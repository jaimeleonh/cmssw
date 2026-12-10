#include <deque>
#include <limits>

#include <Eigen/Core>

#include "DataFormats/L1ScoutingSoA/interface/alpaka/AssociationMapDevice.h"
#include "DataFormats/L1ScoutingSoA/interface/alpaka/BxLookupDevice.h"
#include "DataFormats/L1ScoutingSoA/interface/alpaka/PFCandidateDeviceCollection.h"
#include "DataFormats/L1ScoutingSoA/interface/alpaka/SoftJetDeviceTensor.h"
#include "DataFormats/L1ScoutingSoA/interface/alpaka/VertexDeviceCollection.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "HeterogeneousCore/AlpakaCore/interface/alpaka/EDPutToken.h"
#include "HeterogeneousCore/AlpakaCore/interface/alpaka/Event.h"
#include "HeterogeneousCore/AlpakaCore/interface/alpaka/EventSetup.h"
#include "HeterogeneousCore/AlpakaCore/interface/alpaka/MakerMacros.h"
#include "HeterogeneousCore/AlpakaCore/interface/alpaka/stream/FixedQueueEDProducer.h"
#include "HeterogeneousCore/AlpakaInterface/interface/config.h"
#include "L1TriggerScouting/JetTagging/plugins/alpaka/TransformKernelTorchScript.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "PhysicsTools/ONNXRuntime/interface/Backend.h"
#include "PhysicsTools/ONNXRuntimeAlpaka/interface/TensorCollection.h"
#include "PhysicsTools/ONNXRuntimeAlpaka/interface/alpaka/AlpakaSession.h"
#include "PerfTools/Perfetto/interface/CMSSWPerfettoTrace.h"

namespace ALPAKA_ACCELERATOR_NAMESPACE::l1sc {

  // ONNX Runtime counterpart of SoftJetIdML: jets' constituents are transformed
  // on device into the ParticleTransformer input tensors, scored with ONNX
  // Runtime through PhysicsTools/ONNXRuntimeAlpaka, and the b-jet score is
  // written to the same SoftJetOutputDeviceTensor produced by the PyTorch module.
  //
  // Legacy ParticleTransformer graphs exported with advanced indexed assignment
  // require maxBatchSize=1. Re-export with batch-preserving pair scatters to
  // support larger batches and a smaller final batch.
  class SoftJetIdMLONNXTorchScript : public stream::FixedQueueEDProducer<> {
  public:
    SoftJetIdMLONNXTorchScript(const edm::ParameterSet& params)
        : FixedQueueEDProducer<>(params),
          pf_token_{consumes(params.getParameter<edm::InputTag>("pf"))},
          jets_token_{consumes(params.getParameter<edm::InputTag>("jets"))},
          association_map_token_{consumes(params.getParameter<edm::InputTag>("clusters"))},
          jet_bx_lookup_token_{consumes(params.getParameter<edm::InputTag>("jetBxLookup"))},
          vertex_token_{consumes(params.getParameter<edm::InputTag>("vertices"))},
          vertex_bx_lookup_token_{consumes(params.getParameter<edm::InputTag>("vertexBxLookup"))},
          soft_jet_token_{produces()},
          backend_{cms::Ort::parseBackend(params.getParameter<std::string>("backend"))},
          session_(params.getParameter<edm::FileInPath>("model").fullPath(), backend_),
          max_batch_size_{params.getParameter<uint32_t>("maxBatchSize")} {}

    static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
      edm::ParameterSetDescription desc;
      desc.add<edm::FileInPath>("model");
      desc.add<std::string>("backend", "tensorrt");
      desc.add<edm::InputTag>("pf");
      desc.add<edm::InputTag>("jets");
      desc.add<edm::InputTag>("clusters");
      desc.add<edm::InputTag>("jetBxLookup");
      desc.add<edm::InputTag>("vertices");
      desc.add<edm::InputTag>("vertexBxLookup");
      desc.add<uint32_t>("maxBatchSize", 1);
      descriptions.addWithDefaultLabel(desc);
    }

    void beginStream(edm::StreamID id, Queue queue) override {
      // Create the ONNX Runtime session on this producer's fixed Alpaka queue.
      // The selected execution provider is set by the "backend" parameter.
      session_.bind(queue);

      if (session_.usedCudaFallback()) {
        edm::LogWarning("SoftJetIdMLONNX")
            << "Stream " << id.value() << ": " << cms::Ort::backendName(backend_)
            << " initialization failed, running on the CUDA fallback execution provider";
      } else {
        edm::LogInfo("SoftJetIdMLONNX")
            << "Stream " << id.value() << ": using " << cms::Ort::backendName(backend_)
            << " execution provider";
      }
    }

    void produce(device::Event& event, const device::EventSetup& event_setup) override {
      CMS_PERFETTO_SCOPE("SoftJetIdMLONNXTorchScript produce()");
      // input collections
      const auto& pf = event.get(pf_token_);
      const auto& jets = event.get(jets_token_);
      const auto& association_map = event.get(association_map_token_);
      const auto& jetBxLookup = event.get(jet_bx_lookup_token_);
      const auto& vertices = event.get(vertex_token_);
      const auto& vertexBxLookup = event.get(vertex_bx_lookup_token_);
      SoftJetNewInputDeviceTensor input_tensor =
          kernels::torchscript::transform(event.queue(), pf, jets, association_map, jetBxLookup, vertices, vertexBxLookup);

      const auto job_size = association_map.const_view().offset().metadata().size() - 1;
      auto output_tensor = SoftJetOutputDeviceTensor(event.queue(), job_size);
      output_tensor.zeroInitialise(event.queue());

      if (job_size > 0) {
        CMS_PERFETTO_SCOPE("Run Batched SoftJet ONNX Inference");
        const auto batch_size = std::min<uint32_t>(job_size, max_batch_size_);
        const auto num_batches = (job_size + batch_size - 1) / batch_size;

        // raw softmax scores, one [batch, 2] tensor per batch

        auto input_records = input_tensor.view().records();
        auto output_records = output_tensor.view().records();

        for (uint32_t batch_idx = 0; batch_idx < (num_batches - 1); ++batch_idx) {
          cms::Ort::alpakatools::TensorCollection<Queue> inputs(static_cast<int>(batch_size),
                                                                static_cast<int>(job_size));
          cms::Ort::alpakatools::TensorCollection<Queue> outputs(static_cast<int>(batch_size),
                                                                  static_cast<int>(job_size));

          // inputs.add<SoftJetNewInputTensorSoA>("pf_points", batch_idx, input_records.points());
          inputs.add<SoftJetNewInputTensorSoA>("pf_features", batch_idx, input_records.features());
          inputs.add<SoftJetNewInputTensorSoA>("pf_mask", batch_idx, input_records.mask());
          inputs.add<SoftJetNewInputTensorSoA>("jet_features", batch_idx, input_records.jet_features());

          outputs.add<SoftJetOutputTensorSoA>("softmax", batch_idx, output_records.output());

          // ONNX Runtime writes the softmax scores to the staged [batch, 2]
          // buffers, and unpacks them into the scores SoA columns
          session_.forward(event.queue(), inputs, outputs);
        }

      }

      // put device-side product into event
      event.emplace(soft_jet_token_, std::move(output_tensor));
    }

  private:
    // event query tokens
    const device::EDGetToken<PFCandidateDeviceCollection> pf_token_;
    const device::EDGetToken<ClusterObjDeviceCollection> jets_token_;
    // clustering output
    const device::EDGetToken<AssociationMapDevice> association_map_token_;
    const device::EDGetToken<BxLookupDevice> jet_bx_lookup_token_;
    const device::EDGetToken<VertexDeviceCollection> vertex_token_;
    const device::EDGetToken<BxLookupDevice> vertex_bx_lookup_token_;
    // put ml output into event
    const device::EDPutToken<SoftJetOutputDeviceTensor> soft_jet_token_;
    // ONNX Runtime execution provider selected by the "backend" parameter
    const cms::Ort::Backend backend_;
    // ONNX Runtime session bound to the module queue
    ort::AlpakaSession session_;
    // batch size for the inference
    const uint32_t max_batch_size_;
  };

}  // namespace ALPAKA_ACCELERATOR_NAMESPACE::l1sc

DEFINE_FWK_ALPAKA_MODULE(l1sc::SoftJetIdMLONNXTorchScript);
