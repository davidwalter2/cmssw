// CandidateLeafTrackProducer
//
// Emits, per candidate, the tracks of a chosen subset of leaf daughters, plus
// two parallel index vectors so a single-track CVH maker's per-track outputs
// can be keyed back to the candidate AND to the leaf position the downstream
// kinematic fit uses.
//
// `mode` selects the subset:
//   "bachelor" (default) : the DIRECT leaf daughters of the candidate (the
//                          bachelors -- e.g. the B+ -> [J/psi] K kaon). Fit with
//                          the bachelor mass hypothesis by the single-track maker.
//   "jpsi"               : the leaf tracks of daughter(0) (the J/psi composite,
//                          which stage-1 always puts first) -- i.e. the two
//                          muons. Fit with the muon hypothesis.
//   "bachelorUnique"     : the bachelors of all candidates, each distinct track
//                          ONCE (ordered by its row in the source collection), so
//                          that a track shared by several candidates is refitted
//                          once and has one row in its table (NanoAOD Kaon).
//
// The decomposition rule (shared with the two-track maker): a candidate's
// COMPOSITE daughters are two-track subsystems; its DIRECT LEAF daughters are
// single tracks. Generic across channels:
//   B+ -> [J/psi] K            : composite {J/psi}, leaf {K}     -> bachelor {K}, jpsi {mu,mu}
//   Bc -> [J/psi] pi           : composite {J/psi}, leaf {pi}    -> bachelor {pi}
//   B0 -> [J/psi] [K*0]        : composite {J/psi, K*0}, leaf {} -> bachelor {}
//
// Emitted products:
//   reco::TrackCollection (unlabeled) : the selected leaf tracks (value copies,
//                                       preserving the TrackExtraRef so the
//                                       single-track maker reaches the hits).
//   std::vector<int> "candIdx"        : parent candidate row of each track.
//   std::vector<int> "leafIdx"        : the track's position in the candidate's
//                                       canonical leaf ordering (depth-first,
//                                       daughter(0) first) -- the SAME ordering
//                                       JpsiXKinematicFitProducer uses, so the
//                                       fit can map (candIdx, leafIdx) -> refit
//                                       track with no positional assumptions.
// In "bachelorUnique" mode, instead of candIdx and leafIdx:
//   edm::ValueMap<int> "trackIdx"     : keyed to the emitted tracks, the row of
//                                       each in `trackSrc` (-1 = not from it).
//   edm::ValueMap<int> "bach0Row"     : keyed to the candidates, the row in the
//                                       emitted tracks of the first bachelor
//                                       (-1 = none).

#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "Analysis/HitAnalyzer/interface/CandidateLegTrack.h"
#include "DataFormats/Candidate/interface/VertexCompositeCandidate.h"
#include "DataFormats/Candidate/interface/VertexCompositeCandidateFwd.h"
#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/Provenance/interface/ProductID.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Utilities/interface/InputTag.h"

namespace ana_hitanalyzer {

class CandidateLeafTrackProducer : public edm::stream::EDProducer<> {
public:
  explicit CandidateLeafTrackProducer(const edm::ParameterSet& cfg)
      : candToken_(consumes<reco::VertexCompositeCandidateCollection>(
            cfg.getParameter<edm::InputTag>("src"))),
        mode_(cfg.existsAs<std::string>("mode") ? cfg.getParameter<std::string>("mode")
                                                : std::string("bachelor")) {
    if (mode_ != "bachelor" && mode_ != "jpsi" && mode_ != "bachelorUnique")
      throw cms::Exception("Configuration")
          << "CandidateLeafTrackProducer mode must be bachelor|jpsi|bachelorUnique, got '" << mode_ << "'";
    tracksPut_ = produces<reco::TrackCollection>();
    if (mode_ == "bachelorUnique") {
      trackSrcToken_ = consumes<reco::TrackCollection>(cfg.getParameter<edm::InputTag>("trackSrc"));
      trackIdxPut_ = produces<edm::ValueMap<int>>("trackIdx");
      bach0RowPut_ = produces<edm::ValueMap<int>>("bach0Row");
    } else {
      candIdxPut_ = produces<std::vector<int>>("candIdx");
      leafIdxPut_ = produces<std::vector<int>>("leafIdx");
    }
  }

  void produce(edm::Event& iEvent, const edm::EventSetup&) override {
    edm::Handle<reco::VertexCompositeCandidateCollection> candH;
    iEvent.getByToken(candToken_, candH);
    if (mode_ == "bachelorUnique") {
      produceUnique(iEvent, candH);
      return;
    }

    auto tracks = std::make_unique<reco::TrackCollection>();
    auto candIdx = std::make_unique<std::vector<int>>();
    auto leafIdx = std::make_unique<std::vector<int>>();

    const bool wantJpsi = (mode_ == "jpsi");

    for (size_t ic = 0; ic < candH->size(); ++ic) {
      const auto& cand = (*candH)[ic];

      // Canonical leaf ordering (collectLegs, shared with
      // JpsiXKinematicFitProducer / CandidateLeafTrackIndexProducer) -> the
      // global leafIdx of each selected leaf.
      std::vector<const reco::Candidate*> full;
      collectLegs(&cand, full);

      // Membership sets (pointer identity into `full`).
      //  jpsi     : leaves under daughter(0) (the J/psi composite).
      //  bachelor : the DIRECT leaf daughters of the candidate.
      std::vector<const reco::Candidate*> jpsiLeaves;
      if (cand.numberOfDaughters() > 0)
        collectLegs(cand.daughter(0), jpsiLeaves);

      for (size_t g = 0; g < full.size(); ++g) {
        const reco::Candidate* leaf = full[g];
        const reco::TrackRef track = legTrack(leaf);
        if (track.isNull()) continue;

        bool selected = false;
        if (wantJpsi) {
          for (const auto* j : jpsiLeaves)
            if (j == leaf) { selected = true; break; }
        } else {
          // bachelor: leaf is a DIRECT daughter of the candidate.
          for (size_t id = 0; id < cand.numberOfDaughters(); ++id)
            if (cand.daughter(id) == leaf) {
              selected = true;
              break;
            }
        }
        if (!selected) continue;

        tracks->push_back(*track);  // value copy keeps the TrackExtraRef
        candIdx->push_back(static_cast<int>(ic));
        leafIdx->push_back(static_cast<int>(g));
      }
    }

    iEvent.put(tracksPut_, std::move(tracks));
    iEvent.put(candIdxPut_, std::move(candIdx));
    iEvent.put(leafIdxPut_, std::move(leafIdx));
  }

private:
  using Key = std::pair<edm::ProductID, reco::TrackRef::key_type>;

  // The tracks of a candidate's bachelors (its DIRECT leaf daughters), in the
  // canonical leaf order.
  static std::vector<reco::TrackRef> bachelorTracks(const reco::VertexCompositeCandidate& cand) {
    std::vector<const reco::Candidate*> full;
    collectLegs(&cand, full);
    std::vector<reco::TrackRef> out;
    for (const reco::Candidate* leaf : full)
      for (size_t id = 0; id < cand.numberOfDaughters(); ++id)
        if (cand.daughter(id) == leaf) {
          const reco::TrackRef track = legTrack(leaf);
          if (track.isNonnull()) out.push_back(track);
        }
    return out;
  }

  void produceUnique(edm::Event& iEvent, const edm::Handle<reco::VertexCompositeCandidateCollection>& candH) {
    edm::Handle<reco::TrackCollection> srcH;
    iEvent.getByToken(trackSrcToken_, srcH);

    // The bachelors of all candidates, each distinct track once, ordered by
    // (product, key).
    std::map<Key, reco::TrackRef> distinct;
    for (const auto& cand : *candH)
      for (const auto& track : bachelorTracks(cand))
        distinct.emplace(Key(track.id(), track.key()), track);

    auto tracks = std::make_unique<reco::TrackCollection>();
    std::vector<int> trackIdx;
    std::map<Key, int> row;
    for (const auto& [k, track] : distinct) {
      row[k] = static_cast<int>(tracks->size());
      tracks->push_back(*track);  // value copy keeps the TrackExtraRef
      trackIdx.push_back(srcH.isValid() && track.id() == srcH.id() ? static_cast<int>(track.key()) : -1);
    }

    std::vector<int> bach0Row(candH->size(), -1);
    for (size_t ic = 0; ic < candH->size(); ++ic) {
      const auto bach = bachelorTracks((*candH)[ic]);
      if (!bach.empty())
        bach0Row[ic] = row.at(Key(bach[0].id(), bach[0].key()));
    }

    const edm::OrphanHandle<reco::TrackCollection> outH = iEvent.put(tracksPut_, std::move(tracks));
    auto trackIdxMap = std::make_unique<edm::ValueMap<int>>();
    edm::ValueMap<int>::Filler tf(*trackIdxMap);
    tf.insert(outH, trackIdx.begin(), trackIdx.end());
    tf.fill();
    iEvent.put(trackIdxPut_, std::move(trackIdxMap));
    auto bach0RowMap = std::make_unique<edm::ValueMap<int>>();
    edm::ValueMap<int>::Filler bf(*bach0RowMap);
    bf.insert(candH, bach0Row.begin(), bach0Row.end());
    bf.fill();
    iEvent.put(bach0RowPut_, std::move(bach0RowMap));
  }

  const edm::EDGetTokenT<reco::VertexCompositeCandidateCollection> candToken_;
  const std::string mode_;
  edm::EDGetTokenT<reco::TrackCollection> trackSrcToken_;
  edm::EDPutTokenT<reco::TrackCollection> tracksPut_;
  edm::EDPutTokenT<std::vector<int>> candIdxPut_;
  edm::EDPutTokenT<std::vector<int>> leafIdxPut_;
  edm::EDPutTokenT<edm::ValueMap<int>> trackIdxPut_;
  edm::EDPutTokenT<edm::ValueMap<int>> bach0RowPut_;
};

}  // namespace ana_hitanalyzer

using ana_hitanalyzer::CandidateLeafTrackProducer;
DEFINE_FWK_MODULE(CandidateLeafTrackProducer);
