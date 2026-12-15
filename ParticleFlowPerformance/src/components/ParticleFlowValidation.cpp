/*
 * Copyright (c) 2020-2024 Key4hep-Project.
 *
 * This file is part of Key4hep.
 * See https://key4hep.github.io/key4hep-doc/ for further info.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include "PFValidationMatching.h"

// k4FWCore
#include "k4FWCore/Consumer.h"
#include "k4Interface/IGeoSvc.h"

// Gaudi
#include "Gaudi/Property.h"
#include "GaudiKernel/ServiceHandle.h"

// EDM4hep
#include "edm4hep/CaloHitMCParticleLinkCollection.h"
#include "edm4hep/Constants.h"
#include "edm4hep/MCParticleCollection.h"
#include "edm4hep/ReconstructedParticleCollection.h"
#include "edm4hep/TrackCollection.h"
#include "edm4hep/TrackMCParticleLinkCollection.h"
#include "edm4hep/TrackState.h"
#include "edm4hep/utils/kinematics.h"

// DD4hep
#include "DD4hep/Detector.h"
#include "DD4hep/Volumes.h"

// ROOT
#include "Math/VectorUtil.h"
#include "TFile.h"
#include "TNamed.h"
#include "TTree.h"

// STL
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace {

/// The matchings, see ParticleFlowValidation. To remove one, remove its entries here, its case in
/// runMatchers and its table function.
enum Matcher : int { kA, kAe, kAw, kT };
/// in the order of Matcher, used in the property Matchers and the branch names
constexpr auto kMatcherNames = std::to_array<std::string_view>({"A", "Ae", "Aw", "T"});
constexpr int kNMatchers = kMatcherNames.size();
static_assert(kNMatchers == kT + 1, "one entry of kMatcherNames per Matcher");

/// position of an MC particle in mcParticles, -1 for a particle of another collection
int indexIn(const edm4hep::MCParticleCollection& mcParticles, const edm4hep::MCParticle& mc) {
  const auto id = mc.getObjectID();
  return id.collectionID == mcParticles.getID() ? id.index : -1;
}

/// A calorimeter hit or a track: a node of the IoU matchings
struct Node {
  double weight = 0.; ///< energy for hits, momentum at the IP for tracks (0 if undefined)
  int bestMC = -1;    ///< MC particle with the largest link weight (ties: the lower MC index, as argmax)
  float bestWeight = -1.f;
  int truth = -1; ///< target
  int reco = -1;  ///< PFO, the first one containing the node

  void addLink(int mc, float w) {
    if (bestMC < 0 || w > bestWeight || (w == bestWeight && mc < bestMC)) {
      bestWeight = w;
      bestMC = mc;
    }
  }
};
using NodeMap = std::unordered_map<podio::ObjectID, Node>;

struct Nodes {
  NodeMap hits;
  NodeMap tracks;
};

/// The truth targets of one event. MC particles are numbered as in their collection, targets as in `targets`.
struct Truth {
  std::vector<double> caloE; ///< per MC particle: energy of its calorimeter hits
  std::vector<int> nHits;
  std::vector<double> trackP; ///< per MC particle: momentum of its tracks
  std::vector<int> nTracks;
  std::vector<char> isCaloTarget;
  std::vector<int> targets; ///< MC particle per target

  int nTargets() const { return targets.size(); }
};

/// The reconstructed particles of one event
struct Reco {
  const edm4hep::ReconstructedParticleCollection& pfos;
  std::vector<double> caloE; ///< per PFO: energy of the hits it owns as nodes
  std::vector<int> nHits;
  std::vector<double> trackP; ///< per PFO: momentum of the tracks it owns as nodes
  std::vector<int> nTracks;

  explicit Reco(const edm4hep::ReconstructedParticleCollection& p)
      : pfos(p), caloE(p.size(), 0.), nHits(p.size(), 0), trackP(p.size(), 0.), nTracks(p.size(), 0) {}

  int size() const { return pfos.size(); }
};

/// The matchings of one event, empty for those not run
using Matches = std::array<std::optional<pfval::MatchResult>, kNMatchers>;

} // namespace

/** @struct ParticleFlowValidation
 *
 *  Gaudi Consumer that evaluates the performance of a particle-flow reconstruction by
 *  matching reconstructed particles to Monte Carlo truth targets.
 *
 *  Truth targets are, similar to HitPf (arXiv:2603.04084), the MC particles that enter the
 *  calorimeter: those produced in the tracking region with more than TargetMinCaloEnergy of
 *  reconstructed calorimeter energy. Every calorimeter hit and every track is attributed to the MC
 *  particle with the largest link weight. The tracking region is the one of ddsim: the
 *  tracking_volume of the DD4hep geometry if there is one, otherwise the cylinder given by
 *  tracker_region_rmax and tracker_region_zmax.
 *  Optionally (IncludeTrackOnlyTargets) particles of this region that only left a track are targets as
 *  well, unless one of their descendants is a target (decays and interactions in the tracker).
 *
 *  The matchings between PFOs and targets listed in Matchers (default: A) are computed with an
 *  intersection over union (IoU) of the calorimeter hits and tracks, a threshold and a one-to-one
 *  assignment that maximises the summed IoU:
 *    - A  : node counts (each hit and each track counts 1), as in HitPf
 *    - Ae : energy weighted calorimeter hits, tracks do not contribute (weight 0, as the hit
 *           energies used by HitPf)
 *    - Aw : energy weighted, hits with their energy and tracks with their momentum
 *    - T  : the track decides: a pair in which the PFO or the target has a track (used by a PFO)
 *           gets the IoU of the momentum-weighted tracks alone, all other pairs that of the
 *           energy-weighted calorimeter hits (Aw with an infinite track weight)
 *
 *  input:
 *    - MC particles                           : edm4hep::MCParticleCollection
 *    - reconstructed particles (PFOs)         : edm4hep::ReconstructedParticleCollection
 *    - calorimeter hit to MC links            : edm4hep::CaloHitMCParticleLinkCollection
 *    - track to MC links                      : edm4hep::TrackMCParticleLinkCollection
 *
 *  output:
 *    - ROOT file with the tree "events", one entry per event: vectors with one element per target
 *      ("target_E", ...) and per PFO ("pfo_E", ...) and event-level quantities. The matchings are
 *      given by indices: target_A_match is the position of the matched PFO in the vectors pfo_*,
 *      pfo_A_match that of the matched target in the vectors target_* (-1: unmatched)
 */
struct ParticleFlowValidation final
    : k4FWCore::Consumer<void(const edm4hep::MCParticleCollection&, const edm4hep::ReconstructedParticleCollection&,
                              const edm4hep::CaloHitMCParticleLinkCollection&,
                              const edm4hep::TrackMCParticleLinkCollection&)> {

  ParticleFlowValidation(const std::string& name, ISvcLocator* svcLoc)
      : Consumer(name, svcLoc,
                 {
                     KeyValues("MCParticles", {edm4hep::labels::MCParticles}),
                     KeyValues("PFOs", {"PandoraPFOs"}),
                     KeyValues("CaloHitMCLinks", {"CalohitMCTruthLink"}),
                     KeyValues("TrackMCLinks", {"SiTracksMCTruthLink"}),
                 }) {}

  // ---------------------------------------------------------------------------
  StatusCode initialize() override {
    if (const auto sc = Consumer::initialize(); sc.isFailure()) {
      return sc;
    }
    if (findMatchers().isFailure()) {
      return StatusCode::FAILURE;
    }
    if (!m_geoSvc) {
      error() << "Unable to retrieve the GeoSvc " << m_geoSvc.name() << endmsg;
      return StatusCode::FAILURE;
    }
    auto* detector = m_geoSvc->getDetector();
    if (!detector) {
      error() << "GeoSvc did not provide a DD4hep detector" << endmsg;
      return StatusCode::FAILURE;
    }
    if (findTrackingRegion(*detector).isFailure()) {
      return StatusCode::FAILURE;
    }
    const double origin[3] = {0., 0., 0.};
    double field[3] = {0., 0., 0.};
    detector->field().magneticField(origin, field);
    m_Bz = field[2] / dd4hep::tesla;
    info() << "Tracking region: " << m_trackingRegion.description() << "; Bz = " << m_Bz << " T" << endmsg;

    m_outFile = std::make_unique<TFile>(m_outputFile.value().c_str(), "RECREATE");
    if (!m_outFile || m_outFile->IsZombie()) {
      error() << "Cannot open output file: " << m_outputFile.value() << endmsg;
      return StatusCode::FAILURE;
    }
    bookTree();
    return StatusCode::SUCCESS;
  }

  // ---------------------------------------------------------------------------
  void operator()(const edm4hep::MCParticleCollection& mcParticles,
                  const edm4hep::ReconstructedParticleCollection& pfos,
                  const edm4hep::CaloHitMCParticleLinkCollection& caloLinks,
                  const edm4hep::TrackMCParticleLinkCollection& trackLinks) const override {
    Nodes nodes = attributeNodes(caloLinks, trackLinks, mcParticles);
    const Truth truth = findTargets(mcParticles, nodes);
    const Reco reco = collectPFOs(pfos, nodes);
    const Matches matches = runMatchers(nodes, truth, reco);

    std::lock_guard<std::mutex> lock(m_mutex); // the tree and its branch buffers are shared by all events
    fillTargets(mcParticles, truth, reco, matches);
    fillPFOs(reco, matches);
    fillEvent(mcParticles, truth, reco);
    m_tree->Fill();
  }

  // ---------------------------------------------------------------------------
  StatusCode finalize() override {
    if (m_outFile) {
      m_outFile->cd();
      std::ostringstream cfg;
      cfg << "PFOs=" << locations("PFOs") << ";MCParticles=" << locations("MCParticles")
          << ";CaloHitMCLinks=" << locations("CaloHitMCLinks") << ";TrackMCLinks=" << locations("TrackMCLinks")
          << ";Matchers=" << join(m_matcherNames.value()) << ";TargetMinCaloEnergy=" << m_minCaloEnergy.value()
          << ";IncludeTrackOnlyTargets=" << m_includeTrackOnly.value() << ";IoUThreshold=" << m_iouThreshold.value()
          << ";TrackingRegion=" << m_trackingRegion.description() << ";Bz=" << m_Bz;
      TNamed("configuration", cfg.str().c_str()).Write();
      m_tree->Write();
      m_outFile->Close();
    }
    return Consumer::finalize();
  }

private:
  /// pT [GeV] = kPtPerFieldRadius * Bz [T] * R [mm], R = 1 / |omega|
  static constexpr double kPtPerFieldRadius = 0.299792458e-3;

  static std::string join(const std::vector<std::string>& names) {
    std::string out;
    for (const auto& name : names) {
      out += (out.empty() ? "" : ",") + name;
    }
    return out;
  }

  std::string locations(std::string_view input) const { return join(inputLocations(input)); }

  /// the matchings in Matchers
  StatusCode findMatchers() {
    m_matchers.clear();
    for (const auto& name : m_matcherNames.value()) {
      const auto it = std::ranges::find(kMatcherNames, name);
      if (it == kMatcherNames.end()) {
        error() << "Unknown matching " << name << " in Matchers" << endmsg;
        return StatusCode::FAILURE;
      }
      const auto matcher = Matcher(it - kMatcherNames.begin());
      if (runs(matcher)) {
        error() << "Matching " << name << " given twice in Matchers" << endmsg;
        return StatusCode::FAILURE;
      }
      m_matchers.push_back(matcher);
    }
    if (m_matchers.empty()) {
      error() << "No matching in Matchers" << endmsg;
      return StatusCode::FAILURE;
    }
    return StatusCode::SUCCESS;
  }

  bool runs(Matcher m) const { return std::ranges::find(m_matchers, m) != m_matchers.end(); }

  // ---------------------------------------------------------------------------
  // truth targets

  /// Every calorimeter hit and track with a link, attributed to the MC particle with the largest link weight
  Nodes attributeNodes(const edm4hep::CaloHitMCParticleLinkCollection& caloLinks,
                       const edm4hep::TrackMCParticleLinkCollection& trackLinks,
                       const edm4hep::MCParticleCollection& mcParticles) const {
    Nodes nodes;
    addLinks(nodes.hits, caloLinks, mcParticles, [](const edm4hep::CalorimeterHit& hit) { return hit.getEnergy(); });
    addLinks(nodes.tracks, trackLinks, mcParticles, [this](const edm4hep::Track& track) { return trackWeight(track); });
    return nodes;
  }

  template <typename Links, typename WeightOf>
  static void addLinks(NodeMap& nodes, const Links& links, const edm4hep::MCParticleCollection& mcParticles,
                       const WeightOf& weightOf) {
    for (const auto& link : links) {
      const int mc = indexIn(mcParticles, link.getTo());
      if (mc < 0) {
        continue;
      }
      const auto object = link.getFrom();
      auto [it, inserted] = nodes.try_emplace(object.getObjectID());
      if (inserted) {
        it->second.weight = weightOf(object);
      }
      it->second.addLink(mc, link.getWeight());
    }
  }

  /// The truth targets (see above); sets the target of the nodes
  Truth findTargets(const edm4hep::MCParticleCollection& mcParticles, Nodes& nodes) const {
    const int nMC = mcParticles.size();
    Truth truth;
    truth.caloE.assign(nMC, 0.);
    truth.nHits.assign(nMC, 0);
    truth.trackP.assign(nMC, 0.);
    truth.nTracks.assign(nMC, 0);
    std::vector<char> inRegion(nMC);
    for (int i = 0; i < nMC; ++i) {
      const auto& v = mcParticles[i].getVertex();
      inRegion[i] = m_trackingRegion.contains(v.x, v.y, v.z);
    }
    // If a decay from the generator happens behind the tracker (e.g. a K0S in the calorimeter), ddsim attributes the
    // hits to the decay products. They belong to the particle that left the tracker, as if Geant4 had decayed it.
    for (auto& [id, node] : nodes.hits) {
      while (node.bestMC >= 0 && !inRegion[node.bestMC] && !mcParticles[node.bestMC].isCreatedInSimulation()) {
        const auto parents = mcParticles[node.bestMC].getParents();
        node.bestMC = parents.empty() ? -1 : indexIn(mcParticles, parents[0]);
      }
      if (node.bestMC >= 0) {
        truth.caloE[node.bestMC] += node.weight;
        ++truth.nHits[node.bestMC];
      }
    }
    for (const auto& [id, node] : nodes.tracks) {
      ++truth.nTracks[node.bestMC];
      truth.trackP[node.bestMC] += node.weight;
    }
    // Only particles produced in the tracking region can be targets. ddsim also keeps backscatter from the calorimeter.
    truth.isCaloTarget.resize(nMC);
    for (int i = 0; i < nMC; ++i) {
      truth.isCaloTarget[i] = inRegion[i] && truth.caloE[i] > m_minCaloEnergy.value();
    }
    // A particle that only left a track is a target only if none of its descendants is a target:
    // after a decay or interaction in the tracker the daughters are the targets, otherwise the
    // same particle would be counted twice. A descendant from the region with a track is always a
    // target or has one among its own descendants, so the deepest particle with a track or
    // calorimeter hits wins (e.g. the muon of a pi -> mu decay in the tracker, also if the track
    // mostly follows the pion).
    std::vector<char> hasTargetBelow(nMC, false);
    std::vector<int> toVisit; // particles whose ancestors still have to be marked
    for (int i = 0; i < nMC; ++i) {
      if (truth.isCaloTarget[i] || (inRegion[i] && truth.nTracks[i] > 0)) {
        toVisit.push_back(i);
      }
    }
    while (!toVisit.empty()) {
      const int i = toVisit.back();
      toVisit.pop_back();
      for (const auto& parent : mcParticles[i].getParents()) {
        const int p = indexIn(mcParticles, parent);
        if (p >= 0 && !hasTargetBelow[p]) {
          hasTargetBelow[p] = true;
          toVisit.push_back(p);
        }
      }
    }
    std::vector<int> targetOf(nMC, -1); // target per MC particle, -1 if none
    for (int i = 0; i < nMC; ++i) {
      const bool trackTarget = m_includeTrackOnly.value() && inRegion[i] && !truth.isCaloTarget[i] &&
                               truth.nTracks[i] > 0 && !hasTargetBelow[i];
      if (truth.isCaloTarget[i] || trackTarget) {
        targetOf[i] = truth.targets.size();
        truth.targets.push_back(i);
      }
    }
    for (auto& [id, node] : nodes.hits) {
      node.truth = node.bestMC >= 0 ? targetOf[node.bestMC] : -1;
    }
    for (auto& [id, node] : nodes.tracks) {
      node.truth = targetOf[node.bestMC];
    }
    return truth;
  }

  // ---------------------------------------------------------------------------
  // reconstructed particles

  /// Sets the PFO of the nodes (the first PFO containing it) and adds the PFO hits and tracks without a link
  Reco collectPFOs(const edm4hep::ReconstructedParticleCollection& pfos, Nodes& nodes) const {
    Reco reco(pfos);
    for (int i = 0; i < reco.size(); ++i) {
      for (const auto& cluster : reco.pfos[i].getClusters()) {
        for (const auto& hit : cluster.getHits()) {
          auto [it, inserted] = nodes.hits.try_emplace(hit.getObjectID());
          if (inserted) {
            it->second.weight = hit.getEnergy();
          }
          if (it->second.reco < 0) {
            it->second.reco = i;
            reco.caloE[i] += it->second.weight;
            ++reco.nHits[i];
          }
        }
      }
      for (const auto& track : reco.pfos[i].getTracks()) {
        auto [it, inserted] = nodes.tracks.try_emplace(track.getObjectID());
        if (inserted) {
          it->second.weight = trackWeight(track);
        }
        if (it->second.reco < 0) {
          it->second.reco = i;
          reco.trackP[i] += it->second.weight;
          ++reco.nTracks[i];
        }
      }
    }
    return reco;
  }

  /// weight of a track node in the energy-weighted matchings: its momentum [GeV] at the IP, 0 if the track has no
  /// state there or the momentum is undefined (omega or Bz zero)
  double trackWeight(const edm4hep::Track& track) const {
    const auto state = track.getTrackState(edm4hep::TrackState::AtIP);
    if (!state || state->omega == 0.f || !std::isfinite(state->omega) || m_Bz == 0.) {
      return 0.;
    }
    const double pt = kPtPerFieldRadius * std::abs(m_Bz / state->omega);
    return pt * std::hypot(1., state->tanLambda); // tanLambda = pz / pt
  }

  // ---------------------------------------------------------------------------
  // matchings, one function each

  Matches runMatchers(const Nodes& nodes, const Truth& truth, const Reco& reco) const {
    const double threshold = m_iouThreshold.value();
    Matches matches;
    for (const Matcher m : m_matchers) {
      auto& result = matches[m];
      switch (m) {
      case kA:
        result = pfval::matchByIoU(tableA(nodes, truth, reco), threshold);
        break;
      case kAe:
        result = pfval::matchByIoU(tableAe(nodes, truth, reco), threshold);
        break;
      case kAw:
        result = pfval::matchByIoU(tableAw(nodes, truth, reco), threshold);
        break;
      case kT:
        result = pfval::matchByIoU(tableT(nodes, truth, reco), threshold);
        break;
      }
    }
    return matches;
  }

  /// A: every hit and every track counts 1, as in HitPf
  static pfval::OverlapTable tableA(const Nodes& nodes, const Truth& truth, const Reco& reco) {
    pfval::OverlapTable table(reco.size(), truth.nTargets());
    for (const auto& [id, node] : nodes.hits) {
      table.addNode(node.reco, node.truth, 1.);
    }
    for (const auto& [id, node] : nodes.tracks) {
      table.addNode(node.reco, node.truth, 1.);
    }
    return table;
  }

  /// Ae: the hits with their energy, tracks do not contribute
  static pfval::OverlapTable tableAe(const Nodes& nodes, const Truth& truth, const Reco& reco) {
    pfval::OverlapTable table(reco.size(), truth.nTargets());
    for (const auto& [id, node] : nodes.hits) {
      table.addNode(node.reco, node.truth, node.weight);
    }
    return table;
  }

  /// Aw: the hits with their energy, the tracks with their momentum
  static pfval::OverlapTable tableAw(const Nodes& nodes, const Truth& truth, const Reco& reco) {
    pfval::OverlapTable table(reco.size(), truth.nTargets());
    for (const auto& [id, node] : nodes.hits) {
      table.addNode(node.reco, node.truth, node.weight);
    }
    for (const auto& [id, node] : nodes.tracks) {
      table.addNode(node.reco, node.truth, node.weight);
    }
    return table;
  }

  /// T: the tracks decide wherever there is one (in the PFO or, used by a PFO, in the target), otherwise the
  /// hits with their energy; tracks that no PFO uses do not keep their target from matching its cluster
  static pfval::OverlapTable tableT(const Nodes& nodes, const Truth& truth, const Reco& reco) {
    pfval::OverlapTable table(reco.size(), truth.nTargets());
    for (const auto& [id, node] : nodes.hits) {
      table.addNode(node.reco, node.truth, node.weight);
    }
    for (const auto& [id, node] : nodes.tracks) {
      if (node.reco >= 0) {
        table.addFirstTierNode(node.reco, node.truth, node.weight);
      }
    }
    return table;
  }

  // ---------------------------------------------------------------------------
  // output tree: the vectors have one element per target or PFO of the event

  struct TargetMatch {
    std::vector<int> match; ///< position of the matched PFO, -1 if unmatched
    std::vector<float> iou, bestIoU;
    std::vector<float> angle; ///< between the momenta of the target and the PFO, NaN if unmatched
  };
  struct TargetBranches {
    std::vector<int> mcIndex, pdg, cls, genStatus;
    std::vector<bool> isCreatedInSimulation, isTrackOnly;
    std::vector<float> charge, E, p, theta, phi, vx, vy, vz;
    std::vector<float> caloE, trackP;
    std::vector<int> nHits, nTracks;
    std::array<TargetMatch, kNMatchers> match;
  };
  struct PFOMatch {
    std::vector<int> match; ///< position of the matched target, -1 if unmatched
    std::vector<float> bestIoU;
  };
  struct PFOBranches {
    std::vector<int> pdg, cls;
    std::vector<float> charge, E, p, theta, phi, caloE, trackP;
    std::vector<int> nHits, nTracks, nClusters;
    std::array<PFOMatch, kNMatchers> match;
  };
  struct EventBranches {
    float trueVisE = 0.f, trueVisM = 0.f, recoVisE = 0.f, recoVisM = 0.f, genVisE = 0.f, genVisM = 0.f;
    float trueCaloVisE = 0.f, trueCaloVisM = 0.f; // calorimeter targets only (without track-only targets)
  };

  void fillTargets(const edm4hep::MCParticleCollection& mcParticles, const Truth& truth, const Reco& reco,
                   const Matches& matches) const {
    auto& T = m_targets;
    T = {};
    for (int t = 0; t < truth.nTargets(); ++t) {
      const int i = truth.targets[t];
      const auto mc = mcParticles[i];
      const auto p4 = edm4hep::utils::p4(mc, edm4hep::utils::UseEnergy);
      T.mcIndex.push_back(i);
      T.pdg.push_back(mc.getPDG());
      T.cls.push_back(int(pfval::classify(mc.getPDG(), mc.getCharge())));
      T.charge.push_back(mc.getCharge());
      T.genStatus.push_back(mc.getGeneratorStatus());
      T.isCreatedInSimulation.push_back(mc.isCreatedInSimulation());
      T.isTrackOnly.push_back(!truth.isCaloTarget[i]);
      T.E.push_back(p4.E());
      T.p.push_back(p4.P());
      T.theta.push_back(p4.Theta());
      T.phi.push_back(p4.Phi());
      T.vx.push_back(mc.getVertex().x);
      T.vy.push_back(mc.getVertex().y);
      T.vz.push_back(mc.getVertex().z);
      T.caloE.push_back(truth.caloE[i]);
      T.nHits.push_back(truth.nHits[i]);
      T.nTracks.push_back(truth.nTracks[i]);
      T.trackP.push_back(truth.trackP[i]);
      for (const Matcher m : m_matchers) {
        const auto& result = *matches[m];
        const int r = result.truthToReco[t];
        auto& M = T.match[m];
        M.match.push_back(r);
        M.iou.push_back(result.truthIoU[t]);
        M.bestIoU.push_back(result.truthBestIoU[t]);
        M.angle.push_back(
            r >= 0 ? ROOT::Math::VectorUtil::Angle(p4, edm4hep::utils::p4(reco.pfos[r], edm4hep::utils::UseEnergy))
                   : std::nan(""));
      }
    }
  }

  void fillPFOs(const Reco& reco, const Matches& matches) const {
    auto& P = m_pfos;
    P = {};
    for (int r = 0; r < reco.size(); ++r) {
      const auto pfo = reco.pfos[r];
      const auto p4 = edm4hep::utils::p4(pfo, edm4hep::utils::UseEnergy);
      P.pdg.push_back(pfo.getPDG());
      P.cls.push_back(int(pfval::classify(pfo.getPDG(), pfo.getCharge())));
      P.charge.push_back(pfo.getCharge());
      P.E.push_back(p4.E());
      P.p.push_back(p4.P());
      P.theta.push_back(p4.Theta());
      P.phi.push_back(p4.Phi());
      P.caloE.push_back(reco.caloE[r]);
      P.nHits.push_back(reco.nHits[r]);
      P.nTracks.push_back(reco.nTracks[r]);
      P.trackP.push_back(reco.trackP[r]);
      P.nClusters.push_back(pfo.getClusters().size());
      for (const Matcher m : m_matchers) {
        P.match[m].match.push_back(matches[m]->recoToTruth[r]);
        P.match[m].bestIoU.push_back(matches[m]->recoBestIoU[r]);
      }
    }
  }

  void fillEvent(const edm4hep::MCParticleCollection& mcParticles, const Truth& truth, const Reco& reco) const {
    auto& E = m_event;
    edm4hep::LorentzVectorE trueVis, trueCaloVis, recoVis, genVis;
    for (int i : truth.targets) {
      const auto p4 = edm4hep::utils::p4(mcParticles[i], edm4hep::utils::UseEnergy);
      trueVis += p4;
      if (truth.isCaloTarget[i]) {
        trueCaloVis += p4;
      }
    }
    for (const auto& pfo : reco.pfos) {
      recoVis += edm4hep::utils::p4(pfo, edm4hep::utils::UseEnergy);
    }
    for (const auto& mc : mcParticles) {
      const int apdg = std::abs(mc.getPDG());
      if (mc.getGeneratorStatus() == 1 && apdg != 12 && apdg != 14 && apdg != 16) {
        genVis += edm4hep::utils::p4(mc, edm4hep::utils::UseEnergy);
      }
    }
    E.trueVisE = trueVis.E();
    E.trueVisM = trueVis.M();
    E.trueCaloVisE = trueCaloVis.E();
    E.trueCaloVisM = trueCaloVis.M();
    E.recoVisE = recoVis.E();
    E.recoVisM = recoVis.M();
    E.genVisE = genVis.E();
    E.genVisM = genVis.M();
  }

  void bookTree() {
    m_outFile->cd();
    m_tree = new TTree("events", "particle-flow validation: truth targets and PFOs per event");
    auto* t = m_tree;

    auto& T = m_targets;
    t->Branch("target_mcIndex", &T.mcIndex);
    t->Branch("target_pdg", &T.pdg);
    t->Branch("target_cls", &T.cls);
    t->Branch("target_charge", &T.charge);
    t->Branch("target_genStatus", &T.genStatus);
    t->Branch("target_isCreatedInSimulation", &T.isCreatedInSimulation);
    t->Branch("target_isTrackOnly", &T.isTrackOnly);
    t->Branch("target_E", &T.E);
    t->Branch("target_p", &T.p);
    t->Branch("target_theta", &T.theta);
    t->Branch("target_phi", &T.phi);
    t->Branch("target_vx", &T.vx);
    t->Branch("target_vy", &T.vy);
    t->Branch("target_vz", &T.vz);
    t->Branch("target_caloE", &T.caloE);
    t->Branch("target_nHits", &T.nHits);
    t->Branch("target_nTracks", &T.nTracks);
    t->Branch("target_trackP", &T.trackP);

    auto& P = m_pfos;
    t->Branch("pfo_pdg", &P.pdg);
    t->Branch("pfo_cls", &P.cls);
    t->Branch("pfo_charge", &P.charge);
    t->Branch("pfo_E", &P.E);
    t->Branch("pfo_p", &P.p);
    t->Branch("pfo_theta", &P.theta);
    t->Branch("pfo_phi", &P.phi);
    t->Branch("pfo_caloE", &P.caloE);
    t->Branch("pfo_nHits", &P.nHits);
    t->Branch("pfo_nTracks", &P.nTracks);
    t->Branch("pfo_trackP", &P.trackP);
    t->Branch("pfo_nClusters", &P.nClusters);

    for (const Matcher m : m_matchers) {
      const std::string name(kMatcherNames[m]);
      t->Branch(("target_" + name + "_match").c_str(), &T.match[m].match);
      t->Branch(("target_" + name + "_iou").c_str(), &T.match[m].iou);
      t->Branch(("target_" + name + "_bestIoU").c_str(), &T.match[m].bestIoU);
      t->Branch(("target_" + name + "_angle").c_str(), &T.match[m].angle);
      t->Branch(("pfo_" + name + "_match").c_str(), &P.match[m].match);
      t->Branch(("pfo_" + name + "_bestIoU").c_str(), &P.match[m].bestIoU);
    }

    auto& E = m_event;
    t->Branch("trueVisE", &E.trueVisE);
    t->Branch("trueVisM", &E.trueVisM);
    t->Branch("trueCaloVisE", &E.trueCaloVisE);
    t->Branch("trueCaloVisM", &E.trueCaloVisM);
    t->Branch("recoVisE", &E.recoVisE);
    t->Branch("recoVisM", &E.recoVisM);
    t->Branch("genVisE", &E.genVisE);
    t->Branch("genVisM", &E.genVisM);
  }

  // ---------------------------------------------------------------------------
  // geometry

  /// the tracking region of ddsim, in which it keeps the secondaries: the shape tracking_volume
  /// (Geant4TVUserParticleHandler), or the cylinder of the constants tracker_region_* (Geant4TCUserParticleHandler)
  struct TrackingRegion {
    dd4hep::Volume volume;                  ///< used if valid
    double rMax = 0., zMin = 0., zMax = 0.; ///< cylinder [mm]

    /// true if the point [mm] lies in the region
    bool contains(double x, double y, double z) const {
      if (volume.isValid()) {
        const double point[3] = {x * dd4hep::mm, y * dd4hep::mm, z * dd4hep::mm};
        return volume->Contains(point);
      }
      return std::hypot(x, y) <= rMax && z >= zMin && z <= zMax;
    }

    std::string description() const {
      if (volume.isValid()) {
        return "tracking_volume";
      }
      std::ostringstream out;
      out << "cylinder with r < " << rMax << " mm, " << zMin << " < z < " << zMax << " mm";
      return out.str();
    }
  };

  StatusCode findTrackingRegion(const dd4hep::Detector& detector) {
    m_trackingRegion.volume = detector.trackingVolume();
    if (m_trackingRegion.volume.isValid()) {
      return StatusCode::SUCCESS;
    }
    const auto& constants = detector.constants();
    if (!constants.contains("tracker_region_rmax") || !constants.contains("tracker_region_zmax")) {
      error() << "The geometry has neither a tracking_volume nor the constants tracker_region_rmax and "
                 "tracker_region_zmax"
              << endmsg;
      return StatusCode::FAILURE;
    }
    m_trackingRegion.rMax = detector.constant<double>("tracker_region_rmax") / dd4hep::mm;
    m_trackingRegion.zMax = detector.constant<double>("tracker_region_zmax") / dd4hep::mm;
    m_trackingRegion.zMin = constants.contains("tracker_region_zmin")
                                ? detector.constant<double>("tracker_region_zmin") / dd4hep::mm
                                : -m_trackingRegion.zMax;
    return StatusCode::SUCCESS;
  }

  // ---------------------------------------------------------------------------
  Gaudi::Property<std::string> m_outputFile{this, "OutputFile", "pflow_validation.root", "Output ROOT file"};
  Gaudi::Property<double> m_minCaloEnergy{this, "TargetMinCaloEnergy", 0.01,
                                          "Minimum reconstructed calorimeter energy [GeV] of a truth target"};
  Gaudi::Property<bool> m_includeTrackOnly{this, "IncludeTrackOnlyTargets", false,
                                           "Also use MC particles that only left a track as targets, if none of their "
                                           "descendants is a target (false as in HitPf: their PFOs count as fakes)"};
  Gaudi::Property<std::vector<std::string>> m_matcherNames{
      this, "Matchers", {"A"}, "Matchings to compute: A, Ae, Aw, T"};
  Gaudi::Property<double> m_iouThreshold{this, "IoUThreshold", 0.25, "Minimum IoU of a matched PFO-target pair"};
  ServiceHandle<IGeoSvc> m_geoSvc{this, "GeoSvcName", "GeoSvc", "Geometry service"};

  std::vector<Matcher> m_matchers; ///< from Matchers
  TrackingRegion m_trackingRegion;
  double m_Bz = 0.;

  std::unique_ptr<TFile> m_outFile;
  TTree* m_tree = nullptr; // owned by m_outFile
  mutable TargetBranches m_targets;
  mutable PFOBranches m_pfos;
  mutable EventBranches m_event;

  mutable std::mutex m_mutex;
};

DECLARE_COMPONENT(ParticleFlowValidation)
