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
#ifndef PFVALIDATION_MATCHING_H
#define PFVALIDATION_MATCHING_H

// Framework-independent pieces of the particle-flow validation: particle classes,
// intersection-over-union bookkeeping and the one-to-one assignment. Kept free of Gaudi/EDM4hep so they can be unit
// tested.

#include <map>
#include <utility>
#include <vector>

namespace pfval {

/// Particle classes, numbered as in HitPf (arXiv:2603.04084).
enum class PFClass : int { Unknown = -1, Electron = 0, ChargedHadron = 1, NeutralHadron = 2, Photon = 3, Muon = 4 };
constexpr int kNClasses = 5;

/// Class from a PDG code and the charge. Electrons, muons and photons are identified by the
/// PDG code, every other particle is a charged or neutral hadron according to its charge.
/// This is used for MC particles and for reconstructed particles alike.
PFClass classify(int pdg, double charge);

/// Sparse overlap bookkeeping between reconstructed objects (rows) and truth targets (columns).
/// Sizes include all contributions, also those from nodes without a partner on the other side.
struct OverlapTable {
  std::vector<double> recoSize;                  ///< size (count or energy) per reco object
  std::vector<double> truthSize;                 ///< size per truth target
  std::map<std::pair<int, int>, double> overlap; ///< (reco, truth) -> intersection

  /// Optional first tier (used for the tracks in matching T): a pair in which the reco object or
  /// the target has first-tier weight gets the IoU of the first tier alone, all other pairs the IoU
  /// of the nodes added with addNode.
  std::vector<double> recoSizeFirst;
  std::vector<double> truthSizeFirst;
  std::map<std::pair<int, int>, double> overlapFirst;

  OverlapTable(int nReco, int nTruth)
      : recoSize(nReco, 0.), truthSize(nTruth, 0.), recoSizeFirst(nReco, 0.), truthSizeFirst(nTruth, 0.) {}

  /// add a node of the given weight with labels reco (-1: none) and truth (-1: none)
  void addNode(int reco, int truth, double weight);

  /// add a node of the first tier
  void addFirstTierNode(int reco, int truth, double weight);

  /// IoU = intersection / (recoSize + truthSize - intersection), of the first tier if the reco
  /// object or the target has first-tier weight
  double iou(int reco, int truth) const;
};

/// Result of a one-to-one matching.
struct MatchResult {
  std::vector<int> recoToTruth;    ///< matched truth index per reco object, -1 if unmatched
  std::vector<int> truthToReco;    ///< matched reco index per truth target, -1 if unmatched
  std::vector<double> recoIoU;     ///< IoU of the matched pair per reco object (0 if unmatched)
  std::vector<double> truthIoU;    ///< IoU of the matched pair per truth target (0 if unmatched)
  std::vector<double> recoBestIoU; ///< largest IoU of any pair of this reco object, matched or not
  std::vector<double> truthBestIoU;
};

/// Pairs with IoU below the threshold are discarded, the remaining pairs are assigned one to
/// one maximising the summed IoU (as scipy.optimize.linear_sum_assignment in HitPf).
MatchResult matchByIoU(const OverlapTable& table, double iouThreshold);

/// Maximum-weight assignment for a dense rows x cols matrix (Hungarian algorithm).
/// Returns the assigned column per row, -1 for unassigned rows (only if rows > cols).
/// Every row/column is assigned when possible, including zero-weight pairs; callers drop
/// pairs they do not want afterwards.
std::vector<int> maxWeightAssignment(const std::vector<std::vector<double>>& weights);

} // namespace pfval

#endif
