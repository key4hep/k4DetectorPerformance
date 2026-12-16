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

#include <cmath>
#include <cstdlib>
#include <limits>

namespace pfval {

PFClass classify(int pdg, double charge) {
  switch (std::abs(pdg)) {
  case 11:
    return PFClass::Electron;
  case 13:
    return PFClass::Muon;
  case 22:
    return PFClass::Photon;
  case 0:
    return PFClass::Unknown;
  default:
    return std::abs(charge) > 0.1 ? PFClass::ChargedHadron : PFClass::NeutralHadron;
  }
}

void OverlapTable::addNode(int reco, int truth, double weight) {
  if (reco >= 0) {
    recoSize[reco] += weight;
  }
  if (truth >= 0) {
    truthSize[truth] += weight;
  }
  if (reco >= 0 && truth >= 0) {
    overlap[{reco, truth}] += weight;
  }
}

void OverlapTable::addFirstTierNode(int reco, int truth, double weight) {
  if (reco >= 0) {
    recoSizeFirst[reco] += weight;
  }
  if (truth >= 0) {
    truthSizeFirst[truth] += weight;
  }
  if (reco >= 0 && truth >= 0) {
    overlapFirst[{reco, truth}] += weight;
    overlap[{reco, truth}] += 0.; // the matching visits the pairs of overlap
  }
}

double OverlapTable::iou(int reco, int truth) const {
  const bool first = recoSizeFirst[reco] > 0. || truthSizeFirst[truth] > 0.;
  const auto& over = first ? overlapFirst : overlap;
  const auto it = over.find({reco, truth});
  if (it == over.end()) {
    return 0.;
  }
  const double uni =
      first ? recoSizeFirst[reco] + truthSizeFirst[truth] - it->second : recoSize[reco] + truthSize[truth] - it->second;
  return uni > 0. ? it->second / uni : 0.;
}

std::vector<int> maxWeightAssignment(const std::vector<std::vector<double>>& weights) {
  const int nRows = weights.size();
  if (nRows == 0) {
    return {};
  }
  const int nCols = weights[0].size();
  if (nCols == 0) {
    return std::vector<int>(nRows, -1);
  }
  // The O(n^2 m) Hungarian algorithm below needs n <= m, transpose otherwise.
  const bool transposed = nRows > nCols;
  const int n = transposed ? nCols : nRows;
  const int m = transposed ? nRows : nCols;
  auto cost = [&](int i, int j) { return transposed ? -weights[j][i] : -weights[i][j]; };

  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> u(n + 1, 0.), v(m + 1, 0.);
  std::vector<int> p(m + 1, 0), way(m + 1, 0); // p[j]: row (1-based) assigned to column j
  for (int i = 1; i <= n; ++i) {
    p[0] = i;
    int j0 = 0;
    std::vector<double> minv(m + 1, inf);
    std::vector<char> used(m + 1, false);
    do {
      used[j0] = true;
      const int i0 = p[j0];
      double delta = inf;
      int j1 = 0;
      for (int j = 1; j <= m; ++j) {
        if (used[j]) {
          continue;
        }
        const double cur = cost(i0 - 1, j - 1) - u[i0] - v[j];
        if (cur < minv[j]) {
          minv[j] = cur;
          way[j] = j0;
        }
        if (minv[j] < delta) {
          delta = minv[j];
          j1 = j;
        }
      }
      for (int j = 0; j <= m; ++j) {
        if (used[j]) {
          u[p[j]] += delta;
          v[j] -= delta;
        } else {
          minv[j] -= delta;
        }
      }
      j0 = j1;
    } while (p[j0] != 0);
    do {
      const int j1 = way[j0];
      p[j0] = p[j1];
      j0 = j1;
    } while (j0 != 0);
  }

  std::vector<int> result(nRows, -1);
  for (int j = 1; j <= m; ++j) {
    if (p[j] == 0) {
      continue;
    }
    if (transposed) {
      result[j - 1] = p[j] - 1;
    } else {
      result[p[j] - 1] = j - 1;
    }
  }
  return result;
}

MatchResult matchByIoU(const OverlapTable& table, double iouThreshold) {
  const int nReco = table.recoSize.size();
  const int nTruth = table.truthSize.size();
  MatchResult res{std::vector<int>(nReco, -1),     std::vector<int>(nTruth, -1),   std::vector<double>(nReco, 0.),
                  std::vector<double>(nTruth, 0.), std::vector<double>(nReco, 0.), std::vector<double>(nTruth, 0.)};

  // Only rows/columns with at least one pair above threshold take part in the assignment.
  std::vector<int> rows, cols;
  std::vector<int> rowOf(nReco, -1), colOf(nTruth, -1);
  for (const auto& [key, inter] : table.overlap) {
    const auto [r, t] = key;
    const double iou = table.iou(r, t);
    res.recoBestIoU[r] = std::max(res.recoBestIoU[r], iou);
    res.truthBestIoU[t] = std::max(res.truthBestIoU[t], iou);
    if (iou < iouThreshold || iou <= 0.) {
      continue;
    }
    if (rowOf[r] < 0) {
      rowOf[r] = rows.size();
      rows.push_back(r);
    }
    if (colOf[t] < 0) {
      colOf[t] = cols.size();
      cols.push_back(t);
    }
  }
  if (rows.empty()) {
    return res;
  }

  std::vector<std::vector<double>> w(rows.size(), std::vector<double>(cols.size(), 0.));
  for (const auto& [key, inter] : table.overlap) {
    const auto [r, t] = key;
    if (rowOf[r] < 0 || colOf[t] < 0) {
      continue;
    }
    const double iou = table.iou(r, t);
    if (iou >= iouThreshold && iou > 0.) {
      w[rowOf[r]][colOf[t]] = iou;
    }
  }

  const auto assignment = maxWeightAssignment(w);
  for (size_t i = 0; i < rows.size(); ++i) {
    const int j = assignment[i];
    if (j < 0 || w[i][j] <= 0.) {
      continue; // zero-weight pairs only fill up the assignment
    }
    const int r = rows[i], t = cols[j];
    res.recoToTruth[r] = t;
    res.truthToReco[t] = r;
    res.recoIoU[r] = w[i][j];
    res.truthIoU[t] = w[i][j];
  }
  return res;
}

} // namespace pfval
