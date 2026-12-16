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
// Unit tests for the framework-independent parts of ParticleFlowValidation:
// the Hungarian assignment is compared with a brute-force search on random matrices.

#include "PFValidationMatching.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>

using namespace pfval;

namespace {
int nFailures = 0;

void check(bool ok, const char* what) {
  if (!ok) {
    std::cerr << "FAILED: " << what << std::endl;
    ++nFailures;
  }
}

double assignmentWeight(const std::vector<std::vector<double>>& w, const std::vector<int>& a) {
  double sum = 0.;
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i] >= 0) {
      sum += w[i][a[i]];
    }
  }
  return sum;
}

// Best total weight over all one-to-one assignments (rows <= cols assumed by permuting columns).
double bruteForce(const std::vector<std::vector<double>>& w) {
  const int nRows = w.size(), nCols = w[0].size();
  std::vector<int> cols(nCols);
  std::iota(cols.begin(), cols.end(), 0);
  double best = 0.;
  do {
    double sum = 0.;
    for (int i = 0; i < std::min(nRows, nCols); ++i) {
      if (nRows <= nCols) {
        sum += w[i][cols[i]];
      } else {
        sum += w[cols[i]][i];
      }
    }
    best = std::max(best, sum);
  } while (std::next_permutation(cols.begin(), cols.end()));
  return best;
}

std::vector<std::vector<double>> transpose(const std::vector<std::vector<double>>& w) {
  std::vector<std::vector<double>> t(w[0].size(), std::vector<double>(w.size()));
  for (size_t i = 0; i < w.size(); ++i) {
    for (size_t j = 0; j < w[0].size(); ++j) {
      t[j][i] = w[i][j];
    }
  }
  return t;
}
} // namespace

int main() {
  // --- Hungarian algorithm vs brute force, including sparse matrices with many zeros
  std::mt19937 rng(42);
  std::uniform_real_distribution<double> uni(0., 1.);
  for (int iter = 0; iter < 3000; ++iter) {
    const int nRows = 1 + rng() % 6, nCols = 1 + rng() % 6;
    const double zeroFraction = uni(rng);
    std::vector<std::vector<double>> w(nRows, std::vector<double>(nCols));
    for (auto& row : w) {
      for (auto& x : row) {
        x = uni(rng) < zeroFraction ? 0. : uni(rng);
      }
    }
    const auto a = maxWeightAssignment(w);
    std::vector<int> usedCols;
    for (int c : a) {
      if (c >= 0) {
        usedCols.push_back(c);
      }
    }
    std::sort(usedCols.begin(), usedCols.end());
    check(std::adjacent_find(usedCols.begin(), usedCols.end()) == usedCols.end(), "assignment is one to one");
    check(int(usedCols.size()) == std::min(nRows, nCols), "assignment is complete");
    const double expected = nRows <= nCols ? bruteForce(w) : bruteForce(transpose(w));
    check(std::abs(assignmentWeight(w, a) - expected) < 1e-9, "assignment is optimal");
  }

  // --- IoU bookkeeping and threshold: reco 0 = {t0 x3, noise x1}, reco 1 = {t0 x1, t1 x2}
  OverlapTable table(2, 2);
  for (int k = 0; k < 3; ++k) {
    table.addNode(0, 0, 1.);
  }
  table.addNode(0, -1, 1.);
  table.addNode(1, 0, 1.);
  table.addNode(1, 1, 1.);
  table.addNode(1, 1, 1.);
  table.addNode(-1, 1, 1.); // truth node not in any reco object
  check(std::abs(table.iou(0, 0) - 3. / 5.) < 1e-12, "IoU(0,0) = 3/5");
  check(std::abs(table.iou(1, 1) - 2. / 4.) < 1e-12, "IoU(1,1) = 2/4");
  check(std::abs(table.iou(1, 0) - 1. / 6.) < 1e-12, "IoU(1,0) = 1/6");
  auto m = matchByIoU(table, 0.25);
  check(m.recoToTruth[0] == 0 && m.recoToTruth[1] == 1, "diagonal matching");
  m = matchByIoU(table, 0.55);
  check(m.recoToTruth[0] == 0 && m.recoToTruth[1] == -1 && m.truthToReco[1] == -1, "threshold removes pair");
  check(std::abs(m.truthBestIoU[1] - 0.5) < 1e-12, "best IoU kept for unmatched");

  // Hungarian beats greedy: greedy would take (0,0)=0.6 and leave reco 1 unmatched
  OverlapTable t2(2, 2);
  t2.overlap[{0, 0}] = 0.6;
  t2.overlap[{0, 1}] = 0.5;
  t2.overlap[{1, 0}] = 0.5;
  t2.recoSize = {1., 1.};
  t2.truthSize = {1., 1.};
  // IoU = o / (2 - o): 0.6 -> 0.4286, 0.5 -> 0.3333; sum of off-diagonal 0.667 > 0.429
  m = matchByIoU(t2, 0.25);
  check(m.recoToTruth[0] == 1 && m.recoToTruth[1] == 0, "Hungarian prefers the larger total IoU");

  // --- first tier (matching T): tracks decide wherever there is one, otherwise the hits.
  // target 0: charged, its track in reco 0 (track only), its hits (10 GeV) in reco 1 (cluster only);
  // target 1: neutral, 1 GeV of hits in reco 1 and 2 GeV in reco 2; reco 2 also has a track of no target.
  OverlapTable t3(3, 2);
  t3.addFirstTierNode(0, 0, 5.);
  t3.addNode(1, 0, 10.);
  t3.addNode(1, 1, 1.);
  t3.addFirstTierNode(2, -1, 3.);
  t3.addNode(2, 1, 2.);
  check(std::abs(t3.iou(0, 0) - 1.) < 1e-12, "track PFO and charged target: track IoU");
  check(t3.iou(1, 0) == 0., "cluster PFO and charged target: no track overlap");
  check(std::abs(t3.iou(1, 1) - 1. / 13.) < 1e-12, "cluster PFO and neutral target: hit IoU 1 / (11 + 3 - 1)");
  check(t3.iou(2, 1) == 0., "PFO with a track and neutral target: no track overlap");
  m = matchByIoU(t3, 0.25);
  check(m.recoToTruth[0] == 0 && m.recoToTruth[1] == -1 && m.recoToTruth[2] == -1, "T: target 0 to its track");
  check(m.truthToReco[1] == -1, "T: neutral target below threshold");

  // --- classes
  check(classify(211, 1.) == PFClass::ChargedHadron, "pi+");
  check(classify(3312, -1.) == PFClass::ChargedHadron, "Xi- is charged");
  check(classify(1000010020, 1.) == PFClass::ChargedHadron, "deuteron is charged");
  check(classify(130, 0.) == PFClass::NeutralHadron, "K0L");
  check(classify(-11, 1.) == PFClass::Electron, "positron");
  check(classify(22, 0.) == PFClass::Photon, "photon");
  check(classify(-13, 1.) == PFClass::Muon, "mu+");

  if (nFailures == 0) {
    std::cout << "all PFValidationMatching tests passed" << std::endl;
  }
  return nFailures == 0 ? 0 : 1;
}
