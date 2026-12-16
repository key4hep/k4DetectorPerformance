#!/bin/bash
##
## Copyright (c) 2020-2024 Key4hep-Project.
##
## This file is part of Key4hep.
## See https://key4hep.github.io/key4hep-doc/ for further info.
##
## Licensed under the Apache License, Version 2.0 (the "License");
## you may not use this file except in compliance with the License.
## You may obtain a copy of the License at
##
##     http://www.apache.org/licenses/LICENSE-2.0
##
## Unless required by applicable law or agreed to in writing, software
## distributed under the License is distributed on an "AS IS" BASIS,
## WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
## See the License for the specific language governing permissions and
## limitations under the License.
##

##
## Test for ParticleFlowValidation: runs it on a CLD reconstruction output (with PandoraPFOs and
## the calorimeter hit and track to MC links), checks the output trees and runs the plotting script.
##
## Usage: testParticleFlowValidation.sh /path/to/reco.edm4hep.root
##

set -eu

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
RUN_FILE="${SCRIPT_DIR}/runParticleFlowValidation.py"
PLOT_SCRIPT="${PFLOW_PLOT_SCRIPT:-${SCRIPT_DIR}/../scripts/plotParticleFlowPerformance.py}"
INPUT_FILE="${1:-}"
CLD_XML="${PFLOW_CLD_COMPACT_FILE:-${K4GEO}/FCCee/CLD/compact/CLD_o2_v09/CLD_o2_v09.xml}"
VALIDATION_FILE="${VALIDATION_FILE:-pflow_validation_test.root}"
PLOT_DIR="${PLOT_DIR:-pflow_validation_test_plots}"

if [ -z "${INPUT_FILE}" ] || [ ! -f "${INPUT_FILE}" ]; then
  echo "ERROR: input file not given or not found: '${INPUT_FILE}'"
  exit 1
fi

rm -f "${VALIDATION_FILE}"
k4run "${RUN_FILE}" \
  --inputFile "${INPUT_FILE}" \
  --compactFile "${CLD_XML}" \
  --matchers A,Ae,Aw,T \
  --validationFile "${VALIDATION_FILE}"

# Loose checks so that wrong collection names or a broken matching (empty trees, nothing
# matched) fail the test
python3 - "${VALIDATION_FILE}" <<'EOF'
import sys
import ROOT

f = ROOT.TFile.Open(sys.argv[1])
errors = []
events = f.Get("events")


def count(column, selection):
    """number of elements of a vector column in all events"""
    return events.Draw(column, selection, "goff")


n_targets = count("target_E", "") if events else 0
if n_targets == 0:
    sys.exit("ERROR: events tree missing or empty")
if n_targets < 5 * events.GetEntries():
    errors.append(f"only {n_targets} targets in {events.GetEntries()} events")
for matcher in ["A", "Ae", "Aw", "T"]:
    match, iou = f"target_{matcher}_match", f"target_{matcher}_iou"
    n_matched = count(match, f"{match} >= 0")
    if n_matched < 0.5 * n_targets:
        errors.append(f"matcher {matcher}: only {n_matched} of {n_targets} targets matched")
    if count(match, f"{match} >= 0 && ({iou} < 0.25 || {iou} > 1.0001)") > 0:
        errors.append(f"matcher {matcher}: matched pair with IoU outside [0.25, 1]")
    if count(f"pfo_{matcher}_match", f"pfo_{matcher}_match >= 0") != n_matched:
        errors.append(f"matcher {matcher}: matched PFOs and matched targets differ")
for e in errors:
    print("ERROR:", e)
sys.exit(1 if errors else 0)
EOF

python3 "${PLOT_SCRIPT}" "${VALIDATION_FILE}:test" --matchers A,T --output-dir "${PLOT_DIR}" --n-bootstrap 20
for pdf in efficiency fake_rate confusion_matrices energy_resolution angular_resolution visible_energy_mass \
  clustering_efficiency fake_energy matching_iou; do
  if [ ! -s "${PLOT_DIR}/${pdf}.pdf" ]; then
    echo "ERROR: ${PLOT_DIR}/${pdf}.pdf not written"
    exit 1
  fi
done

echo "ParticleFlowValidation test completed successfully."
