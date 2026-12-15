#
# Copyright (c) 2020-2024 Key4hep-Project.
#
# This file is part of Key4hep.
# See https://key4hep.github.io/key4hep-doc/ for further info.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
"""Run ParticleFlowValidation on an existing EDM4hep reconstruction output.

Example:
  k4run runParticleFlowValidation.py --inputFile out_reco_edm4hep_REC.edm4hep.root \
      --compactFile $K4GEO/FCCee/CLD/compact/CLD_o2_v07/CLD_o2_v07.xml
"""

import os

from Gaudi.Configuration import INFO
from Configurables import EventDataSvc, GeoSvc, ParticleFlowValidation
from k4FWCore import IOSvc, ApplicationMgr
from k4FWCore.parseArgs import parser


def csv_list(value):
    return [item.strip() for item in value.split(",") if item.strip()]


parser.add_argument("--inputFile", required=True, help="Input EDM4hep ROOT file(s), comma-separated")
parser.add_argument("--validationFile", default="pflow_validation.root", help="Output ROOT file with the trees")
parser.add_argument(
    "--compactFile",
    default=os.path.join(os.environ.get("K4GEO", ""), "FCCee/CLD/compact/CLD_o2_v07/CLD_o2_v07.xml"),
    help="Detector geometry XML file (used for the tracking region and the field)",
)
parser.add_argument("--mcParticles", default="MCParticles")
parser.add_argument("--pfos", default="PandoraPFOs")
parser.add_argument("--caloHitMCLinks", default="CalohitMCTruthLink")
parser.add_argument("--trackMCLinks", default="SiTracksMCTruthLink")
parser.add_argument("--matchers", default="A", help="Comma-separated matchings: A, Ae, Aw, T")
parser.add_argument("--minCaloEnergy", type=float, default=0.01, help="Minimum calo energy of a target [GeV]")
parser.add_argument("--includeTrackOnlyTargets", type=int, default=0, choices=[0, 1])
parser.add_argument("--iouThreshold", type=float, default=0.25)
args = parser.parse_known_args()[0]

io = IOSvc("IOSvc")
io.Input = csv_list(args.inputFile)

geoservice = GeoSvc("GeoSvc")
geoservice.detectors = [args.compactFile]
geoservice.EnableGeant4Geo = False
geoservice.OutputLevel = INFO

val = ParticleFlowValidation("ParticleFlowValidation")
val.MCParticles = [args.mcParticles]
val.PFOs = [args.pfos]
val.CaloHitMCLinks = [args.caloHitMCLinks]
val.TrackMCLinks = [args.trackMCLinks]
val.Matchers = csv_list(args.matchers)
val.TargetMinCaloEnergy = args.minCaloEnergy
val.IncludeTrackOnlyTargets = bool(args.includeTrackOnlyTargets)
val.IoUThreshold = args.iouThreshold
val.OutputFile = args.validationFile
val.OutputLevel = INFO

ApplicationMgr(
    TopAlg=[val],
    EvtSel="NONE",
    EvtMax=-1,
    ExtSvc=[geoservice, EventDataSvc("EventDataSvc")],
    OutputLevel=INFO,
)
