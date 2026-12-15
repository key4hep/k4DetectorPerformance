<!--
Copyright (c) 2020-2024 Key4hep-Project.

This file is part of Key4hep.
See https://key4hep.github.io/key4hep-doc/ for further info.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
-->
# ParticleFlowValidation

`ParticleFlowValidation` evaluates a particle-flow reconstruction by matching its reconstructed
particles (PFOs) to Monte Carlo truth targets. It writes a ROOT tree with
the quantities needed for the performance plots of
[arXiv:2603.04084](https://arxiv.org/abs/2603.04084) (HitPf).

The truth definition and the default matching follow the HitPf code (Zenodo records
[18775074](https://doi.org/10.5281/zenodo.18775074) and
[18751314](https://doi.org/10.5281/zenodo.18751314)), so that the results can be compared with the
plots of the paper.

## Inputs

| Property         | Type                                       | Default              |
|------------------|--------------------------------------------|----------------------|
| `MCParticles`    | `edm4hep::MCParticleCollection`            | `MCParticles`        |
| `PFOs`           | `edm4hep::ReconstructedParticleCollection` | `PandoraPFOs`        |
| `CaloHitMCLinks` | `edm4hep::CaloHitMCParticleLinkCollection` | `CalohitMCTruthLink` |
| `TrackMCLinks`   | `edm4hep::TrackMCParticleLinkCollection`   | `SiTracksMCTruthLink`|

The PFOs need their clusters (with hits) and tracks.

The tracking region and the magnetic field are taken from the detector geometry of the `GeoSvc`, see
[Detector geometry](#detector-geometry).

Other properties: `Matchers` (`["A"]`, see [Matching](#matching)), `TargetMinCaloEnergy` (0.01 GeV),
`IncludeTrackOnlyTargets` (false; if true, particles that only left a track are targets as well, unless one of
their descendants is a target), `IoUThreshold` (0.25), `OutputFile`.

## Detector geometry

The DD4hep geometry has to provide two things:

1. **The tracking region.** The truth targets are the particles that were produced in this region and reach
   the calorimeter. It is the region in which ddsim keeps the secondary particles, so the algorithm uses
   the same definitions, in this order:
   - the `tracking_volume`, a `parallelworld_volume` of any shape:

     ```xml
     <parallelworld_volume name="tracking_volume" anchor="/world" material="Air" connected="false">
       <shape type="Polycone" material="Air"> ... </shape>
     </parallelworld_volume>
     ```

   - without a `tracking_volume`, the cylinder given by the constants `tracker_region_rmax` and
     `tracker_region_zmax` (and `tracker_region_zmin` if it is not symmetric):

     ```xml
     <constant name="tracker_region_rmax" value="2100*mm"/>
     <constant name="tracker_region_zmax" value="3200*mm"/>
     ```

   With neither of them the initialisation fails.
2. **A solenoid field along z at the origin.** Its Bz gives the track momenta at the IP from the curvature.
   Without a field the tracks have no momentum and count 0 in the matchings `Aw` and `T`.

## Truth targets

1. Every calorimeter hit and every track is attributed to the MC particle with the largest
   `CaloHitMCLinks` or `TrackMCLinks` weight.
2. Targets are the particles that were produced in the [tracking region](#detector-geometry) and have
   more than `TargetMinCaloEnergy` of reconstructed calorimeter hit energy.

ddsim attributes the hits of a shower to the particle that entered the calorimeter. The exception are decays that
the generator placed behind the tracker, e.g. of a K0S in the calorimeter: ddsim attributes the hits to the decay
products. Such hits are given to the first ancestor that was produced in the tracking region, here the K0S, as if
Geant4 had decayed it.

Classes: electrons, muons and photons by PDG code, all other particles are charged or neutral
hadrons according to their charge. The same rule is applied to PFOs.

<!-- ### Known limitations of this definition

- **Particles that only leave a track are not targets** (default, as in HitPf). A charged
  particle that does not reach the calorimeter (e.g. a low-pT looper, at 2 T below roughly 0.6 GeV
  in the CLD barrel) is not in the efficiency denominator, and a PFO built from its track counts
  as a fake. This inflates the charged-hadron fake rate at low energy. It is a tracking question
  that may be orthogonal to the particle-flow algorithm, but the final validation should cover it:
  `IncludeTrackOnlyTargets = True` also uses particles that own a track as targets, unless one of
  their descendants is a target (a calorimeter target, or a particle with a track that is a target
  itself or has one among its descendants). Without that condition, particles that decayed or
  interacted in the tracker would be counted twice (their daughters are targets already, and
  Pandora uses the daughters, not the parent track). In Z -> uds at 91 GeV (CLD_o2_v09) track-only
  targets are 7% of all targets.
- **In a decay chain with several tracks the deepest particle is the target.** If a particle and
  one of its descendants both own a track (e.g. a low-momentum pi -> mu decay in the tracker,
  where neither reaches the calorimeter), only the descendant is a target, even if the
  reconstruction mostly followed the parent; the parent's track then has no target and its PFO
  counts as a fake. In Z -> uds at 91 GeV this affects 0.03% of the targets, in about half of
  these cases the descendant's track has more hits than the parent's.
- **Ancestors are not checked: a target can descend from another target.** A particle produced
  in the tracker (inside the tracking region) by a calorimeter target is a target of its
  own, e.g. a bremsstrahlung photon or a delta electron of an electron, or the recoil proton of a
  pion that scattered in the tracker. These are separate particles in the detector, but the
  parent's energy at production includes the daughter's, so the true visible energy (the sum of
  the targets) counts it twice. In Z -> uds at 91 GeV 2.7% of the calorimeter targets have a
  calorimeter target as ancestor (mostly photons radiated by electrons), with
  `IncludeTrackOnlyTargets` another 0.03% of the targets are track-only targets with a
  calorimeter target as ancestor.
- Electrons and positrons from photon conversions anywhere in the tracking region are electron
  targets (as in HitPf). Most electron targets in hadronic events are such secondaries, and most
  of them have no reconstructed track, so they tend to be reconstructed as photons.
- After a kink, decay or nuclear interaction in the tracker, the track and the calorimeter hits can
  belong to different particles.
- **Hits of particles that Geant4 produced outside the tracking region belong to no target.** ddsim keeps such
  particles if they left hits in the tracker, e.g. backscatter from the calorimeter.
- HitPf assigns hits without any MC link to the first MC particle; here they belong to no target.
- HitPf classes particles by a PDG table that puts Xi-, deuterons, tritons and He nuclei into
  neutral hadrons; here they are charged hadrons. -->

## Matching

Calorimeter hits and tracks are the nodes. Where nodes are weighted, a hit counts with its energy and
a track with its momentum at the IP; a track without one (no track state there, or zero curvature)
counts 0. Each node has a truth label (target or none) and a
reco label (the first PFO containing it, or none). For every PFO-target pair the intersection over
union (IoU) is computed, pairs below `IoUThreshold` are dropped and the rest is assigned one to
one, maximising the summed IoU (Hungarian algorithm). Since targets and PFOs are disjoint, pairs
with IoU > 0.5 are always unique, the assignment only decides between pairs with 0.25 < IoU < 0.5.
Unmatched PFOs are fakes, unmatched targets are missed.

The matchings listed in `Matchers` (by default only `A`) are computed in the same job; their branches
start with their name:

- `A`: every node counts 1 (HitPf).
- `Ae`: calorimeter hits weighted with their energy, tracks do not count.
- `Aw`: calorimeter hits weighted with their energy, tracks with their momentum.
- `T`: the track decides. A pair in which the PFO or the target has a track gets the IoU of the
  momentum-weighted tracks alone; all other pairs get the IoU of the energy-weighted calorimeter
  hits (`Aw` with an infinite track weight). A charged PFO is thus matched to the target of its
  track, a cluster without track only to a target without track. Tracks that no PFO uses are
  ignored, so that they do not keep their target from matching its cluster.

## Output

The ROOT file has one tree, `events`, with one entry per event:

- `target_*`: vectors with one element per truth target: its MC properties (`target_cls`, `target_E`,
  `target_theta`, `target_phi`, vertex, position `target_mcIndex` in the MC particle collection, ...), its
  reconstructed calorimeter energy and tracks (`target_caloE`, `target_nHits`, `target_nTracks`,
  `target_trackP`). `target_isTrackOnly` marks the track-only targets (`target_caloE` at most
  `TargetMinCaloEnergy`).
- `pfo_*`: vectors with one element per PFO (`pfo_cls`, `pfo_E`, `pfo_theta`, `pfo_phi`, `pfo_caloE`, ...).
- per matching `<M>`: `target_<M>_match`, the position of the matched PFO in the vectors `pfo_*`, and
  `pfo_<M>_match`, the position of the matched target in the vectors `target_*` (-1: unmatched);
  `target_<M>_iou` and `target_<M>_angle`, the IoU and the opening angle of the matched pair; and
  `target_<M>_bestIoU` and `pfo_<M>_bestIoU`, the best IoU of any pair.
- per event: visible energy and mass, true (sum of the targets, `trueVisE`/`trueVisM`; of the calorimeter
  targets only, i.e. without track-only targets, `trueCaloVisE`/`trueCaloVisM`), reconstructed (sum of all
  PFOs) and generator level (stable generator particles without neutrinos).

The matched objects are found with the indices, e.g. the energies of the PFOs matched to the targets:

```python
df = ROOT.RDataFrame("events", "pandora.root")
df = df.Define("matched", "target_A_match >= 0")
df = df.Define("ratio", "Take(pfo_E, target_A_match[matched]) / target_E[matched]")
```

The file also contains:

- `configuration`: a `TNamed` with the settings and the tracking region.

## Running

```bash
k4run ParticleFlowPerformance/test/runParticleFlowValidation.py \
    --inputFile out_reco_edm4hep_REC.edm4hep.root \
    --compactFile $K4GEO/FCCee/CLD/compact/CLD_o2_v07/CLD_o2_v07.xml \
    --validationFile pandora.root
# compare the matchings for one input (all of them computed by the validation)
k4run ParticleFlowPerformance/test/runParticleFlowValidation.py \
    --inputFile out_reco_edm4hep_REC.edm4hep.root \
    --compactFile $K4GEO/FCCee/CLD/compact/CLD_o2_v07/CLD_o2_v07.xml \
    --matchers A,Ae,Aw,T --validationFile pandora_matchings.root
```
