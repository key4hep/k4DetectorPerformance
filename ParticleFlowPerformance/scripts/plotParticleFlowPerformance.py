#!/usr/bin/env python3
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
"""Particle-flow performance plots from ParticleFlowValidation output files.

Makes the plots of arXiv:2603.04084 (HitPf) for one or several inputs, e.g. one file per
particle-flow algorithm, overlaid in the same plots:

  efficiency.pdf             PID efficiency vs true energy (Fig. 4 top)
  fake_rate.pdf              fake rate vs reco energy (Fig. 4 bottom)
  confusion_matrices.pdf     confusion matrices for 1-10 and 10-100 GeV (Fig. 5)
  energy_resolution.pdf      (q84 - q16) / 2 / median of E_reco/E_true vs true energy (Fig. 6 top),
                             for matches with the correct class (see --resolution-any-class)
  momentum_resolution.pdf    the same with p_reco/p_true for the charged classes (independent of the PFO's
                             mass hypothesis; not in the paper)
  angular_resolution.pdf     68% quantile of the opening angle vs true energy (Fig. 6 bottom)
  visible_energy_mass.pdf    E_vis and M_vis ratios with median and sigma/mu (Fig. 7)
  clustering_efficiency.pdf  matched regardless of class vs true energy (Fig. 8)
  fake_energy.pdf            energy fraction in unmatched PFOs vs reco energy (Fig. 9)
  matching_iou.pdf           IoU of the matched pairs (matching diagnostics)
  summary.txt                the numbers of the plots (of the per-class plots: the points in the energy range)
  plots.root                 the plotted graphs and histograms and the canvases, one directory per PDF
                             and per page (e.g. efficiency/efficiency_charged_hadrons/), for interactive viewing

The plots are listed in PLOTS (near the end), one entry per PDF with its observable and axis titles.
How they look (energy binning, axis ranges, classes shown) comes from TOML files: config/default.toml,
then the files given with --config, e.g. --config hitpf_figures for the binning and axes of the
figures of the HitPf paper. Each entry prepares its results as ROOT objects (one graph or histogram per
series) and lays out its pages (ranges, titles, legend entries); the pages are then drawn, printed and
written to plots.root.

The per-class files have one page per class of the configuration (by default charged hadrons, photons
and neutral hadrons as in the paper, then electrons and muons). Note that with the truth definition at
the calorimeter entrance most electron and muon targets in hadronic events are secondaries (conversions
in the tracker, decays in flight), which explains e.g. electrons reconstructed as photons. The plots of
targets can be split by their origin (split_by_origin in the configuration, by default for muons): one
page for the primary targets (from the generator) and one for the secondary targets (created in the
simulation). The plots of PFOs (fake rate, fake energy) keep one page per class.

Each series is one input file with one matching (--matchers): A (hit counts, as HitPf), Ae
(energy weighted hits), Aw (energy weighted hits and tracks) or T (the track decides where there is
one, otherwise the energy weighted hits).
Several matchers for one input compare the matchings, several inputs compare algorithms.

Definitions (--definitions): by default classes are by PDG code for e, mu and photons and by charge for
hadrons, and the resolutions use the matches with the correct class. "hitpf" switches to the definitions
of the HitPf analysis code (classes from PDG lists, only pi/p as charged hadrons and n/K0L as neutral
hadrons in the resolutions, fakes in the confusion matrix selected by their calorimeter hit energy,
energy ranges excluding the lower edge), with the PDG lists made charge symmetric. "hitpf-quirks"
reproduces that code exactly, including the signed PDG lists (no anti-neutrons etc.), only positive
charged PFOs and no protons in the charged-hadron resolution and no K0L in the neutral-hadron
resolution. Not reproducible here: the paper's resolutions also require the correct class from HitPf.
The definitions can also be chosen per input, as file.root:label:DEFINITIONS, e.g. to overlay the same
file with our and the HitPf definitions.

Targets (--targets): an output made with IncludeTrackOnlyTargets also has targets that only left a track.
"calo" leaves them out: the PFOs matched to them count as unmatched (fakes) and the true visible energy
is that of the calorimeter targets, as in an output made without track-only targets apart from the
matching, which saw them. Per input as file.root:label:DEFINITIONS:TARGETS (DEFINITIONS may be empty).

Examples:
  plotParticleFlowPerformance.py pandora.root:Pandora mlpf.root:MLPF --output-dir plots
  plotParticleFlowPerformance.py pandora.root:Pandora --definitions hitpf-quirks --config hitpf_figures
  plotParticleFlowPerformance.py pandora.root:"HitPf defs":hitpf-quirks pandora.root:"our defs":default
  plotParticleFlowPerformance.py trackonly.root:"calo targets"::calo trackonly.root:"all targets"::all
"""

from __future__ import annotations

import argparse
import copy
import ctypes
import dataclasses
import hashlib
import os
import re
import tomllib
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any, Literal, NamedTuple, Protocol, TextIO, TypeVar

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)
# the histograms belong to the script, not to whichever file is open
ROOT.TH1.AddDirectory(False)

# the targets, the PFOs or the events of an input: arrays by name
Columns = dict[str, np.ndarray]
# arrays resampled together by the bootstrap
Samples = tuple[np.ndarray, ...]


class Measurement(NamedTuple):
    """A value with its lower and upper uncertainty."""

    value: float
    err_low: float
    err_high: float


class BinnedPoint(NamedTuple):
    """A point vs energy: the bin centre with its distances to the bin edges, and the value with its
    uncertainties (as the errors of a TGraphAsymmErrors)."""

    x: float
    ex_low: float
    ex_high: float
    y: float
    ey_low: float
    ey_high: float

    @property
    def low_edge(self) -> float:
        return self.x - self.ex_low

    @property
    def high_edge(self) -> float:
        return self.x + self.ex_high


class Distribution(NamedTuple):
    """Per-event values (e.g. the visible energy) with their median and relative width."""

    values: np.ndarray
    median: float
    rel: float


# compute an observable for a series and a class: the points of all non-empty bins
Observable = Callable[["Series", int, "Settings"], list[BinnedPoint]]
ResolutionKind = Literal["energy", "momentum", "angle"]
VisibleKind = Literal["E", "M"]

# class numbering of ParticleFlowValidation (as in HitPf)
ELECTRON, CHARGED_HADRON, NEUTRAL_HADRON, PHOTON, MUON = 0, 1, 2, 3, 4
CLASS_NAMES = {
    ELECTRON: "electrons",
    CHARGED_HADRON: "charged hadrons",
    NEUTRAL_HADRON: "neutral hadrons",
    PHOTON: "photons",
    MUON: "muons",
}
CLASS_SHORT = {ELECTRON: "e", CHARGED_HADRON: "CH", NEUTRAL_HADRON: "NH", PHOTON: "#gamma", MUON: "#mu"}
CONFUSION_ORDER = [CHARGED_HADRON, PHOTON, NEUTRAL_HADRON, ELECTRON, MUON]

# -----------------------------------------------------------------------------
# Definitions of the HitPf analysis code (github.com/mgarciam/HitPF evaluation code,
# src/evaluation/plots and src/utils/inference/efficiency_calc_and_plots.py), used with
# --definitions hitpf / hitpf-quirks
# -----------------------------------------------------------------------------

# class -> PDG codes of the HitPf code (our_to_pandora_mapping), for true and reco particles
HITPF_CLASS_PDGS = {
    ELECTRON: [11, -11],
    CHARGED_HADRON: [211, -211, 2212, -2212, 321, -321, 3222, 3112, 3224, -3112, -3224],
    NEUTRAL_HADRON: [2112, 130, 310, 3122, 3212],
    PHOTON: [22],
    MUON: [13, -13],
}
# true classes of the confusion matrix (pid_conversion_dict): Xi- and charged nuclei are "neutral"
HITPF_CM_TRUE = {11: 0, -11: 0, 211: 1, -211: 1, 130: 2, -130: 2, 2112: 2, -2112: 2, 22: 3, 321: 1, -321: 1,
                 2212: 1, -2212: 1, 310: 2, -310: 2, 3122: 2, -3122: 2, 3212: 2, -3212: 2, 3112: 1, -3112: 1,
                 3222: 1, -3222: 1, 3224: 1, -3224: 1, 3312: 2, -3312: 2, 13: 4, -13: 4, 3322: 2, -3322: 2,
                 1000020030: 2, 1000010050: 2, 1000010048: 2, 3334: 1, -3334: 1, 1000020032: 2, 1000080128: 2,
                 1000110208: 2, 1000040064: 2, 1000070144: 2, 1000010020: 2, 1000010030: 2, 1000020040: 2}
# reco classes of the confusion matrix (pandora_to_our_mapping); other PDGs count as missed
HITPF_CM_RECO = {211: 1, -211: 1, -13: 4, 13: 4, 11: 0, -11: 0, 22: 3, 2112: 2, 130: 2, -2112: 2}
# true classes of the resolution plots, and the single Pandora PDG required with hitpf-quirks.
# calculate_resolution preselects |PDG| in [211, 2212] and [2112, 130], but get_response_for_id_i
# then keeps only |PDG| == 211 and == 2112, i.e. no protons and no K0L (QUIRKS)
HITPF_RESOLUTION_TRUE = {CHARGED_HADRON: [211, 2212], NEUTRAL_HADRON: [2112, 130], PHOTON: [22]}
HITPF_RESOLUTION_TRUE_QUIRKS = {CHARGED_HADRON: [211], NEUTRAL_HADRON: [2112], PHOTON: [22]}
HITPF_RESOLUTION_RECO_PDG = {CHARGED_HADRON: 211, NEUTRAL_HADRON: 2112, PHOTON: 22}
UNKNOWN = -1  # class of particles outside all lists: not in any denominator
MISSED = -2  # reco class that counts as "missed" in the confusion matrix (hitpf-quirks)


def classify_by_lists(pdg: np.ndarray, lists: dict[int, list[int]], signed: bool) -> np.ndarray:
    """Class per PDG code from class -> PDG lists; |PDG| is used unless signed."""
    lookup: dict[int, int] = {}
    for cls, codes in lists.items():
        for code in codes:
            lookup[code if signed else abs(code)] = cls
    keys = pdg if signed else np.abs(pdg)
    return np.array([lookup.get(int(k), UNKNOWN) for k in keys], dtype=int)


def classify_by_map(pdg: np.ndarray, mapping: dict[int, int], default: int) -> np.ndarray:
    return np.array([mapping.get(int(k), default) for k in pdg], dtype=int)


DEFINITIONS = ("default", "hitpf", "hitpf-quirks")


class Definitions:
    """Class assignments and selections of one series: ours (default) or those of the HitPf code.

    hitpf:        HitPf definitions with the PDG lists made charge symmetric
    hitpf-quirks: HitPf definitions exactly, including what looks unintended (signed PDG lists, i.e. no
            anti-neutrons; Xi- and nuclei as neutral hadrons in the confusion matrix; only pi+-
            (no protons) with positive charged PFOs in the charged-hadron resolution and only
            n/nbar (no K0L) in the neutral-hadron resolution; other Pandora PDGs as missed)
    """

    def __init__(self, name: str = "default") -> None:
        if name not in DEFINITIONS:
            raise ValueError(f"unknown definitions {name!r}, expected one of {DEFINITIONS}")
        self.name = name
        self.hitpf = name != "default"
        self.quirks = name == "hitpf-quirks"

    def apply(self, series: Series) -> None:
        """Add the class columns used by the plots to the target and PFO arrays of a series."""
        t, p = series.targets, series.pfos
        if self.hitpf:
            lists, signed = HITPF_CLASS_PDGS, self.quirks
            t["effCls"] = classify_by_lists(t["pdg"], lists, signed)
            t["effRecoCls"] = classify_by_lists(t["recoPdg"], lists, signed)
            p["effCls"] = classify_by_lists(p["pdg"], lists, signed)
            if self.quirks:
                t["cmCls"] = classify_by_map(t["pdg"], HITPF_CM_TRUE, UNKNOWN)
                t["cmRecoCls"] = classify_by_map(t["recoPdg"], HITPF_CM_RECO, MISSED)
                p["cmCls"] = classify_by_map(p["pdg"], HITPF_CM_RECO, MISSED)
            else:
                t["cmCls"], t["cmRecoCls"], p["cmCls"] = t["effCls"], t["effRecoCls"], p["effCls"]
        else:
            t["effCls"], t["effRecoCls"], p["effCls"] = t["cls"], t["recoCls"], p["cls"]
            t["cmCls"], t["cmRecoCls"], p["cmCls"] = t["cls"], t["recoCls"], p["cls"]

    def resolution_selection(self, t: Columns, cls: int, any_class: bool) -> np.ndarray:
        """Matched targets entering the resolution of a class."""
        matched = t["match"] >= 0
        if not self.hitpf or cls not in HITPF_RESOLUTION_TRUE:
            sel = matched & (t["effCls"] == cls)
            # e.g. a charged hadron reconstructed as neutral hadron gets its direction from the cluster
            # position, which is off by hundreds of mrad at low energy and dominates the quantile
            return sel if any_class else sel & (t["effRecoCls"] == cls)
        true_pdgs = HITPF_RESOLUTION_TRUE_QUIRKS if self.quirks else HITPF_RESOLUTION_TRUE
        sel = matched & np.isin(np.abs(t["pdg"]), true_pdgs[cls])
        if any_class:
            return sel
        if self.quirks:
            return sel & (t["recoPdg"] == HITPF_RESOLUTION_RECO_PDG[cls])
        return sel & (t["effRecoCls"] == cls)


# =============================================================================
# Configuration: the plot choices (binning, axis ranges, classes) from TOML files
# =============================================================================

HERE = os.path.dirname(os.path.realpath(__file__))
# config/ next to scripts/ in the source tree, share/ParticleFlowPerformance/config next to bin/ when installed
CONFIG_DIRS = [os.path.join(HERE, "..", "config"), os.path.join(HERE, "..", "share", "ParticleFlowPerformance", "config")]
CLASS_KEYS = {cls: name.replace(" ", "_") for cls, name in CLASS_NAMES.items()}  # e.g. charged_hadrons
CLASS_BY_KEY = {key: cls for cls, key in CLASS_KEYS.items()}
AUTO = "auto"
TOP_LEVEL = "top level"


def config_path(name: str) -> str:
    """A configuration file given by path, or by name (e.g. hitpf_figures) from the configuration directory."""
    if os.path.isfile(name):
        return name
    file_name = name if name.endswith(".toml") else name + ".toml"
    for directory in CONFIG_DIRS:
        path = os.path.normpath(os.path.join(directory, file_name))
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(f"configuration {name!r} is neither a file nor in {[os.path.normpath(d) for d in CONFIG_DIRS]}")


def merge(base: dict, override: dict) -> dict:
    """base with the values of override. [binning] and [energy_range] are replaced as a whole (they each
    describe one choice); under [plots] the tables of each plot and of its classes are merged."""
    merged = {**base, **{key: value for key, value in override.items() if key != "plots"}}
    plots = {name: dict(table) for name, table in base.get("plots", {}).items()}
    for name, table in override.get("plots", {}).items():
        target = plots.setdefault(name, {})
        for key, value in table.items():
            if isinstance(value, dict) and isinstance(target.get(key), dict):
                target[key] = {**target[key], **value}
            else:
                target[key] = value
    merged["plots"] = plots
    return merged


def config_pair(value: object, where: str) -> tuple[float, float]:
    if not (isinstance(value, list) and len(value) == 2 and all(isinstance(v, (int, float)) for v in value)):
        raise ValueError(f"[{where}]: expected two numbers, got {value!r}")
    return float(value[0]), float(value[1])


class Table:
    """A table of the configuration with typed getters. It remembers what was read: check() raises on the
    other keys, so that a misspelt option is not silently ignored."""

    def __init__(self, data: dict, where: str) -> None:
        self.data, self.where = data, where
        self.read: set[str] = set()

    def get(self, key: str, default: object = None, required: bool = False) -> Any:
        self.read.add(key)
        if key not in self.data:
            if required:
                raise ValueError(f"[{self.where}]: {key} is missing")
            return default
        return self.data[key]

    def table(self, key: str) -> Table:
        value = self.get(key, {})
        if not isinstance(value, dict):
            raise TypeError(f"[{self.where}]: {key} must be a table")
        return Table(value, key if self.where == TOP_LEVEL else f"{self.where}.{key}")

    def number(self, key: str, default: float | None = None, required: bool = False) -> float:
        value = self.get(key, default, required)
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            raise TypeError(f"[{self.where}]: {key} must be a number, got {value!r}")
        return float(value)

    def limit(self, key: str, default: float | None = None) -> float | None:
        """An axis limit: a number, or None if not given or "auto"."""
        value = self.get(key, default)
        if value is None or value == AUTO:
            return None
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            raise TypeError(f"[{self.where}]: {key} must be a number or \"{AUTO}\", got {value!r}")
        return float(value)

    def flag(self, key: str, default: bool) -> bool:
        value = self.get(key, default)
        if not isinstance(value, bool):
            raise TypeError(f"[{self.where}]: {key} must be true or false, got {value!r}")
        return value

    def choice(self, key: str, choices: Sequence[str]) -> str:
        value = self.get(key, required=True)
        if value not in choices:
            raise ValueError(f"[{self.where}]: {key} must be one of {list(choices)}, got {value!r}")
        return value

    def pair(self, key: str, required: bool = False) -> Any:
        value = self.get(key, required=required)
        return None if value is None else config_pair(value, f"{self.where}.{key}")

    def classes(self, key: str, default: list[int]) -> list[int]:
        value = self.get(key)
        if value is None:
            return default
        unknown = [v for v in value if v not in CLASS_BY_KEY]
        if unknown:
            raise ValueError(f"[{self.where}]: unknown classes {unknown}, expected some of {list(CLASS_BY_KEY)}")
        return [CLASS_BY_KEY[v] for v in value]

    def check(self) -> None:
        unknown = sorted(set(self.data) - self.read)
        if unknown:
            raise ValueError(f"unknown option(s) {unknown} in [{self.where}]")


class Binning:
    """Energy bins of the per-class plots, shared by all series."""

    def __init__(self, edges: np.ndarray, closed_right: bool, arithmetic_centre: bool) -> None:
        self.edges = edges
        self.closed_right = closed_right  # bins (low, high], otherwise [low, high)
        self.arithmetic_centre = arithmetic_centre  # points at (low + high) / 2, otherwise at sqrt(low * high)

    @classmethod
    def read(cls, t: Table) -> Binning:
        spec = t.table("edges")
        if set(spec.data) == {"log"}:
            # bins of 1/per_decade decades from `from` until `to` is covered
            e = spec.table("log")
            low, high, per_decade = e.number("from", required=True), e.number("to", required=True), e.number("per_decade", required=True)
            n = int(np.ceil((np.log10(high) - np.log10(low)) * per_decade - 1e-9))
            edges = np.logspace(np.log10(low), np.log10(low) + n / per_decade, n + 1)
        elif set(spec.data) == {"exp"}:
            # exp(arange(ln from, ln to, step)), i.e. a factor exp(step) per bin, the last edge below `to`
            e = spec.table("exp")
            edges = np.exp(np.arange(np.log(e.number("from", required=True)), np.log(e.number("to", required=True)), e.number("step", required=True)))
        else:
            raise ValueError(f"[{spec.where}]: expected either log = {{...}} or exp = {{...}}")
        e.check()
        spec.check()
        binning = cls(edges, t.choice("closed", ["left", "right"]) == "right", t.choice("point", ["geometric", "arithmetic"]) == "arithmetic")
        t.check()
        return binning

    @property
    def n_bins(self) -> int:
        return len(self.edges) - 1

    def index(self, values: np.ndarray) -> np.ndarray:
        """Bin index per value, -1 outside."""
        idx = np.digitize(values, self.edges, right=self.closed_right) - 1
        idx[(idx < 0) | (idx >= self.n_bins)] = -1
        return idx

    def counts(self, values: np.ndarray, selected: np.ndarray) -> np.ndarray:
        idx = self.index(values[selected])
        return np.bincount(idx[idx >= 0], minlength=self.n_bins)

    def centre(self, low: float, high: float) -> float:
        return 0.5 * (low + high) if self.arithmetic_centre else np.sqrt(low * high)

    def nearest_edge(self, energy: float) -> float:
        """The bin edge closest to energy on a log scale, e.g. 50 -> 10^1.7 = 50.12 for 10 bins per decade."""
        return float(self.edges[np.argmin(np.abs(np.log(self.edges / energy)))])


@dataclass
class EnergyRange:
    """x axis of the per-class plots (a plot can start a class elsewhere with energy_min). With to_bin_edges
    the limits are moved to the nearest bin edge, so that the axis ends with a whole bin."""

    min: dict[int, float]
    max: dict[int, float]
    binning: Binning
    to_bin_edges: bool

    @classmethod
    def read(cls, t: Table, binning: Binning) -> EnergyRange:
        energy_range = cls({}, {}, binning, t.flag("to_bin_edges", True))
        for limits, side in ((energy_range.min, "min"), (energy_range.max, "max")):
            m = t.table(side)
            limits.update({c: energy_range.limit(m.number(key, required=True)) for c, key in CLASS_KEYS.items()})
            m.check()
        t.check()
        return energy_range

    def limit(self, energy: float) -> float:
        return self.binning.nearest_edge(energy) if self.to_bin_edges else energy


class Config:
    """default.toml, then the files of --config in order: later files override earlier ones."""

    def __init__(self, names: Sequence[str]) -> None:
        self.sources = [config_path("default")] + [config_path(name) for name in names]
        data: dict = {}
        for path in self.sources:
            with open(path, "rb") as f:
                data = merge(data, tomllib.load(f))
        top = Table(data, TOP_LEVEL)
        self.classes = top.classes("classes", [])
        self.split_by_origin = top.classes("split_by_origin", [])
        self.binning = Binning.read(top.table("binning"))
        self.energy_range = EnergyRange.read(top.table("energy_range"), self.binning)
        self.plots: dict = top.get("plots", {})
        top.check()

    def plot(self, name: str) -> Table:
        return Table(self.plots.get(name, {}), f"plots.{name}")

    def check_plot_names(self, names: Sequence[str]) -> None:
        unknown = sorted(set(self.plots) - set(names))
        if unknown:
            raise ValueError(f"configuration for unknown plots {unknown}, known: {list(names)}")


QUANTILE_LOW, QUANTILE_HIGH = 0.16, 0.84
ANGLE_QUANTILE = 0.68


@dataclass
class Settings:
    """What all plots share, chosen once from the command line and the configuration."""

    config: Config
    binning: Binning
    energy_range: EnergyRange
    title: str  # text above each plot
    min_entries: int  # minimum entries per bin for the resolutions
    n_bootstrap: int
    resolution_any_class: bool
    seed: int
    rng: np.random.Generator  # of the bootstrap; per page and series, see for_series

    def for_series(self, page: str, s: Series) -> Settings:
        """The settings with random numbers of their own for a page and a series, so that a series gets the
        same bootstrap uncertainties whichever other series and plots are made in the same run."""
        key = hashlib.sha256(f"{page}|{s.key}".encode()).digest()
        return dataclasses.replace(self, rng=np.random.default_rng([self.seed, int.from_bytes(key[:8], "little")]))


# Petroff colour scheme and markers
COLORS = [ROOT.kP6Blue, ROOT.kP6Yellow, ROOT.kP6Red, ROOT.kP6Grape, ROOT.kP6Gray, ROOT.kP6Violet]
# from 6 series on (P6 Grape and Violet are hard to tell apart as small markers)
COLORS_MANY = [ROOT.kP8Blue, ROOT.kP8Orange, ROOT.kP8Red, ROOT.kP8Green, ROOT.kP8Pink, ROOT.kP8Cyan,
               ROOT.kP8Gray, ROOT.kP8Azure]
MARKERS = [ROOT.kFullSquare, ROOT.kFullCircle, ROOT.kFullTriangleUp, ROOT.kFullTriangleDown, ROOT.kFullCross,
           ROOT.kFullCrossX]


def series_style(index: int, n_series: int) -> tuple[int, int]:
    """Colour and marker of the index-th of n_series series."""
    colors = COLORS_MANY if n_series >= 6 else COLORS
    return colors[index % len(colors)], MARKERS[index % len(MARKERS)]


# =============================================================================
# Input
# =============================================================================


TARGETS = ("all", "calo")


class Series:
    """One input file with one matching; targets "calo" leaves out the track-only targets."""

    def __init__(self, path: str, label: str, matcher: str, defs: Definitions, targets: str = "all") -> None:
        self.path, self.label, self.matcher, self.defs, self.target_kind = path, label, matcher, defs, targets
        df = open_events(path, matcher)
        targets_, pfos_ = f"target_{matcher}_", f"pfo_{matcher}_"
        target_columns = {
            c: "target_" + c for c in ["cls", "pdg", "E", "p", "theta", "isCreatedInSimulation", "isTrackOnly"]
        }
        target_columns |= {c: targets_ + c for c in ["match", "iou", "angle"]}
        match = targets_ + "match"
        target_columns["recoE"] = f"valuesOfMatched(pfo_E, {match}, NAN)"
        target_columns["recoP"] = f"valuesOfMatched(pfo_p, {match}, NAN)"
        target_columns["recoCls"] = f"valuesOfMatched(pfo_cls, {match}, {UNKNOWN})"
        target_columns["recoPdg"] = f"valuesOfMatched(pfo_pdg, {match}, 0)"
        pfo_columns = {c: "pfo_" + c for c in ["cls", "pdg", "E", "p", "caloE"]}
        pfo_columns["match"] = pfos_ + "match"
        pfo_columns["trueIsTrackOnly"] = f"valuesOfMatched(target_isTrackOnly, {pfos_}match, false)"
        event_columns = [f"{which}Vis{kind}" for which in ["true", "trueCalo", "reco"] for kind in "EM"]

        # booked first, so that the file is read once
        target_vectors = {c: flatten(df, expression) for c, expression in target_columns.items()}
        pfo_vectors = {c: flatten(df, expression) for c, expression in pfo_columns.items()}
        event_arrays = df.AsNumpy(event_columns, lazy=True)
        self.targets = {c: np.array(v.GetValue()) for c, v in target_vectors.items()}
        self.pfos = {c: np.array(v.GetValue()) for c, v in pfo_vectors.items()}
        self.events = {c: np.asarray(v) for c, v in event_arrays.GetValue().items()}
        if targets == "calo":
            self.drop_track_only_targets()
        defs.apply(self)

    def drop_track_only_targets(self) -> None:
        """Remove the track-only targets; the PFOs matched to them become unmatched, the true visible energy
        is that of the calorimeter targets."""
        t, p, e = self.targets, self.pfos, self.events
        keep = ~t["isTrackOnly"].astype(bool)
        self.targets = {c: v[keep] for c, v in t.items()}
        p["match"] = np.where((p["match"] >= 0) & p["trueIsTrackOnly"].astype(bool), -1, p["match"])
        e["trueVisE"], e["trueVisM"] = e["trueCaloVisE"], e["trueCaloVisM"]

    @property
    def key(self) -> str:
        """What identifies the series' numbers (not its label)."""
        return f"{os.path.realpath(self.path)}|{self.matcher}|{self.defs.name}|{self.target_kind}"

    def with_origin(self, origin: str) -> Series:
        """The series with only its primary (from the generator) or secondary (created in the simulation)
        targets; the PFOs are unchanged."""
        keep = self.targets["isCreatedInSimulation"].astype(bool) == (origin == "secondary")
        view = copy.copy(self)
        view.targets = {c: v[keep] for c, v in self.targets.items()}
        return view


# origins of a target: from the generator or created in the simulation (decays in flight, interactions,
# conversions, ...)
ORIGINS = ("primary", "secondary")


ROOT.gInterpreter.Declare("""
/// the values of the matched objects, at the positions match; missing where unmatched (-1)
template <typename T>
ROOT::RVec<T> valuesOfMatched(const ROOT::RVec<T>& values, const ROOT::RVec<int>& match,
                              std::type_identity_t<T> missing) {
  return Map(match, [&](int i) { return i >= 0 ? values[i] : missing; });
}

/// books one vector with the values of all events from a column with a vector per event
template <typename T>
auto flattenColumn(ROOT::RDF::RNode df, const std::string& column) {
  using Values = std::vector<std::conditional_t<std::is_same_v<T, bool>, int, T>>; // no numpy for vector<bool>
  auto append = [](Values& all, const ROOT::RVec<T>& values) { all.insert(all.end(), values.begin(), values.end()); };
  auto merge = [](Values a, const Values& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
  };
  return df.Aggregate(append, merge, column);
}
""")


def flatten(df: ROOT.RDF.RNode, expression: str) -> ROOT.RDF.RResultPtr:
    """Books the values of a vector column, or of an expression, of all events as one std::vector. The plots need
    the single values, not histograms, for the quantiles and the bootstrap; AsNumpy would give an array of vectors."""
    df = ROOT.RDF.AsRNode(df.Define("flattened", expression))
    element = re.search(r"<(\w+)>", df.GetColumnType("flattened")).group(1)  # of RVec<...>
    return ROOT.flattenColumn[element](df, "flattened")


def open_events(path: str, matcher: str) -> ROOT.RDataFrame:
    """The tree events of an output of ParticleFlowValidation, with the branches of a matching."""
    with ROOT.TFile.Open(path) as file:
        if file.Get("targets"):
            raise RuntimeError(f"{path} was made by an older ParticleFlowValidation (separate target and PFO trees)")
        if not file.Get("events"):
            raise RuntimeError(f"no tree events in {path}")
    df = ROOT.RDataFrame("events", path)
    if not df.HasColumn(f"target_{matcher}_match"):
        raise RuntimeError(f"matching {matcher} not in {path}: not in the Matchers of ParticleFlowValidation?")
    return df


def parse_input(spec: str) -> tuple[str, str, str | None, str | None]:
    """file.root[:label[:definitions[:targets]]] -> (path, label, definitions or None, targets or None).
    The path ends at the first ".root" followed by ":" or the end, so that it can contain colons, e.g. an
    XRootD URL (root://eosuser.cern.ch//eos/...); a path without ".root" ends at the first colon."""
    whole = re.match(r"(.*?\.root)(?::|$)", spec)
    if whole:
        path, rest = whole.group(1), spec[whole.end() :]
    else:
        path, _, rest = spec.partition(":")
    label, _, rest = rest.partition(":")
    defs, _, targets = rest.partition(":")
    if defs and defs not in DEFINITIONS:
        raise ValueError(f"unknown definitions {defs!r} in {spec!r}, expected one of {DEFINITIONS}")
    if targets and targets not in TARGETS:
        raise ValueError(f"unknown targets {targets!r} in {spec!r}, expected one of {TARGETS}")
    return path, label or os.path.splitext(os.path.basename(path))[0], defs or None, targets or None


def make_series(
    inputs: Sequence[str], matchers: Sequence[str], default_defs: Definitions, default_targets: str = "all"
) -> list[Series]:
    """One series per input and matching; default_defs and default_targets for the inputs without their own."""
    series = []
    for spec in inputs:
        path, label, defs_name, targets = parse_input(spec)
        defs = Definitions(defs_name) if defs_name else default_defs
        for matcher in matchers:
            if len(matchers) == 1:
                text = label
            elif len(inputs) == 1:
                text = f"matching {matcher}"
            else:
                text = f"{label} ({matcher})"
            series.append(Series(path, text, matcher, defs, targets or default_targets))
    return series


# =============================================================================
# Statistics
# =============================================================================


def efficiency_points(passed: np.ndarray, total: np.ndarray) -> list[Measurement | None]:
    """Ratio per bin with Clopper-Pearson 68% intervals; None for an empty bin."""
    points: list[Measurement | None] = []
    for k, n in zip(passed, total, strict=True):
        if n == 0:
            points.append(None)
            continue
        eff = k / n
        low = ROOT.TEfficiency.ClopperPearson(int(n), int(k), 0.6827, False)
        high = ROOT.TEfficiency.ClopperPearson(int(n), int(k), 0.6827, True)
        points.append(Measurement(eff, eff - low, high - eff))
    return points


def bootstrap(
    stat: Callable[..., float], samples: Samples, rng: np.random.Generator, n_bootstrap: int
) -> tuple[float, float]:
    """Value of stat(*samples) and its bootstrap standard deviation; samples share the resampling."""
    value = stat(*samples)
    n = len(samples[0])
    replicas = []
    for _ in range(n_bootstrap):
        idx = rng.integers(0, n, n)
        replicas.append(stat(*[s[idx] for s in samples]))
    return value, float(np.std(replicas, ddof=1))


def relative_width(ratio: np.ndarray) -> float:
    """Half-width of the 16-84% interval divided by the median."""
    low, median, high = np.quantile(ratio, [QUANTILE_LOW, 0.5, QUANTILE_HIGH])
    return 0.5 * (high - low) / median if median > 0 else np.nan


def angle_quantile(angle: np.ndarray) -> float:
    return np.quantile(angle, ANGLE_QUANTILE)


def energy_fraction(energy: np.ndarray, is_fake: np.ndarray) -> float:
    total = energy.sum()
    return energy[is_fake].sum() / total if total > 0 else np.nan


# =============================================================================
# Observables: per-class observables return the points of all non-empty energy bins
# =============================================================================


def binned_points(measurements: list[Measurement | None], binning: Binning) -> list[BinnedPoint]:
    """The points of the non-empty bins; the energy range of a plot is applied by binned_graph."""
    points: list[BinnedPoint] = []
    for low, high, m in zip(binning.edges[:-1], binning.edges[1:], measurements, strict=True):
        if m is None:
            continue
        x = binning.centre(low, high)
        points.append(BinnedPoint(x, x - low, high - x, *m))
    return points


def matching_efficiency(s: Series, cls: int, settings: Settings, require_class: bool) -> list[BinnedPoint]:
    """Fraction of the targets of a class matched to a PFO (of the same class if require_class)."""
    t, binning = s.targets, settings.binning
    is_cls = t["effCls"] == cls
    matched = t["match"] >= 0
    if require_class:
        matched &= t["effRecoCls"] == cls
    passed = binning.counts(t["E"], is_cls & matched)
    total = binning.counts(t["E"], is_cls)
    return binned_points(efficiency_points(passed, total), binning)


def efficiency(s: Series, cls: int, settings: Settings) -> list[BinnedPoint]:
    """PID efficiency: matched to a PFO of the same class."""
    return matching_efficiency(s, cls, settings, require_class=True)


def clustering_efficiency(s: Series, cls: int, settings: Settings) -> list[BinnedPoint]:
    """Matched to a PFO of any class."""
    return matching_efficiency(s, cls, settings, require_class=False)


def fake_rate(s: Series, cls: int, settings: Settings) -> list[BinnedPoint]:
    """Fraction of the PFOs of a class without a matched target."""
    p, binning = s.pfos, settings.binning
    is_cls = p["effCls"] == cls
    fake = binning.counts(p["E"], is_cls & (p["match"] < 0))
    total = binning.counts(p["E"], is_cls)
    return binned_points(efficiency_points(fake, total), binning)


def binned_bootstrap(
    values_by_bin: Sequence[Samples | None],
    stat: Callable[..., float],
    rng: np.random.Generator,
    n_bootstrap: int,
    min_entries: int,
    scale: float = 1.0,
) -> list[Measurement | None]:
    points: list[Measurement | None] = []
    for samples in values_by_bin:
        if samples is None or len(samples[0]) < min_entries:
            points.append(None)
            continue
        value, error = bootstrap(stat, samples, rng, n_bootstrap)
        points.append(Measurement(scale * value, scale * error, scale * error))
    return points


def resolution(s: Series, cls: int, settings: Settings, kind: ResolutionKind) -> list[BinnedPoint]:
    t, binning = s.targets, settings.binning
    sel = s.defs.resolution_selection(t, cls, settings.resolution_any_class)
    stat: Callable[[np.ndarray], float]
    if kind == "energy":
        sel &= np.isfinite(t["recoE"]) & (t["E"] > 0)
        values, stat, scale = t["recoE"] / np.where(t["E"] > 0, t["E"], 1.0), relative_width, 1.0
    elif kind == "momentum":
        # independent of the mass hypothesis of the PFO (Pandora uses the pion mass for all charged hadrons)
        sel &= np.isfinite(t["recoP"]) & (t["p"] > 0)
        values, stat, scale = t["recoP"] / np.where(t["p"] > 0, t["p"], 1.0), relative_width, 1.0
    else:
        sel &= np.isfinite(t["angle"])
        values, stat, scale = t["angle"], angle_quantile, 1000.0  # mrad
    idx = binning.index(t["E"])
    by_bin = [(values[sel & (idx == i)],) for i in range(binning.n_bins)]
    points = binned_bootstrap(by_bin, stat, settings.rng, settings.n_bootstrap, settings.min_entries, scale)
    return binned_points(points, binning)


def energy_resolution(s: Series, cls: int, settings: Settings) -> list[BinnedPoint]:
    return resolution(s, cls, settings, "energy")


def momentum_resolution(s: Series, cls: int, settings: Settings) -> list[BinnedPoint]:
    return resolution(s, cls, settings, "momentum")


def angular_resolution(s: Series, cls: int, settings: Settings) -> list[BinnedPoint]:
    return resolution(s, cls, settings, "angle")


def fake_energy(s: Series, cls: int, settings: Settings) -> list[BinnedPoint]:
    """Fraction of the energy of the PFOs of a class in PFOs without a matched target."""
    p, binning = s.pfos, settings.binning
    sel = p["effCls"] == cls
    idx = binning.index(p["E"])
    by_bin: list[Samples | None] = []
    for i in range(binning.n_bins):
        in_bin = sel & (idx == i)
        by_bin.append((p["E"][in_bin], p["match"][in_bin] < 0) if in_bin.any() else None)
    points = binned_bootstrap(by_bin, energy_fraction, settings.rng, settings.n_bootstrap, 1)
    return binned_points(points, binning)


def confusion_matrix(s: Series, erange: tuple[float, float]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rows: true classes + fake, columns: predicted classes + missed, in percent (NaN without entries),
    with the entries per row (fake row: all fakes in the range) and the denominator of each percentage.

    Default: targets by true energy, [low, high); fake row = unmatched PFOs of a predicted class /
    all PFOs of that class with the PFO energy in the range.
    HitPf code: strict inequalities; fakes selected by the sum of their calorimeter hit energies
    (clusterless PFOs never enter); fake row normalised by the column of the matrix, i.e. by the
    targets in the range matched to a PFO of the class plus the fakes of the class.
    """
    t, p = s.targets, s.pfos
    n = len(CONFUSION_ORDER)
    matrix = np.full((n + 1, n + 1), np.nan)
    counts = np.zeros(n + 1, dtype=int)
    denominators = np.zeros((n + 1, n + 1), dtype=int)
    if s.defs.hitpf:
        in_range = (t["E"] > erange[0]) & (t["E"] < erange[1])
        in_range_fake = (p["caloE"] > erange[0]) & (p["caloE"] < erange[1])
    else:
        in_range = (t["E"] >= erange[0]) & (t["E"] < erange[1])
        in_range_fake = (p["E"] >= erange[0]) & (p["E"] < erange[1])
    matched = t["match"] >= 0
    # a match to a PFO whose class is not in the matrix counts as missed (hitpf-quirks)
    found = matched & np.isin(t["cmRecoCls"], CONFUSION_ORDER)
    for row, cls in enumerate(CONFUSION_ORDER):
        sel = in_range & (t["cmCls"] == cls)
        counts[row] = sel.sum()
        if counts[row] == 0:
            continue
        denominators[row] = counts[row]
        for col, reco in enumerate(CONFUSION_ORDER):
            matrix[row, col] = 100.0 * (sel & found & (t["cmRecoCls"] == reco)).sum() / counts[row]
        matrix[row, n] = 100.0 * (sel & ~found).sum() / counts[row]
    fakes = p["match"] < 0
    for col, reco in enumerate(CONFUSION_ORDER):
        n_fake = (in_range_fake & fakes & (p["cmCls"] == reco)).sum()
        if s.defs.hitpf:
            denominator = n_fake + (in_range & found & (t["cmRecoCls"] == reco)).sum()
        else:
            denominator = (in_range_fake & (p["cmCls"] == reco)).sum()
        if denominator > 0:
            matrix[n, col] = 100.0 * n_fake / denominator
            denominators[n, col] = denominator
    counts[n] = (in_range_fake & fakes).sum()
    return matrix, counts, denominators


def visible_ratio(s: Series, kind: VisibleKind) -> Distribution:
    e = s.events
    true = e["trueVis" + kind]
    ok = true > 0
    ratio = e["recoVis" + kind][ok] / true[ok]
    return Distribution(ratio, float(np.median(ratio)), relative_width(ratio))


def visible_absolute(s: Series, kind: VisibleKind, reference_mass: float) -> Distribution:
    """Reconstructed visible energy or mass [GeV] of the events of visible_ratio, with sigma/mu for mu = the
    reference mass, e.g. m_Z (half-width of the 16-84 % interval over m_Z)."""
    e = s.events
    value = e["recoVis" + kind][e["trueVis" + kind] > 0]
    low, median, high = np.quantile(value, [QUANTILE_LOW, 0.5, QUANTILE_HIGH])
    return Distribution(value, median, 0.5 * (high - low) / reference_mass)


# =============================================================================
# Prepared results: ROOT objects, one per series (unstyled)
# =============================================================================

def graph_points(graph: ROOT.TGraphAsymmErrors) -> list[BinnedPoint]:
    return [
        BinnedPoint(
            graph.GetPointX(i),
            graph.GetErrorXlow(i),
            graph.GetErrorXhigh(i),
            graph.GetPointY(i),
            graph.GetErrorYlow(i),
            graph.GetErrorYhigh(i),
        )
        for i in range(graph.GetN())
    ]


def binned_graph(
    name: str, label: str, points: list[BinnedPoint], erange: tuple[float, float]
) -> ROOT.TGraphAsymmErrors:
    """The points of one series in the energy range of a plot (the bins overlapping it), without NaN values."""
    graph = ROOT.TGraphAsymmErrors()
    graph.SetNameTitle(name, label)
    for p in points:
        if p.high_edge <= erange[0] * 1.0001 or p.low_edge >= erange[1] * 0.9999 or not np.isfinite(p.y):
            continue
        i = graph.GetN()
        graph.SetPoint(i, p.x, p.y)
        graph.SetPointError(i, p.ex_low, p.ex_high, p.ey_low, p.ey_high)
    return graph


def normalised_hist(name: str, title: str, values: np.ndarray, binning: tuple[int, float, float], norm: float | None) -> ROOT.TH1D:
    """Histogram of the values divided by norm (default: by its entries)."""
    hist = ROOT.TH1D(name, title, *binning)
    if len(values):
        hist.FillN(len(values), np.ascontiguousarray(values, dtype=np.float64), ROOT.nullptr)
    if hist.GetEntries() > 0:
        hist.Scale(1.0 / (hist.GetEntries() if norm is None else norm))
    return hist


@dataclass
class Histogram:
    """Normalised histogram of one series with the numbers of its legend entry."""

    hist: ROOT.TH1D
    median: float = np.nan
    rel: float = np.nan


def visible_histogram(name: str, label: str, distribution: Distribution, style: HistStyle, entry: str) -> Histogram:
    """Visible energy or mass of one series, normalised to its events; the title is the legend entry."""
    values, median, rel = distribution
    title = entry.format(label=label, median=median, rel=100 * rel)
    return Histogram(normalised_hist(name, title, values, style.bins, len(values)), median, rel)


def iou_histogram(name: str, s: Series, bins: tuple[int, float, float]) -> Histogram:
    matched = s.targets["match"] >= 0
    return Histogram(normalised_hist(name, s.label, s.targets["iou"][matched], bins, None))


@dataclass
class Confusion:
    """Confusion matrix of one series as histograms: x the predicted classes and missed, y the true
    classes from the top with the fakes at the bottom."""

    percent: ROOT.TH2D  # 0 where undefined
    denominator: ROOT.TH2D  # entries each percentage is relative to, 0: undefined
    entries: ROOT.TH1D  # entries per row of the matrix (fake row: all fakes in the range)

    def matrix(self) -> np.ndarray:
        """Percentages with rows and columns in the order of confusion_matrix, NaN where undefined."""
        n = self.entries.GetNbinsX()
        return np.array(
            [
                [
                    self.percent.GetBinContent(col + 1, n - row) if self.denominator.GetBinContent(col + 1, n - row) > 0 else np.nan
                    for col in range(n)
                ]
                for row in range(n)
            ]
        )

    def counts(self) -> list[int]:
        return [int(self.entries.GetBinContent(i + 1)) for i in range(self.entries.GetNbinsX())]


def confusion_hists(name: str, s: Series, erange: tuple[float, float]) -> Confusion:
    matrix, counts, denominators = confusion_matrix(s, erange)
    n = len(CONFUSION_ORDER) + 1
    xlabels = [CLASS_SHORT[c] for c in CONFUSION_ORDER] + ["missed"]
    ylabels = [CLASS_SHORT[c] for c in CONFUSION_ORDER] + ["fake"]
    percent = ROOT.TH2D(name, s.label, n, 0.0, n, n, 0.0, n)
    denominator = ROOT.TH2D(name + "_denominator", s.label, n, 0.0, n, n, 0.0, n)
    entries = ROOT.TH1D(name + "_entries", s.label, n, 0.0, n)
    for hist in (percent, denominator):
        for i, text in enumerate(xlabels):
            hist.GetXaxis().SetBinLabel(i + 1, text)
        for i, text in enumerate(ylabels):
            hist.GetYaxis().SetBinLabel(n - i, text)
        hist.GetXaxis().SetTitle("Predicted")
        hist.GetYaxis().SetTitle("True")
    for row in range(n):
        entries.GetXaxis().SetBinLabel(row + 1, ylabels[row])
        entries.SetBinContent(row + 1, counts[row])
        for col in range(n):
            value = matrix[row, col]
            percent.SetBinContent(col + 1, n - row, value if np.isfinite(value) else 0.0)
            denominator.SetBinContent(col + 1, n - row, denominators[row, col])
    return Confusion(percent, denominator, entries)


# =============================================================================
# Laid out pages: what each page shows (ranges, titles, legend entries)
# =============================================================================


@dataclass
class BinnedFigure:
    """Graphs vs energy, one per series."""

    name: str
    title: str
    xtitle: str
    ytitle: str
    graphs: list[ROOT.TGraphAsymmErrors]
    labels: list[str]
    xmin: float  # lower end of the plot's energy range, always labelled
    frame_xmin: float  # lower if the centre of a bin lies below xmin
    xmax: float
    frame_xmax: float  # higher if the centre of a bin lies above xmax
    ymin: float
    ymax: float
    logy: bool
    empty_note: str | None  # shown if no series has a point

    def objects(self) -> list[tuple[str, ROOT.TObject]]:
        return list(zip(object_keys(self.labels), self.graphs, strict=True))


@dataclass
class HistFigure:
    """Normalised histograms, one per series."""

    name: str
    title: str
    xtitle: str
    ytitle: str
    hists: list[ROOT.TH1D]
    labels: list[str]
    entries: list[str]  # legend entries
    xrange: tuple[float, float]
    ymax: float
    long_entries: bool  # one legend entry per line, from the left canvas edge

    def objects(self) -> list[tuple[str, ROOT.TObject]]:
        return list(zip(object_keys(self.labels), self.hists, strict=True))


@dataclass
class ConfusionFigure:
    name: str
    title: str
    matrices: list[Confusion]
    labels: list[str]
    erange: tuple[float, float]

    def objects(self) -> list[tuple[str, ROOT.TObject]]:
        objects: list[tuple[str, ROOT.TObject]] = []
        for key, m in zip(object_keys(self.labels), self.matrices, strict=True):
            objects += [(key, m.percent), (key + "_denominator", m.denominator), (key + "_entries", m.entries)]
        return objects


Figure = BinnedFigure | HistFigure | ConfusionFigure


def object_keys(labels: Sequence[str]) -> list[str]:
    """Names of the series' objects in plots.root: their labels, made unique."""
    keys: list[str] = []
    for i, label in enumerate(labels):
        key = label.replace("/", "_") or "series"
        keys.append(f"{key}_{i}" if key in keys else key)
    return keys


def layout_binned(
    name: str,
    title: str,
    xtitle: str,
    ytitle: str,
    graphs: list[ROOT.TGraphAsymmErrors],
    labels: list[str],
    erange: tuple[float, float],
    logy: bool,
    ymin: float | None,
    ymax: float | None,
    empty_note: str,
) -> BinnedFigure:
    points = [p for graph in graphs for p in graph_points(graph)]
    values = [p.y for p in points if p.y > 0 or not logy]
    # automatic log ranges span full decades: with less than about two decades ROOT draws a grid
    # line at every minor tick
    auto_ymin = ymin is None
    if ymin is None:
        if logy:
            # no positive value (e.g. no fakes in a small sample): an empty frame over four decades
            ymin = 10.0 ** np.floor(np.log10(0.5 * min(values))) if values else 1e-4
        else:
            ymin = 0.0
    if ymax is None:
        if logy:
            # headroom for the error bars, but not above 1 for rates and fractions
            top = (1.5 * max(values) if max(values) > 1.0 else min(1.0, 1.5 * max(values))) if values else 1.0
            ymax = 10.0 ** np.ceil(np.log10(top) - 1e-9)
        else:
            ymax = 1.15 * max(values) if values else 1.0
    if logy and auto_ymin and ymax / ymin < 100.0:
        ymin = ymax / 100.0
    # points outside the y range are drawn as arrows at the edge, e.g. a zero fake rate on a log axis
    above, below = sum(p.y > ymax for p in points), sum(p.y < ymin for p in points)
    if above or below:
        print(f"note: {name}: {above} point(s) above and {below} below the y range, drawn as arrows")
    # a bin whose centre lies just outside the energy range (e.g. 1.346-1.644 GeV, centre 1.495, for a
    # lower limit of 1.5 GeV) would not be drawn at all: the frame starts or ends at the edge of that bin instead
    xmin, xmax = erange
    frame_xmin = min([xmin] + [p.low_edge for p in points if p.x < xmin])
    frame_xmax = max([xmax] + [p.high_edge for p in points if p.x > xmax])
    note = None if points else empty_note
    return BinnedFigure(
        name, title, xtitle, ytitle, graphs, labels, xmin, frame_xmin, xmax, frame_xmax, ymin, ymax, logy, note
    )


def layout_hists(
    name: str,
    title: str,
    xtitle: str,
    ytitle: str,
    hists: Sequence[Histogram],
    labels: list[str],
    xrange: tuple[float, float],
    ymax: float,
    long_entries: bool = False,
) -> HistFigure:
    entries = [h.hist.GetTitle() for h in hists]
    return HistFigure(name, title, xtitle, ytitle, [h.hist for h in hists], labels, entries, xrange, ymax, long_entries)


def max_in_range(hist: ROOT.TH1D, xrange: tuple[float, float]) -> float:
    axis = hist.GetXaxis()
    contents = [hist.GetBinContent(i) for i in range(1, axis.GetNbins() + 1) if xrange[0] <= axis.GetBinCenter(i) <= xrange[1]]
    return max(contents, default=0.0)


# =============================================================================
# The plot types: from the series to the laid out pages of one PDF, styled by the configuration
# =============================================================================


class Plot(Protocol):
    name: str  # of the PDF, of its directory in plots.root and of its table [plots.<name>] in the configuration

    def style(self, config: Config) -> object:
        """The plot's options from the configuration (raises on unknown options)."""
        ...

    def make(self, series: Sequence[Series], settings: Settings, summary: TextIO) -> Sequence[Figure]:
        """The laid out pages; writes the plot's numbers to the summary."""
        ...


def page_class_name(pc: PageClass) -> str:
    """e.g. "muons" or "secondary muons" """
    cls, origin = pc
    return f"{origin} {CLASS_NAMES[cls]}" if origin else CLASS_NAMES[cls]


def page_title(text: str, settings: Settings) -> str:
    return f"{text}  {settings.title}".strip()


@dataclass
class ClassStyle:
    """How one class of a per-class plot is shown."""

    energy_min: float
    y_min: float | None  # None: automatic
    y_max: float | None
    grow_to_fit: bool  # y_max grows to fit the points


@dataclass
class PerClassStyle:
    log_y: bool
    classes: list[int]  # one page each, in this order
    by_class: dict[int, ClassStyle]
    split_by_origin: list[int]  # classes with one page per target origin instead


# a page of a per-class plot: a class, and the origin of its targets or None for all
PageClass = tuple[int, str | None]


@dataclass
class PerClassPlot:
    """An observable vs energy, one page per class (or per class and origin of the targets, see
    split_by_origin in the configuration)."""

    name: str
    ytitle: str
    observable: Observable
    empty_note: str = "no entries"  # shown without any point, formatted with min_entries
    of_targets: bool = True  # False for the observables of the PFOs, which are never split by origin
    xtitle: str = "E_{true} [GeV]"  # the energy the observable is binned in

    def style(self, config: Config) -> PerClassStyle:
        t = config.plot(self.name)
        log_y = t.flag("log_y", False)
        classes = t.classes("classes", config.classes)
        y_min, y_max, grow = t.limit("y_min"), t.limit("y_max"), t.flag("grow_to_fit", False)
        by_class = {}
        for cls, key in CLASS_KEYS.items():
            c = t.table(key)
            style = ClassStyle(
                energy_min=config.energy_range.limit(c.number("energy_min", config.energy_range.min[cls])),
                y_min=c.limit("y_min", y_min),
                y_max=c.limit("y_max", y_max),
                grow_to_fit=c.flag("grow_to_fit", grow),
            )
            if style.grow_to_fit and (style.y_min is None or style.y_max is None):
                raise ValueError(f"[{c.where}]: grow_to_fit needs y_min and y_max")
            c.check()
            by_class[cls] = style
        t.check()
        split = config.split_by_origin if self.of_targets else []
        return PerClassStyle(log_y, classes, by_class, split)

    def make(self, series: Sequence[Series], settings: Settings, summary: TextIO) -> list[BinnedFigure]:
        style = self.style(settings.config)
        page_classes: list[PageClass] = [
            (cls, origin)
            for cls in style.classes
            for origin in (ORIGINS if cls in style.split_by_origin else (None,))
        ]
        pages = [self.page(series, pc, style, settings) for pc in page_classes]
        for pc, page in zip(page_classes, pages, strict=True):
            write_rows(summary, f"{self.name} {page_class_name(pc)}", page.labels, page.graphs)
        return pages

    def page(self, series: Sequence[Series], pc: PageClass, style: PerClassStyle, settings: Settings) -> BinnedFigure:
        cls, origin = pc
        name = f"{self.name}_{CLASS_KEYS[cls]}" + (f"_{origin}" if origin else "")
        if origin:
            series = [s.with_origin(origin) for s in series]
        cs = style.by_class[cls]
        erange = (cs.energy_min, settings.energy_range.max[cls])
        graphs = [
            binned_graph(f"{name}_{i}", s.label, self.observable(s, cls, settings.for_series(name, s)), erange)
            for i, s in enumerate(series)
        ]
        ymin, ymax = self.yrange(cs, graphs)
        empty_note = self.empty_note.format(min_entries=settings.min_entries)
        labels = [s.label for s in series]
        title = page_title(page_class_name(pc), settings)
        return layout_binned(
            name, title, self.xtitle, self.ytitle, graphs, labels, erange, style.log_y, ymin, ymax, empty_note
        )

    def yrange(
        self, cs: ClassStyle, graphs: Sequence[ROOT.TGraphAsymmErrors]
    ) -> tuple[float | None, float | None]:
        """The configured y range (None: automatic), with y_max grown to fit the points if configured."""
        ymin, ymax = cs.y_min, cs.y_max
        if cs.grow_to_fit and ymin is not None and ymax is not None:
            values = [p.y for graph in graphs for p in graph_points(graph)]
            ymax = max(ymax, ymin + 1.05 * (max(values, default=0.0) - ymin))
        return ymin, ymax


@dataclass
class ConfusionPlot:
    """Confusion matrices, one page per energy range (true energy; the fake row by the PFO energy)."""

    name: str

    def style(self, config: Config) -> list[tuple[float, float]]:
        t = config.plot(self.name)
        ranges = [config_pair(r, f"plots.{self.name}.energy_ranges") for r in t.get("energy_ranges", required=True)]
        t.check()
        return ranges

    def make(self, series: Sequence[Series], settings: Settings, summary: TextIO) -> list[ConfusionFigure]:
        pages = [self.page(series, erange, settings) for erange in self.style(settings.config)]
        for page in pages:
            write_confusion(summary, page)
        return pages

    def page(self, series: Sequence[Series], erange: tuple[float, float], settings: Settings) -> ConfusionFigure:
        name = f"confusion_{erange[0]:g}_{erange[1]:g}_GeV"
        matrices = [confusion_hists(f"{name}_{i}", s, erange) for i, s in enumerate(series)]
        # the HitPf definitions exclude the lower edge of the range
        strict = {s.defs.hitpf for s in series}
        if len(strict) == 1:
            # TLatex drops the space after a command such as #leq: a kern instead
            lower = "< E" if strict.pop() else "#leq #kern[0.3]{E}"
            title = page_title(f"{erange[0]:g} GeV {lower} < {erange[1]:g} GeV", settings)
        else:  # series with different range conventions
            title = page_title(f"{erange[0]:g}-{erange[1]:g} GeV", settings)
        return ConfusionFigure(name, title, matrices, [s.label for s in series], erange)


@dataclass
class HistStyle:
    """Binning and axis ranges of a distribution."""

    bins: tuple[int, float, float]
    x: tuple[float, float]
    y_max_at_least: float
    y_headroom: float  # y_max: this factor times the highest bin in the x range

    @classmethod
    def read(cls, t: Table) -> HistStyle:
        bins = t.get("bins", required=True)
        if not (isinstance(bins, list) and len(bins) == 3 and isinstance(bins[0], int)):
            raise ValueError(f"[{t.where}]: bins must be [n, low, high]")
        style = cls(
            bins=(bins[0], float(bins[1]), float(bins[2])),
            x=t.pair("x", required=True),
            y_max_at_least=t.number("y_max_at_least", 0.0),
            y_headroom=t.number("y_headroom", required=True),
        )
        t.check()
        return style

    def ranges(self, hists: Sequence[Histogram]) -> tuple[tuple[float, float], float]:
        """x range and maximum of the y axis."""
        peak = max((max_in_range(h.hist, self.x) for h in hists if h.hist.GetEntries() > 0), default=0.0)
        ymax = max(self.y_max_at_least, self.y_headroom * peak) if peak > 0 else (self.y_max_at_least or 1.0)
        return self.x, ymax


VISIBLE_NAMES: dict[VisibleKind, str] = {"E": "energy", "M": "mass"}


@dataclass
class VisibleRatioPlot:
    """Reconstructed over true visible energy and mass per event (Fig. 7), with median and sigma/mu."""

    name: str

    def style(self, config: Config) -> HistStyle:
        return HistStyle.read(config.plot(self.name))

    def make(self, series: Sequence[Series], settings: Settings, summary: TextIO) -> list[HistFigure]:
        style = self.style(settings.config)
        summary.write("\n# visible energy and mass: median and sigma/mu of reco/true\n")
        pages = []
        for kind, quantity in VISIBLE_NAMES.items():
            name = f"visible_{quantity}_ratio"
            entry = "{label}: #mu = {median:.3f}, #sigma/#mu = {rel:.1f}%"
            hists = [
                visible_histogram(f"{name}_{i}", s.label, visible_ratio(s, kind), style, entry)
                for i, s in enumerate(series)
            ]
            for s, h in zip(series, hists, strict=True):
                summary.write(f"{s.label!r} {kind}vis median {h.median:.4f} sigma/mu {h.rel:.4f}\n")
            xrange, ymax = style.ranges(hists)
            xtitle = f"{kind}_{{reco}}/{kind}_{{true}}"
            labels = [s.label for s in series]
            pages.append(
                layout_hists(name, settings.title, xtitle, "Event fraction", hists, labels, xrange, ymax, long_entries=True)
            )
        return pages


@dataclass
class AbsoluteStyle:
    hist: HistStyle
    reference_mass: float  # sigma/mu with mu = this mass [GeV], e.g. m_Z for Z -> qq at the Z pole
    reference_label: str  # its name in TLatex, e.g. m_{Z}


@dataclass
class VisibleAbsolutePlot:
    """Reconstructed visible energy and mass per event, with the median and
    sigma over a reference mass: meant for Z -> qq at the Z pole (range and reference from the configuration)."""

    name: str

    def style(self, config: Config) -> AbsoluteStyle:
        t = config.plot(self.name)
        mass, label = t.number("reference_mass", required=True), t.get("reference_label", required=True)
        if not isinstance(label, str):
            raise TypeError(f"[{t.where}]: reference_label must be a string, got {label!r}")
        return AbsoluteStyle(HistStyle.read(t), mass, label)

    def make(self, series: Sequence[Series], settings: Settings, summary: TextIO) -> list[HistFigure]:
        style = self.style(settings.config)
        reference = style.reference_label.replace("{", "").replace("}", "")  # e.g. m_Z
        summary.write(f"\n# visible energy and mass [GeV]: median and sigma/{reference} of reco\n")
        pages = []
        for kind, quantity in VISIBLE_NAMES.items():
            name = f"visible_{quantity}"
            entry = "{label}: median {median:.1f}, #sigma/" + style.reference_label.replace("{", "{{").replace("}", "}}") + " {rel:.2f}%"
            distributions = [visible_absolute(s, kind, style.reference_mass) for s in series]
            hists = [
                visible_histogram(f"{name}_{i}", s.label, d, style.hist, entry)
                for i, (s, d) in enumerate(zip(series, distributions, strict=True))
            ]
            for s, h in zip(series, hists, strict=True):
                summary.write(
                    f"{s.label!r} {kind}vis median {h.median:.2f} GeV sigma/{reference.replace('_', '')} {h.rel:.4f}\n"
                )
            xrange, ymax = style.hist.ranges(hists)
            xtitle = f"{kind}_{{vis, reco}} [GeV]"
            labels = [s.label for s in series]
            pages.append(
                layout_hists(name, settings.title, xtitle, "Event fraction", hists, labels, xrange, ymax, long_entries=True)
            )
        return pages


@dataclass
class IoUPlot:
    """IoU of the matched pairs (matching diagnostics)."""

    name: str

    def style(self, config: Config) -> HistStyle:
        return HistStyle.read(config.plot(self.name))

    def make(self, series: Sequence[Series], settings: Settings, summary: TextIO) -> list[HistFigure]:
        style = self.style(settings.config)
        hists = [iou_histogram(f"{self.name}_{i}", s, style.bins) for i, s in enumerate(series)]
        xrange, ymax = style.ranges(hists)
        labels = [s.label for s in series]
        return [layout_hists(self.name, settings.title, "IoU of matched pairs", "Fraction", hists, labels, xrange, ymax)]


# =============================================================================
# ROOT page layout: canvases, legends and texts measured in pixels
# =============================================================================

WIDTH, HEIGHT = 600, 552
T = TypeVar("T")


LABEL_SIZE, TITLE_SIZE = 26, 28
LEFT_MARGIN, Y_TITLE_OFFSET = 0.16, 1.7
# measured on rendered frames (600 px canvas, pixel fonts): the y labels end 1 px left of the axis; the
# inner edge of the y title lies 1.6 * TITLE_SIZE * offset - 14.8 px left of the axis and the title is
# about 27 px thick
Y_TITLE_PX_PER_OFFSET, Y_TITLE_INSET, Y_TITLE_THICKNESS = 1.6 * TITLE_SIZE, 14.8, 27.0


def style_axes(frame: ROOT.TH1, xtitle: str, ytitle: str, y_title_offset: float = Y_TITLE_OFFSET) -> None:
    for axis in (frame.GetXaxis(), frame.GetYaxis()):
        axis.SetLabelFont(43)
        axis.SetLabelSize(LABEL_SIZE)
        axis.SetTitleFont(43)
        axis.SetTitleSize(TITLE_SIZE)
    frame.GetXaxis().SetTitle(xtitle)
    frame.GetYaxis().SetTitle(ytitle)
    frame.GetXaxis().SetTitleOffset(1.1)
    frame.GetYaxis().SetTitleOffset(y_title_offset)


def y_labels(ymin: float, ymax: float, logy: bool) -> list[str]:
    """The labels ROOT puts on a y axis (510 divisions): decades on a log axis, otherwise the multiples
    of the bin width chosen by THLimitsFinder, e.g. 0, 0.005, ..., 0.045."""
    if logy:
        exponents = range(int(np.ceil(np.log10(ymin) - 1e-9)), int(np.floor(np.log10(ymax) + 1e-9)) + 1)
        return [{0: "1", 1: "10"}.get(e, f"10^{{{e}}}") for e in exponents]
    low, high, width, n = ctypes.c_double(), ctypes.c_double(), ctypes.c_double(), ctypes.c_int()
    ROOT.THLimitsFinder.Optimize(ymin, ymax, 10, low, high, n, width, "")
    step = width.value
    decimals = next(d for d in range(12) if abs(step * 10**d - round(step * 10**d)) < 1e-6 * step * 10**d)
    tolerance = 1e-9 * (ymax - ymin)
    labels = []
    for k in range(n.value + 1):
        v = low.value + k * step
        if ymin - tolerance <= v <= ymax + tolerance:
            text = f"{v:.{decimals}f}"
            text = text.rstrip("0").rstrip(".") if "." in text else text
            labels.append("0" if float(text) == 0 else text)
    return labels


def y_axis_layout(ymin: float, ymax: float, logy: bool) -> tuple[float, float]:
    """(left margin, y title offset): the title 5 px clear of the widest label (e.g. 0.045), the left
    margin wide enough for it."""
    widest = max((text_width(label, LABEL_SIZE) for label in y_labels(ymin, ymax, logy)), default=0)
    offset = max(Y_TITLE_OFFSET, (widest + 1 + 5 + Y_TITLE_INSET) / Y_TITLE_PX_PER_OFFSET)
    title_outer_px = Y_TITLE_PX_PER_OFFSET * offset - Y_TITLE_INSET + Y_TITLE_THICKNESS
    return max(LEFT_MARGIN, (title_outer_px + 3) / WIDTH), offset


def new_canvas(name: str, n_legend_rows: int) -> ROOT.TCanvas:
    canvas = ROOT.TCanvas(name, name, WIDTH, HEIGHT)
    canvas.SetCanvasSize(WIDTH, HEIGHT)
    canvas.SetLeftMargin(LEFT_MARGIN)
    canvas.SetRightMargin(0.04)
    canvas.SetTopMargin(0.08)
    # room for the x axis title and a compact legend below the frame
    canvas.SetBottomMargin(0.17 + 0.05 * n_legend_rows)
    canvas.SetGridy()
    return canvas


LEGEND_SIZE, LEGEND_MIN_SIZE = 22, 15
LEGEND_X1, LEGEND_X2 = 0.16, 0.96
LEGEND_X1_LONG = 0.04  # legends with one long entry per line (e.g. with mu and sigma/mu): from the canvas edge
LEGEND_MARGIN = 0.25  # TLegend default: fraction of a column for the marker (of the two-column layout)


def legend_layout(labels: Sequence[str], columns: int = 2, x1: float = LEGEND_X1) -> tuple[int, int]:
    """(columns, rows) of a legend below the frame from x1 (NDC): one column if a label does not fit next
    to its marker in a column of the two-column layout (e.g. long labels with several series)."""
    columns = min(columns, len(labels))
    if columns > 1:
        column_px = (LEGEND_X2 - x1) * WIDTH / columns
        if max(text_width(to_tlatex(label), LEGEND_SIZE) for label in labels) > (1.0 - LEGEND_MARGIN) * column_px:
            columns = 1
    return columns, (len(labels) + columns - 1) // columns


def legend_below(
    canvas: ROOT.TCanvas, labels: Sequence[str], columns: int = 2, x1: float = LEGEND_X1
) -> ROOT.TLegend:
    """A legend below the frame from x1 (NDC) to LEGEND_X2. It is painted where it was constructed:
    the first paint overwrites what SetX1NDC etc. set before."""
    columns, rows = legend_layout(labels, columns, x1)
    bottom = 0.01
    row = 0.05 * HEIGHT / canvas.GetWh()  # same row height in pixels on taller canvases
    legend = ROOT.TLegend(x1, bottom, LEGEND_X2, bottom + row * rows)
    legend.SetNColumns(columns)
    # the same marker space in pixels as in the two-column layout
    legend.SetMargin(LEGEND_MARGIN * columns / 2)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextFont(43)
    legend.SetTextSize(LEGEND_SIZE)
    return legend


def fit_legend_text(legend: ROOT.TLegend, canvas: ROOT.TCanvas, entries: Sequence[str]) -> None:
    """Shrink the legend text (not below LEGEND_MIN_SIZE) so that the widest entry fits its column."""
    # before the first paint X1/X2 hold the NDC coordinates given to the constructor, the NDC getters are 0
    x1, x2 = legend.GetX1NDC() or legend.GetX1(), legend.GetX2NDC() or legend.GetX2()
    column_px = (x2 - x1) * canvas.GetWw() / max(1, legend.GetNColumns())
    available = (1.0 - legend.GetMargin()) * column_px
    widest = max((text_width(to_tlatex(entry), LEGEND_SIZE) for entry in entries), default=0)
    if widest > available:
        size = max(LEGEND_MIN_SIZE, int(LEGEND_SIZE * available / widest))
        if size * widest / LEGEND_SIZE > available:
            print(f"warning: legend entry wider than the plot even at text size {size}")
        legend.SetTextSize(size)


# TLatex with the pixel fonts does not render UTF-8: translate the symbols likely in a --title
TLATEX_SYMBOLS = {
    "→": "#rightarrow", "←": "#leftarrow", "±": "#pm", "×": "#times", "≤": "#leq", "≥": "#geq",
    "°": "#circ", "α": "#alpha", "γ": "#gamma", "μ": "#mu", "ν": "#nu", "π": "#pi", "σ": "#sigma",
    "τ": "#tau", "√": "#sqrt",
}
HEADER_SIZE, HEADER_MIN_SIZE = 24, 17


def to_tlatex(text: str) -> str:
    text = "".join(TLATEX_SYMBOLS.get(ch, ch) for ch in text)
    if not text.isascii():
        print(f"warning: non-ASCII characters in {text!r} will not render in ROOT")
    return text


def latex_width(latex: ROOT.TLatex, canvas: ROOT.TCanvas) -> int:
    """Width in pixels of a TLatex in pixel font 43. Measured on a copy in font 42 (same face) with
    the equivalent relative size: in batch mode GetBoundingBox gets pixel-font sizes wrong (about
    a tenth of the real width). Relative sizes are fractions of the smaller canvas dimension."""
    probe = ROOT.TLatex(0.0, 0.0, latex.GetTitle())
    probe.SetNDC()
    probe.SetTextFont(42)
    probe.SetTextSize(latex.GetTextSize() / min(canvas.GetWw(), canvas.GetWh()))
    width, height = ctypes.c_uint(), ctypes.c_uint()
    probe.GetBoundingBox(width, height)
    return width.value


_PROBE_CANVAS: ROOT.TCanvas | None = None


def text_width(text: str, size: float) -> int:
    """Width in pixels of a text in pixel font 43 at the given size, on a canvas of the default size."""
    global _PROBE_CANVAS
    # GetBoundingBox measures on the current pad, which must be the probe canvas whose size the conversion
    # assumes. The current canvas is restored afterwards: take it before creating the probe canvas, which
    # becomes the current pad when it is created
    previous = ROOT.gPad.GetCanvas() if ROOT.gPad else None
    if _PROBE_CANVAS is None:
        _PROBE_CANVAS = ROOT.TCanvas("text_width_probe", "", WIDTH, HEIGHT)
        _PROBE_CANVAS.SetCanvasSize(WIDTH, HEIGHT)
    latex = ROOT.TLatex(0.0, 0.0, text)
    latex.SetTextFont(43)
    latex.SetTextSize(size)
    _PROBE_CANVAS.cd()
    try:
        return latex_width(latex, _PROBE_CANVAS)
    finally:
        if previous:
            previous.cd()


def header(canvas: ROOT.TCanvas, text: str) -> list[ROOT.TLatex]:
    """Text above the frame, from the left frame edge to the right canvas margin. Shrunk to fit;
    if it would get smaller than HEADER_MIN_SIZE, split into two lines at the first double space
    (between the plot's own label and --title) and the top margin grows to make room.
    Call it before drawing anything (it sets the top margin) and draw the returned TLatex objects
    last (a histogram drawn without "same" clears the pad)."""
    if not text:
        return []
    canvas.cd()
    left, right = canvas.GetLeftMargin(), canvas.GetRightMargin()
    available = (1.0 - left - right) * canvas.GetWw()
    lines = [to_tlatex(text)]
    size = HEADER_SIZE
    probe = ROOT.TLatex(left, 0.0, lines[0])
    probe.SetNDC()
    probe.SetTextFont(43)
    probe.SetTextSize(size)
    width = latex_width(probe, canvas)
    if width > available and HEADER_SIZE * available / width < HEADER_MIN_SIZE and "  " in text:
        lines = [to_tlatex(part.strip()) for part in text.split("  ", 1)]
    latexes = []
    for line in lines:
        latex = ROOT.TLatex(left, 0.0, line)
        latex.SetNDC()
        latex.SetTextFont(43)
        latex.SetTextSize(HEADER_SIZE)
        latexes.append(latex)
    widest = max(latex_width(latex, canvas) for latex in latexes)
    size = max(HEADER_MIN_SIZE, min(HEADER_SIZE, int(HEADER_SIZE * available / widest)))
    if size * widest / HEADER_SIZE > available:
        print(f"warning: header {text!r} is wider than the plot even at text size {size}")
    line_height = 1.25 * size / canvas.GetWh()
    top = max(canvas.GetTopMargin(), (len(lines) + 0.4) * line_height)
    canvas.SetTopMargin(top)
    for i, latex in enumerate(latexes):
        latex.SetTextSize(size)
        latex.SetY(1.0 - (i + 1.0) * line_height)
    return latexes


class Page:
    """A canvas and everything drawn on it. PyROOT deletes an object once Python holds no reference to it,
    which also removes it from the canvas: the page keeps the objects as long as the canvas lives.
    Everything is drawn on the page's canvas, whichever pad is current (e.g. text_width makes its probe
    canvas current)."""

    def __init__(self, canvas: ROOT.TCanvas) -> None:
        self.canvas = canvas
        self.objects: list[object] = []
        self.header_lines: list[ROOT.TLatex] = []
        self.legend: ROOT.TLegend | None = None
        self.y_title_offset = Y_TITLE_OFFSET

    def keep(self, obj: T) -> T:
        self.objects.append(obj)
        return obj

    def draw(self, obj: T, option: str = "") -> T:
        """Draw obj on the page's canvas and keep it."""
        self.canvas.cd()
        obj.Draw(option)
        return self.keep(obj)

    def fit_y_axis(self, ymin: float, ymax: float) -> None:
        """Room for the y labels and title (the left margin grows for long labels). It sets the left
        margin, so call it before the header and the frame."""
        left, self.y_title_offset = y_axis_layout(ymin, ymax, bool(self.canvas.GetLogy()))
        self.canvas.SetLeftMargin(left)

    def header(self, text: str) -> None:
        """Text above the frame. It sets the top margin, so call it before drawing; drawn by finish."""
        self.header_lines = header(self.canvas, text)

    def frame(self, x1: float, y1: float, x2: float, y2: float, xtitle: str, ytitle: str) -> ROOT.TH1F:
        self.canvas.cd()  # DrawFrame draws on the current pad
        frame = self.keep(self.canvas.DrawFrame(x1, y1, x2, y2))
        style_axes(frame, xtitle, ytitle, self.y_title_offset)
        return frame

    def text(
        self,
        x: float,
        y: float,
        text: str,
        size: float,
        align: int = 22,
        color: int = ROOT.kBlack,
        ndc: bool = True,
    ) -> ROOT.TLatex:
        """Text in pixel font 43 at the given size, by default centred on (x, y) in NDC."""
        latex = ROOT.TLatex(x, y, text)
        if ndc:
            latex.SetNDC()
        latex.SetTextAlign(align)
        latex.SetTextFont(43)
        latex.SetTextSize(size)
        latex.SetTextColor(color)
        return self.draw(latex)

    def line(
        self, x1: float, y1: float, x2: float, y2: float, width: int = 1, style: int = 1, color: int = ROOT.kBlack
    ) -> ROOT.TLine:
        line = ROOT.TLine(x1, y1, x2, y2)
        line.SetLineWidth(width)
        line.SetLineStyle(style)
        line.SetLineColor(color)
        return self.draw(line)

    def arrow(self, x: float, start: float, end: float, color: int) -> ROOT.TArrow:
        """A vertical arrow from start to end (user coordinates)."""
        arrow = ROOT.TArrow(x, start, x, end, 0.012, "|>")
        arrow.SetLineColor(color)
        arrow.SetFillColor(color)
        arrow.SetLineWidth(2)
        return self.draw(arrow)

    def add_legend(self, entries: Sequence[str], columns: int = 2, x1: float = LEGEND_X1) -> ROOT.TLegend:
        """The legend below the frame from x1 (NDC), filled by add_series and drawn by finish."""
        self.legend = legend_below(self.canvas, entries, columns, x1)
        return self.legend

    def add_series(self, obj: ROOT.TAttLine, label: str, index: int, n_series: int, option: str, legend_option: str) -> None:
        """Style a series, draw it (unless option is empty) and add it to the legend."""
        assert self.legend is not None, "add_legend before add_series"
        style_series(obj, index, n_series)
        if option:
            self.draw(obj, option)
        else:
            self.keep(obj)  # for its legend entry
        self.legend.AddEntry(obj, label, legend_option)

    def finish(self, draw_legend: bool = True) -> ROOT.TCanvas:
        """Draw the legend and the header last (a histogram drawn without "same" clears the pad)."""
        if self.legend is not None and draw_legend:
            self.draw(self.legend)
        for line in self.header_lines:
            self.draw(line)
        self.canvas._keep = self.objects
        return self.canvas


def log_axis_labels(
    page: Page,
    frame: ROOT.TH1,
    xmin: float,
    xmax: float,
    first_label: float | None = None,
    size: float = 26,
    min_gap_px: float = 10,
) -> None:
    """Labels of a log x axis at 1, 2, 3, 5 x 10^n and the axis start, as plain numbers.

    ROOT's SetMoreLogLabels labels every integer (crowded at 3 4 5 6 and 7 8 9 10) and writes
    10^{-1}, 2#times10^{-1} below 1. Here labels are picked by priority (decades, axis start, 2 and 5,
    3) and a label is left out if it would come closer than min_gap_px to one already placed.
    first_label (default xmin) is always labelled, also when the frame starts a bit lower.
    """
    canvas = page.canvas
    first_label = xmin if first_label is None else first_label
    frame.GetXaxis().SetLabelSize(0)
    left, right = canvas.GetLeftMargin(), canvas.GetRightMargin()
    width_px = canvas.GetWw() * (1 - left - right)

    def x_px(v: float) -> float:
        return (np.log(v) - np.log(xmin)) / (np.log(xmax) - np.log(xmin)) * width_px

    def text(v: float) -> str:
        return f"{float(f'{v:.2g}'):g}"  # e.g. the default start 10^-0.5 as 0.32

    def half_width(v: float) -> float:
        return 0.28 * size * len(text(v))  # Arial digits are about 0.55 of the font size wide

    candidates: list[tuple[int, float]] = []
    for exponent in range(int(np.floor(np.log10(xmin))), int(np.ceil(np.log10(xmax))) + 1):
        for mantissa, priority in ((1, 0), (2, 2), (5, 2), (3, 3)):
            v = round(mantissa * 10.0**exponent, 6)
            if first_label * 1.0001 < v <= xmax * 1.01:  # e.g. 20 at the end of an axis to 19.95
                candidates.append((priority, v))
    candidates.append((0, first_label))
    placed: list[float] = []
    for _, v in sorted(candidates):
        if all(abs(x_px(v) - x_px(w)) >= half_width(v) + half_width(w) + min_gap_px for w in placed):
            placed.append(v)
    y = canvas.GetBottomMargin() - 0.012
    for v in sorted(placed):
        page.text(left + x_px(v) / canvas.GetWw(), y, text(v), size, align=23)


def decade_grid(page: Page, xmin: float, xmax: float, ymin: float, ymax: float) -> None:
    """One grid line per decade of a log y axis: with less than about four decades ROOT puts a grid line
    at every minor tick."""
    page.canvas.SetGridy(0)
    style = ROOT.gStyle
    for exponent in range(int(np.ceil(np.log10(ymin) - 1e-9)), int(np.floor(np.log10(ymax) + 1e-9)) + 1):
        y = 10.0**exponent
        if ymin < y < ymax:
            page.line(xmin, y, xmax, y, style.GetGridWidth(), style.GetGridStyle(), style.GetGridColor())


def confusion_canvas(name: str, n_tiles: int, n_series: int, text_size: int, n_legend_rows: int) -> ROOT.TCanvas:
    """Like new_canvas, but tall enough for the numbers of all series stacked in each tile."""
    top_px = 0.08 * HEIGHT
    bottom_px = (0.14 + 0.05 * n_legend_rows) * HEIGHT
    frame_px = max(HEIGHT - top_px - bottom_px, n_tiles * (1.2 * text_size * n_series + 8))
    height = int(round(top_px + bottom_px + frame_px))
    canvas = ROOT.TCanvas(name, name, WIDTH, height)
    canvas.SetCanvasSize(WIDTH, height)
    canvas.SetLeftMargin(0.15)
    canvas.SetRightMargin(0.03)
    canvas.SetTopMargin(top_px / height)
    canvas.SetBottomMargin(bottom_px / height)
    return canvas


def style_tiles(hist: ROOT.TH2D) -> None:
    """Tiles from white to light blue (0-100 %), so that the numbers in them stay readable."""
    hist.SetMinimum(0.0)
    hist.SetMaximum(100.0)
    stops = np.array([0.0, 1.0])
    red, green, blue = np.array([1.0, 0.45]), np.array([1.0, 0.68]), np.array([1.0, 0.85])
    ROOT.TColor.CreateGradientColorTable(2, stops, red, green, blue, 100)
    for axis in (hist.GetXaxis(), hist.GetYaxis()):
        axis.SetLabelFont(43)
        axis.SetLabelSize(24)
        axis.SetTitleFont(43)
        axis.SetTitleSize(26)
        axis.SetTickLength(0)
    hist.GetXaxis().SetTitleOffset(1.2)
    hist.GetYaxis().SetTitleOffset(1.6)


def style_series(obj: ROOT.TAttLine, index: int, n_series: int) -> None:
    color, marker = series_style(index, n_series)
    obj.SetLineColor(color)
    if isinstance(obj, ROOT.TGraph):
        obj.SetMarkerColor(color)
        obj.SetMarkerStyle(marker)
        obj.SetMarkerSize(1.1)
    else:
        obj.SetLineWidth(2)


# =============================================================================
# Drawing the laid out pages (styles the prepared objects)
# =============================================================================


def draw_binned(fig: BinnedFigure) -> ROOT.TCanvas:
    page = Page(new_canvas(fig.name, legend_layout(fig.labels)[1]))
    page.canvas.SetLogx()
    if fig.logy:
        page.canvas.SetLogy()
    page.fit_y_axis(fig.ymin, fig.ymax)
    page.header(fig.title)
    frame = page.frame(fig.frame_xmin, fig.ymin, fig.frame_xmax, fig.ymax, fig.xtitle, fig.ytitle)
    if fig.logy:
        decade_grid(page, fig.frame_xmin, fig.frame_xmax, fig.ymin, fig.ymax)
    log_axis_labels(page, frame, fig.frame_xmin, fig.frame_xmax, first_label=fig.xmin)
    page.add_legend(fig.labels)
    if fig.empty_note is not None:
        page.text(0.56, 0.55, fig.empty_note, size=22)
    # points outside the y range (above a fixed y_max, below y_min, e.g. zero on a log axis): an arrow
    # at that edge instead of nothing
    if fig.logy:
        below_top, above_bottom = fig.ymin * 1.5, fig.ymax / 1.5
    else:
        below_top, above_bottom = fig.ymin + 0.08 * (fig.ymax - fig.ymin), fig.ymax - 0.08 * (fig.ymax - fig.ymin)
    n_series = len(fig.graphs)
    for i, (graph, label) in enumerate(zip(fig.graphs, fig.labels, strict=True)):
        page.add_series(graph, label, i, n_series, "P same" if graph.GetN() > 0 else "", "p")
        color = series_style(i, n_series)[0]
        for p in graph_points(graph):
            if p.y > fig.ymax:
                page.arrow(p.x, above_bottom, fig.ymax, color)
            elif p.y < fig.ymin:
                page.arrow(p.x, below_top, fig.ymin, color)
    return page.finish()


def draw_hists(fig: HistFigure) -> ROOT.TCanvas:
    columns, x1 = (1, LEGEND_X1_LONG) if fig.long_entries else (2, LEGEND_X1)
    page = Page(new_canvas(fig.name, legend_layout(fig.entries, columns, x1)[1]))
    page.fit_y_axis(0.0, fig.ymax)
    page.header(fig.title)
    if fig.long_entries:
        page.canvas.SetGridx()
    page.frame(fig.xrange[0], 0.0, fig.xrange[1], fig.ymax, fig.xtitle, fig.ytitle)
    legend = page.add_legend(fig.entries, columns, x1)
    if fig.long_entries:
        legend.SetMargin(0.08)
    for i, (hist, entry) in enumerate(zip(fig.hists, fig.entries, strict=True)):
        page.add_series(hist, entry, i, len(fig.hists), "hist same", "l")
    if fig.long_entries:
        fit_legend_text(legend, page.canvas, fig.entries)
    return page.finish()


def draw_confusion(fig: ConfusionFigure) -> ROOT.TCanvas:
    """One tile per (true, predicted), one number per series stacked in the tile."""
    n_tiles = len(CONFUSION_ORDER) + 1  # the classes and missed / fake
    matrices = [m.matrix() for m in fig.matrices]
    n_series = len(matrices)
    text_size = 20 if n_series < 3 else (16 if n_series <= 4 else 14)
    page = Page(confusion_canvas(fig.name, n_tiles, n_series, text_size, legend_layout(fig.labels)[1]))
    page.header(fig.title)
    # tiles coloured by the first series only; a copy without the series label as title, which a viewer
    # of the saved canvas (e.g. JSROOT) would show above the frame
    tiles = fig.matrices[0].percent.Clone(fig.name + "_tiles")
    tiles.SetTitle("")
    style_tiles(tiles)
    page.draw(tiles, "col")
    canvas = page.canvas
    tile_px = (1.0 - canvas.GetTopMargin() - canvas.GetBottomMargin()) * canvas.GetWh() / n_tiles
    step = min(0.22, 1.15 * text_size / tile_px)
    for row in range(n_tiles):
        for col in range(n_tiles):
            for i, matrix in enumerate(matrices):
                value = matrix[row, col]
                text = f"{value:.0f}" if np.isfinite(value) else "-"
                y = n_tiles - row - 0.5 + step * ((n_series - 1) / 2.0 - i)
                color = series_style(i, n_series)[0] if n_series > 1 else ROOT.kBlack
                page.text(col + 0.5, y, text, text_size, color=color, ndc=False)
    page.line(0.0, 1.0, n_tiles, 1.0, width=2)  # above the fake row
    legend = page.add_legend(fig.labels)
    for i, label in enumerate(fig.labels):
        color, style = series_style(i, n_series)
        marker = page.keep(ROOT.TMarker())
        marker.SetMarkerStyle(style)
        marker.SetMarkerColor(color)
        legend.AddEntry(marker, label, "p")
    return page.finish(draw_legend=n_series > 1)


def draw(fig: Figure) -> ROOT.TCanvas:
    if isinstance(fig, BinnedFigure):
        return draw_binned(fig)
    if isinstance(fig, HistFigure):
        return draw_hists(fig)
    return draw_confusion(fig)


# =============================================================================
# Output
# =============================================================================


def print_pdf(path: str, canvases: Sequence[ROOT.TCanvas]) -> None:
    canvases[0].Print(path + "[")
    for canvas in canvases:
        canvas.Print(path, f"Title:{canvas.GetName()}")
    canvases[-1].Print(path + "]")


def write_root(out: ROOT.TFile, pdf_name: str, figures: Sequence[Figure], canvases: Sequence[ROOT.TCanvas]) -> None:
    """One directory per PDF and per page, with the series' objects and the canvas."""
    directory = out.mkdir(pdf_name)
    for fig, canvas in zip(figures, canvases, strict=True):
        page = directory.mkdir(fig.name)
        page.cd()
        for key, obj in fig.objects():
            obj.Write(key)
        canvas.Write("canvas")
    ROOT.gROOT.cd()


def write_summary_header(out: TextIO, series: Sequence[Series], settings: Settings) -> None:
    out.write(f"# ParticleFlowValidation summary, configuration: {', '.join(settings.config.sources)}\n")
    for s in series:
        out.write(
            f"# {s.label!r}: {s.path} matching {s.matcher}, definitions: {s.defs.name}, targets: {s.target_kind}\n"
        )


def write_rows(out: TextIO, title: str, labels: Sequence[str], graphs: Sequence[ROOT.TGraphAsymmErrors]) -> None:
    out.write(f"\n# {title}\n# series E[GeV] Elow Ehigh value err_low err_high\n")
    for label, graph in zip(labels, graphs, strict=True):
        for p in graph_points(graph):
            out.write(
                f"{label!r} {p.x:.4g} {p.low_edge:.4g} {p.high_edge:.4g} {p.y:.5g} {p.ey_low:.3g} {p.ey_high:.3g}\n"
            )


def write_confusion(out: TextIO, fig: ConfusionFigure) -> None:
    erange = fig.erange
    out.write(f"\n# confusion matrix {erange[0]:g}-{erange[1]:g} GeV [%], rows true "
              f"{[CLASS_SHORT[c] for c in CONFUSION_ORDER] + ['fake']}, columns predicted + missed\n")
    for label, m in zip(fig.labels, fig.matrices, strict=True):
        out.write(f"{label!r} entries per row {m.counts()}\n")
        for row in m.matrix():
            out.write("  " + " ".join(f"{v:6.1f}" for v in row) + "\n")


# =============================================================================
# The plots, one PDF each, in the order of the summary; styled by the configuration ([plots.<name>])
# =============================================================================

TOO_FEW = "no bin with #geq {min_entries} matched particles"

PLOTS: list[Plot] = [
    PerClassPlot("efficiency", "Efficiency", efficiency),
    PerClassPlot("fake_rate", "Fake rate", fake_rate, of_targets=False, xtitle="E_{reco} [GeV]"),
    PerClassPlot("clustering_efficiency", "Clustering efficiency", clustering_efficiency),
    PerClassPlot("energy_resolution", "#sigma_{E}/E", energy_resolution, empty_note=TOO_FEW),
    PerClassPlot("momentum_resolution", "#sigma_{p}/p", momentum_resolution, empty_note=TOO_FEW),
    PerClassPlot("angular_resolution", "#sigma_{#alpha} [mrad]", angular_resolution, empty_note=TOO_FEW),
    PerClassPlot("fake_energy", "Fake energy fraction", fake_energy, of_targets=False, xtitle="E_{reco} [GeV]"),
    ConfusionPlot("confusion_matrices"),
    VisibleRatioPlot("visible_energy_mass"),
    VisibleAbsolutePlot("visible_energy_mass_abs"),
    IoUPlot("matching_iou"),
]


# =============================================================================
# Main
# =============================================================================


def at_least_two(text: str) -> int:
    value = int(text)
    if value < 2:
        raise argparse.ArgumentTypeError("needs at least 2 (the uncertainty is the spread of the replicas)")
    return value


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "inputs",
        nargs="+",
        help="ParticleFlowValidation output files, optionally as file.root:label, file.root:label:DEFINITIONS "
        f"({', '.join(DEFINITIONS)}) or file.root:label:DEFINITIONS:TARGETS ({', '.join(TARGETS)})",
    )
    parser.add_argument("--matchers", default="A", help="comma-separated matchings to plot (default: %(default)s)")
    parser.add_argument(
        "--definitions",
        default="default",
        choices=DEFINITIONS,
        help="definitions for the inputs without their own: ours, those of the HitPf analysis code with the PDG "
        "lists made charge symmetric, or those of the HitPf code including what looks unintended there "
        "(default: %(default)s)",
    )
    parser.add_argument(
        "--config",
        action="append",
        default=[],
        help="plot configuration (binning, axis ranges) on top of default.toml: a TOML file or the name of one "
        "in the configuration directory, e.g. hitpf_figures; can be repeated, later ones override",
    )
    parser.add_argument(
        "--targets",
        default="all",
        choices=TARGETS,
        help="targets for the inputs without their own: all, or only the calorimeter targets, i.e. without the "
        "track-only targets of an output made with IncludeTrackOnlyTargets (default: %(default)s)",
    )
    parser.add_argument("--output-dir", default=".")
    parser.add_argument("--title", default="", help="text above each plot, e.g. the sample")
    parser.add_argument("--min-entries", type=int, default=20, help="minimum entries per bin for resolutions")
    parser.add_argument(
        "--resolution-any-class",
        action="store_true",
        help="use all matched particles for the resolutions, not only those reconstructed with the correct class",
    )
    parser.add_argument(
        "--n-bootstrap", type=at_least_two, default=200, help="bootstrap replicas for the uncertainties (default: %(default)s)"
    )
    parser.add_argument("--seed", type=int, default=12345)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = Config(args.config)
    # check the whole configuration before reading the inputs
    config.check_plot_names([plot.name for plot in PLOTS])
    for plot in PLOTS:
        plot.style(config)
    settings = Settings(
        config=config,
        binning=config.binning,
        energy_range=config.energy_range,
        title=args.title,
        min_entries=args.min_entries,
        n_bootstrap=args.n_bootstrap,
        resolution_any_class=args.resolution_any_class,
        seed=args.seed,
        rng=np.random.default_rng(args.seed),
    )
    matchers = [m.strip() for m in args.matchers.split(",") if m.strip()]
    series = make_series(args.inputs, matchers, Definitions(args.definitions), args.targets)
    os.makedirs(args.output_dir, exist_ok=True)

    # prepare and lay out all plots
    pdfs: list[tuple[str, Sequence[Figure]]] = []
    with open(os.path.join(args.output_dir, "summary.txt"), "w") as summary:
        write_summary_header(summary, series, settings)
        for plot in PLOTS:
            pdfs.append((plot.name, plot.make(series, settings, summary)))

    # draw
    root_file = ROOT.TFile(os.path.join(args.output_dir, "plots.root"), "RECREATE")
    ROOT.gROOT.cd()
    for pdf_name, pages in pdfs:
        if not pages:
            print(f"note: {pdf_name}: no pages (e.g. no classes configured), no PDF")
            continue
        canvases = [draw(page) for page in pages]
        print_pdf(os.path.join(args.output_dir, pdf_name + ".pdf"), canvases)
        write_root(root_file, pdf_name, pages, canvases)
    root_file.Close()
    print(f"plots, summary.txt and plots.root written to {args.output_dir}")


if __name__ == "__main__":
    main()
