#!/usr/bin/env python3
"""PARMA continuous cosmic-ray source (``parma_continuous_column``).

PHYSICS MODULE: single owner of the cosmic-ray seed source, applied to each
species s in {electron, positron, photon}.  PARMA gives the steady
omnidirectional flux phi_s(E, z) (cm^-2 s^-1 MeV^-1, ``getSpec`` IDs 31, 32
and 33) and its zenith law.  The engine carries the
electromagnetic cascade itself, so the required EXTERNAL rate follows from
the stationary number balance above energy E of the
angle-integrated transport equation,

    Q_s(>E, z) = -d/dz int_E^inf phi_s <mu> dE'                  (streaming)
                 + chi(z) [L_s(>E, z) - B_s(>E, z)]              [cm^-3 s^-1]
    L_s(>E) = phi_s(E) S_s(E) + int_E^inf phi_s Sigma_s dE'
    B_s(>E) = sum_p int phi_p(E') K_{p->s}(>=E; E') dE'
    q_s(E, z) = -dQ_s/dE.

S_s is the realised continuous drag of the species (zero for photons),
Sigma_s the total rate of its discrete events and K_{p->s} their yield: the
particles of species s that leave the events of a primary p at or above E, a
surviving primary included (``RreaEventYieldsAbove``, the engine's own
final-state functions, through the table probe at the transport tables'
reference density; chi = rho/rho_ref from the run's density profile).  Sigma
and K are averaged over each energy interval of the grid, which resolves the
many events that move a primary by less than one interval.  A positron that
slows through the floor of the grid annihilates at rest into two 511 keV
photons, and the 511 keV line is their uncollided flux,

    Phi_511(z) = 2 S_+(E_min) phi_+(E_min, z) / Sigma_photon(m c^2),

with S in MeV/m and Phi_511 in cm^-2 s^-1, stored as a point mass at m c^2.
Two coincident energy edges give its inclusive and exclusive cumulative
limits. PARMA's own line (``get511flux``) is not used. This local uncollided
closure is not an upper bound on atmospheric emission or nonlocal transport.
<mu> is the mean zenith cosine (mu = 1 is DOWNWARD), so the
streaming term is the divergence of the net vertical current.  Q is made
non-increasing in E: where the engine's cascade makes more than PARMA's flux
loses, the excess stays in the run, and the audit reports it.

Through the bottom and top faces enters the inward partial current
phi_s int |mu| f dmu over the inward half of the normalized zenith law f.
The side of a source cylinder is not fed.  Charged species fill the cylinder
where an electron can run away; photons, whose mean free path is 0.2 to 3 km,
fill the whole domain radius.  Below the floor of the grid nothing is
injected.

Sampling factorizes per Sato (2016): altitude and energy from q (the faces
are the two end atoms of the altitude distribution), direction zenith from
the normalized angular law ``getSpecAng`` (class 5, the shared
electron/positron parametrization, a stated model limitation; class 6 for
photons, including the local line; weighted by |mu| on a face), uniform azimuth.
The angle-integrated balance does not enforce angular stationarity: isotropic
rest-annihilation pairs do not sustain the line's prescribed downward bias.
PARMA uses
``mu = cos(theta) = 1`` for vertically DOWNWARD motion while simulation +z is
up, so the emitted direction has ``d_z = -mu``.  Electron and positron macros
share one weight to O(1/N), their resolution split in proportion to their
physical rates; photons carry their own weight.

The schedule also carries the TARGET BACKGROUND at t = 0, with the field
on throughout. Interpreting PARMA's omnidirectional fluence as scalar flux
gives the target differential density

    n_s(E, z) = phi_s(E, z) / (beta(E) c)      [cm^-3 MeV^-1]
    N_bath,s  = A_cm2 * int dz_cm int dE  phi_s / (beta c),

sampled per species with the 1/beta weight (slightly softer than the flux
spectrum -- slow particles accumulate; beta = 1 for photons) and the same
angular law, at the same per-species macro weight as the stream.

Citations: Sato (2015) PLoS ONE 10:e0144679; Sato (2016) PLoS ONE
11:e0160390; https://phits.jaea.go.jp/expacs/ (research use with citation;
commercial use requires JAEA agreement).  Fixed model assumptions: solar reference
2019-05-27 (most recent bundled daily W index), geometry parameter g = 0.15;
only latitude/longitude are configurable.  PARMA is evaluated at the
atmospheric depth of the run's own density profile
(``atmospheric_depth_g_cm2``), not at a standard atmosphere.

Determinism: a fresh run queries the Fortran adapter and the probe once and
stores the resulting flux/angle/loss/births table (text, %.17e) inside the run
directory; schedule generation reads only that table, so restart regeneration
needs neither PARMA, gfortran nor the probe. Across machines the platform libm
(exp/log/pow) can shift values by last-ulp amounts, so the driver compares
numeric cells with a tight relative tolerance.
Sampling is a Latin hypercube: stratified quantiles per channel,
decorrelated by independent SplitMix64 Fisher-Yates permutations keyed by
the source realization ID.

The engine replicates the full schedule on every MPI rank
(uniqueparticles=0 partitioning), so schedule memory and parsing cost scale
with the total macro count on every rank. Production resolution is a JSON
tuning parameter and requires an explicit convergence/performance study.

Standalone audit:  python scripts/rrea_parma_source.py --help
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import shutil
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from pathlib import Path

from rrea_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M,
    atmospheric_depth_g_cm2,
    load_air_density_profile,
    DEFAULT_DENSITY_PROFILE,
    DOMAIN_HEIGHT_M,
    DOMAIN_RADIUS_M,
    ELECTRON_REST_ENERGY_EV,
    SEED_SCHEDULE_FIELDS,
    SPLITMIX64_STREAM_BASE,
    splitmix64_permutation,
)
from rrea_run_support import C, PARMA_CONTINUOUS_SOURCE_DEFAULTS


def relativistic_beta(kinetic_energy_eV: float) -> float:
    """Exact v/c for an electron or positron of the given kinetic energy."""
    gamma = 1.0 + kinetic_energy_eV / ELECTRON_REST_ENERGY_EV
    return math.sqrt(max(1.0 - 1.0 / (gamma * gamma), 0.0))

ROOT = Path(__file__).resolve().parents[1]
# Vendored PARMA model code + data (standalone, tracked): subroutines.f90,
# input/, LICENSE and README from github.com/davsar89/COSMIC_RAY_FLUXES.
# No external clone is needed at run time.
UPSTREAM_DIR = ROOT / "rrea_parma_upstream"
ADAPTER_SOURCE = ROOT / "scripts/parma_electron_query.f90"

TABLE_FORMAT = "PARMA_SOURCE_TABLE_V8"  # V7 lacks the depth; still loads
# The query parameters a stored table echoes and a restart must repeat.
_QUERY_ECHO = ("latitude_deg", "longitude_deg", "minimum_energy_eV", "maximum_energy_eV")
# Seed-schedule species ids (the engine injects 1 -> rrea_electrons,
# 2 -> rrea_positrons, 3 -> rrea_photons), with PARMA's spectral particle id
# and angular class of each.
SPECIES = ("electron", "positron", "photon")
SPECIES_SEED_ID = {"electron": 1, "positron": 2, "photon": 3}
SPECTRAL_PARTICLE_ID = {"electron": 31, "positron": 32, "photon": 33}
ANGULAR_CLASS = {"electron": 5, "positron": 5, "photon": 6}
# Extra per-species salt decorrelating the Latin hypercubes.
_SPECIES_SALTS = {
    "electron": 0, "positron": 0x9BD3F27A51C86E15, "photon": 0x3C6EF372FE94F82B}
# Extra salt for the t=0 bath block's own hypercube.
_BATH_SALT = 0x7C55E1A94D3B26F7
SPEED_OF_LIGHT_CM_PER_S = 100.0 * C

# Baseline grids; the committed refinement test doubles them.
ALTITUDE_NODE_COUNT = 29
SPECTRAL_ENERGY_NODE_COUNT = 256
ANGULAR_ENERGY_NODE_COUNT = 33
MU_NODE_COUNT = 129

# Distinct per-channel salts decorrelate the Latin-hypercube permutations;
# time is strictly stratified and unpermuted.
_CHANNEL_SALTS = {
    "altitude": 0xA511E9B3D3C0FF11,
    "energy": 0x8F0C2B7A6E5D4C3B,
    "mu": 0xC3A5F1D2B4E60789,
    "radius": 0x5D2E8C4A9F1B3E67,
    "position_azimuth": 0xE7B9D1F3A5C70B2D,
    "direction_azimuth": 0x1F3E5D7C9BA0D2E5,
}


@dataclass(frozen=True)
class ParmaSourceTable:
    latitude_deg: float
    longitude_deg: float
    minimum_energy_eV: float
    maximum_energy_eV: float
    solar_w_index: float
    rigidity_gv: float
    altitude_km: list[float]
    energy_eV: list[float]
    spec_cm2_s_mev: dict[str, list[list[float]]]  # [species][altitude][energy]
    line_flux_cm2_s: list[float]  # integrated 511 keV photon flux [altitude]
    angular_energy_eV: list[float]
    mu: list[float]
    angular: dict[int, list[list[list[float]]]]  # [class][alt][ang energy][mu]
    density_ratio: list[float]  # rho/rho_ref of the transport tables [altitude]
    loss_cm3_s: dict[str, list[list[float]]]  # L_s(>E) at rho_ref [species][alt][energy]
    births_cm3_s: dict[str, list[list[float]]]  # B_s(>E) at rho_ref, same shape
    atmospheric_depth_g_cm2: list[float] | None = None  # PARMA's query depth [altitude]


def _log_grid(minimum: float, maximum: float, count: int) -> list[float]:
    ratio = maximum / minimum
    return [minimum * ratio ** (i / (count - 1)) for i in range(count)]


def _build_grids(
    minimum_energy_eV: float, maximum_energy_eV: float, refine: int = 1,
    domain_height_m: float = DOMAIN_HEIGHT_M,
) -> tuple[list[float], list[float], list[float], list[float]]:
    nz = (ALTITUDE_NODE_COUNT - 1) * refine + 1
    ne = SPECTRAL_ENERGY_NODE_COUNT * refine
    nea = (ANGULAR_ENERGY_NODE_COUNT - 1) * refine + 1
    nmu = (MU_NODE_COUNT - 1) * refine + 1
    alt_min_km = ALTITUDE_AT_Z0_M / 1000.0
    alt_max_km = (ALTITUDE_AT_Z0_M + domain_height_m) / 1000.0
    altitude_km = [
        alt_min_km + (alt_max_km - alt_min_km) * i / (nz - 1) for i in range(nz)
    ]
    energy_eV = _log_grid(minimum_energy_eV, maximum_energy_eV, ne)
    if minimum_energy_eV <= ELECTRON_REST_ENERGY_EV <= maximum_energy_eV:
        energy_eV = sorted([e for e in energy_eV if e != ELECTRON_REST_ENERGY_EV]
                           + [ELECTRON_REST_ENERGY_EV] * 2)
    angular_energy_eV = _log_grid(minimum_energy_eV, maximum_energy_eV, nea)
    mu = [-1.0 + 2.0 * i / (nmu - 1) for i in range(nmu)]
    return altitude_km, energy_eV, angular_energy_eV, mu


def _ensure_adapter_binary() -> Path:
    if not (UPSTREAM_DIR / "subroutines.f90").is_file():
        raise SystemExit(
            f"vendored PARMA model missing at {UPSTREAM_DIR}; it is tracked "
            "in this repository; restore it from Git"
        )
    binary = UPSTREAM_DIR / "parma_electron_query"
    sources = (UPSTREAM_DIR / "subroutines.f90", ADAPTER_SOURCE)
    if binary.is_file() and all(
        binary.stat().st_mtime >= source.stat().st_mtime for source in sources
    ):
        return binary
    if shutil.which("gfortran") is None:
        raise SystemExit(
            "gfortran is required to build the PARMA adapter (run under "
            "WSL/Linux); restarts of an existing run do not need it"
        )
    # Same flags as the upstream Makefile; subroutines first so its modules
    # exist when the adapter compiles.
    command = [
        "gfortran", "-O2", "-std=legacy", "-ffree-line-length-none",
        "-fno-backtrace", "-o", str(binary),
        str(sources[0]), str(sources[1]),
    ]
    result = subprocess.run(
        command, cwd=UPSTREAM_DIR, capture_output=True, text=True
    )
    if result.returncode != 0:
        raise SystemExit(
            f"PARMA adapter build failed:\n{' '.join(command)}\n{result.stderr}"
        )
    return binary


def annihilation_line_flux(
    energy_eV: list[float], spec: dict[str, list[float]],
    rates: dict[str, list[float]],
) -> float:
    """Local uncollided closure Phi_511 = 2 S_+ phi_+ / Sigma_gamma
    [cm^-2 s^-1]. The zero-width interval probes Sigma at exactly m c^2;
    1e-6 converts the drag's eV to the spectrum's MeV. See module assumptions."""
    if not energy_eV[0] <= ELECTRON_REST_ENERGY_EV <= energy_eV[-1]:
        return 0.0
    node = bisect_left(energy_eV, ELECTRON_REST_ENERGY_EV)
    return (2.0e-6 * rates["continuous_drag_eV_per_m_positron"][0]
            * spec["positron"][0] / rates["discrete_per_m_photon"][node])


def engine_balance(
    energy_eV: list[float], spec: dict[str, list[float]],
    rates: dict[str, list[float]],
    line_flux_cm2_s: float = 0.0,
) -> tuple[dict[str, list[float]], dict[str, list[float]]]:
    """L_s(>E) and B_s(>E) on the energy nodes at the reference density
    [cm^-3 s^-1], from the probe's rates: the continuous drag in eV/m on the
    nodes and, per energy interval, the discrete rate in 1/m and the yields
    K_{p->s}(>=T; E') in 1/m, row-major [threshold node T][interval of E'].

    Each interval contributes its flux times its mean yield. At a threshold
    crossing near an interval edge, the weighting error is first order in
    the interval width. Its size relative to the net external source depends
    on cancellation between losses and births. Compare signed rates under
    refinement and check thresholds near the 511 keV line separately
    (see the field-off PARMA investigation in JOURNAL.md)."""
    count = len(energy_eV)
    intervals = count - 1
    # Flux in each interval (trapezoid), times the 1/m -> 1/cm factor.
    flux = {
        name: [0.5e-8 * (row[i] + row[i + 1]) * (energy_eV[i + 1] - energy_eV[i])
               for i in range(intervals)]
        for name, row in spec.items()}
    line_node = bisect_left(energy_eV, ELECTRON_REST_ENERGY_EV)
    if line_flux_cm2_s:
        flux["photon"][line_node] = 0.01 * line_flux_cm2_s
    loss, births = {}, {}
    for name in SPECIES:
        above = [0.0]  # events in the intervals at and above each node
        for f, rate in zip(reversed(flux[name]), reversed(rates[f"discrete_per_m_{name}"])):
            above.append(above[-1] + f * rate)
        drag = rates.get(f"continuous_drag_eV_per_m_{name}", [0.0] * count)
        loss[name] = [1.0e-8 * s * f + events
                      for s, f, events in zip(drag, spec[name], reversed(above))]
        births[name] = [
            sum(f * k for primary in SPECIES for f, k in zip(
                flux[primary],
                rates[f"yield_above_per_m_{primary}_{name}"][j:j + intervals]))
            for j in range(0, count * intervals, intervals)]
    # Positrons slowing through the floor annihilate at rest.
    stopped = 2.0e-8 * rates["continuous_drag_eV_per_m_positron"][0] * spec["positron"][0]
    births["photon"] = [b + stopped * (e <= ELECTRON_REST_ENERGY_EV and i <= line_node)
                        for i, (b, e) in enumerate(zip(births["photon"], energy_eV))]
    return loss, births


def _density_ratios(
    altitude_km: list[float], density_profile: Path, transport_config: Path
) -> list[float]:
    profile = load_air_density_profile(density_profile)
    ref = json.loads(Path(transport_config).read_text(encoding="utf-8"))["reference_density_kg_m3"]
    return [profile.interpolate(1000.0 * a) / ref for a in altitude_km]


def query_parma_table(
    *,
    latitude_deg: float,
    longitude_deg: float,
    minimum_energy_eV: float,
    maximum_energy_eV: float,
    probe: Path,
    transport_config: Path,
    density_profile: Path,
    domain_height_m: float = DOMAIN_HEIGHT_M,
    refine: int = 1,
    probe_sampling: tuple[int, int] | None = None,
) -> ParmaSourceTable:
    """Evaluate PARMA on the module grids via the batch adapter (fresh runs),
    and the engine's losses and births there via the transport tables' own
    probe, both in the atmosphere of density_profile. probe_sampling optionally
    sets (samples per channel, seed) for independent convergence checks."""
    altitude_km, energy_eV, angular_energy_eV, mu = _build_grids(
        minimum_energy_eV, maximum_energy_eV, refine, domain_height_m
    )
    nz, ne, nea, nmu = len(altitude_km), len(energy_eV), len(angular_energy_eV), len(mu)
    depth = atmospheric_depth_g_cm2([1000.0 * a for a in altitude_km], density_profile)
    lines = [
        f"{latitude_deg!r} {longitude_deg!r}",
        str(nz),
        " ".join(repr(v) for v in depth),
        str(ne),
        " ".join(repr(v / 1.0e6) for v in energy_eV),
        str(nea),
        " ".join(repr(v / 1.0e6) for v in angular_energy_eV),
        str(nmu),
        " ".join(repr(v) for v in mu),
    ]
    probed = subprocess.run(
        [str(probe), str(transport_config), *(str(v) for v in (probe_sampling or ()))],
        input="\n".join(repr(e) for e in energy_eV) + "\n",
        capture_output=True, text=True, check=True).stdout.splitlines()
    sizes = {f"discrete_per_m_{p}": ne - 1 for p in SPECIES}
    sizes.update({f"continuous_drag_eV_per_m_{p}": ne for p in SPECIES[:2]})
    sizes.update({f"yield_above_per_m_{p}_{s}": ne * (ne - 1)
                  for p in SPECIES for s in SPECIES})
    rates: dict[str, list[float]] = {label: [] for label in sizes}
    for line in probed:
        label, _, value = line.partition("=")
        if label in rates:
            rates[label].append(float(value))
    if {label: len(values) for label, values in rates.items()} != sizes:
        raise SystemExit(f"{probe}: rates do not cover the {ne} energy nodes")
    binary = _ensure_adapter_binary()
    result = subprocess.run(
        [str(binary)],
        cwd=UPSTREAM_DIR,  # the model opens its data as 'input/...'
        input="\n".join(lines) + "\n",
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise SystemExit(f"PARMA adapter failed: {result.stderr.strip()}")
    take, expect = _token_reader(result.stdout.split(), "PARMA adapter output")

    def block(label: str, *shape: int) -> list[float]:
        expect(label)
        if [int(v) for v in take(len(shape))] != list(shape):
            raise SystemExit("PARMA adapter grid sizes disagree with the request")
        return [float(v) for v in take(math.prod(shape))]

    expect("PARMA_QUERY_V4")
    expect("SOLAR_W")
    solar_w_index = float(take(1)[0])
    expect("RIGIDITY_GV")
    rigidity_gv = float(take(1)[0])
    spec = {}
    for name in SPECIES:
        flat = block(f"SPEC{SPECTRAL_PARTICLE_ID[name]}", nz, ne)
        spec[name] = [flat[iz * ne:(iz + 1) * ne] for iz in range(nz)]
    angular = {}
    for cls in sorted(set(ANGULAR_CLASS.values())):
        flat = block(f"ANG{cls}", nz, nea, nmu)
        angular[cls] = [
            [flat[(iz * nea + ie) * nmu:(iz * nea + ie + 1) * nmu] for ie in range(nea)]
            for iz in range(nz)]
    balance, line_flux = [], []
    for iz in range(nz):
        rows = {name: spec[name][iz] for name in SPECIES}
        line_flux.append(annihilation_line_flux(energy_eV, rows, rates))
        balance.append(engine_balance(energy_eV, rows, rates, line_flux[-1]))
    return ParmaSourceTable(
        latitude_deg=latitude_deg,
        longitude_deg=longitude_deg,
        minimum_energy_eV=minimum_energy_eV,
        maximum_energy_eV=maximum_energy_eV,
        solar_w_index=solar_w_index,
        rigidity_gv=rigidity_gv,
        altitude_km=altitude_km,
        energy_eV=energy_eV,
        spec_cm2_s_mev=spec,
        line_flux_cm2_s=line_flux,
        angular_energy_eV=angular_energy_eV,
        mu=mu,
        angular=angular,
        density_ratio=_density_ratios(altitude_km, density_profile, transport_config),
        loss_cm3_s={name: [loss[name] for loss, _ in balance] for name in SPECIES},
        births_cm3_s={name: [births[name] for _, births in balance] for name in SPECIES},
        atmospheric_depth_g_cm2=depth,
    )


def write_parma_source_table(table: ParmaSourceTable, path: Path) -> None:
    def block(name: str, values) -> list[str]:
        """One named block; nested lists are flattened row-major."""
        while values and isinstance(values[0], list):
            values = [v for row in values for v in row]
        return [f"{name} {len(values)}"] + [f"{v:.17e}" for v in values]

    lines = [
        TABLE_FORMAT,
        *(f"{name} {getattr(table, name):.17e}" for name in _QUERY_ECHO),
        f"solar_w_index {table.solar_w_index:.17e}",
        f"rigidity_gv {table.rigidity_gv:.17e}",
        *block("altitude_km", table.altitude_km),
        *block("energy_eV", table.energy_eV),
        *block("angular_energy_eV", table.angular_energy_eV),
        *block("mu", table.mu),
        *block("density_ratio", table.density_ratio),
        *block("atmospheric_depth_g_cm2", table.atmospheric_depth_g_cm2 or []),
        *block("line_flux_cm2_s", table.line_flux_cm2_s),
        *(line for name in SPECIES
          for line in block(f"spec_{name}_cm2_s_mev", table.spec_cm2_s_mev[name])),
        *(line for cls in sorted(table.angular)
          for line in block(f"angular_{cls}", table.angular[cls])),
        *(line for name in SPECIES
          for line in block(f"loss_{name}_cm3_s", table.loss_cm3_s[name])),
        *(line for name in SPECIES
          for line in block(f"births_{name}_cm3_s", table.births_cm3_s[name])),
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def _token_reader(tokens: list[str], source: str):
    """take(count) and expect(label) over one whitespace-token stream."""
    cursor = 0

    def take(count: int) -> list[str]:
        nonlocal cursor
        chunk = tokens[cursor:cursor + count]
        if len(chunk) != count:
            raise SystemExit(f"{source}: truncated")
        cursor += count
        return chunk

    def expect(label: str) -> None:
        got = take(1)[0]
        if got != label:
            raise SystemExit(f"{source}: expected {label}, got {got}")

    return take, expect


def load_parma_source_table(path: Path) -> ParmaSourceTable:
    take, expect = _token_reader(
        path.read_text(encoding="utf-8").split(), f"{path} (PARMA source table)")

    def scalar(name: str) -> str:
        expect(name)
        return take(1)[0]

    def block(name: str) -> list[float]:
        count = int(scalar(name))
        return [float(v) for v in take(count)]

    table_format = take(1)[0]
    if table_format not in (TABLE_FORMAT, "PARMA_SOURCE_TABLE_V7"):
        raise SystemExit(f"{path}: not a {TABLE_FORMAT} file")
    echo = {name: float(scalar(name)) for name in _QUERY_ECHO}
    solar_w_index = float(scalar("solar_w_index"))
    rigidity_gv = float(scalar("rigidity_gv"))
    altitude_km = block("altitude_km")
    energy_eV = block("energy_eV")
    angular_energy_eV = block("angular_energy_eV")
    mu = block("mu")
    density_ratio = block("density_ratio")
    depth = block("atmospheric_depth_g_cm2") if table_format == TABLE_FORMAT else []
    line_flux = block("line_flux_cm2_s")
    if len(energy_eV) < 2:
        raise SystemExit(f"{path}: PARMA energy grid needs at least two edges")
    line_node = bisect_left(energy_eV, ELECTRON_REST_ENERGY_EV)
    has_line = energy_eV[0] <= ELECTRON_REST_ENERGY_EV <= energy_eV[-1]
    if (len(line_flux) != len(altitude_km)
            or any(not math.isfinite(v) or v < 0.0 for v in line_flux)
            or (not has_line and any(line_flux))
            or (has_line and energy_eV[line_node:line_node + 2] != [ELECTRON_REST_ENERGY_EV] * 2)
            or any(not math.isfinite(e) or e <= 0.0 for e in energy_eV)
            or any(b < a or (b == a and i != line_node)
                   for i, (a, b) in enumerate(zip(energy_eV, energy_eV[1:])))):
        raise SystemExit(f"{path}: invalid PARMA energy grid or line flux")
    nz, ne, nea, nmu = (
        len(altitude_km), len(energy_eV), len(angular_energy_eV), len(mu)
    )

    def per_altitude(name: str, width: int) -> list[list[float]]:
        flat = block(name)
        if len(flat) != nz * width or len(density_ratio) != nz or len(depth) not in (0, nz):
            raise SystemExit(f"{path}: inconsistent PARMA table block sizes")
        return [flat[iz * width:(iz + 1) * width] for iz in range(nz)]

    return ParmaSourceTable(
        **echo,
        solar_w_index=solar_w_index,
        rigidity_gv=rigidity_gv,
        altitude_km=altitude_km,
        energy_eV=energy_eV,
        spec_cm2_s_mev={
            name: per_altitude(f"spec_{name}_cm2_s_mev", ne) for name in SPECIES},
        line_flux_cm2_s=line_flux,
        angular_energy_eV=angular_energy_eV,
        mu=mu,
        angular={
            cls: [[plane[ie * nmu:(ie + 1) * nmu] for ie in range(nea)]
                  for plane in per_altitude(f"angular_{cls}", nea * nmu)]
            for cls in sorted(set(ANGULAR_CLASS.values()))},
        density_ratio=density_ratio,
        loss_cm3_s={name: per_altitude(f"loss_{name}_cm3_s", ne) for name in SPECIES},
        births_cm3_s={name: per_altitude(f"births_{name}_cm3_s", ne) for name in SPECIES},
        atmospheric_depth_g_cm2=depth or None,
    )


def ensure_parma_source_table(table_path: Path, **query) -> ParmaSourceTable:
    """Load the run's stored table, or generate it once on a fresh start with
    the keyword arguments of query_parma_table.

    The stored table is the sole sampling input, so restarts regenerate the
    schedule without PARMA present (to the platform libm's last ulp; the
    driver's restart compare is numeric).  A parameter mismatch against the
    currently resolved configuration is the one drift channel the schedule
    compare cannot see, so it fails closed here.
    """
    if table_path.exists():
        table = load_parma_source_table(table_path)
        for name in _QUERY_ECHO:
            if getattr(table, name) != query[name]:
                raise SystemExit(
                    f"{table_path}: stored {name}={getattr(table, name)!r} disagrees "
                    f"with the resolved configuration {query[name]!r}; a PARMA run "
                    "cannot change source parameters across a restart"
                )
        if "density_profile" in query:  # rho at the nodes sets the engine rates; the
            # column above them (T_top, rho above the domain) sets PARMA's depth X(z).
            for name, expected in (
                    ("density_ratio", _density_ratios(
                        table.altitude_km, query["density_profile"], query["transport_config"])),
                    ("atmospheric_depth_g_cm2", atmospheric_depth_g_cm2(
                        [1000.0 * a for a in table.altitude_km], query["density_profile"]))):
                if getattr(table, name) is not None and not all(  # V7 tables: no depth
                        math.isclose(a, b, rel_tol=1.0e-12, abs_tol=0.0)
                        for a, b in zip(getattr(table, name), expected)):
                    raise SystemExit(
                        f"{table_path}: stored {name} disagrees with the resolved "
                        "density profile / reference density; a PARMA run cannot change "
                        "atmosphere or reference density across a restart")
        return table
    table = query_parma_table(**query)
    write_parma_source_table(table, table_path)
    return table


def _production_cumulative(rate_above: list[float]) -> list[float]:
    """Integral of q = -dQ/dE after the non-increasing envelope of Q.
    Differences preserve band counts, including the jump at a spectral line."""
    rate_above = list(rate_above)
    for i in range(len(rate_above) - 2, -1, -1):
        rate_above[i] = max(rate_above[i], rate_above[i + 1])
    return [rate_above[0] - v for v in rate_above]


def _trapezoid_cumulative(x: list[float], y: list[float], atom: float = 0.0) -> list[float]:
    """Continuum integral, with an integrated point mass at coincident edges."""
    cumulative = [0.0]
    for i in range(1, len(x)):
        cumulative.append(
            cumulative[-1] + 0.5 * (y[i] + y[i - 1]) * (x[i] - x[i - 1])
            + (atom if x[i] == x[i - 1] else 0.0)
        )
    return cumulative


def _invert_piecewise_linear_density(
    x: list[float], y: list[float], cumulative: list[float], q: float
) -> float:
    """Invert the CDF of a piecewise-linear density at quantile q in (0, 1).

    Grid endpoints are integration BOUNDS, not samples; q never reaches 0/1
    (stratified quantiles are interior), so results are strictly inside.
    """
    total = cumulative[-1]
    target = q * total
    k = min(bisect_right(cumulative, target), len(cumulative) - 1) - 1
    k = max(k, 0)
    segment = cumulative[k + 1] - cumulative[k]
    if segment <= 0.0:
        return x[k]
    dx = x[k + 1] - x[k]
    y0, y1 = y[k], y[k + 1]
    a = target - cumulative[k]
    if y1 == y0 or a == 0.0:
        t = a / segment
    else:
        # Solve y0*t + (y1-y0)*t^2/2 = a/dx for t in [0, 1].
        slope = (y1 - y0) / dx
        disc = y0 * y0 + 2.0 * slope * a
        t = 2.0 * a / (dx * (y0 + math.sqrt(max(disc, 0.0))))
    return x[k] + min(max(t, 0.0), 1.0) * dx


def _interpolate_log(x: list[float], y: list[float], value: float) -> float:
    k = min(max(bisect_right(x, value) - 1, 0), len(x) - 2)
    t = (math.log(value) - math.log(x[k])) / (math.log(x[k + 1]) - math.log(x[k]))
    return (1.0 - t) * y[k] + t * y[k + 1]


def _zenith_laws(mu: list[float], planes: list[list[list[float]]]) -> dict:
    """The zenith law of one angular class at (altitude, angular energy) and
    its two inward halves weighted by |mu| (mu = 1 is down, so the top face
    admits mu > 0): for each, the density over mu and its cumulative."""
    laws = {}
    for region, weight in (("cylinder", [1.0] * len(mu)),
                           ("top", [max(m, 0.0) for m in mu]),
                           ("bottom", [max(-m, 0.0) for m in mu])):
        density = [[[w * v for w, v in zip(weight, row)] for row in plane]
                   for plane in planes]
        laws[region] = (density, [[_trapezoid_cumulative(mu, row) for row in plane]
                                  for plane in density])
    return laws


class PreparedParmaSource:
    """Rates and CDF machinery precomputed from one stored table (single owner).

    A stream birth lies in one of three regions: the volume ("cylinder") or
    the "top" or "bottom" face; the stationary background is the "bath".
    """

    def __init__(self, table: ParmaSourceTable):
        self.table = table
        energy_mev = [e / 1.0e6 for e in table.energy_eV]
        self._energy_mev = energy_mev
        altitude_cm = [1.0e5 * a for a in table.altitude_km]
        last = len(altitude_cm) - 1
        self._laws = {cls: _zenith_laws(table.mu, planes)
                      for cls, planes in table.angular.items()}
        self._log_ang_energy = [math.log(e) for e in table.angular_energy_eV]
        # Stream: column rate (cm^-2 s^-1), its volume part per altitude node
        # (cm^-3 s^-1) and its two face atoms.  Bath: n = phi/(beta c).
        self.production_rate: dict[str, list[float]] = {}
        self.column_rate_cm2_s: dict[str, float] = {}
        self.face_rate_cm2_s: dict[str, dict[str, float]] = {}
        self.bath_density_cm3: dict[str, list[float]] = {}  # [altitude]
        self.bath_column_cm2: dict[str, float] = {}
        # Terms of Q_s(>E), cm^-3 s^-1 [species][term][altitude][energy].
        self.balance: dict[str, dict[str, list[list[float]]]] = {}
        # Continuum densities (bath/faces) and energy cumulatives (all regions)
        # [species][region][altitude][energy].
        self.density: dict[str, dict[str, list[list[float]]]] = {}
        self.cumulative: dict[str, dict[str, list[list[float]]]] = {}
        self._altitude_cumulative: dict[str, list[float]] = {}
        self._bath_altitude_cumulative: dict[str, list[float]] = {}
        for name in SPECIES:
            spec = table.spec_cm2_s_mev[name]
            line = table.line_flux_cm2_s if name == "photon" else [0.0] * len(altitude_cm)
            laws = self._laws[ANGULAR_CLASS[name]]
            # Partial current through a horizontal plane, phi int |mu| f dmu
            # over the half moving down ("top") or up ("bottom").
            inflow: dict[str, list[list[float]]] = {"top": [], "bottom": []}
            atoms = {"top": [], "bottom": [],
                     "bath": [v / SPEED_OF_LIGHT_CM_PER_S for v in line]}
            for region, rows in inflow.items():
                for row, phi_line, part, full in zip(spec, line, laws[region][1], laws["cylinder"][1]):
                    share = [p[-1] / f[-1] for p, f in zip(part, full)]
                    rows.append([
                        phi * _interpolate_log(table.angular_energy_eV, share, e)
                        for phi, e in zip(row, table.energy_eV)])
                    atoms[region].append(phi_line * _interpolate_log(
                        table.angular_energy_eV, share, ELECTRON_REST_ENERGY_EV))
            beta = (lambda e: 1.0) if name == "photon" else relativistic_beta
            self.density[name] = {
                "bath": [[phi / (beta(e) * SPEED_OF_LIGHT_CM_PER_S)
                          for phi, e in zip(row, table.energy_eV)] for row in spec],
                **inflow,
            }
            cumulative = self.cumulative[name] = {
                region: [_trapezoid_cumulative(energy_mev, row, atom)
                         for row, atom in zip(rows, atoms[region])]
                for region, rows in self.density[name].items()}
            # Net downward current above each energy node.
            current = [[down[-1] - up[-1] - d + u for d, u in zip(down, up)]
                       for down, up in zip(cumulative["top"], cumulative["bottom"])]
            terms: dict[str, list[list[float]]] = {
                "streaming": [], "loss": [], "births": [], "external": []}
            for iz, chi in enumerate(table.density_ratio):
                lo, hi = max(iz - 1, 0), min(iz + 1, last)
                dz = altitude_cm[hi] - altitude_cm[lo]
                terms["streaming"].append(
                    [(below - above) / dz for below, above in zip(current[lo], current[hi])])
                terms["loss"].append([chi * v for v in table.loss_cm3_s[name][iz]])
                terms["births"].append([chi * v for v in table.births_cm3_s[name][iz]])
                terms["external"].append([s + l - b for s, l, b in zip(
                    terms["streaming"][-1], terms["loss"][-1], terms["births"][-1])])
            self.balance[name] = terms
            cumulative["cylinder"] = [_production_cumulative(row) for row in terms["external"]]
            self.production_rate[name] = [c[-1] for c in cumulative["cylinder"]]
            self._altitude_cumulative[name] = _trapezoid_cumulative(
                table.altitude_km, self.production_rate[name])
            self.face_rate_cm2_s[name] = {
                "top": cumulative["top"][last][-1], "bottom": cumulative["bottom"][0][-1]}
            self.column_rate_cm2_s[name] = (
                self._altitude_cumulative[name][-1] * 1.0e5  # dz km -> cm
                + sum(self.face_rate_cm2_s[name].values()))
            self.bath_density_cm3[name] = [c[-1] for c in cumulative["bath"]]
            self._bath_altitude_cumulative[name] = _trapezoid_cumulative(
                table.altitude_km, self.bath_density_cm3[name])
            self.bath_column_cm2[name] = self._bath_altitude_cumulative[name][-1] * 1.0e5
        if max(self.column_rate_cm2_s.values()) <= 0.0:
            raise SystemExit("PARMA table carries no positive production rate")

    # -- inversions -------------------------------------------------------
    def sample_stream_site(self, species: str, q: float) -> tuple[float, str]:
        """Altitude (km) and region of a stream birth: the two faces are the
        end atoms of the altitude distribution."""
        grid = self.table.altitude_km
        volume = self._altitude_cumulative[species]
        target = (q * self.column_rate_cm2_s[species]
                  - self.face_rate_cm2_s[species]["bottom"]) / 1.0e5
        if target < 0.0:
            return grid[0], "bottom"
        if target >= volume[-1]:
            return grid[-1], "top"
        return _invert_piecewise_linear_density(
            grid, self.production_rate[species], volume, target / volume[-1]), "cylinder"

    def sample_bath_altitude(self, species: str, q: float) -> float:
        return _invert_piecewise_linear_density(
            self.table.altitude_km, self.bath_density_cm3[species],
            self._bath_altitude_cumulative[species], q,
        )

    def _altitude_bracket(self, altitude_km: float) -> tuple[int, float]:
        grid = self.table.altitude_km
        k = min(max(bisect_right(grid, altitude_km) - 1, 0), len(grid) - 2)
        return k, (altitude_km - grid[k]) / (grid[k + 1] - grid[k])

    def sample_energy_eV(
        self, species: str, region: str, q: float, altitude_km: float
    ) -> float:
        # Interpolate the unnormalized CDF, preserving the line's point mass
        # and the altitude interpolation used by the integrated source rate.
        cums = self.cumulative[species][region]
        k, w = self._altitude_bracket(altitude_km)
        cdf = lambda j: (1.0 - w) * cums[k][j] + w * cums[k + 1][j]
        target = q * cdf(-1)
        energy = self.table.energy_eV
        j = min(max(bisect_right(range(len(energy)), target, key=cdf) - 1, 0), len(energy) - 2)
        if energy[j] == energy[j + 1]:
            return energy[j]
        mass = cdf(j + 1) - cdf(j)
        fraction = (target - cdf(j)) / mass
        if region == "cylinder":  # linear cumulative Q on each open interval
            return energy[j] + fraction * (energy[j + 1] - energy[j])
        spec = self.density[species][region]
        density = [(1.0 - w) * spec[k][i] + w * spec[k + 1][i] for i in (j, j + 1)]
        return 1.0e6 * _invert_piecewise_linear_density(
            self._energy_mev[j:j + 2], density, [0.0, mass], fraction)

    def sample_mu(
        self, species: str, region: str, q: float, altitude_km: float,
        energy_eV: float,
    ) -> float:
        density, cumulative = self._laws[ANGULAR_CLASS[species]][
            "cylinder" if region == "bath" else region]
        k, wz = self._altitude_bracket(altitude_km)
        log_e = math.log(energy_eV)
        grid = self._log_ang_energy
        j = min(max(bisect_right(grid, log_e) - 1, 0), len(grid) - 2)
        we = (log_e - grid[j]) / (grid[j + 1] - grid[j])
        we = min(max(we, 0.0), 1.0)
        corners = 0.0
        for iz, wa in ((k, 1.0 - wz), (k + 1, wz)):
            for ie, wb in ((j, 1.0 - we), (j + 1, we)):
                corners += wa * wb * _invert_piecewise_linear_density(
                    self.table.mu, density[iz][ie], cumulative[iz][ie], q,
                )
        return min(max(corners, -1.0), 1.0)


def parma_source_audit(
    prepared: PreparedParmaSource, *, source_radius_m: float
) -> dict:
    table = prepared.table
    altitude_cm = [1.0e5 * a for a in table.altitude_km]
    decades = [
        min(range(len(table.energy_eV)),
            key=lambda i: abs(math.log(table.energy_eV[i] / 10.0 ** power)))
        for power in range(5, 10)
        if table.minimum_energy_eV <= 10.0 ** power <= table.maximum_energy_eV]
    species = {}
    for name in SPECIES:
        radius_m = DOMAIN_RADIUS_M if name == "photon" else source_radius_m
        area_cm2 = math.pi * (radius_m * 100.0) ** 2

        def column(rows: list[list[float]]) -> list[float]:
            return [_trapezoid_cumulative(altitude_cm, [row[i] for row in rows])[-1]
                    for i in decades]

        species[name] = {
            "source_radius_m": radius_m,
            "physical_particles_per_s": area_cm2 * prepared.column_rate_cm2_s[name],
            "column_rate_cm2_s": prepared.column_rate_cm2_s[name],
            "face_rate_cm2_s": dict(prepared.face_rate_cm2_s[name]),
            # Stationary bath n = phi/(beta c): exact kinetic identity.
            "physical_bath_particles": area_cm2 * prepared.bath_column_cm2[name],
            # Column terms of Q(>E) above each decade energy, cm^-2 s^-1;
            # "injected" is what the non-increasing Q keeps of "external".
            "balance_above": {
                "energy_eV": [table.energy_eV[i] for i in decades],
                **{term: column(rows) for term, rows in prepared.balance[name].items()},
                "injected": column([[c[-1] - v for v in c]
                                    for c in prepared.cumulative[name]["cylinder"]]),
            },
        }
    return {"source_radius_m": source_radius_m, "species": species}


def write_parma_seed_schedule(
    path: Path,
    *,
    table: ParmaSourceTable,
    case_id: str,
    macro_count: int,
    realization_id: int,
    stop_time_s: float,
    source_radius_m: float,
    sampling_interval_s: float | None = None,
    append_offset: int = 0,
) -> tuple[float, dict]:
    """Stratified source intervals with weight = rate * interval / count.

    Electron and positron macros share one weight, in proportion to their
    rates, and photons carry their own: macro_count macros per interval for
    each of the two, or in its bath when that holds more than an interval
    brings.  The first interval fixes weights and the stationary bath. Extensions use
    independent permutations at the same resolution, never resampling history.
    A positive append_offset appends after that many existing pulse macros;
    their header and rows remain untouched, and PARMA indices start there.
    Returns the scheduled weight (bath included) and its physical-rate audit.
    The driver validates the counts, times and radius.
    """
    if sampling_interval_s is None:
        sampling_interval_s = stop_time_s
    if not 0.0 < sampling_interval_s <= stop_time_s:
        raise ValueError("sampling_interval_s must be positive and no longer than stop_time_s")
    prepared = PreparedParmaSource(table)
    audit = parma_source_audit(prepared, source_radius_m=source_radius_m)
    ndot = {name: audit["species"][name]["physical_particles_per_s"] for name in SPECIES}
    bath_physical = {name: audit["species"][name]["physical_bath_particles"] for name in SPECIES}
    counts = {}
    for group in (("electron", "positron"), ("photon",)):
        rate = sum(ndot[name] for name in group)
        budget = max(len(group), round(macro_count * min(1.0, rate * sampling_interval_s
                                       / sum(bath_physical[name] for name in group))))
        first = min(max(round(budget * ndot[group[0]] / rate), 1), budget - len(group) + 1)
        counts.update(zip(group, (first, budget - first)))
    weights = {name: ndot[name] * sampling_interval_s / counts[name] for name in SPECIES}
    # Stationary bath at t=0, at the same per-species weight as the stream.
    bath_counts = {name: round(bath_physical[name] / weights[name]) for name in SPECIES}

    def channel_permutations(block_counts: dict[str, int], extra_salt: int):
        return {
            (name, channel): splitmix64_permutation(
                block_counts[name],
                SPLITMIX64_STREAM_BASE ^ realization_id ^ channel_salt
                ^ _SPECIES_SALTS[name] ^ extra_salt)
            for name in SPECIES if block_counts[name]
            for channel, channel_salt in _CHANNEL_SALTS.items()
        }

    bath_perms = channel_permutations(bath_counts, _BATH_SALT)
    stream_counts = dict.fromkeys(SPECIES, 0)

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a" if append_offset else "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=SEED_SCHEDULE_FIELDS)
        if not append_offset:
            writer.writeheader()
        macro_index = append_offset

        def emit_row(name: str, time_s: float, index: int, block: int,
                     permutations: dict, *, bath: bool = False) -> None:
            nonlocal macro_index
            q = {channel: (permutations[(name, channel)][index] + 0.5) / block
                 for channel in _CHANNEL_SALTS}
            altitude_km, region = (
                (prepared.sample_bath_altitude(name, q["altitude"]), "bath") if bath
                else prepared.sample_stream_site(name, q["altitude"]))
            energy_eV = prepared.sample_energy_eV(name, region, q["energy"], altitude_km)
            mu = prepared.sample_mu(name, region, q["mu"], altitude_km, energy_eV)
            radius = audit["species"][name]["source_radius_m"] * math.sqrt(q["radius"])
            position_phi = 2.0 * math.pi * q["position_azimuth"]
            direction_phi = 2.0 * math.pi * q["direction_azimuth"]
            x = radius * math.cos(position_phi)
            y = radius * math.sin(position_phi)
            # The domain (the table's span) is half-open in z: a top-face birth starts just inside.
            z_m = (math.nextafter(1000.0 * table.altitude_km[-1] - ALTITUDE_AT_Z0_M, 0.0)
                   if region == "top"
                   else altitude_km * 1000.0 - ALTITUDE_AT_Z0_M)
            sin_theta = math.sqrt(max(1.0 - mu * mu, 0.0))
            # PARMA mu=1 is downward; simulation +z is up.  Unit direction
            # hint; the injection primitive derives the momentum from the
            # energy (kinetic for e-/e+, total for a photon).
            writer.writerow(
                {
                    "case_id": case_id,
                    "macro_index": macro_index,
                    "time_s": f"{time_s:.17e}",
                    "x_m": f"{x:.17e}",
                    "y_m": f"{y:.17e}",
                    "z_m": f"{z_m:.17e}",
                    "kinetic_energy_eV": f"{energy_eV:.17e}",
                    "ux": f"{sin_theta * math.cos(direction_phi):.17e}",
                    "uy": f"{sin_theta * math.sin(direction_phi):.17e}",
                    "uz": f"{-mu:.17e}",
                    "weight_real_electrons": f"{weights[name]:.17e}",
                    "species_id": str(SPECIES_SEED_ID[name]),
                    "source_region": f"parma_column_{region}",
                }
            )
            macro_index += 1

        # Bath block: the stationary population, all at t = 0.
        for name in SPECIES:
            block = bath_counts[name]
            for index in range(block):
                emit_row(name, 0.0, index, block, bath_perms, bath=True)
        for interval in range(math.ceil(stop_time_s / sampling_interval_s)):
            stream_perms = channel_permutations(counts, interval * 0x9E3779B97F4A7C15)
            events = [
                (interval * sampling_interval_s
                 + sampling_interval_s * (index + 0.5) / counts[name], name, index)
                for name in SPECIES for index in range(counts[name])
            ]
            if interval:
                events.sort()
            for event_time, name, index in events:
                if event_time >= stop_time_s:
                    continue
                emit_row(name, event_time, index, counts[name], stream_perms)
                stream_counts[name] += 1
    audit.update(
        {
            "macro_count": macro_count,
            "sampling_interval_s": sampling_interval_s,
            "species_macro_counts": stream_counts,
            "species_macro_weights": weights,
            "bath_macro_counts": bath_counts,
        }
    )
    return sum((stream_counts[name] + bath_counts[name]) * weights[name]
               for name in SPECIES), audit


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "PARMA continuous-column source audit: print the balance of each "
            "species, its birth-rate profile and the physical injection rate "
            "without launching WarpX."
        )
    )
    defaults = PARMA_CONTINUOUS_SOURCE_DEFAULTS
    parser.add_argument("--source-radius-m", type=float, required=True,
                        help="charged source cylinder radius (a run derives its own from the field)")
    parser.add_argument(
        "--table", type=Path, default=None,
        help="load this stored table instead of querying PARMA",
    )
    parser.add_argument(
        "--refine", type=int, default=1,
        help="grid refinement factor for convergence checks",
    )
    parser.add_argument("--probe", type=Path, help="rrea_interaction_table_probe "
                        "built next to warpx.rz (fresh queries)")
    args = parser.parse_args()
    if args.table is not None:
        table = load_parma_source_table(args.table)
    else:
        config = ROOT / "rrea_transport_tables/schema6/production/transport_physics.json"
        table = query_parma_table(
            latitude_deg=defaults["latitude_deg"],
            longitude_deg=defaults["longitude_deg"],
            minimum_energy_eV=defaults["minimum_energy_eV"],
            maximum_energy_eV=json.loads(config.read_text())["charged_energy_range_eV"][1],
            probe=args.probe,
            transport_config=config,
            density_profile=DEFAULT_DENSITY_PROFILE,
            refine=args.refine,
        )
    prepared = PreparedParmaSource(table)
    audit = parma_source_audit(prepared, source_radius_m=args.source_radius_m)
    print(
        f"PARMA source, lat {table.latitude_deg:g} deg, "
        f"lon {table.longitude_deg:g} deg, solar W index {table.solar_w_index:.4g}, "
        f"rigidity {table.rigidity_gv:.4g} GV"
    )
    print(
        f"energy window [{table.minimum_energy_eV:.3e}, "
        f"{table.maximum_energy_eV:.3e}] eV (truncated to the RREA charged "
        "tables; PARMA's unsupported tail is excluded by construction)"
    )
    for name in SPECIES:
        entry = audit["species"][name]
        balance = entry["balance_above"]
        print(f"\n{name}: column terms of Q(>E), cm^-2 s^-1")
        print("    E_MeV        loss      births   streaming    external    injected")
        for i, energy_eV in enumerate(balance["energy_eV"]):
            print(f"{energy_eV / 1.0e6:9.3g}" + "".join(
                f"  {balance[term][i]:10.3e}"
                for term in ("loss", "births", "streaming", "external", "injected")))
        faces = entry["face_rate_cm2_s"]
        print(
            f"  faces: top {faces['top']:.4e}, bottom {faces['bottom']:.4e} cm^-2 s^-1; "
            f"stream {entry['column_rate_cm2_s']:.4e} cm^-2 s^-1 -> "
            f"Ndot = {entry['physical_particles_per_s']:.4e} /s at radius "
            f"{entry['source_radius_m']:g} m"
        )
        bath = entry["physical_bath_particles"]
        print(
            f"  bath at t=0 (n = phi/(beta c)): {bath:.4e} particles; "
            f"bath / Ndot = {bath / entry['physical_particles_per_s']:.3e} s"
        )


if __name__ == "__main__":
    main()
