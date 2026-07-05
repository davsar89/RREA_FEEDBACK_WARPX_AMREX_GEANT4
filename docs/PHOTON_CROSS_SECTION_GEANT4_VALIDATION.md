# Photon Cross-Section Fetching and GEANT4-Anchored Validation

Status: procedure document (2026-07). Describes how the schema-4 photon
interaction tables are built, and a concrete, local, reproducible path to
validate them against GEANT4 10.7.4. Companion to
`docs/SCATTERING_REVIEW_2026_07.md`, which does the same for the
electron/positron scattering channels. This document covers the **photon**
side (Compton, photoelectric, pair/triplet, and the coherent term we
deliberately drop).

> Scope note. The charged-particle validation harness
> (`tools/geant4_reference_dump/g4_reference_dump.cc` + `run_dump.ps1`) already
> exists and is green. It dumps `eIoni`/`eBrem`/`annihil` only. **The photon
> processes are currently unvalidated by any GEANT4 anchor.** This document
> specifies the missing photon anchor and reuses the existing toolchain,
> build recipe, and comparator conventions verbatim so it slots into the same
> `tmp/scattering_validation` workflow.

---

## 1. What the runtime consumes (the objects under test)

The schema-4 photon transport (`native_amrex_rrea/warpx_overlay/Source/Rrea/RreaParticleInteraction.cpp:1522-2242`)
depends on exactly two scalar tables plus the final-state samplers:

| Table (manifest name) | File | Runtime consumer | What it controls |
|---|---|---|---|
| `photon_interaction_mfp_air` | `mc_tables/photon_interaction_mfp_air.csv` | `PhotonFeedbackMeanFreePath` (`RreaInteractionTables.cpp:2133`) | **Whether** a photon interacts over `ds = c·dt` (optical depth) |
| `photon_channel_probabilities_air` | `mc_tables/photon_channel_probabilities_air.csv` | `SamplePhotonChannel` (`RreaInteractionTables.cpp:2143`) | **Which** channel fires (Compton / photoelectric / pair-nuclear / pair-triplet) |

The final-state samplers, driven only after a channel is chosen, are:

| Channel | Sampler | Source |
|---|---|---|
| Compton | `SampleComptonKleinNishinaFinalState` | `RreaInteractionTables.cpp:2210` |
| Photoelectric | `SamplePhotoelectricFinalState` (subshell CDF) | `RreaInteractionTables.cpp:2258` |
| Pair / triplet | `SamplePairFinalState` (correlated cascade) | `RreaInteractionTables.cpp:2337` |

Validation therefore has **two independent tiers**:

- **Tier 1 — rates.** Do the `1/λ` per channel and the channel-selection
  fractions match GEANT4? This tests the two scalar tables. Cheap, high value,
  gates correctness of the interaction rate and branching.
- **Tier 2 — final states.** Do the sampled secondary spectra (recoil/electron
  energy, e⁺/e⁻ sharing, emission angles) match GEANT4? This tests the
  samplers. More work; this is where the known approximations (free-electron
  Klein–Nishina, isotropic photoelectron, heuristic Bethe–Heitler pair
  cascade) show up quantitatively.

### 1.1 The coherent (Rayleigh) policy — read this first

The channel table carries a `p_rayleigh_if_full_photon_transport` column but
the four **charged-feedback** channels sum to exactly 1 with coherent
**excluded** (build policy string
`charged_feedback_excludes_rayleigh_by_default`,
`build_rrea_full_transport_tables.py:438`). The runtime MFP uses
`charged_feedback_mfp_m_stp`, i.e. `1/(Σ compt+phot+conv)` **without** coherent.

Consequence for validation: compare the runtime against the GEANT4
**charged-feedback total** (`compt + phot + conv`), and validate the coherent
term (`Rayl`) **separately and informationally** — it documents what we drop,
it must not be folded into the PASS/FAIL total. Rayleigh is elastic and
forward-peaked (no charged secondary, no energy transfer); dropping it is a
standard RREA/TGF modelling choice, not a defect, but the small low-energy
photon-direction change it would cause is a stated approximation.

---

## 2. How the tables are built today (provenance being checked)

Both tables are **derived from NIST XCOM**
(`source_data/nist_xcom_air.csv`), not from GEANT4. That independence is what
makes a GEANT4 comparison meaningful.

XCOM columns (mass attenuation, cm²/g) for dry air:

```
coherent_scattering | incoherent_scattering | photoelectric_absorption |
pair_production_nuclear | pair_production_electron |
total_attenuation_with_coherent | total_attenuation_without_coherent
```

Build steps (see `build_rrea_full_transport_tables.py`, XCOM stage):

1. **Unit conversion.** Each component `μ/ρ [cm²/g]` → macroscopic
   `Σ = (μ/ρ)·ρ₀ [1/length]` at STP dry-air density
   **ρ₀ = 1.20479×10⁻³ g/cm³ = 1.20479 kg/m³**, expressed as `*_inverse_m_stp`.
   Density scaling at altitude is applied at runtime (`Σ(z) = Σ_stp · ρ(z)/ρ₀`),
   so the tables are pinned to STP.
2. **Channel mapping.** `incoherent → compton`,
   `photoelectric_absorption → photoelectric`,
   `pair_production_nuclear → pair_nuclear`,
   `pair_production_electron → pair_triplet`,
   `coherent → coherent (carried, not used)`.
3. **Charged-feedback total.**
   `total_charged_feedback = compton + photoelectric + pair_nuclear + pair_triplet`
   (coherent excluded); `charged_feedback_mfp_m_stp = 1 / total_charged_feedback`.
4. **Channel probabilities.** `p_x = Σ_x / total_charged_feedback`, so the four
   `p_*_charged_feedback` sum to 1 at every grid row (`p_sum_charged_feedback`
   column verifies `== 1`).

So the GEANT4 comparison simultaneously cross-checks **XCOM ↔ GEANT4** for air
(two independent evaluated databases) *and* the repo's unit/mapping arithmetic.

---

## 3. Why GEANT4 is a valid independent anchor

Run GEANT4 with `G4EmStandardPhysics_option4` on `G4_AIR` (NIST dry air:
identical composition, ρ = 1.20479×10⁻³ g/cm³, I = 85.7 eV to the table set —
this equality is asserted in the charged-side review). `option4` uses the most
accurate standard EM models:

| Process | GEANT4 `option4` model | Independent of XCOM? |
|---|---|---|
| `compt` Compton | `G4KleinNishinaModel` (incl. scattering function + Doppler) | Mostly (own parameterization; both include electron binding) |
| `phot` photoelectric | `G4LivermorePhotoElectricModel` (Sandia/EPDL) | Partly shared lineage with XCOM (EPDL/Sandia) — treat photoelectric agreement as a consistency check, not a fully blind test |
| `conv` pair | `G4BetheHeitler5D` | Yes |
| `Rayl` Rayleigh | `G4LivermoreRayleighModel` | Yes |

Two subtleties that make or break the comparison:

- **GEANT4 `conv` is nuclear + electron combined.** Standard EM lumps the
  electron-field (triplet) contribution into the pair cross section via
  `Z(Z+1)`-type screening; it does **not** expose a separate triplet cross
  section. XCOM splits `pair_nuclear` and `pair_electron`. **Therefore compare
  GEANT4 `conv` against XCOM `pair_nuclear + pair_electron` (the sum), and the
  runtime `p_pair_nuclear + p_pair_triplet` against the GEANT4 conv fraction.**
  Do not compare triplet alone against GEANT4.
- **Photon total cross sections are production-cut independent.** Unlike
  `eIoni`/`eBrem` dE/dx, the `compt`/`phot`/`conv`/`Rayl` totals do not depend
  on a delta/gamma cut. Pass `cut = 0` to `ComputeCrossSectionPerVolume`.

---

## 4. Tier 1 — cross-section / MFP / channel-fraction validation

### 4.1 The GEANT4 API

`G4EmCalculator::ComputeCrossSectionPerVolume(E, particle, processName, material, cut)`
returns the **macroscopic** cross section (GEANT4 internal unit `1/mm`) — i.e.
the inverse attenuation length `Σ = 1/λ` for that single process. For photons:

| processName | meaning |
|---|---|
| `"compt"` | Compton |
| `"phot"` | photoelectric |
| `"conv"` | pair (nuclear + electron, combined) |
| `"Rayl"` | Rayleigh / coherent |

Convert `1/mm → 1/m` by `×1000`. `λ = 1/Σ` gives the mean free path in metres,
directly comparable to `*_mfp_m_stp` in the table.

### 4.2 The dump program

Add a **new** file `tools/geant4_reference_dump/g4_photon_dump.cc` (do not edit
the existing charged-side dump). It mirrors `g4_reference_dump.cc` exactly —
same detector (`G4_AIR` box), same physics list, same log-energy grid, same
CSV/units conventions — but iterates the gamma processes:

```cpp
// g4_photon_dump.cc — photon macroscopic cross sections for G4_AIR, option4.
// Companion to g4_reference_dump.cc (charged side). Output CSV in 1/m and m
// at STP dry-air density. Validates photon_interaction_mfp_air.csv and
// photon_channel_probabilities_air.csv (charged-feedback = compt+phot+conv).
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>

#include "G4Box.hh"
#include "G4EmCalculator.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Gamma.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"

namespace {
class DumpDetector : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* air = G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
    auto* solid = new G4Box("World", 5.0 * m, 5.0 * m, 5.0 * m);
    auto* logical = new G4LogicalVolume(solid, air, "World");
    return new G4PVPlacement(nullptr, {}, logical, "World", nullptr, false, 0);
  }
};
class DumpPhysics : public G4VModularPhysicsList {
 public:
  DumpPhysics() { RegisterPhysics(new G4EmStandardPhysics_option4()); }
};
class DumpPrimary : public G4VUserPrimaryGeneratorAction {
 public:
  DumpPrimary() : gun_(1) {
    gun_.SetParticleDefinition(G4Gamma::Gamma());
    gun_.SetParticleEnergy(1.0 * MeV);
    gun_.SetParticleMomentumDirection({0.0, 0.0, 1.0});
  }
  void GeneratePrimaries(G4Event* e) override { gun_.GeneratePrimaryVertex(e); }
 private:
  G4ParticleGun gun_;
};
double arg_double(int c, char** v, const char* n, double d) {
  for (int i = 1; i + 1 < c; ++i) if (!std::strcmp(v[i], n)) return std::atof(v[i + 1]);
  return d;
}
std::string arg_string(int c, char** v, const char* n, const std::string& d) {
  for (int i = 1; i + 1 < c; ++i) if (!std::strcmp(v[i], n)) return v[i + 1];
  return d;
}
constexpr double kEvPerMeV = 1.0e6;
constexpr double kMmPerM = 1.0e3;   // (1/mm) -> (1/m)
}  // namespace

int main(int argc, char** argv) {
  const std::string out = arg_string(argc, argv, "--out", "ref_photon_air.csv");
  const double emin_kev = arg_double(argc, argv, "--emin-keV", 1.0);
  const double emax_mev  = arg_double(argc, argv, "--emax-MeV", 100.0);
  const double ppd       = arg_double(argc, argv, "--ppd", 40.0);

  auto* rm = new G4RunManager();
  rm->SetVerboseLevel(0);
  rm->SetUserInitialization(new DumpDetector());
  rm->SetUserInitialization(new DumpPhysics());
  rm->SetUserAction(new DumpPrimary());
  rm->Initialize();
  rm->BeamOn(1);  // force physics-table construction

  auto* air = G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
  auto* ga  = G4Gamma::Gamma();
  G4EmCalculator calc;
  calc.SetVerbose(0);

  std::ofstream f(out);
  f << "energy_eV,energy_MeV,"
       "compton_inverse_m,photoelectric_inverse_m,conv_inverse_m,rayleigh_inverse_m,"
       "charged_feedback_total_inverse_m,total_with_coherent_inverse_m,"
       "charged_feedback_mfp_m,"
       "p_compton,p_photoelectric,p_conv\n";

  const double emin_mev = emin_kev * 1.0e-3;
  const int n = static_cast<int>(std::round(ppd * std::log10(emax_mev / emin_mev))) + 1;
  for (int i = 0; i < n; ++i) {
    const double e_mev = emin_mev * std::pow(10.0, std::log10(emax_mev / emin_mev) * i / (n - 1));
    const double e = e_mev * MeV;
    // 1/mm -> 1/m. cut = 0: photon totals are production-cut independent.
    const double s_c = calc.ComputeCrossSectionPerVolume(e, ga, "compt", air, 0.0) / (1.0 / mm) * kMmPerM;
    const double s_p = calc.ComputeCrossSectionPerVolume(e, ga, "phot",  air, 0.0) / (1.0 / mm) * kMmPerM;
    const double s_v = calc.ComputeCrossSectionPerVolume(e, ga, "conv",  air, 0.0) / (1.0 / mm) * kMmPerM;
    const double s_r = calc.ComputeCrossSectionPerVolume(e, ga, "Rayl",  air, 0.0) / (1.0 / mm) * kMmPerM;
    const double cf = s_c + s_p + s_v;                 // charged-feedback total
    const double tot = cf + s_r;                       // with coherent
    const double mfp = cf > 0.0 ? 1.0 / cf : 0.0;
    const double pc = cf > 0.0 ? s_c / cf : 0.0;
    const double pp = cf > 0.0 ? s_p / cf : 0.0;
    const double pv = cf > 0.0 ? s_v / cf : 0.0;
    char line[512];
    std::snprintf(line, sizeof(line),
        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
        e_mev * kEvPerMeV, e_mev, s_c, s_p, s_v, s_r, cf, tot, mfp, pc, pp, pv);
    f << line;
  }
  f.close();
  std::printf("wrote %s (%d energies)\n", out.c_str(), n);
  delete rm;
  return 0;
}
```

Register it in `tools/geant4_reference_dump/CMakeLists.txt` (one block, mirrors
the existing optional `g4_msc_slab` target):

```cmake
if(EXISTS ${PROJECT_SOURCE_DIR}/g4_photon_dump.cc)
  add_executable(g4_photon_dump g4_photon_dump.cc)
  target_link_libraries(g4_photon_dump PRIVATE ${Geant4_LIBRARIES} Threads::Threads)
endif()
```

### 4.3 Build

Same toolchain the charged dump uses — MSYS2 MinGW-w64 against the local
GEANT4 10.7.4 install. From an MSYS2 MinGW64 shell (or any shell with
`C:\tools\msys64\mingw64\bin` on `PATH`):

```bash
cmake -S F:/WarpX/tools/geant4_reference_dump \
      -B F:/WarpX/tmp/build_g4_reference_dump \
      -G "MinGW Makefiles" \
      -DGeant4_DIR=F:/GEANT4/geant4-v10.7.4-install/lib/Geant4-10.7.4
cmake --build F:/WarpX/tmp/build_g4_reference_dump --target g4_photon_dump -j
```

(`find_package(Geant4)` is already in the CMakeLists; only the `-DGeant4_DIR`
hint is needed. `Geant4_DIR` must point at the directory that contains
`Geant4Config.cmake` — on this install that is
`.../lib/Geant4-10.7.4` (verified), **not** `lib/cmake/Geant4`.)

### 4.4 Run

Add `tools/geant4_reference_dump/run_photon_dump.ps1`, a copy of `run_dump.ps1`
that sets the **same explicit data-set environment** (never source the install's
stale `geant4.sh`) and calls the photon exe:

```powershell
param(
  [string]$Exe = "F:/WarpX/tmp/build_g4_reference_dump/g4_photon_dump.exe",
  [string]$Out = "F:/WarpX/tmp/scattering_validation/ref_photon_air.csv",
  [double]$EminKeV = 1.0, [double]$EmaxMeV = 100.0, [double]$Ppd = 40.0
)
$data = "F:/GEANT4/geant4-v10.7.4-install/share/Geant4-10.7.4/data"
$env:G4LEDATA          = "$data/G4EMLOW7.13"          # required: Livermore phot/Rayl models
$env:G4ENSDFSTATEDATA  = "$data/G4ENSDFSTATE2.3"
$env:G4LEVELGAMMADATA  = "$data/PhotonEvaporation5.7"
$env:G4RADIOACTIVEDATA = "$data/RadioactiveDecay5.6"
$env:G4PARTICLEXSDATA  = "$data/G4PARTICLEXS3.1.1"
$env:G4PIIDATA         = "$data/G4PII1.3"
$env:G4SAIDXSDATA      = "$data/G4SAIDDATA2.0"
$env:PATH = "C:\tools\msys64\mingw64\bin;" + $env:PATH
$outDir = Split-Path -Parent $Out
if (-not (Test-Path $outDir)) { New-Item -ItemType Directory -Force $outDir | Out-Null }
& $Exe --out $Out --emin-keV $EminKeV --emax-MeV $EmaxMeV --ppd $Ppd
exit $LASTEXITCODE
```

`G4LEDATA` (G4EMLOW7.13) is mandatory here: `option4` uses the Livermore
photoelectric and Rayleigh models, which load `G4LEDATA`. The charged dump
tolerated a missing `G4LEDATA`; the photon dump will not.

### 4.5 Comparator

Add `scripts/validate_rrea_photon_xsec_vs_geant4_emcalc.py`, mirroring the
staged PASS/FAIL + max-deviation + JSON-report style of
`validate_rrea_scattering_vs_geant4_data.py`. It reads the GEANT4 CSV and the
two `mc_tables` CSVs, interpolates the tables (log–log) onto the GEANT4 grid,
and reports per-stage max relative deviation:

```python
# core of the comparator (illustrative)
import csv, json, math
from pathlib import Path

TABLES = Path("rrea_transport_tables/mc_tables")
G4 = Path("tmp/scattering_validation/ref_photon_air.csv")

def loglog(x, xs, ys):            # log-log interp, clamp at ends
    if x <= xs[0]:  return ys[0]
    if x >= xs[-1]: return ys[-1]
    import bisect
    j = bisect.bisect_right(xs, x); lo, hi = j - 1, j
    t = (math.log(x) - math.log(xs[lo])) / (math.log(xs[hi]) - math.log(xs[lo]))
    return math.exp(math.log(ys[lo]) + t * (math.log(ys[hi]) - math.log(ys[lo])))

def load(path, ecol, *vcols):     # -> energies[], {vcol: values[]}
    E, cols = [], {c: [] for c in vcols}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            E.append(float(r[ecol]))
            for c in vcols: cols[c].append(float(r[c]))
    # collapse duplicated XCOM edge energies (keep last) to keep interp monotone
    return E, cols

# 1. component 1/lambda: G4 compt/phot/(conv==nuclear+triplet) vs table
gE, gC = load(G4, "energy_eV", "compton_inverse_m", "photoelectric_inverse_m",
              "conv_inverse_m", "rayleigh_inverse_m", "charged_feedback_total_inverse_m")
tE, tC = load(TABLES / "photon_interaction_mfp_air.csv", "energy_eV",
              "compton_inverse_m_stp", "photoelectric_inverse_m_stp",
              "pair_nuclear_inverse_m_stp", "pair_triplet_inverse_m_stp",
              "coherent_inverse_m_stp", "total_charged_feedback_inverse_m_stp")

def reldev(a, b): return abs(a - b) / max(abs(b), 1e-300)

stages = {}
def stage(name, pairs, energies, floor_ev):
    devs = [reldev(a, b) for (a, b), e in zip(pairs, energies) if e >= floor_ev]
    stages[name] = max(devs) if devs else 0.0

# S-P1  Compton 1/lambda (floor 10 keV: below this photoelectric dominates)
stage("compton_sigma",
      [(loglog(e, tE, tC["compton_inverse_m_stp"]), g)
       for e, g in zip(gE, gC["compton_inverse_m"])], gE, 1.0e4)
# S-P2  pair: G4 conv  vs  table (pair_nuclear + pair_triplet)
stage("pair_sigma",
      [(loglog(e, tE, tC["pair_nuclear_inverse_m_stp"]) +
        loglog(e, tE, tC["pair_triplet_inverse_m_stp"]), g)
       for e, g in zip(gE, gC["conv_inverse_m"]) ], gE, 1.1e6)   # above 2 m_e c^2
# S-P3  photoelectric 1/lambda (shared EPDL/Sandia lineage: consistency, not blind)
stage("photoelectric_sigma",
      [(loglog(e, tE, tC["photoelectric_inverse_m_stp"]), g)
       for e, g in zip(gE, gC["photoelectric_inverse_m"])], gE, 1.0e4)
# S-P4  charged-feedback total 1/lambda (what the MFP inverts)
stage("charged_feedback_total",
      [(loglog(e, tE, tC["total_charged_feedback_inverse_m_stp"]), g)
       for e, g in zip(gE, gC["charged_feedback_total_inverse_m"])], gE, 1.0e4)
# S-P5  channel FRACTIONS (the actual branching): p_compton, p_photo, p_conv
pE, pC = load(TABLES / "photon_channel_probabilities_air.csv", "energy_eV",
              "p_compton_charged_feedback", "p_photoelectric_charged_feedback",
              "p_pair_nuclear_charged_feedback", "p_pair_triplet_charged_feedback")
# compare table (p_compton) and (p_nuclear+p_triplet) to G4 fractions;
# G4 fractions come from the dump's p_compton / p_conv columns.
# ... (same reldev pattern, floor 10 keV) ...
# S-P6  coherent (INFORMATIONAL, never gates): G4 Rayl vs table coherent column
stage("rayleigh_informational",
      [(loglog(e, tE, tC["coherent_inverse_m_stp"]), g)
       for e, g in zip(gE, gC["rayleigh_inverse_m"])], gE, 1.0e4)

TOL = {"compton_sigma": 0.03, "pair_sigma": 0.05, "photoelectric_sigma": 0.05,
       "charged_feedback_total": 0.03, "channel_fractions": 0.03}
gating = {k: v for k, v in stages.items() if k not in ("rayleigh_informational",)}
ok = all(stages[k] <= TOL.get(k, 0.05) for k in gating)
print(json.dumps({"stages": stages, "pass": ok}, indent=2))
```

Write the JSON report to `tmp/scattering_validation/photon_xsec_vs_geant4.json`
and exit non-zero on failure, exactly like the charged comparator.

### 4.6 Acceptance criteria and expected agreement

| Stage | Quantity | Energy window | PASS threshold | Expected |
|---|---|---|---|---|
| S-P1 | Compton `1/λ` | ≥ 10 keV | ≤ 3% | ~1–2% (both bind-corrected) |
| S-P2 | Pair `1/λ` (conv vs nuclear+triplet) | ≥ 1.1 MeV | ≤ 5% | ~2–4% |
| S-P3 | Photoelectric `1/λ` | ≥ 10 keV | ≤ 5% | ~1–3%, larger at edges |
| S-P4 | Charged-feedback total `1/λ` | ≥ 10 keV | ≤ 3% | ~1–2% |
| S-P5 | Channel fractions `p_compt`, `p_conv` | ≥ 10 keV | ≤ 3% (absolute in fraction) | ~1–2% |
| S-P6 | Rayleigh `1/λ` | all | **informational** | documents dropped term |

Caveats baked into the windows:

- **Photoelectric edges.** Air has K-edges at N ≈ 0.40 keV, O ≈ 0.53 keV,
  Ar ≈ 3.2 keV. XCOM duplicates the edge energy; GEANT4 (Livermore) places the
  jump at its own edge value. Deviations of tens of percent within ±a few eV of
  an edge are expected and meaningless — the ≥ 10 keV floor excludes them. The
  RREA/TGF-relevant band (tens of keV to ~100 MeV) is edge-free.
- **Photoelectric shared lineage.** XCOM and GEANT4-Livermore both descend from
  EPDL/Sandia, so S-P3 is a **consistency** check (parser/units), not a blind
  cross-database test. Treat S-P1, S-P2, S-P4 as the physics-independent anchors.
- **No density rescaling.** `G4_AIR` and the tables share ρ₀; compare `1/m`
  directly. If a future run changes air density, scale one side by `ρ/ρ₀`.

---

## 5. Tier 2 — final-state / secondary-spectrum validation

`G4EmCalculator` returns **cross sections only**. To validate the samplers you
must generate final states in GEANT4 and histogram the secondaries, then drive
the runtime samplers over the same incident energies and compare distributions.

### 5.1 Reference generation in GEANT4

Two viable methods (the second is cleaner):

1. **Thin-slab forced interaction.** Fire mono-energetic gammas at a thin
   `G4_AIR` slab, collect secondaries via `SteppingAction`/`TrackingAction`,
   tag by creator process (`compt`/`phot`/`conv`). This reuses the `g4_msc_slab`
   pattern already in the tree (`tools/geant4_reference_dump/g4_msc_slab.cc`).
2. **Direct model sampling (preferred).** Instantiate the model
   (`G4KleinNishinaModel`, `G4LivermorePhotoElectricModel`, `G4BetheHeitler5D`),
   `SetupForMaterial(G4_AIR)`, and call `SampleSecondaries(...)` in a loop at
   each fixed incident energy. This isolates the final-state kinematics from
   transport/geometry and gives clean histograms with no slab-thickness bias.

For each incident energy in a fixed set (reuse the charged harness's
`FIXTURE_ENERGIES_MEV = [0.3, 1.0, 5.0, 20.0, 100.0]`), dump histograms of:

| Channel | Observables to histogram |
|---|---|
| Compton | recoil-electron kinetic energy; photon scattering cos θ; (their correlation) |
| Photoelectric | photoelectron kinetic energy (≈ E_γ − binding); **photoelectron polar angle** |
| Pair | e⁻ and e⁺ kinetic-energy sharing `E₋/(E₋+E₊)`; opening/polar angles |

### 5.2 Runtime side (deterministic, no MC noise)

Drive the samplers offline exactly as `RreaScatteringSamplerSmoke.cpp` does
for the charged channels — evaluate the quantile functions on dense
deterministic `u`-grids so the comparison is distributional, not noisy:

- `SampleComptonKleinNishinaFinalState(E, u_mu, u_accept)` over `u_mu ∈ (0,1)`.
- `SamplePhotoelectricFinalState(E, u)` over `u ∈ (0,1)` (subshell CDF).
- `SamplePairFinalState(E, PairNuclear|PairTriplet, u_inv, u_pp, u_pa, u_lp, u_la)`
  over a Sobol/grid sweep of the 5 draws.

Compare CDFs with a Kolmogorov-style max-CDF-gap statistic (the sampler smoke
already uses `|Δu|` node tolerances, e.g. ≤ 0.005 for the Moller CDF).

### 5.3 What Tier 2 is expected to reveal (from the code review)

These are **known approximations**, so Tier 2 quantifies them rather than
gating on zero deviation:

- **Compton** should match GEANT4 well ≳ 100 keV. Below ~50 keV the runtime's
  **free-electron** Klein–Nishina (`RreaInteractionTables.cpp:2221`) omits the
  incoherent scattering function / Doppler broadening that `G4KleinNishinaModel`
  includes → expect a low-energy angular/recoil discrepancy. Also flag the
  fixed 128-point uniform-μ quadrature: above ~30 MeV the forward KN peak
  (width ~1/α) is under-resolved by the grid, so expect growing high-energy
  deviation in the scattering-angle CDF.
- **Photoelectron angle** is emitted **isotropically** in schema-4
  (`RreaParticleInteraction.cpp:1898-1917`), vs GEANT4's Sauter–Gavrila →
  expect a clear angular-distribution mismatch (energy spectrum should still
  match, since `E = E_γ − binding` is correct).
- **Pair energy sharing** uses a heuristic invariant-mass cascade
  (`μ = μ_min·exp(log_range·u²)`, `RreaInteractionTables.cpp:2386-2394`) with
  a scalar energy-closure fixup, **not** the Bethe–Heitler differential cross
  section → expect the `E₋/(E₋+E₊)` distribution to differ in shape (total
  energy and thresholds are exact). This is the most physically significant
  photon-secondary approximation to quantify.

Tier 2 does not have to *pass* a tight tolerance to be useful: its deliverable
is a documented, GEANT4-anchored error curve for each sampler, feeding the
decision of whether to upgrade any sampler (e.g. Khan-rejection KN with an
`r`-variable that auto-resolves the forward peak; Sauter–Gavrila photoelectron;
a reweighted or tabulated Bethe–Heitler pair share).

---

## 6. One-shot runbook

```bash
# 0. (once) build the photon dump against the local GEANT4 10.7.4
cmake -S F:/WarpX/tools/geant4_reference_dump -B F:/WarpX/tmp/build_g4_reference_dump \
      -G "MinGW Makefiles" \
      -DGeant4_DIR=F:/GEANT4/geant4-v10.7.4-install/lib/Geant4-10.7.4
cmake --build F:/WarpX/tmp/build_g4_reference_dump --target g4_photon_dump -j
```

```powershell
# 1. dump GEANT4 photon cross sections (1 keV - 100 MeV, 40 pts/decade)
pwsh F:/WarpX/tools/geant4_reference_dump/run_photon_dump.ps1
```

```bash
# 2. compare against the checked-in tables -> JSON report, non-zero on FAIL
python F:/WarpX/scripts/validate_rrea_photon_xsec_vs_geant4_emcalc.py \
    --g4-csv    F:/WarpX/tmp/scattering_validation/ref_photon_air.csv \
    --table-set rrea_transport_tables \
    --out-dir   F:/WarpX/tmp/scattering_validation
# read: tmp/scattering_validation/photon_xsec_vs_geant4.json
```

Tier 2 (final states) is a separate `g4_photon_finalstate` target + comparator,
built and run the same way once Tier 1 is green.

---

## 7. Outputs and where they live

Mirror the charged-side layout under `tmp/scattering_validation/`:

| Artifact | Producer |
|---|---|
| `ref_photon_air.csv` | `g4_photon_dump` via `run_photon_dump.ps1` |
| `photon_xsec_vs_geant4.json` | `validate_rrea_photon_xsec_vs_geant4_emcalc.py` |
| `ref_photon_finalstate_*.csv` (Tier 2) | `g4_photon_finalstate` |
| `photon_finalstate_vs_geant4.json` (Tier 2) | Tier-2 comparator |

Once green, add a one-line summary to `docs/SCATTERING_REVIEW_2026_07.md`
§"validation path" so the photon anchor sits alongside the three charged
anchors, and record the run SHA/date the way the charged review does.

---

## 8. Common failure modes (triage)

| Symptom | Likely cause |
|---|---|
| Program aborts at init loading `phot`/`Rayl` | `G4LEDATA` not set to `G4EMLOW7.13` — the Livermore models need it |
| All `1/λ` off by a constant factor | unit slip (`1/mm`↔`1/m`) or density mismatch (`G4_AIR` ≠ ρ₀) |
| Pair stage fails but nuclear alone matches | compared triplet alone — must use GEANT4 `conv` vs XCOM `nuclear + electron` |
| Huge deviation only below ~3 keV | photoelectric K-edges — expected; raise the energy floor |
| `find_package(Geant4)` fails | wrong `-DGeant4_DIR`; must be the dir holding `Geant4Config.cmake` (`.../lib/Geant4-10.7.4` here), and keep MinGW on `PATH` |
| Comparator interp non-monotone near 3.2 keV | duplicated Ar-edge energy in XCOM grid — collapse duplicates (keep one side) before interpolating |

---

## 9. References

- **Repo (under test):** `photon_interaction_mfp_air.csv`,
  `photon_channel_probabilities_air.csv`,
  `source_data/nist_xcom_air.csv`,
  `build_rrea_full_transport_tables.py`,
  `native_amrex_rrea/src/RreaInteractionTables.cpp` (samplers),
  `native_amrex_rrea/warpx_overlay/Source/Rrea/RreaParticleInteraction.cpp:1522-2242` (transport).
- **Existing GEANT4 harness (charged side, reuse verbatim):**
  `tools/geant4_reference_dump/g4_reference_dump.cc`, `g4_msc_slab.cc`,
  `CMakeLists.txt`, `run_dump.ps1`;
  `scripts/validate_rrea_scattering_vs_geant4_data.py`;
  `docs/SCATTERING_REVIEW_2026_07.md`.
- **GEANT4 install:** `F:/GEANT4/geant4-v10.7.4-install`
  (data under `share/Geant4-10.7.4/data`, incl. `G4EMLOW7.13`).
- **GEANT4 docs:** [G4EmCalculator class reference](https://apc.u-paris.fr/~franco/g4doxy/html/classG4EmCalculator.html);
  [Physics processes — Book for Application Developers](https://geant4.web.cern.ch/documentation/dev/bfad_html/ForApplicationDevelopers/TrackingAndPhysics/physicsProcess.html).
- **Databases:** NIST XCOM (photon cross sections); NIST `G4_AIR` / ICRU-37 (I = 85.7 eV).
