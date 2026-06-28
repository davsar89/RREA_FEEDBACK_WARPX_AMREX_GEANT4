# Gourbin v4 Profiled Multiplication Anomaly Fix

Status: patch adds source-level fixes for the near-threshold profiled v4 over-multiplication regression.

## Diagnosis

The profiled runs at E0 = 80.5--81.0 kV/m multiplied energetic electrons by hundreds of times while the integrated avalanche-length estimate was almost unity.  The highest-leverage code issue was not the field sign or density scaling; it was hard-secondary angular bookkeeping.

Before this patch, hard-Moller and hard-Bhabha secondaries inherited the parent direction exactly.  Near threshold this is a large bias: a 1 MeV electron producing a 100 keV hard Moller secondary should launch that secondary at about 65 degrees in the free-electron lab kinematic approximation, not perfectly along the field-aligned parent direction.  The patch adds a coupled free-electron lab-angle sampler for hard Moller/Bhabha events and applies recoil to the surviving parent direction.

The patch also applies brems photon recoil to the charged parent direction.  Previously, brems energy was removed but the parent direction remained unchanged after radiating a finite-angle photon.

Finally, the schema-4 demotion rule remains permissive for MeV particles, avoiding the earlier dark-density-map bug, but demotes sub-hard-secondary-threshold electrons when the local field is below the local runaway classifier.  This prevents a long-lived 10--100 keV kinetic reservoir from reaccelerating after scatter in near-threshold cases.

## Implemented source contracts

- `moller_secondary_cos_theta_lab(...)`
- `moller_primary_cos_theta_lab(...)`
- `sample_moller_lab_directions(...)`
- `ElectronHardMollerAzimuth` deterministic RNG channel
- hard-Moller kinetic secondary spawn uses sampled secondary direction
- hard-Moller parent direction is updated by sampled recoil direction
- hard-Bhabha secondary direction and positron recoil are sampled similarly
- electron and positron bremsstrahlung apply charged-parent recoil from emitted photon momentum
- `schema4_low_energy_nonrunaway` demotes only sub-hard-threshold, sub-runaway schema-4 electrons

## Validation

Run static/source checks:

```bash
python -m py_compile scripts/validate_gourbin_v4_profiled_multiplication_anomaly_fix.py
python scripts/validate_gourbin_v4_profiled_multiplication_anomaly_fix.py --json
python scripts/validate_gourbin_v4_full_transport_tables.py --require-final-physics
python scripts/validate_gourbin_amrex_final_requirements.py
```

Then rebuild WarpX using the existing overlay preparation rule and rerun a low-weight no-cloud-closure profiled diagnostic.

The expected regression target is not exact equality with the integrated estimate because the runtime contains stochastic hard secondaries and photon/positron feedback, but the pathological result should disappear: near-threshold E0 = 80.5--81.0 kV/m should not create hundreds-fold `E >= 1 MeV` multiplication in a few microseconds when cloud-current closure is disabled.

## Recommended runtime smoke tests

1. No-field hard-Moller single-particle smoke: event rate can be nonzero, but secondary `uz/u` should not be identically equal to the parent `uz/u`.
2. Fixed-field constant-density threshold bracket: compare v4 multiplication around the known constant-field threshold before rerunning the profiled atmosphere.
3. Profiled E0 = 80.5 and 81.0 kV/m, low-weight/no-cloud-closure: record `hard_moller_event_weight`, `moller_secondary_angle` if promoted to diagnostics, and `N(E>=1MeV)`.
4. Re-run the 100 us profiled video only after the low-weight near-threshold diagnostic no longer shows hundreds-fold early multiplication.

## Post-review diagnostic patch

The post-fix E0=80.5 kV/m run still multiplied too strongly, so the next
runtime should be diagnostic-first rather than another production video.  This
patch adds:

- `gourbin.debug_transport_energy_ledger=1`: sparse CSV-like stdout ledger rows
  with initial/final kinetic energy, field work, drag, restricted collision
  loss, hard-Moller expected weight, sampled hard-Moller event count and
  secondary energy, initial and final `-E·dir`, and the final demotion threshold.
- `gourbin.debug_transport_energy_ledger_step_interval=N`: only print ledger
  rows every N transport steps.
- `gourbin.debug_transport_energy_ledger_particle_mod=M`: only print particles
  with deterministic particle id modulo M equal to zero.
- `gourbin.debug_disable_hard_moller_secondaries=1`: disable discrete hard-Moller
  secondary spawning while restoring the hard-Moller mean energy loss to the
  continuous collision drag.  This isolates whether the 80.5 kV/m multiplication
  is coming from hard-secondary branching rather than field work or density.

The electron runaway/demotion gate now recomputes `-E·dir` after hard-Moller
recoil, bremsstrahlung recoil, and multiple scattering.  The previous gate used
the pre-interaction direction, which could keep scattered near-threshold
particles kinetic even when their final direction was no longer runaway-capable.
