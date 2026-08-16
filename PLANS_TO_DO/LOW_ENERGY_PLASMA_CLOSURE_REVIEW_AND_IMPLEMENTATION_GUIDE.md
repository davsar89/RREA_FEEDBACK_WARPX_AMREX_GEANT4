# Low-Energy Plasma Closure in the RREA WarpX/AMReX Model

## Physics review, corrected literature reconstruction, and step-by-step implementation guide

**Review target:** `rrea_warpx_amrex`, supplied code-bundle commit `e5c4a37`  
**Reviewed bundle:** `CODE_BUNDLE(20260815-230657).md`  
**Bundle SHA-256:** `42950f5447270a23a9b16a7d5ba3f85c2f782b4a1b4814b7b806311ada4d284c`  
**Review date:** 2026-08-16  
**Primary scope:** low-energy electron and ion chemistry, mobility, conductivity, carrier drift, and their coupling to the self-consistent electric field  
**Secondary scope:** coefficient provenance, nonlinear coupling, checkpoint compatibility, diagnostics, numerical convergence, and production-run acceptance criteria

> **Review boundary.** This is a static review of the supplied Markdown code bundle. The bundle states that binary files and files larger than 2 MB were omitted. I did not compile the repository, inspect omitted binary artifacts, or rerun its production simulations. The code excerpts below are proposed patches tied to the reviewed interfaces; they require compilation, native tests, real-path tests, and scientific convergence runs before adoption.

---

## Status labels used in this guide

- **VERIFIED — CODE:** directly checked in the supplied source bundle.
- **VERIFIED — LITERATURE:** checked against the cited primary publication or its publisher/full-text representation.
- **DERIVED:** independently calculated from cited values; the equations and units are shown.
- **RECOMMENDED:** a proposed engineering or modeling change.
- **OPTIONAL:** a potentially useful extension that should not block the primary repair.
- **NEEDS RUN:** cannot be established by static inspection and requires simulation evidence.

This guide keeps three separate questions apart:

1. Does the implementation solve its stated equations consistently?
2. Are the equations and material coefficients adequate for the intended physical claim?
3. Are the resulting self-quenching outputs numerically and statistically converged?

The present implementation is comparatively strong on the first question. The principal weakness is the second, with important unfinished work under the third.

---

# 1. Executive conclusion

## 1.1 The central problem

The self-quenching result is created by a nonlinear feedback loop:

\[
\text{runaway ionization}
\rightarrow
(n_e,n_+,n_-)
\rightarrow
\sigma
\rightarrow
\mathbf E
\rightarrow
\text{future runaway multiplication and ionization}.
\]

For low-energy electrons,

\[
\sigma_e=e\mu_e n_e.
\]

In a locally uniform, attachment-dominated region with an approximately constant source during a short interval,

\[
\frac{dn_e}{dt}=S_e-\nu_{\rm att}n_e,
\qquad
n_e\longrightarrow\frac{S_e}{\nu_{\rm att}},
\]

and therefore

\[
\sigma_e\sim eS_e\frac{\mu_e}{\nu_{\rm att}}.
\]

This explains why mobility and attachment are high-leverage inputs. It also shows why they must be treated together: a higher mobility increases current per electron, while a higher attachment frequency shortens the free-electron lifetime. They are correlated through the same local reduced field, and their separate maximum factors must not be multiplied as though they were independent corrections.

## 1.2 What the implementation already does well

**VERIFIED — CODE**

The low-energy solver is not careless. Its internal numerical structure is one of the stronger parts of the codebase:

- Attachment is integrated with the exact exponential solution for a source held constant during one step.
- Each attached electron is transferred to the negative-ion population.
- Attachment and recombination are subjected to a local charge-conservation audit.
- Carrier drift is a finite-volume update in RZ geometry.
- The code uses the same face mobility and upwind donor density for both the carrier number flux and the face conductivity.
- The elliptic field operator consumes the physical face conductivity rather than merely a cell-centered diagnostic.
- Face conductivity, electric field, donor choice, and carrier flux are iterated to a confirmed Picard fixed point.
- Persisted fluid charge is updated from the divergence of the same face current.
- The implementation checks positivity, multidimensional outgoing CFL, finite-volume continuity, face-current identity, algebraic solver residual, and Gauss-law consistency.
- Invalid configuration, nonlinear nonconvergence, or conservation failure causes an abort rather than a silent clamp.

These properties should be preserved. The appropriate repair is a controlled upgrade of the material closure, not a wholesale replacement of the carrier-field coupling.

## 1.3 What is physically inadequate

**VERIFIED — CODE**

The sanctioned production path currently uses a fixed reduced electron mobility

\[
K_{0,e}=0.076\;\mathrm{m^2\,V^{-1}\,s^{-1}},
\]

with local mobility

\[
\mu_e=\frac{K_{0,e}}{N/N_0},
\]

and a field-independent three-body attachment normalization

\[
\nu_{\rm att}
=
\nu_{3,0}\left(\frac{N}{N_0}\right)^2,
\qquad
\nu_{3,0}=1.5\times10^7\;\mathrm{s^{-1}},
\]

while the local reduced field changes substantially as the plasma screens the ambient field. Both coefficients are therefore frozen near one effective operating point even though the model's headline phenomenon is the evolution through a broad range of \(E/N\).

The closure further omits field-dependent ion transport, detachment, electron diffusion, and active recombination in production. Those omissions do not all have equal priority. Field-dependent electron mobility and attachment directly control the first collapse and are the primary repair. The others should be gated by measured timescales or flux ratios rather than added indiscriminately.

## 1.4 Important correction found during the re-check

The repository repeatedly attributes the 2024 swarm paper to “Dujko et al.” That attribution is incorrect.

**VERIFIED — LITERATURE**

The actual paper is:

> J. de Urquijo, O. González-Magaña, E. Basurto, and A. M. Juárez,  
> “Two- and three-body attachment, electron transport and ionisation in water-air mixtures,”  
> *Journal of Physics D: Applied Physics* 57, 125205 (2024),  
> DOI: [10.1088/1361-6463/ad164a](https://doi.org/10.1088/1361-6463/ad164a).

More importantly, the same paper contains measured dry-air **flux drift velocities** down to 3 Td, together with the measured density-squared-normalized attachment coefficient. The current repository analysis says that measured mobility data do not reach the 3–18 Td operating band and consequently combines the attachment table with older theoretical or differently defined drift data. That premise is not correct for this source.

## 1.5 Correction to the expected magnitude

**DERIVED**

Using the dry-air columns of de Urquijo et al. Tables 2 and 5:

- At 10 Td, the measured values reproduce the shipped constants closely:
  - \(K_0\approx0.07481\;\mathrm{m^2/V/s}\), versus 0.076 shipped.
  - \(\nu_{3,0}\approx1.495\times10^7\;\mathrm{s^{-1}}\), versus \(1.5\times10^7\) shipped.
- At 3 Td:
  - measured \(K_0\) is about 1.78 times the shipped constant;
  - measured \(\nu_{3,0}\) is about 2.64 times the shipped constant;
  - the simplified attachment-dominated ratio \(K_0/\nu_{3,0}\) is therefore about 0.67 of the current model.
- Raw attachment nodes around 3.3–4.5 Td are nonmonotonic and imply larger attachment-rate ratios. That scatter must be retained as measurement uncertainty or represented by a separately versioned fit, not silently smoothed away.

The repository's “up to approximately 9 times on attachment” statement compares the reported \(\eta/N^2\) coefficient, not the actual temporal attachment frequency. The rate is proportional to both \(\eta/N^2\) and flux drift velocity. At 3 Td, the coefficient changes by about 4.88 times relative to 10 Td, but the flux velocity is only about 0.54 of its 10 Td value, giving a rate-frequency change of about 2.65 times.

This correction changes the anticipated magnitude and the balance of effects. It does not remove the need for a field-dependent closure, because the complete nonlinear transient cannot be inferred from a one-cell steady-state ratio.

## 1.6 Recommended decision

Implement the repair in controlled stages:

1. Correct the literature attribution and coefficient reconstruction.
2. Add passive diagnostics for local \(E/N\), \(K_0(E/N)\), and \(\nu_{\rm att}(E/N,N)\).
3. Introduce an authenticated, table-driven flux mobility inside the existing Picard loop.
4. Introduce table-driven attachment using the beginning-of-step field as a first production implementation.
5. Prove time-step convergence. Add a fully coupled chemistry-field outer iteration only if the coefficient lag is material.
6. Run coefficient-envelope, seed-replicate, and macroparticle-resolution campaigns through the collapse.
7. Add recombination, detachment, or diffusion only where dedicated diagnostics show that they act on the modeled timescale.
8. Continue to report precise collapse timing as conditional on the separate quasi-electrostatic field-communication approximation.

---

# 2. Reviewed source map

The closure is distributed across the following files:

| Concern | Reviewed source |
|---|---|
| Fluid configuration and state | `native_amrex_rrea/include/rrea/LowEnergyFluidState.H` |
| Attachment, recombination, cell conductivity | `native_amrex_rrea/src/LowEnergyFluidState.cpp` |
| Face mobility, drift flux, face conductivity, carrier update | `native_amrex_rrea/src/LowEnergyFluidFaceTransport.cpp` |
| Step ordering and Picard iteration | `native_amrex_rrea/src/RreaAmrexAdvance.cpp` |
| Conductivity-Poisson operator | `native_amrex_rrea/src/ConductivityPoissonSolver.cpp` |
| Runtime parsing and canonical configuration | `native_amrex_rrea/warpx_overlay/Source/Rrea/RreaWarpXCoupling.cpp` |
| Production defaults and overrides | `config/rrea_defaults.json`, `scripts/run_rrea_profiled_video_capture.py` |
| Current literature regression | `scripts/verify_fluid_closure_anchors.py` |
| Existing implementation notes | `FLUID_CLOSURE_PLAN.md` |
| Native tests | `LowEnergyFluidStateSmoke.cpp`, `RreaAmrexAdvanceSmoke.cpp`, `ConductivityPoissonSolverSmoke.cpp` |

Relevant source-line ranges inside the repository files at commit `e5c4a37`:

- `LowEnergyFluidState.H:13–48`: configuration.
- `LowEnergyFluidState.H:98–142`: chemistry, face transport, drift, and conductivity APIs.
- `LowEnergyFluidState.H:191–206`: frozen drift state and attachment cache.
- `LowEnergyFluidState.cpp:129–336`: source, attachment, and recombination update.
- `LowEnergyFluidState.cpp:338–406`: diagnostic conductivity and Maxwell time.
- `LowEnergyFluidFaceTransport.cpp:29–49`: density-scaled mobility helper.
- `LowEnergyFluidFaceTransport.cpp:101–168`: mobility validation.
- `LowEnergyFluidFaceTransport.cpp:170–203`: frozen carrier preparation.
- `LowEnergyFluidFaceTransport.cpp:205–366`: face flux and face conductivity.
- `LowEnergyFluidFaceTransport.cpp:368–630`: conservative carrier drift.
- `RreaAmrexAdvance.cpp:727–941`: full production step and Picard solve.
- `ConductivityPoissonSolver.cpp:251–279`: physical face coefficient.
- `ConductivityPoissonSolver.cpp:444–514`: \(\beta\) and right-hand side.
- `ConductivityPoissonSolver.cpp:681–873`: solve and authoritative face-field recovery.
- `RreaWarpXCoupling.cpp:2024–2107`: chemistry and mobility parsing.
- `RreaWarpXCoupling.cpp:5963–5994`: canonical physics configuration.
- `run_rrea_profiled_video_capture.py:2112–2133`: production closure arguments.
- `verify_fluid_closure_anchors.py:49–160`: current literature constants and assumptions.

---

# 3. Current physical and numerical model

## 3.1 Fluid species and state

The low-energy fluid contains:

- low-energy electrons, \(n_e\);
- positive ions, \(n_+\);
- negative ions, \(n_-\);
- corresponding source-rate accumulators;
- cell-centered conductivity, \(\sigma\);
- Maxwell time, \(\tau_M=\epsilon_0/\sigma\);
- an independently persisted fluid charge density.

The energetic electrons, photons, and positrons remain kinetic macroparticles. Below-cutoff charged products and ionization generated by their interactions feed the fluid source accumulators.

## 3.2 Chemistry currently implemented

Ignoring drift, the electron equation is

\[
\frac{dn_e}{dt}=S_e-\nu_{\rm att}n_e.
\]

For the density-scaled model,

\[
\nu_{\rm att}
=
\nu_{2,0}\chi+\nu_{3,0}\chi^2,
\qquad
\chi=\frac{N}{N_0}.
\]

Production currently uses \(\nu_{2,0}=0\) and \(\nu_{3,0}=1.5\times10^7\;\mathrm{s^{-1}}\).

For a source held constant during a step, the implementation computes

\[
n_e^{n+1}
=
n_e^n e^{-\nu\Delta t}
+
S_e\frac{1-e^{-\nu\Delta t}}{\nu},
\]

or \(n_e^n+S_e\Delta t\) when \(\nu=0\).

The number attached during the step is obtained from exact mass balance and added to the negative-ion population. Positive-ion and direct-negative-ion source channels are added separately.

### Assessment

The attachment integration is a sound implementation of its stated local model. The weakness is not forward-Euler chemistry; it is the assumption that \(\nu\) remains a density-only coefficient while the local electron energy distribution changes with \(E/N\).

## 3.3 Recombination currently implemented

The optional ion-ion neutralization path applies

\[
\Delta n=\alpha n_+n_-\Delta t,
\]

capped by the smaller ion population. The production coefficient is zero.

This path is positivity preserving but first-order. It would become time-step dependent if enabled in a stiff regime. It should either remain off after a timescale demonstration or be replaced by an exact/implicit pair update before production use.

## 3.4 Mobility currently implemented

The code supports:

- an absolute constant mobility; or
- a reduced mobility scaled by neutral density.

For production electrons,

\[
\mu_e(\mathbf x)
=
\frac{K_{0,e}}
{\max(\chi(\mathbf x),\chi_{\rm floor})}.
\]

The same configuration field named `ion_mobility_density_ratio_floor` is also used for electron mobility. That naming should be corrected or generalized when the closure is revised.

No mobility coefficient depends on local \(E/N\).

## 3.5 Face flux and face conductivity

For each carrier species \(s\), the code obtains a face mobility by averaging neighboring cell mobilities:

\[
\mu_{s,f}=\frac{\mu_{s,L}+\mu_{s,R}}{2},
\]

with one-sided values at physical boundaries.

The normal drift velocity is

\[
v_{s,f}={\rm sign}(q_s)\mu_{s,f}E_f.
\]

The code selects an upwind donor density according to the sign of \(v_{s,f}\) and calculates

\[
\Gamma_{s,f}=v_{s,f}n_{s,\rm donor}.
\]

It accumulates face conductivity as

\[
\sigma_f=e\sum_s\mu_{s,f}n_{s,\rm donor}.
\]

The charge current reconstructed from the number flux is therefore algebraically identical to \(\sigma_fE_f\). This identity is explicitly checked later in the step.

### Design constraint

Any closure upgrade must use the same evaluated mobility in both expressions. Evaluating one mobility for carrier drift and another for the elliptic coefficient would reintroduce a continuity inconsistency that the current code has carefully eliminated.

## 3.6 Conductivity-Poisson equation

The evolution solve constructs

\[
\beta_f=\epsilon_0+\Delta t\,\sigma_f
\]

and solves a finite-volume equation of the form

\[
-\nabla\cdot\left(\beta\nabla\phi^{n+1}\right)
=
\rho_{\rm material}^*+\rho_{\rm external}.
\]

The physical face electric field is recovered from the exact operator flux divided by the exact weighted coefficient, then synchronized and averaged to the cell-centered fields.

The solver therefore does not consume only the cell-centered `Conductivity()` diagnostic. It consumes the separately constructed physical face conductivity.

## 3.7 Nonlinear Picard iteration

The production step is:

1. Apply kinetic source accumulators and fluid chemistry.
2. Compute cell conductivity and Maxwell time for diagnostics.
3. Freeze the post-chemistry carrier state and density ratio.
4. Build an initial face mobility, donor, flux, and conductivity from the current face field.
5. Assemble the pre-drift material charge.
6. Solve the conductivity-Poisson equation.
7. Rebuild face transport from the returned physical face field.
8. Compare donor changes and normalized current changes.
9. Copy the trial transport to the next iteration.
10. Require a second confirmation solve after the first apparent fixed point.
11. Abort if no fixed point is reached within 20 iterations.
12. Apply one full-step finite-volume carrier update from the converged flux.
13. Recompute cell conductivity and Maxwell time.
14. Check current identity, continuity, positivity, and Gauss law.

The existing Picard loop is already the correct insertion point for a field-dependent mobility. The field returned by each solve can be converted to \(E/N\), the mobility can be reevaluated, and the next face coefficient can be rebuilt.

## 3.8 Attachment cache

The density-scaled attachment factors are cached against:

- \(\Delta t\);
- the density `MultiFab` pointer;
- \(\nu_2\);
- \(\nu_3\);
- the scalar fallback density ratio.

The cache does not inspect density contents, a field pointer, field contents, an \(E/N\)-table identifier, or a closure revision.

This is safe only because the current density profile and scalar coefficients are static. Adding field dependence inside this cached expression without changing the cache contract would silently reuse stale chemistry.

---

# 4. Why this closure controls self-quenching

## 4.1 Maxwell relaxation

The characteristic local electric-relaxation time is

\[
\tau_M=\frac{\epsilon_0}{\sigma}.
\]

As the low-energy conductivity rises, \(\tau_M\) shortens. When the field relaxes on a timescale comparable to or shorter than the local runaway-growth time, the accelerating field is reduced before the runaway population can continue its previous exponential growth.

Dwyer's 2012 feedback-discharge model explicitly calculates the large-scale field from drifting low-energy electrons and ions and includes two- and three-body attachment and recombination. The low-energy plasma is therefore central to the discharge, not an observational postprocessor.

Gourbin and Celestin's 2024 self-consistent model likewise couples energetic-particle transport, a low-energy fluid, and electromagnetic fields. Their self-quenching work connects electron-density saturation and dielectric relaxation to limits on runaway multiplication and TGF duration.

## 4.2 Mobility and attachment have opposing direct effects

Increasing mobility increases the current carried by a fixed free-electron population:

\[
\sigma_e\propto\mu_e.
\]

Increasing attachment decreases the lifetime and accumulated population of those electrons:

\[
n_e\propto\frac{1}{\nu_{\rm att}}
\]

in the simplest steady local limit.

If both coefficients increase as \(E/N\) falls, conductivity can increase, decrease, or remain similar depending on their ratio and the transient history. A static statement such as “mobility is 1.8 times larger” or “attachment is several times larger” cannot determine the quench by itself.

## 4.3 The transient history matters

The local \(\mu/\nu\) ratio is explanatory, not a substitute for the simulation. The production system also contains:

- a time-dependent ionization source;
- electron and ion advection;
- evolving space charge;
- a nonlinear field response;
- changing runaway multiplication;
- finite boundaries and spatial gradients;
- macroparticle deposition noise;
- population control during late phases.

The corrected answer must come from coupled coefficient and numerical-convergence studies.

---

# 5. Literature reconstruction

## 5.1 Primary references

### R1 — Dwyer 2012

J. R. Dwyer, “The relativistic feedback discharge model of terrestrial gamma ray flashes,” *Journal of Geophysical Research: Space Physics* 117, A02308 (2012).  
DOI: [10.1029/2011JA017160](https://doi.org/10.1029/2011JA017160).

The model calculates the large-scale electric field self-consistently from the motion of low-energy electrons and ions and includes two- and three-body attachment and recombination.

### R2 — Gourbin and Celestin 2024, self-consistent model

P. Gourbin and S. Celestin, “Self Consistent Modeling of Relativistic Runaway Electron Beams Giving Rise to Terrestrial Gamma-Rays Flashes,” *Journal of Geophysical Research: Space Physics* 129 (2024).  
DOI: [10.1029/2023JA032278](https://doi.org/10.1029/2023JA032278).

This work uses an axisymmetric electromagnetic PIC framework coupled to energetic-particle Monte Carlo transport and a low-energy fluid. It reports field screening, low-energy electron-density saturation, and high-energy particle saturation.

### R3 — Gourbin and Celestin 2024, self-quenching

P. Gourbin and S. Celestin, “On the Self-Quenching of Relativistic Runaway Electron Avalanches Producing Terrestrial Gamma Ray Flashes,” *Geophysical Research Letters* 51 (2024).  
DOI: [10.1029/2023GL107488](https://doi.org/10.1029/2023GL107488).

The paper reports natural self-quenching for constrained runaway populations and relates the previously found electron-density saturation to limits on TGF duration.

### R4 — de Urquijo et al. 2024

J. de Urquijo, O. González-Magaña, E. Basurto, and A. M. Juárez, “Two- and three-body attachment, electron transport and ionisation in water-air mixtures,” *Journal of Physics D: Applied Physics* 57, 125205 (2024).  
DOI: [10.1088/1361-6463/ad164a](https://doi.org/10.1088/1361-6463/ad164a).

The room-temperature pulsed-Townsend measurements provide, for dry air:

- flux drift velocity \(W_F\);
- density-normalized longitudinal flux diffusion;
- attachment data in the three-body region from 3–30 Td;
- attachment data in the two-body/dissociative region at higher reduced fields.

The paper reports approximately 1–1.5% uncertainty for \(W_F\), 6–10% for dry-air \(\eta/N^2\), and defines the three-body rate coefficient as

\[
k_3=W_F\frac{\eta}{N^2}.
\]

### R5 — underlying dry-air drift measurements

G. Ruiz-Vargas et al., “Electron drift velocities and longitudinal diffusion coefficients in air and water vapour-air mixtures,” *Journal of Physics D: Applied Physics* 43, 455201 (2010).  
DOI: [10.1088/0022-3727/43/45/455201](https://doi.org/10.1088/0022-3727/43/45/455201).

The 2024 article notes that most of its drift-velocity values had previously been reported in this work.

## 5.2 Correct conversion from measured data

Let

- \(N_0=2.6868\times10^{25}\;\mathrm{m^{-3}}\);
- \(N_0=2.6868\times10^{19}\;\mathrm{cm^{-3}}\);
- \(\mathcal E=E/N\), in Td;
- \(1\;\mathrm{Td}=10^{-21}\;\mathrm{V\,m^2}\).

The reference reduced mobility is

\[
K_0(\mathcal E)
=
\frac{W_F(\mathcal E)}
{\mathcal E\times10^{-21}N_0}.
\]

The three-body rate coefficient is

\[
k_3(\mathcal E)
=
W_F(\mathcal E)
\left(\frac{\eta}{N^2}\right)(\mathcal E).
\]

The attachment frequency normalized to \(N_0\) is

\[
\nu_{3,0}(\mathcal E)
=
k_3(\mathcal E)N_0^2.
\]

At local neutral density \(N=\chi N_0\),

\[
\mu_e(\mathcal E,N)
=
\frac{K_0(\mathcal E)}{\chi},
\]

and

\[
\nu_3(\mathcal E,N)
=
\nu_{3,0}(\mathcal E)\chi^2.
\]

If a two-body term is introduced later,

\[
\nu_{\rm att}
=
\nu_{2,0}(\mathcal E)\chi
+
\nu_{3,0}(\mathcal E)\chi^2.
\]

A single total attachment-frequency table must not be scaled by one density power across both reaction regimes.

## 5.3 Reconstructed dry-air table

The first three data inputs in the table below are transcribed from the dry-air columns of de Urquijo et al. Tables 2 and 5. The remaining columns are independently derived using the equations above.

| E/N (Td) | W_F (10^5 cm/s) | K0 flux (m^2/V/s) | eta/N^2 (10^-39 cm^5) | k3 (cm^6/s) | nu3,0 (s^-1) | K0/current | nu3/current | steady K0/nu3 ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 10.90 | 0.13523 | 50.30 | 5.483e-32 | 3.958e+07 | 1.78 | 2.64 | 0.67 |
| 3.3 | 11.20 | 0.12632 | 65.70 | 7.358e-32 | 5.312e+07 | 1.66 | 3.54 | 0.47 |
| 3.6 | 11.80 | 0.12200 | 63.80 | 7.528e-32 | 5.435e+07 | 1.61 | 3.62 | 0.44 |
| 4 | 12.40 | 0.11538 | 38.40 | 4.762e-32 | 3.437e+07 | 1.52 | 2.29 | 0.66 |
| 4.5 | 13.00 | 0.10752 | 56.90 | 7.397e-32 | 5.340e+07 | 1.41 | 3.56 | 0.40 |
| 5 | 13.60 | 0.10124 | 26.40 | 3.590e-32 | 2.592e+07 | 1.33 | 1.73 | 0.77 |
| 5.5 | 14.30 | 0.09677 | 30.50 | 4.361e-32 | 3.149e+07 | 1.27 | 2.10 | 0.61 |
| 6 | 15.00 | 0.09305 | 20.20 | 3.030e-32 | 2.187e+07 | 1.22 | 1.46 | 0.84 |
| 6.5 | 15.60 | 0.08933 | 24.30 | 3.791e-32 | 2.737e+07 | 1.18 | 1.82 | 0.64 |
| 7 | 16.30 | 0.08667 | 16.40 | 2.673e-32 | 1.930e+07 | 1.14 | 1.29 | 0.89 |
| 8 | 17.50 | 0.08142 | 13.60 | 2.380e-32 | 1.718e+07 | 1.07 | 1.15 | 0.94 |
| 9 | 18.90 | 0.07816 | 12.20 | 2.306e-32 | 1.665e+07 | 1.03 | 1.11 | 0.93 |
| 10 | 20.10 | 0.07481 | 10.30 | 2.070e-32 | 1.495e+07 | 0.98 | 1.00 | 0.99 |
| 12 | 22.80 | 0.07072 | 8.62 | 1.965e-32 | 1.419e+07 | 0.93 | 0.95 | 0.98 |
| 14 | 25.30 | 0.06726 | 7.07 | 1.789e-32 | 1.291e+07 | 0.89 | 0.86 | 1.03 |
| 16 | 27.80 | 0.06467 | 6.81 | 1.893e-32 | 1.367e+07 | 0.85 | 0.91 | 0.93 |
| 18 | 30.20 | 0.06245 | 5.79 | 1.749e-32 | 1.262e+07 | 0.82 | 0.84 | 0.98 |
| 20 | 32.60 | 0.06067 | 5.08 | 1.656e-32 | 1.196e+07 | 0.80 | 0.80 | 1.00 |
| 23 | 36.10 | 0.05842 | 4.51 | 1.628e-32 | 1.175e+07 | 0.77 | 0.78 | 0.98 |
| 26 | 39.40 | 0.05640 | 4.16 | 1.639e-32 | 1.183e+07 | 0.74 | 0.79 | 0.94 |
| 30 | 43.70 | 0.05422 | 3.54 | 1.547e-32 | 1.117e+07 | 0.71 | 0.74 | 0.96 |

The final column is

\[
\frac{K_0(E/N)/\nu_{3,0}(E/N)}
{0.076/(1.5\times10^7)}.
\]

It is a diagnostic for a local, attachment-dominated, steady source. It is not a predicted correction to the full simulation.

## 5.4 Attachment time at a representative TGF density ratio

For \(\chi=0.23\),

\[
\tau_{\rm att}
=
\frac{1}{\nu_{3,0}(E/N)\chi^2}.
\]

The reconstructed central values give approximately:

| E/N | Attachment time at \(N/N_0=0.23\) |
|---:|---:|
| 3 Td | 0.48 microseconds |
| 10 Td | 1.26 microseconds |
| 18 Td | 1.50 microseconds |

These are consistent in order of magnitude with microsecond attachment times used in TGF-altitude discussions. They do not validate the complete fluid closure.

## 5.5 What remains uncertain in the data

The measured table is a major improvement over a fixed coefficient, but it is not a complete atmospheric closure:

- Measurements were made near room temperature; TGF source air is colder.
- The central table is dry air; humidity can alter attachment strongly.
- The certified low end is 3 Td. The code must not silently extrapolate below it.
- Raw low-field attachment values are noisy and nonmonotonic.
- The local-field approximation assumes the swarm coefficients respond to instantaneous local \(E/N\).
- Real storm gas composition, liquid/ice water, and cloud microphysics are not included.
- Ion transport and ion chemistry retain separate uncertainties.

These limitations call for explicit metadata and uncertainty envelopes, not for discarding the measured data.

---

# 6. Revised diagnosis of the repository's current claims

## 6.1 Statements that should be corrected

1. **“Dujko et al. 2024”**  
   Replace with **de Urquijo et al. 2024**.

2. **“Measured mobility coverage begins at 36 Td”**  
   This is not true for the same 2024 paper used for attachment. Its dry-air flux drift velocity reaches 3 Td.

3. **“Up to approximately 9 times on attachment”**  
   This compares \(\eta/N^2\), not the temporal attachment frequency. The reconstructed \(\nu_{3,0}\) is about 2.64 times the current value at 3 Td, with raw-node maxima around 3.6 times in the 3.3–4.5 Td region.

4. **“The current pair is anchored across 10–18 Td”**  
   Numerically, it is very close to the 10 Td row. Mobility falls progressively below the current constant above 10 Td and rises above it below 10 Td.

## 6.2 Conclusion that remains valid

The high-level concern remains valid:

> A field-independent low-energy closure is not sufficient for a self-quenching calculation that evolves through a broad \(E/N\) range.

The corrected data suggest more cancellation between mobility and attachment than the previous review implied over much of the operating band. They do not show that the dynamic effect is negligible.

## 6.3 More precise pre-run expectation

- Near 10 Td, the new central closure should closely reproduce the present constants.
- Above 10 Td, both measured mobility and three-body attachment frequency are lower than the current constants, and their simple ratio remains fairly similar.
- Below 10 Td, both rise; attachment generally rises more strongly.
- Deep in a screened core, the new closure may reduce free-electron persistence and electron conductivity relative to the current model.
- The altered conductivity changes the field history and therefore the ionization source, so the full result is **NEEDS RUN**.

---

# 7. Requirements for a defensible repair

## 7.1 Physical requirements

- Use electron **flux mobility** in the particle-number flux and conductivity.
- Keep two-body and three-body attachment as separate density scalings.
- Evaluate coefficients from local \(E/N\), not electric-field strength alone.
- Use the complete local field magnitude, not only the face-normal component.
- Use the actual positive neutral density to calculate \(E/N\).
- Do not use a mobility density floor as a substitute for physical density in \(E/N\).
- Do not silently extrapolate outside the certified table range.
- Preserve charge transfer from attachment into negative ions.
- Preserve the exact source-plus-attachment integration.

## 7.2 Numerical requirements

- Preserve the face transport-current/elliptic-current identity.
- Reevaluate field-dependent mobility in every Picard iteration.
- Eliminate stale-cache possibilities for field-dependent attachment.
- Preserve positivity, finite-volume continuity, and Gauss-law checks.
- Fail closed on invalid density, nonfinite values, table-range violation, and nonlinear nonconvergence.
- Demonstrate convergence of chemistry-field time centering.
- Demonstrate collapse-phase macroparticle convergence.

## 7.3 Provenance requirements

- Store citation, data transcription, units, conversions, interpolation rule, and uncertainty treatment.
- Bind the closure manifest and every data artifact by SHA-256.
- Put the closure model identifier and manifest digest in canonical physics configuration.
- Refuse checkpoint restart under changed closure physics unless a new epoch is explicitly declared.
- Record the realized \(E/N\) range and all out-of-range counters.

## 7.4 Scientific acceptance requirements

The revised closure should not be accepted on the basis of unit tests alone. It requires:

- a fixed-coefficient reproduction run;
- a central table run;
- lower and upper coefficient-envelope runs;
- independent seed realizations;
- a time-step ladder;
- a collapse-phase macroparticle ladder;
- comparison at physical landmarks such as field or conductivity turnover;
- a clear statement that the quasi-electrostatic field approximation remains a separate limitation.

---

# 8. Proposed closure data product

## 8.1 Recommended directory layout

Add a separately authenticated low-energy closure bundle:

```text
rrea_fluid_closure/
  dry_air_de_urquijo_2024_v1/
    manifest.json
    electron_flux_mobility_and_attachment.csv
    provenance.md
    source_transcription.json
    validation/
      reconstructed_values.csv
      uncertainty_envelopes.csv
      checks.json
```

Do not hide the primary data in C++ arrays. The existing frozen transport-bundle integrity pattern is a good design precedent.

## 8.2 Recommended CSV schema

```csv
en_td,
flux_drift_velocity_m_per_s,
reduced_flux_mobility_ref_m2_per_v_s,
eta_over_n2_cm5,
three_body_rate_cm6_per_s,
three_body_frequency_ref_s,
two_body_frequency_ref_s,
relative_uncertainty_mobility,
relative_uncertainty_three_body,
source_row
```

For the 3–30 Td dry-air table, `two_body_frequency_ref_s` is zero by the declared scope of this data product. It is not a universal assertion that two-body attachment never exists.

## 8.3 Recommended manifest

```json
{
  "schema_version": 1,
  "model_id": "dry_air_de_urquijo_2024_flux_attachment_v1",
  "gas": {
    "composition": "dry air",
    "measurement_temperature_K": [293.0, 300.0]
  },
  "reference_number_density_m3": 2.6868e25,
  "en_certified_range_td": [3.0, 30.0],
  "interpolation": {
    "mobility": "piecewise_log_linear_positive",
    "three_body_frequency": "piecewise_log_linear_positive",
    "extrapolation": "forbidden"
  },
  "source": {
    "citation": "de Urquijo et al., J. Phys. D 57, 125205 (2024)",
    "doi": "10.1088/1361-6463/ad164a",
    "drift_table": 2,
    "attachment_table": 5
  },
  "artifacts": [
    {
      "path": "electron_flux_mobility_and_attachment.csv",
      "sha256": "<computed>"
    },
    {
      "path": "source_transcription.json",
      "sha256": "<computed>"
    }
  ]
}
```

## 8.4 Interpolation policy

### Recommended first release

Use piecewise log-linear interpolation of the positive derived quantities:

- \(K_0(E/N)\);
- \(\nu_{3,0}(E/N)\).

This preserves positivity and treats changes multiplicatively.

### Raw measurement scatter

The low-field attachment data are nonmonotonic. Do not silently force a monotonic curve.

Two acceptable versions are:

1. **Raw-node v1:** piecewise interpolation through the published central values.
2. **Fitted v2:** a separately identified smooth fit with a documented objective, residual table, uncertainty propagation, and direct comparison with raw-node v1.

A fit must not replace the raw transcription in provenance.

## 8.5 Range policy

Production behavior outside 3–30 Td should be:

1. set a device/host range-violation flag;
2. record the minimum or maximum offending \(E/N\) and a representative cell index;
3. reduce the flag across ranks;
4. abort before committing the step.

Never silently clamp.

For exploratory sensitivity studies, explicit model identifiers may be created, for example:

- `hold_3Td_below_range_sensitivity_v1`;
- `log_slope_extension_below_3Td_sensitivity_v1`.

Those models are not equivalent to the measured closure and must not share its identifier or production status.

---

# 9. Phase 0 — correct the literature gate before changing dynamics

This phase should be completed first because it changes the expected physical correction and protects future work from repeating a unit error.

## 9.1 Correct the citation and matching data

In `scripts/verify_fluid_closure_anchors.py`:

- replace “Dujko et al.” with “de Urquijo et al.”;
- add the matching dry-air flux drift-velocity values from the same paper;
- remove the statement that 3–18 Td mobility necessarily requires extrapolation;
- calculate mobility and attachment frequency from the matched source;
- retain older Dutton, Korolov, and related data only as independent cross-checks, clearly labeled by velocity definition and measured range;
- report that the present constants approximate the 10 Td row;
- replace the “9 times attachment” statement with the correct frequency reconstruction.

Suggested source transcription:

```python
DE_URQUIJO_DRY_AIR = (
    # E/N [Td], W_F [1e5 cm/s], eta/N^2 [1e-39 cm^5]
    (3.0, 10.9, 50.30),
    (3.3, 11.2, 65.70),
    (3.6, 11.8, 63.80),
    (4.0, 12.4, 38.40),
    (4.5, 13.0, 56.90),
    (5.0, 13.6, 26.40),
    (5.5, 14.3, 30.50),
    (6.0, 15.0, 20.20),
    (6.5, 15.6, 24.30),
    (7.0, 16.3, 16.40),
    (8.0, 17.5, 13.60),
    (9.0, 18.9, 12.20),
    (10.0, 20.1, 10.30),
    (12.0, 22.8, 8.62),
    (14.0, 25.3, 7.07),
    (16.0, 27.8, 6.81),
    (18.0, 30.2, 5.79),
    (20.0, 32.6, 5.08),
    (23.0, 36.1, 4.51),
    (26.0, 39.4, 4.16),
    (30.0, 43.7, 3.54),
)
```

## 9.2 Correct conversion functions

```python
LOSCHMIDT_M3 = 2.6868e25
LOSCHMIDT_CM3 = 2.6868e19
TD_V_M2 = 1.0e-21


def derived_coefficients(
    en_td: float,
    w_units_1e5_cm_s: float,
    eta_over_n2_units_1e39_cm5: float,
) -> tuple[float, float, float]:
    # Return K0 [m2/V/s], k3 [cm6/s], and nu3_ref [1/s].
    if not (en_td > 0.0):
        raise ValueError("E/N must be positive")

    w_cm_s = w_units_1e5_cm_s * 1.0e5
    w_m_s = w_cm_s * 1.0e-2
    eta_over_n2_cm5 = eta_over_n2_units_1e39_cm5 * 1.0e-39

    k0_m2_per_v_s = (
        w_m_s / (en_td * TD_V_M2 * LOSCHMIDT_M3)
    )
    k3_cm6_per_s = w_cm_s * eta_over_n2_cm5
    nu3_ref_s = k3_cm6_per_s * LOSCHMIDT_CM3**2

    return k0_m2_per_v_s, k3_cm6_per_s, nu3_ref_s
```

## 9.3 Add a 10 Td anchor regression

```python
def test_10_td_reproduces_current_anchor() -> None:
    k0, _, nu3 = derived_coefficients(10.0, 20.1, 10.3)

    assert k0 == pytest.approx(0.07481, rel=3.0e-4)
    assert nu3 == pytest.approx(1.495e7, rel=3.0e-4)

    assert 0.95 <= 0.076 / k0 <= 1.05
    assert 0.95 <= 1.5e7 / nu3 <= 1.05
```

## 9.4 Add a regression against the prior rate mistake

```python
def test_attachment_frequency_is_not_eta_over_n2_alone() -> None:
    _, _, nu3_3 = derived_coefficients(3.0, 10.9, 50.30)
    _, _, nu3_10 = derived_coefficients(10.0, 20.1, 10.30)

    coefficient_ratio = 50.30 / 10.30
    frequency_ratio = nu3_3 / nu3_10

    assert coefficient_ratio > 4.8
    assert frequency_ratio == pytest.approx(2.648, rel=2.0e-3)
    assert frequency_ratio < coefficient_ratio
```

## 9.5 Add dimensional checks

The script should explicitly document and test:

```text
W_F                cm/s
eta/N^2            cm^5
k3 = W_F*eta/N^2   cm^6/s
N0^2               cm^-6
nu3_ref             s^-1
```

A unit-aware test library is optional, but a plain regression with named conversion constants is mandatory.

## 9.6 Phase-0 acceptance criteria

- The script cites the correct authors and DOI.
- Every derived row is regenerated from the published values.
- The 10 Td row reproduces the current constants within measurement-level tolerance.
- The script distinguishes \(\eta/N^2\), \(k_3\), and \(\nu_{3,0}\).
- Documentation tests fail if the old attribution or old “9 times frequency” wording reappears.
- The script output labels raw data, derived data, and model assumptions separately.

---

# 10. Phase 1 — passive diagnostic closure evaluation

Before altering dynamics, evaluate the proposed closure on every authoritative field state and write diagnostics.

This phase answers:

- Does the run remain within 3–30 Td?
- What fraction of the active plasma occupies each reduced-field band?
- How different are the proposed coefficients from the present constants?
- What is the frozen-density change in electron conductivity and Maxwell time?
- Do raw low-field table fluctuations generate problematic spatial roughness?

## 10.1 New per-level fields

Allocate:

- `m_en_td_cell`;
- `m_mu_e_table_cell`;
- `m_nu3_ref_table_cell`;
- `m_nu_att_table_cell`;
- optional low/high uncertainty fields;
- a range-diagnostic reduction structure.

These fields must be passive in Phase 1: they must not enter the solver, source update, diagnostics that influence control flow, or random-number streams.

## 10.2 Compute complete cell-centered field magnitude

The solver already returns authoritative physical face fields and averages them to cell-centered `efield_x` and `efield_z`. The recommended first implementation uses

\[
|E|_{i,j}=\sqrt{E_{r,i,j}^2+E_{z,i,j}^2}
\]

and

\[
\frac{E}{N}[\mathrm{Td}]
=
\frac{|E|}{N}\,10^{21}.
\]

Suggested interface:

```cpp
struct ClosureRangeDiagnostics {
    amrex::Real min_en_td =
        std::numeric_limits<amrex::Real>::max();
    amrex::Real max_en_td = 0.0;
    long below_range_cells = 0;
    long above_range_cells = 0;
    long nonfinite_cells = 0;
};

void BuildElectronClosureCellFields(
    amrex::MultiFab const& er_cell_v_per_m,
    amrex::MultiFab const& ez_cell_v_per_m,
    amrex::MultiFab const& density_ratio,
    LowEnergyElectronClosure const& closure,
    amrex::Real reference_number_density_m3,
    amrex::MultiFab& en_td_cell,
    amrex::MultiFab& mu_e_cell_m2_per_vs,
    amrex::MultiFab& nu3_ref_cell_per_s,
    amrex::MultiFab& nu_att_cell_per_s,
    ClosureRangeDiagnostics& diagnostics);
```

Core relations:

```cpp
double const chi =
    static_cast<double>(density(i, j, k));

if (!std::isfinite(chi) || !(chi > 0.0)) {
    // Device implementation sets an error flag.
}

double const e_mag = std::hypot(
    static_cast<double>(er(i, j, k)),
    static_cast<double>(ez(i, j, k)));

double const neutral_density_m3 =
    reference_number_density_m3 * chi;

double const en_td =
    e_mag * 1.0e21 / neutral_density_m3;

auto const coeff = closure.Evaluate(en_td);

double const mu_local =
    coeff.k0_flux_ref_m2_per_vs / chi;

double const nu_local =
    coeff.nu2_ref_per_s * chi
    + coeff.nu3_ref_per_s * chi * chi;
```

### Critical detail: do not use the mobility floor in \(E/N\)

The existing density floor limits mobility at very low density. It is not a physical replacement for neutral density. Calculate \(E/N\) from the validated positive density first. If a mobility cap is retained, apply it afterward and record where it binds.

## 10.3 Diagnostics to write

At every reduced-diagnostic interval, write:

- minimum and maximum \(E/N\);
- volume-weighted 1st, 10th, 50th, 90th, and 99th percentiles;
- low-electron-density-weighted percentiles;
- ionization-source-weighted percentiles;
- fraction of selected volume below 3 Td and above 30 Td;
- minimum and maximum \(K_0\);
- minimum and maximum \(\nu_{\rm att}\);
- current-model and table-model electron conductivity with densities frozen;
- current-model and table-model Maxwell time with densities frozen;
- number and volume of cells where a mobility cap binds;
- separate active-channel reductions, not only whole-domain means.

## 10.4 Why multiple weighting schemes are necessary

A volume-weighted distribution answers where the field is low. It can be dominated by empty regions.

An electron-weighted distribution answers where existing low-energy electrons reside.

A source-weighted distribution answers where the next increment of plasma is being created.

These can differ substantially during a propagating or collapsing avalanche. One weighting must not be presented as “the” operating \(E/N\).

## 10.5 Phase-1 acceptance criteria

- The fixed production run remains bitwise identical.
- No diagnostic code modifies control flow or RNG streams.
- A manufactured two-component field proves that complete \(|E|\), not one component, is used.
- A manufactured 10 Td state reproduces the current coefficient pair.
- The realized production range is known before enabling the table dynamically.
- Any state below 3 Td is quantified and forces a deliberate range-policy decision.

---

# 11. Phase 2 — table-driven mobility inside the existing Picard loop

## 11.1 Why mobility should be implemented first

Mobility is already part of the nonlinear current-field fixed point. It can be made field dependent without changing the reaction ordering.

Attachment changes the carrier population before the field solve. Its time centering therefore requires a separate decision and should follow mobility.

## 11.2 Closure class

Suggested header:

```cpp
#ifndef RREA_LOW_ENERGY_ELECTRON_CLOSURE_H
#define RREA_LOW_ENERGY_ELECTRON_CLOSURE_H

#include <AMReX_REAL.H>

#include <string>
#include <vector>

namespace rrea {

struct ElectronClosureCoefficients {
    amrex::Real k0_flux_ref_m2_per_vs = 0.0;
    amrex::Real nu2_ref_per_s = 0.0;
    amrex::Real nu3_ref_per_s = 0.0;
};

class LowEnergyElectronClosure {
public:
    static LowEnergyElectronClosure Load(
        std::string const& manifest_path,
        std::string const& expected_manifest_sha256);

    [[nodiscard]]
    ElectronClosureCoefficients EvaluateHost(
        amrex::Real en_td) const;

    [[nodiscard]]
    amrex::Real MinEnTd() const noexcept;

    [[nodiscard]]
    amrex::Real MaxEnTd() const noexcept;

    [[nodiscard]]
    std::string const& ModelId() const noexcept;

    [[nodiscard]]
    std::string const& ManifestSha256() const noexcept;

private:
    std::vector<amrex::Real> m_en_td;
    std::vector<amrex::Real> m_k0_flux_ref;
    std::vector<amrex::Real> m_nu2_ref;
    std::vector<amrex::Real> m_nu3_ref;
    std::string m_model_id;
    std::string m_manifest_sha256;
};

} // namespace rrea

#endif
```

The production implementation needs device-accessible views following the repository's AMReX/GPU conventions. The host API is useful for startup validation and native tests.

## 11.3 Log-linear interpolation

Host illustration:

```cpp
amrex::Real LogLinearPositive(
    amrex::Real x,
    amrex::Real x0,
    amrex::Real x1,
    amrex::Real y0,
    amrex::Real y1)
{
    if (!(x0 > 0.0)
        || !(x1 > x0)
        || !(y0 > 0.0)
        || !(y1 > 0.0)
        || !(x >= x0)
        || !(x <= x1)) {
        throw std::runtime_error(
            "invalid log-linear interpolation interval");
    }

    amrex::Real const f =
        (std::log(x) - std::log(x0))
        / (std::log(x1) - std::log(x0));

    return std::exp(
        std::log(y0)
        + f * (std::log(y1) - std::log(y0)));
}
```

Production GPU code should never throw inside a device kernel. It should set an error flag and abort on the host before state commit.

## 11.4 Extend the configuration model

```cpp
struct LowEnergyFluidConfig {
    // Existing fields...

    std::string electron_mobility_model =
        "reduced_stp_density_scaled";

    std::string electron_closure_model = "none";
    std::string electron_closure_manifest;
    std::string electron_closure_manifest_sha256;
};
```

Allowed electron mobility models become:

- `absolute`;
- `reduced_stp_density_scaled`;
- `en_table_flux_v1`.

## 11.5 Remove stale scientific defaults

The C++ struct currently contains historical physical defaults that differ from sanctioned production JSON. A direct engine invocation can therefore acquire another closure.

Preferred fail-closed defaults:

```cpp
#include <limits>

struct LowEnergyFluidConfig {
    double electron_reduced_mobility_stp_m2_per_vs =
        std::numeric_limits<double>::quiet_NaN();

    double attachment_nu2_stp_s =
        std::numeric_limits<double>::quiet_NaN();

    double attachment_nu3_stp_s =
        std::numeric_limits<double>::quiet_NaN();

    // Other fields...
};
```

Validate only values needed by the selected model. The table model must not require or silently use the constant fields.

## 11.6 Extend `BuildImplicitFaceTransport`

Header change:

```cpp
void BuildImplicitFaceTransport(
    amrex::Geometry const& geom,
    amrex::Array<
        amrex::MultiFab const*,
        AMREX_SPACEDIM> const& face_efield,
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* electron_mobility_cell,
    amrex::Array<
        amrex::MultiFab*,
        AMREX_SPACEDIM> const& face_sigma,
    amrex::Array<
        amrex::MultiFab*,
        AMREX_SPACEDIM> const& face_number_flux,
    amrex::Array<
        amrex::MultiFab*,
        AMREX_SPACEDIM> const& face_donor);
```

The existing constant models pass `nullptr`.

## 11.7 Change only the electron mobility source

Inside the tile loop:

```cpp
bool const has_electron_mobility_field =
    electron_mobility_cell != nullptr;

auto const mu_e = has_electron_mobility_field
    ? electron_mobility_cell->const_array(mfi)
    : amrex::Array4<amrex::Real const>{};

auto carrier_mobility =
    [&](int species, int ii, int jj) {
        if (species == 2
            && has_electron_mobility_field) {
            double const value =
                static_cast<double>(mu_e(ii, jj, k));

            return std::max(value, 0.0);
        }

        return face_mobility(
            mobility[static_cast<std::size_t>(species)],
            checked_density_ratio(
                density_ratio,
                ii,
                jj,
                k,
                config.transport_density_ratio));
    };
```

The supplied field must be globally validated as finite and positive/nonnegative before the kernel uses it. Do not silently turn a NaN into zero.

## 11.8 Preserve current identity exactly

Keep the remainder of the face calculation conceptually unchanged:

```cpp
double const mu_face = has_lo && has_hi
    ? 0.5 * (mu_lo + mu_hi)
    : (has_lo ? mu_lo : mu_hi);

double const velocity =
    charge_sign * mu_face * e_face;

double const number_flux =
    velocity * donor_density;

flux(i, j, k, species) = number_flux;

// Must use exactly the same face mobility and donor density.
sigma_value += qe * mu_face * donor_density;
```

Do not evaluate a cell-centered table for flux and a separately averaged or clamped table for conductivity.

## 11.9 Extend diagnostic conductivity consistently

```cpp
void ComputeConductivity(
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio = nullptr,
    amrex::MultiFab const* electron_mobility_cell = nullptr);
```

Electron branch:

```cpp
if (include_electrons) {
    double const mu_e_local = electron_mobility_cell
        ? static_cast<double>(mu_e(i, j, k))
        : mobility_from(mob_ele, dens);

    value += mu_e_local
        * amrex::max(ne(i, j, k), 0.0);
}
```

Cell conductivity remains diagnostic, but it must describe the same closure as the face operator.

## 11.10 Reevaluate mobility in every Picard iteration

The existing loop becomes:

```text
solve field
-> rebuild cell E/N and table mobility
-> rebuild face transport
-> compare donors and currents
-> confirmation solve
```

Illustrative integration:

```cpp
for (int iteration = 0;
     iteration < max_picard_iterations;
     ++iteration) {

    m_poisson_solver.Solve(
        m_poisson_state,
        poisson_config);

    for (int lev = 0;
         lev < static_cast<int>(m_levels.size());
         ++lev) {

        auto& fluid = *m_fluids[lev];
        auto const& level = m_levels[lev];

        BuildElectronClosureCellFields(
            *level.efield_x,
            *level.efield_z,
            *level.density_ratio,
            m_electron_closure,
            m_reference_number_density_m3,
            *m_en_td_cell[lev],
            *m_mu_e_cell_trial[lev],
            *m_nu3_ref_cell_trial[lev],
            *m_nu_att_cell_trial[lev],
            m_closure_range_diagnostics);

        fluid.BuildImplicitFaceTransport(
            level.geom,
            amrex::GetArrOfConstPtrs(
                m_face_efield[lev]),
            config.fluid,
            m_mu_e_cell_trial[lev].get(),
            amrex::GetArrOfPtrs(
                m_face_sigma_trial[lev]),
            amrex::GetArrOfPtrs(
                m_face_number_flux_trial[lev]),
            amrex::GetArrOfPtrs(
                m_face_donor_trial[lev]));
    }

    // Preserve the existing comparison and confirmation logic.
}
```

An initial table mobility must also be built from the field carried into the step before the first face transport is constructed.

## 11.11 Coefficient convergence metric

The existing current and donor tests are the decisive physical fixed-point tests. Add diagnostic coefficient metrics:

- maximum normalized change in electron mobility;
- maximum normalized change in \(E/N\);
- count of cells crossing table intervals;
- count of cells where a mobility cap changes branch.

Do not replace the current criterion with a coefficient-only criterion. Current convergence is more directly tied to the solved equation.

## 11.12 Phase-2 acceptance criteria

- The old mobility path remains bitwise reproducible when selected.
- Table mobility is reevaluated after every field solve.
- The complete field magnitude is used.
- The existing face-current and Gauss-law checks remain within their previous tolerances.
- The Picard loop converges without unreported under-relaxation.
- Any required under-relaxation is predeclared, included in canonical configuration if physical, and tested for solution independence.
- All realized \(E/N\) values remain in the certified domain or the run aborts.

---

# 12. Field centering in detail

## 12.1 Why face-normal field is insufficient

The normal carrier flux through a face uses the normal field component. Swarm coefficients, however, depend on

\[
E/N=\frac{\sqrt{E_r^2+E_z^2}}{N}.
\]

Using \(|E_r|\) on radial faces and \(|E_z|\) on axial faces would assign different material properties to the same physical state according to face orientation.

## 12.2 Recommended v1 centering

Evaluate \(E/N\), mobility, and attachment at cell centers from complete cell-centered \(E_r,E_z\), then arithmetic-average mobility to each face.

Advantages:

- uses complete \(|E|\);
- uses already authoritative cell fields;
- fits the existing face-mobility structure;
- preserves the current identity;
- is straightforward to test;
- isolates the physical-table change from a more complicated reconstruction change.

## 12.3 Possible direct face-centered v2

For an interior radial face, reconstruct the transverse axial field approximately as

\[
E_z(i+1/2,j)
\approx
\frac14[
E_z(i,j-1/2)+E_z(i,j+1/2)
+E_z(i+1,j-1/2)+E_z(i+1,j+1/2)].
\]

For an interior axial face,

\[
E_r(i,j+1/2)
\approx
\frac14[
E_r(i-1/2,j)+E_r(i+1/2,j)
+E_r(i-1/2,j+1)+E_r(i+1/2,j+1)].
\]

Then combine the authoritative normal face component and reconstructed transverse component.

This should be a separately planned centering A/B comparison. Do not introduce it simultaneously with the first table and then attribute all output differences to the closure.

## 12.4 Axis and boundary treatment

At \(r=0\):

- radial field is fixed by symmetry;
- axial field remains available;
- \(|E|\) remains well defined;
- do not set \(E/N\) to zero merely because \(E_r=0\).

At absorbing boundaries:

- mobility is still a material coefficient;
- the existing no-inflow donor rule remains;
- use a declared one-sided coefficient;
- do not sample fabricated out-of-domain ghost physics.

---

# 13. Phase 3 — table-driven attachment with controlled time centering

## 13.1 Why the density-only cache cannot be reused

The present attachment cache assumes that \(\nu\) depends only on static density, \(\Delta t\), and scalar coefficients. A field-dependent \(\nu(E/N,N)\) changes every step and may change during a nonlinear trial.

The safest first implementation bypasses the cache for the table model.

## 13.2 Extend the chemistry API

```cpp
void UpdateFromIonizationSource(
    double dt,
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio = nullptr,
    amrex::MultiFab const* attachment_frequency_cell = nullptr);
```

Contract:

- `attachment_frequency_cell == nullptr` for existing constant and density-scaled models;
- non-null only for `en_table_attachment_v1`;
- the caller owns range and finite-value validation;
- every value is finite and nonnegative;
- the table path never reads `m_attach_factors`.

## 13.3 Preserve the exact exponential update

Use `expm1` for numerical accuracy at small \(\nu\Delta t\):

```cpp
double const nu = field_dependent
    ? static_cast<double>(nu_field(i, j, k))
    : existing_frequency;

double const x = nu * dt;
double const decay = std::exp(-x);

double const source_factor =
    nu > 0.0
    ? -std::expm1(-x) / nu
    : dt;

double const new_ne =
    old_ne * decay
    + low_electron_source_rate * source_factor;

double const attached = std::max(
    old_ne
    + low_electron_source_rate * dt
    - new_ne,
    0.0);
```

The existing charge transfer, source clearing, and reaction audit should remain.

## 13.4 First production implementation: beginning-of-step field

At the start of the macro step:

1. use \(\mathbf E^n\) and \(N\) to calculate \(E/N\);
2. evaluate \(\nu_{\rm att}^n\);
3. apply the exact reaction update over \(\Delta t\);
4. proceed with the field-dependent mobility and field Picard solve.

This is first-order in coefficient time centering. It is a defensible initial implementation because the existing operator ordering also uses the field carried into the step for the kinetic push that produced the sources.

It is acceptable only if a time-step ladder demonstrates that the lag is smaller than the closure-data uncertainty and statistical noise.

## 13.5 Predictor-corrector option

If the old-field lag is measurable but a full outer iteration is too costly:

1. predict chemistry from \(E^n\);
2. solve mobility, drift, and field;
3. reevaluate attachment from a midpoint or new field;
4. rebuild the reaction state from the original beginning-of-step state;
5. solve the field again;
6. commit only the corrected state.

Do not apply the correction to an already attached population. Every correction must be reconstructed from the same frozen beginning-of-step state and source rates.

## 13.6 Fully coupled chemistry-field outer iteration

A fully coupled implementation freezes:

- \(n_e^n,n_+^n,n_-^n\);
- all source accumulators;
- persisted fluid charge;
- density ratio;
- relevant historical diagnostics.

Each trial is reconstructed from that frozen state.

Pseudo-algorithm:

```cpp
auto const frozen =
    fluid.FreezeChemistryStateAndSources();

FieldState field_guess =
    CurrentFieldState();

for (int outer = 0;
     outer < max_closure_outer_iterations;
     ++outer) {

    BuildElectronClosureCellFields(
        field_guess.er,
        field_guess.ez,
        density_ratio,
        closure,
        en_trial,
        mu_trial,
        nu3_trial,
        nu_att_trial,
        range_diagnostics);

    ReactionTrial reaction_trial =
        fluid.BuildReactionTrial(
            frozen,
            dt,
            nu_att_trial,
            recombination_model);

    fluid.PrepareImplicitCarrierDriftFromTrial(
        reaction_trial,
        geom,
        config,
        density_ratio);

    FieldState field_trial =
        SolveMobilityAndDriftPicard(
            reaction_trial,
            mu_trial);

    if (ClosureOuterConverged(
            field_guess,
            field_trial,
            previous_reaction_trial,
            reaction_trial)) {
        fluid.CommitReactionAndDriftTrial(
            reaction_trial,
            field_trial);
        break;
    }

    field_guess = Relax(
        field_guess,
        field_trial,
        under_relaxation);
}
```

### Required outer convergence metrics

- normalized change in \(E\);
- normalized change in \(\nu_{\rm att}\);
- normalized change in \(n_e\);
- donor changes;
- existing face-current residual;
- reaction charge residual;
- range-status consistency.

### Why frozen trial states are mandatory

Calling the mutating `UpdateFromIonizationSource` during every outer iteration would consume the same sources repeatedly and attach the same population multiple times. That would be a serious physics and conservation error even if the final nonlinear residual appeared small.

## 13.7 Phase-3 acceptance criteria

- The table path bypasses the old cache.
- Charge transfer and the reaction audit remain valid.
- The zero-rate and small-rate limits are accurate.
- The old-field and outer-coupled solutions approach each other as \(\Delta t\to0\).
- The chosen production time step has a quantified chemistry-ordering error.
- Rejected nonlinear trials leave sources and historical state unchanged.

---

# 14. Optional chemistry and transport extensions

These processes can matter, but they should not be mixed into the primary closure patch without a quantitative gate. Adding several uncertain processes simultaneously makes attribution impossible.

## 14.1 Ion-ion recombination

Dwyer's feedback-discharge model includes recombination. Gourbin and Celestin neglect some recombination channels for their modeled density and time range because the corresponding timescales are longer. The correct decision is therefore regime dependent.

Before enabling a coefficient, calculate

\[
\tau_{\rm rec,+}\sim\frac{1}{\alpha n_-},
\qquad
\tau_{\rm rec,-}\sim\frac{1}{\alpha n_+},
\]

and compare them with:

- the local RREA multiplication time;
- the attachment time;
- the Maxwell time;
- the collapse duration;
- the total simulated record.

The current capped explicit update is adequate only when \(\alpha n\Delta t\ll1\). If recombination becomes active, use an exact or implicit update.

For

\[
\dot n_+=\dot n_-=-\alpha n_+n_-,
\]

\(n_+-n_-\) is constant. An illustrative exact pair-loss helper is:

```cpp
double ExactIonPairLoss(
    double n_pos,
    double n_neg,
    double alpha,
    double dt)
{
    double const small = std::min(n_pos, n_neg);
    double const large = std::max(n_pos, n_neg);

    if (!(small > 0.0)
        || !(alpha > 0.0)
        || !(dt > 0.0)) {
        return 0.0;
    }

    double const delta = large - small;
    double remaining_small = 0.0;

    if (delta <= 1.0e-12 * std::max(large, 1.0)) {
        remaining_small =
            small / (1.0 + alpha * small * dt);
    } else {
        double const ratio0 = small / large;
        double const ratio =
            ratio0 * std::exp(-alpha * delta * dt);

        remaining_small =
            delta * ratio / (1.0 - ratio);
    }

    remaining_small = std::clamp(
        remaining_small,
        0.0,
        small);

    return small - remaining_small;
}
```

This formula should be checked against high-precision numerical integration over equal-density, strongly unequal, weak-reaction, and stiff-reaction cases before use.

## 14.2 Detachment

A detachment channel transfers negative ions back to free electrons:

\[
\frac{dn_e}{dt}\supset\nu_{\rm det}n_-,
\qquad
\frac{dn_-}{dt}\supset-\nu_{\rm det}n_-.
\]

It conserves charge automatically. It may matter during field recovery, repeated pulses, or rebounds, but it requires composition-, temperature-, and field-dependent data.

Do not add a guessed constant merely to make the reaction network appear complete. Add a timescale diagnostic first:

\[
\tau_{\rm det}=1/\nu_{\rm det}.
\]

## 14.3 Electron diffusion

The proper electron number flux is generally

\[
\boldsymbol\Gamma_e
=
-\mu_en_e\mathbf E
-D_e\nabla n_e.
\]

Gourbin and Celestin report a regime in which diffusive flux is smaller than drift flux at their smallest resolved scale. That does not automatically establish negligibility for this code's gradients, geometry, and mesh.

First add

\[
R_D
=
\frac{|D_e\nabla n_e|}
{|\mu_en_e\mathbf E|+J_{\rm floor}}.
\]

Report volume-, electron-, and front-weighted percentiles of \(R_D\). If diffusion is significant in the screening front or active channel, add it as a separate face flux.

Do not fold diffusion into an “effective conductivity.” A diffusion current is not generally proportional to \(\mathbf E\), and doing so would break the field solver's exact current identity.

## 14.4 Ion mobility and ion conversion

Ion current may dominate late-time conductivity even when electron current controls the onset. Required diagnostics are:

- positive-ion conductivity share;
- negative-ion conductivity share;
- species-specific center-of-mass drift;
- ion mobility uncertainty;
- ion conversion and clustering timescales.

A more sophisticated electron closure does not validate fixed ion coefficients automatically.

## 14.5 Temperature and humidity

The central de Urquijo table is a dry-air, room-temperature data product. A later atmospheric closure should ideally use

\[
K_0(E/N,T,\text{composition}),
\quad
k_2(E/N,T,\text{composition}),
\quad
k_3(E/N,T,\text{composition}).
\]

Recommended progression:

1. dry-air measured central table;
2. dry-air uncertainty envelope;
3. temperature sensitivity;
4. water-vapor sensitivity;
5. event-conditioned atmospheric composition, only when defensible inputs exist.

Do not introduce humidity as a free tuning parameter chosen to recover a desired quench.

---

# 15. Parser, configuration, provenance, and checkpoint changes

## 15.1 Python driver arguments

Extend the driver choices:

```python
parser.add_argument(
    "--electron-mobility-model",
    choices=[
        "absolute",
        "reduced_stp_density_scaled",
        "en_table_flux_v1",
    ],
    default=None,
)

parser.add_argument(
    "--fluid-attachment-model",
    choices=[
        "constant",
        "density_scaled",
        "en_table_attachment_v1",
    ],
    default=None,
)

parser.add_argument(
    "--electron-closure-manifest",
    type=Path,
)

parser.add_argument(
    "--electron-closure-manifest-sha256",
)
```

Validation:

```python
uses_table = (
    args.electron_mobility_model == "en_table_flux_v1"
    or args.fluid_attachment_model == "en_table_attachment_v1"
)

if uses_table:
    if args.electron_closure_manifest is None:
        parser.error(
            "--electron-closure-manifest is required "
            "for table closure models"
        )
    if not args.electron_closure_manifest_sha256:
        parser.error(
            "--electron-closure-manifest-sha256 is required "
            "for table closure models"
        )
else:
    if args.electron_closure_manifest is not None:
        parser.error(
            "closure manifest supplied but no table model selected"
        )
```

## 15.2 Capture override generation

```python
if uses_table:
    overrides.extend(
        [
            (
                "rrea.electron_closure_manifest="
                f"{args.electron_closure_manifest}"
            ),
            (
                "rrea.electron_closure_manifest_sha256="
                f"{args.electron_closure_manifest_sha256}"
            ),
        ]
    )
```

The override list, allowed-key sets, C&D campaign contracts, and tests that enumerate valid driver keys must all be updated together.

## 15.3 C++ startup validation

The C++ layer must independently verify:

- expected manifest digest;
- schema version;
- model identifier;
- table artifact digest;
- explicit units;
- strictly increasing \(E/N\) nodes;
- finite positive mobility;
- finite nonnegative reaction coefficients;
- certified range;
- interpolation identifier;
- forbidden extrapolation policy.

Do not rely solely on Python validation. Direct engine runs and checkpoint restores must remain fail closed.

## 15.4 Canonical physics configuration

Add at least:

```cpp
put_string(
    "rrea.electron_closure_model",
    m_electron_closure.ModelId());

put_string(
    "rrea.electron_closure_manifest_sha256",
    m_electron_closure.ManifestSha256());

put_real(
    "rrea.electron_closure_min_en_td",
    m_electron_closure.MinEnTd());

put_real(
    "rrea.electron_closure_max_en_td",
    m_electron_closure.MaxEnTd());

put_string(
    "rrea.electron_closure_interpolation",
    m_electron_closure.InterpolationId());
```

Retain the selected mobility and attachment model strings.

## 15.5 Checkpoint epoch

Changing from fixed coefficients to an \(E/N\)-dependent closure changes the physical evolution. It should:

- create a new native checkpoint epoch;
- reject old checkpoints by default;
- require a fresh scientific run;
- never be treated as a retunable technical solver tolerance.

## 15.6 Run metadata

Record:

- closure model ID;
- manifest and artifact SHA-256;
- source citation;
- gas and temperature scope;
- interpolation rule;
- certified \(E/N\) range;
- realized minimum and maximum \(E/N\);
- count and volume of out-of-range states;
- uncertainty branch;
- coefficient-centering model;
- chemistry time-centering model;
- mobility-cap activity;
- whether the table was used dynamically or diagnostically only.

---

# 16. Table generation and validation script

The following is an illustrative generator. The publication transcription should also receive a manual two-person review or an equivalent independent check.

```python
#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

N0_M3 = 2.6868e25
N0_CM3 = 2.6868e19
TD_V_M2 = 1.0e-21

ROWS = (
    # en_td, W_F [1e5 cm/s], eta/N2 [1e-39 cm5]
    (3.0, 10.9, 50.30),
    (3.3, 11.2, 65.70),
    (3.6, 11.8, 63.80),
    (4.0, 12.4, 38.40),
    (4.5, 13.0, 56.90),
    (5.0, 13.6, 26.40),
    (5.5, 14.3, 30.50),
    (6.0, 15.0, 20.20),
    (6.5, 15.6, 24.30),
    (7.0, 16.3, 16.40),
    (8.0, 17.5, 13.60),
    (9.0, 18.9, 12.20),
    (10.0, 20.1, 10.30),
    (12.0, 22.8, 8.62),
    (14.0, 25.3, 7.07),
    (16.0, 27.8, 6.81),
    (18.0, 30.2, 5.79),
    (20.0, 32.6, 5.08),
    (23.0, 36.1, 4.51),
    (26.0, 39.4, 4.16),
    (30.0, 43.7, 3.54),
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def derive(en_td: float, w_u: float, eta_u: float) -> dict[str, float]:
    w_cm_s = w_u * 1.0e5
    w_m_s = w_cm_s * 1.0e-2
    eta_n2_cm5 = eta_u * 1.0e-39

    k0 = w_m_s / (en_td * TD_V_M2 * N0_M3)
    k3 = w_cm_s * eta_n2_cm5
    nu3_ref = k3 * N0_CM3**2

    return {
        "en_td": en_td,
        "flux_drift_velocity_m_per_s": w_m_s,
        "reduced_flux_mobility_ref_m2_per_v_s": k0,
        "eta_over_n2_cm5": eta_n2_cm5,
        "three_body_rate_cm6_per_s": k3,
        "three_body_frequency_ref_s": nu3_ref,
        "two_body_frequency_ref_s": 0.0,
        "relative_uncertainty_mobility": 0.015,
        "relative_uncertainty_three_body": 0.10,
    }


def main() -> int:
    root = Path(
        "rrea_fluid_closure/"
        "dry_air_de_urquijo_2024_v1"
    )
    root.mkdir(parents=True, exist_ok=True)

    csv_path = root / "electron_flux_mobility_and_attachment.csv"
    records = [derive(*row) for row in ROWS]

    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=records[0].keys(),
        )
        writer.writeheader()
        writer.writerows(records)

    row10 = next(
        row for row in records
        if row["en_td"] == 10.0
    )

    assert abs(
        row10["reduced_flux_mobility_ref_m2_per_v_s"]
        - 0.07481
    ) / 0.07481 < 3.0e-4

    assert abs(
        row10["three_body_frequency_ref_s"]
        - 1.495e7
    ) / 1.495e7 < 3.0e-4

    manifest = {
        "schema_version": 1,
        "model_id": (
            "dry_air_de_urquijo_2024_"
            "flux_attachment_v1"
        ),
        "reference_number_density_m3": N0_M3,
        "en_certified_range_td": [3.0, 30.0],
        "source": {
            "citation": (
                "de Urquijo et al., J. Phys. D 57, "
                "125205 (2024)"
            ),
            "doi": "10.1088/1361-6463/ad164a",
            "drift_table": 2,
            "attachment_table": 5,
        },
        "interpolation": {
            "mobility": "piecewise_log_linear_positive",
            "three_body_frequency": (
                "piecewise_log_linear_positive"
            ),
            "extrapolation": "forbidden",
        },
        "artifacts": [
            {
                "path": csv_path.name,
                "sha256": sha256(csv_path),
            }
        ],
    }

    manifest_path = root / "manifest.json"
    manifest_path.write_text(
        json.dumps(
            manifest,
            indent=2,
            sort_keys=True,
        ) + "\n",
        encoding="utf-8",
    )

    print(manifest_path)
    print(sha256(manifest_path))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
```

### Generator limitations

The uncertainty columns above are placeholders based on broad reported ranges. A production uncertainty data product should distinguish:

- point-specific measurement uncertainty;
- correlated calibration uncertainty;
- transcription precision;
- interpolation uncertainty;
- model-form uncertainty from temperature and composition.

---

# 17. Table loader and GPU design

## 17.1 Host validation

Load and validate on the host:

```cpp
struct ClosureTableHost {
    std::vector<double> en_td;
    std::vector<double> k0_ref;
    std::vector<double> nu2_ref;
    std::vector<double> nu3_ref;
};
```

Validation:

```cpp
for (std::size_t i = 0;
     i < table.en_td.size();
     ++i) {

    require_finite_positive(table.en_td[i]);
    require_finite_positive(table.k0_ref[i]);
    require_finite_nonnegative(table.nu2_ref[i]);
    require_finite_nonnegative(table.nu3_ref[i]);

    if (i > 0
        && !(table.en_td[i] > table.en_td[i - 1])) {
        throw std::runtime_error(
            "closure E/N nodes must be strictly increasing");
    }
}
```

Also reject:

- duplicate rows;
- unknown columns where the schema is strict;
- missing source-row identifiers;
- a manifest range that differs from table endpoints;
- a digest that matches the manifest text but not the pinned repository expectation.

## 17.2 Device representation

Twenty-one nodes are compact. A simple device view is sufficient:

```cpp
struct ClosureDeviceView {
    amrex::Real const* en_td = nullptr;
    amrex::Real const* log_k0 = nullptr;
    amrex::Real const* log_nu2 = nullptr;
    amrex::Real const* log_nu3 = nullptr;
    int size = 0;

    AMREX_GPU_HOST_DEVICE
    int Bracket(amrex::Real x) const noexcept;

    AMREX_GPU_HOST_DEVICE
    ElectronClosureCoefficients EvaluateUnchecked(
        amrex::Real x,
        int bracket) const noexcept;
};
```

Zero two-body coefficients need a defined representation because \(\log 0\) is invalid. Options:

- store `nu2` linearly;
- store a presence flag per interval;
- use separate tables for reaction regimes.

Do not replace physical zero by an arbitrary tiny positive value merely to simplify logarithms.

## 17.3 Device error reporting

Use atomics or reductions for:

- nonfinite field;
- nonpositive density;
- below-range \(E/N\);
- above-range \(E/N\);
- nonfinite coefficient;
- negative coefficient;
- invalid interval.

Store, if practical:

- first offending level and cell;
- minimum and maximum offending \(E/N\);
- number of offending cells;
- whether the state was volume-, electron-, or source-significant.

Abort on the host before any irreversible state mutation.

## 17.4 Performance

Per cell, the closure adds approximately:

- one field magnitude;
- one density multiplication;
- one division;
- a small table bracket;
- interpolation;
- several coefficient scalings.

This is likely small relative to particle transport and MLMG, but it should be profiled. Do not cache field-dependent values across changing Picard fields merely to save interpolation cost.

---

# 18. File-by-file modification map

## 18.1 `LowEnergyFluidState.H`

Add:

- table model identifiers;
- optional `electron_mobility_cell` parameter;
- optional `attachment_frequency_cell` parameter;
- optional diagnostic conductivity mobility field;
- fail-closed defaults;
- frozen chemistry trial APIs only if the outer coupling is implemented.

Do not make `LowEnergyFluidState` responsible for table parsing or file integrity.

## 18.2 `LowEnergyFluidState.cpp`

Change:

- add table attachment branch;
- bypass density-only cache for that branch;
- use `expm1`;
- validate supplied frequency field;
- preserve exact source integration;
- preserve negative-ion transfer and charge audit;
- extend cell conductivity to use supplied mobility.

Optional later change:

- exact mutual-neutralization update behind a new model identifier.

## 18.3 `LowEnergyFluidFaceTransport.cpp`

Change:

- accept supplied cell electron mobility;
- preserve current ion paths;
- preserve arithmetic face averaging in v1;
- preserve donor selection;
- preserve `sigma_value += qe * mu_face * donor_density`.

Add native current-identity tests for the table path.

## 18.4 `RreaAmrexAdvance.H/.cpp`

Add per-level closure fields and a closure object binding.

Phase 1:

- evaluate diagnostic closure fields after each authoritative field state.

Phase 2:

- evaluate mobility before initial face transport;
- evaluate trial mobility after every Picard field solve.

Phase 3:

- evaluate beginning-of-step attachment before chemistry;
- add frozen chemistry trials only if full coupling is activated.

## 18.5 `RreaWarpXCoupling.cpp`

Add:

- parser choices;
- closure manifest and expected digest;
- startup loader;
- canonical configuration;
- checkpoint compatibility;
- metadata;
- reduced diagnostics.

## 18.6 `run_rrea_profiled_video_capture.py`

Add:

- table arguments;
- digest requirement;
- summary metadata;
- allowed-key sets;
- campaign-contract changes;
- optional initial-field range preflight.

## 18.7 `verify_fluid_closure_anchors.py`

Replace the current primary reconstruction with the matched de Urquijo dry-air drift and attachment data.

Keep older sources as secondary cross-checks only, with explicit labels such as:

- measured flux;
- bulk time-of-flight;
- magnetic-deflection drift;
- theoretical Boltzmann solution;
- extrapolated versus measured range.

## 18.8 Test files

Update:

- driver argument-key guards;
- canonical-configuration tests;
- checkpoint-mismatch tests;
- documentation-current tests;
- native fluid and advance smokes;
- production-run contract tests;
- table-integrity tests.

---

# 19. Native unit-test specification

## 19.1 Exact node reproduction

```cpp
for (auto const& row : expected_rows) {
    auto const got =
        closure.EvaluateHost(row.en_td);

    require_close(
        got.k0_flux_ref_m2_per_vs,
        row.k0,
        tolerance);

    require_close(
        got.nu3_ref_per_s,
        row.nu3,
        tolerance);
}
```

## 19.2 Log-midpoint interpolation

For nodes \((x_0,y_0)\) and \((x_1,y_1)\), choose

\[
x_m=\sqrt{x_0x_1}.
\]

Log-linear interpolation should return

\[
y_m=\sqrt{y_0y_1}.
\]

Test mobility and attachment separately.

## 19.3 Full-field magnitude

Create a manufactured state with \(E_r=3\) and \(E_z=4\) in consistent units. Verify that the coefficient uses magnitude 5, not component 3 or 4.

Also test:

- \(E_r=0,E_z\ne0\) on the axis;
- opposite component signs;
- zero field;
- nonfinite field rejection.

## 19.4 Density invariance at fixed reduced field

Construct two cells with

\[
E_2=2E_1,
\qquad
N_2=2N_1.
\]

Verify:

- identical \(E/N\);
- identical reference \(K_0\);
- local mobility differs by 1/2;
- local three-body attachment frequency differs by 4;
- the mobility floor, if retained, is reported when it changes the expected scaling.

## 19.5 Face averaging

Set known left and right cell mobilities and verify the current arithmetic face average, including one-sided boundaries.

## 19.6 Face-current identity

For known face field, donor density, and table mobility, verify

\[
q\Gamma_f=\sigma_fE_f
\]

within the existing roundoff tolerance.

Run this test for:

- positive ions;
- negative ions;
- electrons;
- mixed species;
- positive, negative, and zero field;
- donor reversal.

## 19.7 Attachment exactness

For each table node, compare the implemented update against the closed form for:

- zero source;
- nonzero constant source;
- zero old density;
- very small \(\nu\Delta t\);
- large \(\nu\Delta t\);
- zero rate.

## 19.8 Cache regression

Keep the same density `MultiFab` object and contents. Change the field from 10 Td to 3 Td. Apply table attachment to otherwise identical states.

The resulting electron and negative-ion densities must differ. This test fails if the density-pointer cache is accidentally reused.

## 19.9 Range failure

Evaluate at:

- 2.999 Td;
- 30.001 Td.

Verify:

- no production coefficient is accepted;
- the violation is reported;
- no carrier or field state is committed.

## 19.10 Constant-path bitwise reproduction

Run the existing smoke fixtures with the current fixed model and compare exact arrays or stable hashes against the pre-patch baseline.

A table feature should not perturb an unselected fixed path.

## 19.11 Nonlinear fixed-point test

Construct a mobility curve with a strong but bounded change across the trial field. Verify:

- mobility is reevaluated every iteration;
- the donor/current fixed point is confirmed;
- nonconvergence causes an abort;
- any under-relaxation gives the same converged result within tolerance.

## 19.12 Trial-state mutation test

For an outer chemistry iteration:

- save hashes of frozen densities and source arrays;
- perform several rejected trials;
- verify frozen hashes remain unchanged;
- commit once;
- verify sources are consumed exactly once.

---

# 20. Integration and production test matrix

## 20.1 Minimal closure matrix

| ID | Mobility | Attachment | Purpose |
|---|---|---|---|
| C0 | current constant | current constant | exact baseline reproduction |
| C1 | table | current constant | isolate mobility response |
| C2 | current constant | table | isolate attachment response |
| C3 | table | table | central physically consistent closure |
| C4 | lower uncertainty envelope | lower uncertainty envelope | uncertainty branch |
| C5 | upper uncertainty envelope | upper uncertainty envelope | uncertainty branch |
| C6 | raw-node table | fitted table | interpolation/model-form comparison |

The isolation cases are diagnostic. The headline corrected result should come from a jointly consistent mobility-and-attachment model.

## 20.2 Time-step ladder

At minimum:

- 2.5 ns;
- 1.25 ns;
- 0.625 ns.

For each step size, compare:

- early multiplication rate;
- first \(\tau_M=\tau_{\rm RREA}\) crossing;
- field-turnover time;
- conductivity-turnover time;
- peak electron density;
- peak electron conductivity;
- total conductivity and species shares;
- minimum channel field;
- integrated runaway multiplication;
- current-moment peak and time;
- any rebound amplitude and phase.

For beginning-of-step attachment, estimate a zero-step limit. The production step is accepted only if its error is inside a predeclared band.

## 20.3 Seed-replicate ladder

Use at least two independent realization IDs for every decisive branch. Prefer three for:

- current central closure;
- corrected central closure;
- the uncertainty branch that changes the conclusion most.

Estimate the stochastic floor before interpreting a percent-level closure effect.

## 20.4 Macroparticle ladder

Through the collapse, not only the seed pulse:

- 200k target;
- 500k target;
- 1M target;
- strict-abort or uncapped reference segment where feasible.

Compare:

- turnover time;
- minimum field;
- peak and integrated conductivity;
- quench depth;
- rebound amplitude;
- total runaway multiplication;
- current moment;
- spatial extent of the screened core.

The resolution difference must be smaller than the closure effect being claimed.

## 20.5 Physical landmarks instead of one arbitrary clock

Compare models at:

- first \(\tau_M=\tau_{\rm RREA}\) crossing;
- channel-field turnover;
- conductivity maximum;
- low-electron-density plateau;
- runaway-growth-rate sign change;
- minimum channel field;
- end of quench;
- first rebound, if present.

A fixed 10 or 20 microsecond endpoint can compare different phases rather than different physical amplitudes.

## 20.6 Required spatial reductions

Within the active channel, report:

- volume-weighted \(|E|\);
- electron-weighted \(E/N\);
- source-weighted \(E/N\);
- \(K_0\);
- \(\nu_{\rm att}\);
- electron conductivity;
- positive-ion conductivity;
- negative-ion conductivity;
- Maxwell time;
- field-gradient and density-gradient measures;
- diffusion ratio if evaluated.

Whole-domain averages are insufficient because most of the simulated volume is not the active avalanche channel.

## 20.7 Solver robustness matrix

For the central table model, exercise:

- production Poisson tolerance;
- one tighter tolerance;
- production iteration budget;
- a larger iteration budget;
- default bottom solver;
- one independent bottom-solver configuration if supported.

These are technical checks. They must not be confused with physical coefficient uncertainty.

---

# 21. Acceptance criteria

## 21.1 Code correctness

- All existing native and Python tests pass.
- New table, conversion, interpolation, and range tests pass.
- Current identity remains within the existing tolerance.
- Reaction charge residual remains within the existing tolerance.
- Continuity and Gauss-law gates remain within existing tolerances.
- No accepted run has an unreported table-range violation.
- No checkpoint restores under a changed closure digest.
- The old fixed path remains reproducible.

## 21.2 Numerical convergence

Predeclare thresholds before inspecting the preferred result. Example targets are:

- field-turnover time changes by less than 2% between the two finest time steps;
- peak conductivity changes by less than 3%;
- minimum channel field changes by less than 3%;
- integrated multiplication changes by less than 5%;
- coefficient-centering A/B differences remain below the coefficient uncertainty;
- macroparticle differences remain below the closure effect being claimed.

These values are recommended project criteria, not literature constants. If resource constraints require other thresholds, change them before the final campaign and document the rationale.

## 21.3 Scientific robustness

A claim such as “self-quenching persists” is robust when:

- every central and reasonable uncertainty branch quenches;
- the quench exceeds stochastic and discretization error;
- it persists across the macroparticle ladder;
- it is not caused by a coefficient clamp;
- it is not an artifact of comparing different transient phases;
- the corrected closure is not compensating for an unrelated solver failure.

A precise quench time, depth, or rebound requires tighter convergence than a qualitative existence statement.

## 21.4 Reporting language

Until the field and closure limitations are both resolved:

- describe outputs as model-conditioned;
- separate the qualitative existence of screening from exact timing;
- quote closure, time-step, statistical, and geometry bands;
- identify whether a number comes from raw-node or fitted coefficients;
- do not call internal consistency “validation against nature.”

---

# 22. Common wrong fixes and why they fail

1. **Changing only `ComputeConductivity()`.**  
   The field solve uses physical face conductivity. This would change diagnostics but not the field-relaxation current.

2. **Using only the normal face field for \(E/N\).**  
   Material coefficients depend on complete \(|\mathbf E|\), not face orientation.

3. **Putting \(E/N\) into the existing density-pointer cache.**  
   The cache would reuse stale rates as the field changes.

4. **Using bulk velocity without labeling it.**  
   The number-flux/current closure requires flux transport coefficients.

5. **Comparing \(\eta/N^2\) directly with an attachment frequency.**  
   The rate also contains flux velocity and density squared.

6. **Multiplying maximum mobility and attachment factors.**  
   They have opposing direct effects and are correlated through \(E/N\).

7. **Clamping below 3 Td silently.**  
   This invents unmeasured physics in the region most relevant to strong screening.

8. **Forcing a monotonic fit without a new model identifier.**  
   It hides experimental scatter and changes the closure.

9. **Enabling recombination merely because Dwyer's model includes it.**  
   Its relevance depends on local density and timescale.

10. **Folding diffusion into conductivity.**  
    Diffusion is not generally proportional to the electric field.

11. **Mutating chemistry during each nonlinear trial.**  
    Sources and attachment would be applied multiple times.

12. **Continuing an old checkpoint under the new closure.**  
    This mixes two physical models in one trajectory.

13. **Using the mobility floor to calculate neutral density.**  
    A numerical cap is not physical atmospheric density.

14. **Reading one fixed time as an equal-phase comparison.**  
    Different closures can shift the entire transient.

15. **Treating a green test suite as a physical closure.**  
    Tests prove implementation contracts, not atmospheric truth.

16. **Changing mobility, attachment, centering, recombination, and diffusion in one patch.**  
    The result becomes scientifically unattributable.

17. **Selecting a smooth fit after seeing which one produces the desired quench.**  
    The fit and acceptance criteria must be predeclared.

---

# 23. Interaction with the quasi-electrostatic field limitation

The closure repair improves the material response inside the existing field model. It does not make field propagation causal.

The repository's own diagnostic reports collapse states far outside its formal quasi-electrostatic communication regime. Gourbin and Celestin use an electromagnetic field solve, whereas the reviewed implementation uses a conductivity-Poisson update.

Consequently:

- closure-corrected screening existence and broad amplitude can become more credible;
- exact redistribution timing, fast oscillations, and high-frequency radio structure remain conditional on the field approximation;
- a reduced electromagnetic or fully electromagnetic benchmark remains necessary.

Do not combine the closure patch and an electromagnetic solver rewrite into one validation campaign. Isolate the changes so each effect is attributable.

---

# 24. Recommended rollout

## Milestone A — literature correction and passive diagnostics

Deliverables:

- corrected citation;
- matched dry-air table;
- regenerated coefficients;
- conversion tests;
- diagnostic-only \(E/N\) and coefficient fields;
- realized range report.

Exit condition: no dynamics changed and the documentation/regression gate is correct.

## Milestone B — field-dependent mobility

Deliverables:

- authenticated closure bundle;
- table loader;
- cell mobility field;
- Picard integration;
- current-identity tests;
- fixed-path reproduction;
- centering tests.

Exit condition: table mobility is numerically converged and conservation contracts remain intact.

## Milestone C — field-dependent attachment

Deliverables:

- attachment-frequency field;
- cache bypass;
- exact `expm1` integration;
- beginning-of-step time centering;
- time-step ladder.

Exit condition: chemistry-ordering error is bounded and smaller than the scientific uncertainty.

## Milestone D — collapse validation campaign

Deliverables:

- central and uncertainty branches;
- seed replicates;
- macroparticle ladder;
- physical-landmark comparison;
- revised quench report.

Exit condition: the qualitative or quantitative claim is supported by combined error bands.

## Milestone E — conditional improvements

Only if diagnostics require:

- outer chemistry-field iteration;
- fitted closure;
- below-3-Td extension;
- temperature or humidity dependence;
- recombination;
- detachment;
- electron diffusion;
- direct face-centered coefficients;
- electromagnetic benchmark.

---

# 25. Suggested issue breakdown

## Issue 1 — correct the 2024 source and closure arithmetic

**Deliverables**

- corrected attribution;
- matched flux-velocity table;
- regenerated coefficient table;
- unit tests;
- documentation update.

## Issue 2 — create the authenticated fluid-closure bundle

**Deliverables**

- CSV;
- manifest;
- artifact SHA-256;
- provenance;
- loader;
- validation test.

## Issue 3 — add passive \(E/N\) diagnostics

**Deliverables**

- fields;
- reductions;
- metadata;
- proof of no dynamics change.

## Issue 4 — add field-dependent mobility

**Deliverables**

- cell mobility field;
- Picard reevaluation;
- face current tests;
- fixed-path reproduction.

## Issue 5 — add field-dependent attachment

**Deliverables**

- frequency field;
- cache bypass;
- exact integration;
- time-step convergence.

## Issue 6 — run the collapse validation campaign

**Deliverables**

- immutable run plan;
- coefficient branches;
- seed and resolution ladders;
- report at physical landmarks.

## Issue 7 — optional chemistry timescale report

**Deliverables**

- recombination times;
- detachment times;
- diffusion ratios;
- recommendation to enable or retain omission.

---

# 26. Review of the original headline finding

The original finding was:

> “The headline self-quenching result is controlled by the least mature physics component: the low-energy plasma closure.”

After the detailed re-check, a more accurate statement is:

> **The self-quenching result is controlled by a low-energy closure whose numerical conservation structure is strong but whose material coefficients are frozen near one reduced-field point. The repository overstates one low-field attachment factor and overlooks matching measured flux-velocity data in its cited 2024 source. An authenticated, table-driven \(E/N\)-dependent closure is still required, but the measured mobility and attachment changes partly cancel over much of the operating range. The final impact must therefore be established with coupled time-step, seed, and macroparticle convergence runs rather than by multiplying separate coefficient factors.**

This is more critical and more fair:

- it preserves the high-priority warning;
- it acknowledges the implementation's conservation strengths;
- it corrects the citation, velocity definition, and units;
- it does not predict an unrun result;
- it identifies a concrete, staged path to resolution.

---

# 27. Final priority list

## Must be completed before a strong self-quenching claim

1. Correct the 2024 source and coefficient reconstruction.
2. Add field-dependent flux mobility and attachment from one consistent data product.
3. Prove convergence of the attachment-field ordering.
4. Prove collapse-phase macroparticle convergence.
5. Add independent seed replicates.
6. Report coefficient uncertainty and realized \(E/N\) range.
7. Compare at physical landmarks rather than one arbitrary time.
8. Keep exact timing conditional on the quasi-electrostatic field approximation.

## Important but conditional

- direct face-centered coefficient evaluation;
- below-3-Td extension;
- temperature-dependent closure;
- humidity-dependent closure;
- recombination;
- detachment;
- electron diffusion;
- expanded ion chemistry.

## Not a substitute

- tighter multigrid tolerance;
- a single fixed-coefficient sensitivity point;
- a green unit-test suite;
- a comparison at one clock time;
- conservation ledgers alone;
- agreement with an all-physics Coleman-Dwyer comparison.

---

# 28. References

1. J. R. Dwyer, “The relativistic feedback discharge model of terrestrial gamma ray flashes,” *Journal of Geophysical Research: Space Physics* 117, A02308 (2012). [DOI 10.1029/2011JA017160](https://doi.org/10.1029/2011JA017160).

2. P. Gourbin and S. Celestin, “Self Consistent Modeling of Relativistic Runaway Electron Beams Giving Rise to Terrestrial Gamma-Rays Flashes,” *Journal of Geophysical Research: Space Physics* 129 (2024). [DOI 10.1029/2023JA032278](https://doi.org/10.1029/2023JA032278).

3. P. Gourbin and S. Celestin, “On the Self-Quenching of Relativistic Runaway Electron Avalanches Producing Terrestrial Gamma Ray Flashes,” *Geophysical Research Letters* 51 (2024). [DOI 10.1029/2023GL107488](https://doi.org/10.1029/2023GL107488).

4. J. de Urquijo, O. González-Magaña, E. Basurto, and A. M. Juárez, “Two- and three-body attachment, electron transport and ionisation in water-air mixtures,” *Journal of Physics D: Applied Physics* 57, 125205 (2024). [DOI 10.1088/1361-6463/ad164a](https://doi.org/10.1088/1361-6463/ad164a).

5. G. Ruiz-Vargas et al., “Electron drift velocities and longitudinal diffusion coefficients in air and water vapour-air mixtures,” *Journal of Physics D: Applied Physics* 43, 455201 (2010). [DOI 10.1088/0022-3727/43/45/455201](https://doi.org/10.1088/0022-3727/43/45/455201).

---

# 29. Verification record

The following were independently rechecked while preparing this guide:

- supplied bundle commit and relevant source paths;
- current production mobility and attachment values;
- exact-exponential attachment implementation;
- attachment cache key;
- face mobility, donor, number flux, and conductivity identity;
- physical face coefficient in the conductivity-Poisson operator;
- Picard ordering and confirmation solve;
- reaction-charge, continuity, current, and Gauss-law gates;
- production parser choices and canonical configuration;
- authorship and DOI of the 2024 swarm paper;
- the flux definition of the reported drift velocity;
- dry-air Table 2 drift values;
- dry-air Table 5 attachment values;
- the relation \(k_3=W_F\eta/N^2\);
- unit conversions to \(K_0\) and \(\nu_{3,0}\);
- reproduction of the present constants at approximately 10 Td;
- corrected low-field attachment-frequency ratios;
- partial cancellation in the local \(K_0/\nu_3\) diagnostic;
- Dwyer and Gourbin model-scope statements used in the review.

The following remain unverified because they require execution:

- compilation of the proposed snippets;
- GPU implementation details and performance;
- Picard convergence with the new coefficients;
- the realized fraction of production states below 3 Td;
- the size and sign of the final dynamic quench change;
- time-step convergence;
- seed-to-seed variance;
- collapse-phase macroparticle convergence;
- agreement with observed events.

Those items are explicitly assigned to the implementation and campaign phases above.
