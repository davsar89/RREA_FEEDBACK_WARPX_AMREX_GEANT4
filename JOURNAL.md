# Journal

Chronological record of campaigns. What the code *is* lives in `docs/`; this
file records what was tried, what it measured, and what was rejected, so a
later session does not repeat a dead end. Newest first.

Commit hashes quoted in entries up to and including 2026-11-10 belong to a
history that was squashed to ten dated commits on that day; they no longer
resolve and serve only as labels.

## 2026-12-18: Astra reviews the closure and restart work; fixes; the integrated C20 test starts

Why: GPT-6.3 Astra (high effort) reviewed `ba10a46` and `951d0b7`, the 10 ms readiness
changes; every claim was checked (`reviews/2026-12-18_astra_closure100*.md`, untracked).
It found the reaction update, density scaling and source transcriptions correct.

Confirmed and fixed (`0c274d8`):
- Restarts dropped every argument missing from the inheritance list: the checkpoint
  interval (the restart wrote no checkpoints), the transport RNG seed, the pulse size
  (1e9 became 1e12, which the schedule check refuses), macro counts and input tables.
  Each argument now resolves as explicit, then recorded, then default; the launch and the
  checkpoint-owned cutoff are never inherited. The inheritance also crashed on a run pulled
  from OLIVIA, whose `command_attempts/` stays behind (two driver tests had failed since
  `951d0b7`): it falls back to `command.json` and finds recorded inputs in this checkout.
  A pocket run's recorded E0 is the pockets' derived peak and is not inherited
  (`0c274d8` had made every pocket restart abort; caught before use, test added).
  The engine loads the regenerated table (a five-step closure100 launch from main).
- C&D plane diagnostics crashed (TypeError since `ba10a46`); the above-threshold search
  stopped at 16 km whatever the domain.
- Restarting `c20_k100` or `c20_lowe` met a spurious ambient-field change: their audits
  hold a key the current audit no longer computes.
- No table node sat at Morrow-Lowke's two-body zero (47.51 Td), so interpolation started
  attachment at 45 Td (+80% net loss at 47.5 Td). No effect below 45 Td; the C20 run
  peaked at 27.6 Td.
- The dry-air two-body pytest accepted zero (`pytest.approx` with `rel` alone keeps
  abs = 1e-12); the fit misses 180 Td by 4.15%.

Corrected in the documents:
- Detachment: Parkes' rate needs CO2 as third body, which gives 1 ms at 420 ppm, not µs.
  The conduction phase needs no clustering argument: bare-O2⁻ detachment (Pancheshnyi
  2013) is 0.35 s⁻¹ at 32 Td, adding 0.01% to the ion conductivity. At 45 Td the same
  bound is about 40%, so above 40 Td the missing negative-ion chemistry is open.
- The 1% H2O series is no bound on dry air (20% off the fit at 55 Td, 2.7x at 100 Td),
  and a 24% prompt O⁻ electron return at 100 Td would turn net loss into growth.
- The 50 keV cut is validated near 28 Td only. The study at 32 Td swaps regenerated
  bundles with `--transport-config`; the tracking cutoff stays below the hard threshold.
- The reversed pocket field reaches the walls (+10 kV/m at the C20 recording face).

Measured, not changed:
- PARMA's charged and photon budgets are separate: `c20_500us` schedules 100,000 of each
  per 0.4 ms interval, 500 events/µs, so 10 ms needs 5 M events (a 1.5 GB schedule CSV),
  twice the plan's figure.
- A failed launch's attempt record still sets what the next restart inherits: it is the
  latest stated command, and tying attempts to checkpoints would need an engine field.
- The positron N_eff of 8 at 119 µs makes a 10 ms run one realization of re-firing.
- The 29-node PARMA altitude grid spans 500 m on the 20 km domain (357 m before). Real
  PARMA at 250 m moves every column birth rate by at most 0.05% (0.6% with all grids
  doubled, the same on the old domain). Local photon births above 15 km differ by up to
  12% node to node, as at 357 m (10%): the derived profile itself undulates by about
  ±30% with a 2 km period at either spacing. Not pursued; the column rates are converged.
- The three-body join from the measured 30 Td node to Morrow-Lowke at 33 Td attaches
  6.4% more than Morrow-Lowke at 32 Td; the two differ by 20% at 30 Td, so it stays.
- The stored PARMA table's altitude span is not checked against the domain, but no
  restart can change the domain height: it is not an argument, and a restart takes the
  recorded one (16 km for records that predate it).
- The engine simplifications Astra lists (one exposure integral for both reaction
  transfers, no halo for the reaction frequencies, one binding check, no unused density
  argument) wait for the clean build after the integrated test.

Integrated test (plan item 8) started at 23:24 on the workstation as `c20_500us`: 1x8,
the closure100 engine with the code-identical snapshot `repo_916423b`, 504x504 cells over
6–20 km, 10 ns, 50k target, 1e9 pulse plus PARMA. Segment 1 runs to 0.4 ms, the restart
to 0.5 ms restates only what that snapshot's driver does not inherit, and `chk012000` is
kept by hard link for the conduction re-estimate. About 1.15 s/step at first.

## 2026-12-18: Round R14: one rank on a four-core machine; the production capture continues at 1x8

Why: in the C20 run at 80–120 µs one rank waited 74% of its time in `ValidateTransaction`,
and the 10 ms plan sizes the workstation test and the OLIVIA stages from s/step.

Method: epoch-break restarts of run copies on the workstation (i7-4790, 4 cores, 8
hardware threads). Every layout used all 8 threads: RREA loops take
`--transport-omp-threads`, AMReX stays serial. Mean s/step after the first five steps.

| Workload | 4x2 | 2x4 | 1x8 |
|---|---|---|---|
| C20 `c20_lowe` at 120 µs, `951d0b7`, 100 steps | 2.597 | 1.697 | 1.365 |
| Production mesh, `pockets_seed1e9` at 5 µs, `181bdb2`, 40 steps | 5.783 | 3.781 | 3.376 |

- The discharge column lives in one rank's boxes: at 4x2 the C20 ranks transported
  electrons for 1.2–88.5 s each and waited on average 140 of 266 s in `ValidateTransaction`.
  At 1x8 the serial AMReX work (`ReplayInto` 17.6 s, `Redistribute` 5.6 s) is 16% of
  141 s. On OLIVIA's 32 cores 1x32 was slowest (R11c), so the OLIVIA C20 layout comes
  from the devel benchmark, not from this round.
- Not run: 8x1 would oversubscribe the four cores; `max_grid_size` 32 has no rank
  imbalance left to fix at one rank, and a restart cannot change the BoxArray.
- The seven-grid production capture reproduced its six-grid first attempt exactly through
  8.25 µs: every reduced-CSV column at the 67 shared steps, the 34 shared frame weights
  and the particle moments. It then continues at 1x8 from `chk004000` (10 µs) with an
  epoch break (`restart_1x8.sh` on david-local): 4.05 s/step over its first 1000 steps
  against 5.51 s/step at 4x2 over the 250 steps before the switch. That is 1.36x (26% less
  wall time), short of the 1.71x of the replay from 5 µs; the difference was not profiled.
- `c20_lowe`, the C20 run repeated from t = 0 on the engine that records low-energy
  electrons, has the same reduced series as `c20_k100` at every sampled time;
  `e116_videos/pockets_seed1e9_c20_120us.mp4` is its render.

## 2026-12-18: Ion conduction re-arms the pocket field within 0.4 ms (estimate); 10 ms readiness

Why: a flickering gamma-ray flash means the first pulse fires again milliseconds later, so
a 10 ms pocket run must keep the full engine and contain the ms-scale processes. GPT-6.3
Astra reviewed readiness (`reviews/2026-12-18_astra_10ms_readiness*.md`, untracked); every
claim was checked.

Method (scoping estimate, not engine physics; script and outputs untracked in
`reviews/2026-12-18_10ms_conduction_estimate/`): from the C20 `c20_k100` state at 120 µs,
dρ/dt = -∇·(σE) with σ = e(μ₊n₊ + μ₋n₋), exact ion-ion pair loss, no new ionization; E is
the analytic pocket field plus an RZ finite-volume Poisson solution of the space charge, φ = 0
on the walls. Halving the step changes nothing. G is the C&D axis gain at 276 kV/m, a field
diagnostic, not the feedback factor.

| t (ms) | G, top 16 km | G, top 20 km | G, walls at 40 km, ground | max E/N (Td) |
|---|---|---|---|---|
| 0.12 | 9.70 | 9.66 | 9.65 | 27.6 |
| 0.29 | 10.90 | 10.82 | 10.81 | 29.8 |
| 0.57 | 11.87 | 11.66 | 11.63 | 31.2 |
| 1.4 | 12.97 | 12.57 | 12.52 | 31.7 |
| 2.7 | 13.59 | 12.83 | 12.76 | 31.2 |
| 10 | 13.79 | 11.80 | 11.70 | 28.9 |

- The field regains the first pulse's 10.93 e-folds at t = 0.26–0.40 ms for α_ii 1–3e-12
  m³/s and ion mobilities ±25%, while ions move only about 0.6 m in 10 ms; 6.2 and 7.7 C
  cross 12.4 and 13.3 km by 10 ms. Only the full engine can say whether this re-fires.
- For static fields the Silver-Müller walls act as conductors. A top at 16 km, 1.25 km above
  the upper pocket's centre, adds 2.1 e-folds by 10 ms; at 20 km the walls' effect is
  0.1, and the outer and bottom walls change G by less than 0.05.
- E/N stays at or below 32 Td: below the two-body attachment onset and the fields where
  detachment could matter, above the 28 Td where the 50 keV hard-secondary cut was validated.
- Negligible over 10 ms: ion diffusion (0.5 mm), air motion (0.1–0.5 m), gas heating,
  hydrometeor capture (0.8–8% of ions), storm charging (0.01 C), and detachment below about
  35 Td even for bare O2⁻. (Corrected by the entry above: the clustering argument first
  given here did not follow from its source.)
- Rejected at first, adopted after the second review (entry above): Morrow-Lowke's
  two-body zero at 47.5 Td as a table node. The 1% H2O value at 45 Td is not dry-air data.

Changed:
- Pocket runs span 6–20 km MSL (`charge_pocket_domain_height_m`), with the same cells:
  `n_cell_z` defaults to 2016, and C20 uses 504. Taper (E125, C&D) runs keep 6–16 km,
  because there a 20 km top lets the curl-free lateral fringe reach 1.8x threshold above
  16 km. The pocket audit passes on 6–20 km: one region, worst fringe 0.91x. Video frames
  keep 6–16 km.
- Restarts inherit what they do not restate from the newest attempt's resolved
  arguments, mesh and video size included (Astra: an omitted target on a C20 restart
  silently became 400k); since the second review, every argument but the launch. Runs recorded before this change restart in their 16 km
  domain. First contact (C20 mesh, 0-1.5 µs, restart restating no mesh argument): EM record
  496 x 488 cells from 222 m to 13.78 km, continuous at 10 ns; seven frames at 504 x 360
  over 6-16 km; PARMA top-face births at 20 km.
- α_ii 2e-12 → 1.5e-12 m³/s: Brasseur & Chatel (1983) on the run's NRLMSISE-00 profile
  gives 1.46–1.52e-12 over 11–14 km. In the estimate α_ii 1e-12 against 3e-12 moves G at
  10 ms by 1.4 e-folds.
- Electron closure to 100 Td with impact ionization (schema 4: the table holds W, D_L,
  D_T, η3/N², η2/N, α/N; the loader derives the frequencies). The fluid reaction solves
  dn_e/dt = S - (ν_att - ν_ion) n_e exactly; ionization adds n_e and n₊, attachment n₋.
  The unused constant detachment channel is gone. Plan deviation: the plan meant to
  replace Morrow-Lowke two-body attachment with a measured dry-air curve from de Urquijo
  2024 Figs. 6/9, but neither figure nor Table 4 has dry air below 120 Td. Morrow-Lowke
  A4/A5 stay, α/N (Morrow-Lowke) is added, and α - η matches the dry 120–180 Td column
  within 4.2% (pytest). The 1% H2O column differs by 3–20% over 55–80 Td, attaches from
  40–45 Td and is less attaching at 100 Td (-0.27 against -0.73e-19 cm²): a comparison
  series, not a bound on dry air. BOLSIG+ extended `n2_c_excitation.csv` to 100 Td (old rows unchanged).

## 2026-12-18: The C20 discharge reshapes the pocket field and stops itself (bcc9ce4)

Why: the supercritical k = 1.00 C20 run (entry below) was extended from its
80 µs checkpoint to 120 µs to see the quench about two days before the
production capture reaches it. Numbers to 115.7 µs; axis fields are the video's
first-radial-cell |E| with C&D e-folds at 276 kV/m.

- N≥1MeV grows by e every 9–10 µs to 3.6e16 at 80 µs, holds 3.5–4.5e16 to
  105 µs (peak 4.55e16 at 94 µs) and falls to 1.3e16 by 115 µs (e-folding
  10 µs). The closure's max E/N climbs from 17.2 to 27.0 Td, under the 60 Td
  limit.
- The field is reshaped, not removed: 10.9 e-folds on the axis become 9.8. The
  above-threshold length shrinks from 2.72 to 1.25 km while the peak rises from
  116 to 185 kV/m (2.6x threshold) at 12.2 km. The current leaves +2.3 C below the
  most-crossed plane, mostly at 12.3–13.1 km, and -2.3 C spread over
  13.1–14.8 km, so the field dies in the upper half of the runaway region and
  grows below it. The shorter region no longer
  sustains the feedback, and the discharge decays with most of the field in
  place: the currents drew 203 MJ, 6% of the 3.26 GJ in the domain.
- Charge: 2.34 C through the most-crossed plane at 13.1 km (98% fluid, 2%
  kinetic electrons), 10–90% of it between 78 and 107 µs, peak 122 kA at 94 µs.
  The charge moment change is -3.6 C km: low-energy electrons 91%, ions 7%,
  kinetic electrons 2%. That is 5.5% of a pocket's 42.5 C, against about 29 C
  for E125, at the low end of the plan's 2–7 C slender-column estimate. By the
  120 µs end: 2.41 C and -3.7 C km, with 26 kA still flowing through that plane.

Caveats: C20 amplitudes have differed from C10 by up to 50% (2026-11-25), and
the ion phase continues past 120 µs (27% of ∫M dt in E125). Plane currents use
the renderer's plane-current definition on `rrea_video/current_profile.csv`.

## 2026-12-18: The pocket design is supercritical; no charge pump (C20, bcc9ce4)

Why: the 1e9 production capture `pockets_seed1e9` (production mesh, david-local)
was to be pumped, charges raised step by step, if it showed no self-sustained
feedback; at production resolution its second and third generations were
10–17 h away. Scaling both charges by k adds 0.37 C&D e-folds per percent; the
ambient audit passes to k = 1.10 (±46.75 C, 128 kV/m, 14.6 e-folds, 360 MV
column span), |Er| reaches the local threshold beside the lower pocket from
k = 1.11, and reversed super-threshold cells appear by k = 1.20. C20 (504 x 360,
dt 10 ns, 50k-electron target, the configuration of the 2026-11-25 threshold)
ran the production seed, 1e9 x 1 MeV pulse plus PARMA, at k = 1.00 and 1.10:

| k | N≥1MeV gen-1 peak | trough | later |
|---|---|---|---|
| 1.00 | 1.77e13 at 10.5 µs | 1.55e12 at 14 µs | 1.43e14 at 26.5 µs, 3.1e14 at 37 µs, 9.4e14 at 46 µs |
| 1.10 | 7.0e14 at 11.5 µs | 1.06e14 at 14 µs | 2.0e16 at 26 µs (stopped) |

- The second population rises 3.5 µs after the gen-1 peak and crests at
  26.5 µs; a third crest follows at 37 µs. The modulation dies out (crest over
  the next minimum: 11, 1.27, 1.01), and from 30 µs N≥1MeV, low-energy
  electrons and ions e-fold together at 0.10–0.13/µs (8–10 µs).
- At k = 1.00 N e-folds at 0.4/µs over 16–23 µs and gen-2 crests near 8x gen-1,
  with n_e at most 3e11 m^-3 (relaxation about 1 ms): feedback, not screening,
  shapes the curve. At 46 µs n_e is at most 1.6e12 m^-3 (about 170 µs), the
  currents have drawn 0.94 MJ (3e-4) of the 3.3 GJ ambient energy in the
  domain, and the closure's max E/N is still 17.2 Td. At k = 1.10 n_e reaches
  4e13 m^-3 (about 7 µs) by 26 µs.

Conclusion: at its design charge the 0.25–0.5 km core is above the feedback
threshold, though only by a few percent of charge. The wide E125-shape geometry
gave gen-2/gen-1 = 0.026 and 0.153 at 5.8 and 7.0 e-folds, a trend that reaches
about 45 at 10.9; the compact core costs only a factor of about 5. Gen-2/gen-1
overstates the asymptotic factor (gen-1 starts on axis with the full gain): per
round it is about 2–3 (gen-3/gen-2 crest ratio 2.2; 0.1/µs over the 10 µs
crest spacing). ln γ falls by 0.13 per percent of charge between k = 1.10 and
1.00 (a floor: k = 1.10 was screening) and by 0.54 on the wide-geometry slope,
so the threshold lies roughly 1.5–8% below the design, and a pump step should
be 1–2%. The steady growth settles it: no pump is needed. n_e reached the
k = 1.10 density at 72–80 µs; the quench is the entry above. The production
capture continues at k = 1.00: it was paused
(SIGSTOP of its session, safe since the driver times only checkpoint rotation)
for the 1.5 h scan, resumed at step 604 and runs at 5.2 s/step, so its quench
is about two days away on david-local. Runs (untracked):
`~/rrea_local_build/pockets_runs/c20_k100` (workstation) and `c20_k110`
(david-local).

## 2026-12-18: Charge-pocket field and a local trial (main d3c44cb, be50669)

E125's runaway region is 5.4 km wide, and no taper narrows it: the curl-free
fringe of a narrow fade reaches 2.6–6.5 times the local threshold. The new
`--charge-pockets` mode takes the exact field of Gaussian charge clouds instead,
so the lateral extent is Poisson's. Design (`EFIELD_profile/charge_pockets_d4km_318MV.csv`):
+42.5 C at 14.75 km (σ 1.5 km) over −42.5 C at 10.75 km (σ 1.0 km), 318 MV
between centres, 116 kV/m on-axis peak at 12.2 km, 10.91 C&D e-folds at 276 kV/m
over 11.35–14.03 km, 17 Td at most, threshold contour 1.75 km. The field lines
diverge, so the multiplying core is 0.25–0.5 km: 8.0, 2.9 and 0.7 e-folds along
the lines from r = 0.25, 0.5 and 0.75 km. Rejected: d = 4.5–5 km. With E125-like
e-folds and the upper pocket in the domain, every such design has a reversed
super-threshold lobe above the upper pocket.

OLIVIA was under maintenance, so everything ran on david-local: clean production
RZ build, 29/29 RREA ctests (pocket faces and Gauss flux converge at second
order), pytest 154. Local trial, 400x288 mesh (25 m x 34.7 m), 1e9 x 1 MeV pulse
plus PARMA, 4 ranks x 2 threads, 50k-electron target, 2 µs then a restart to
5 µs:

- Pulse at 11.35–11.39 km, PARMA e± within 1.75 km (photons fill the domain by design).
- First frame: |E| matches the probe to 8e-4 of the peak; eps0 div E matches the
  analytic charge to 3e-4 inside, 1.7% on the top wall row (first-order wall faces).
- The restart needed no epoch break; growth per 125 ns runs 1.17–1.22 across it.
- N≥1MeV 5.7e8, 1.8e9, 8.1e9, 4.2e10, 2.1e11 at 1–5 µs: 1.62 e-folds/µs at
  3–5 µs, against v/λ = 1.68 from C&D at the 12.2 km peak (0.89c).
- Electrons carry 99.4–99.5% of the fluid moment; fluid, kinetic and positron
  moments sum to the Maxwell moment within 2.5e-4.

Also rejected: an unconditional reduced-CSV column (readers refuse a CSV that
starts mid-run, so continued E125-family captures would break; pocket captures
only), and the 3x3 video grid for seven maps (4x2 now). Next: the OLIVIA runs of
the plan, 1e9 to 30 µs and 1e12 staged to 30, 80 and 200 µs, once their CPU-hours
are approved (the 2026-12-13 captures averaged 1.45k CPU-h each).

## 2026-12-15: Bloat cleanup after a read-only audit

Retired: the CPU C&D planner (`submit_rrea_cd_campaign.py`; a case is now one
`submit_profiled_video.sh` capture, rerun guide) and the standalone optical
figure (the multiband figure is the one optical product). Removed: the
driver's closure E/N preflight (the engine aborts on any out-of-range cell
with the realized E/N), the deck's unused diag0/diag1 plotfiles and their empty
step-0 `diags/` dumps, duplicate radio validators, unused functions, flags and
JSON keys, and the R11--R13 notes the guide restated from this journal.
The radio observer geometry has one owner (`OBSERVERS`), the dipole projection
one helper. The multiband nadir irradiance now uses the fluence-conserving
arrival projection: same fluence, a sharper early pulse where the emission
centroid rises at about 0.86 c.

## 2026-12-15: E125 convergence campaign stopped, partial result

The ten 32-core captures of 2026-12-13 used 14,509 CPU-hours without an approved
budget, so the four still running were cancelled at 52 h with their analysis
and comparison jobs: dt at 176.4 µs, n800 at 146.1, n1600 at 80.6 and axial at
193.0 µs. Every run passed its current-moment peak (53–71 µs); n1600 had fallen
to 0.61 of it. Changes are relative to the mean of base, salt1 and salt2, whose
sample SDs are 6.2% (peak |M| = 5.10e8 A m), 6.5% (peak N≥1MeV) and 1.5% (∫|M|).

| Refinement | Peak \|M\| | Peak N≥1MeV | ∫\|M\|dt, 0–80.6 µs | Ground VLF fluence |
|---|---:|---:|---:|---:|
| dt 1.25 ns | +7.3% | +10.8% | +0.8% | not reduced |
| 800k / 1.6M macros | +7.2% / +2.6% | +14.5% / +2.3% | +7.0% / +5.4% | not reduced |
| material 0.04 / 0.02 | −11.5% / −15.7% | −12.8% / −18.0% | −0.1% / −6.0% | −9.9% / −24.0% |
| dr 2.5 m | +13.6% | +12.9% | +4.7% | +18.0% |
| dz 3.47 m | −10.1% | −12.0% | −5.2% | not reduced |

Only the timestep looks benign on every metric. Population, material targets and
mesh each move the pulse by 5–16% (VLF fluence up to 24%, 165 µs window), but
with three draws the 95% prediction interval for one run is ±5 SD, which no shift
exceeds, so their ranking is open. Ordered signals: material lowers the peak
monotonically; both larger populations raise the early moment (n800 peaks at
53 µs, control 67 ± 4). Across the draws the LF peak varies by 22% and 16.5 µs,
the VLF fluence by 3.2%, aircraft derivative peaks by <0.4%; 512 azimuths ≤4e-5.
Raw captures were deleted; the ten source series are in OLIVIA `runs/radio_e125_584f356_aqnI7Ij8`.

## 2026-12-13 — R13 radio reconstruction and E125 pulse campaign

The surface reducer now saves By, measures enclosed charge and evaluates
fixed fractional delays once. At time knots it takes the right slope (left at
the final sample). A 0.5 µs RMS Gaussian dipole through the native Maxwell
solver, recorder and reducer on a small domain gave peak-normalized waveform
errors of 0.072% ground and 0.095% aircraft in Eθ at production spacings,
0.019% and 0.029% at half spacings and timestep. On-axis Ez gave 4.28% and
1.78%. This tests prescribed currents.

OLIVIA 3336534, 12 threads, archived E125 720 µs record, 256 azimuths and
stride 4. Four alternating pairs against 584f356 on 128 samples starting
200 µs into each observer record. Median seconds/sample including staging
fell from 0.009012 to 0.007849 at ground and 0.008234 to 0.007437 at the
aircraft. With the shifted pass, 0.01786 to 0.01561 and 0.01678 to 0.01486.
The 37.4 GB scan took 23.8 s, geometry about 1 s per pass and initial Numba
startup 2.65/0.68 s. Combined peak RSS 7.35 GiB. In the full ground series
the knot convention changed Eθ by at most 4.85e-6 of peak and the LF and VLF
traces by less than 1.6e-7 of their respective peaks.

OLIVIA 3336612 compared the first 200 µs at 10 ns to 20/40 ns after a
321-tap, 5 MHz Kaiser FIR (beta 10) on the 2.5 ns surface samples. Maximum
40 ns changes were 0.0044% in ground peaks, 0.0013% in band fluences,
0.048% in aircraft peaks, 0.225% in derivatives and 20 ns in timing.
Ground + aircraft took 203/118/61 s plus 41 s of shared filtering for the
coarser cases. Keep 10 ns pending other discharges. Discarded 3336535, whose
temporary benchmark imported the wrong kernel. The production reducer ran
independently. At 100 µs the archived pulse gave 4.08 V/m VLF versus 14.67
at 720 µs, both 31.03 V/m LF. The 720 µs signed VLF/LF fluences were
14.87/21.68 µJ/m², with a 33 mC peak change of effective enclosed charge.

OLIVIA build 3336533 (584f356), 29/29 smokes locally and remotely. Ten
matched PARMA+pulse captures to 200 µs (odd jobs 3336651–3336669) vary
controller salt, timestep, material targets, population or one mesh spacing.
Even jobs reduce them and 3336671 compares windows. Job 3338681 exercised
the reduction on a 10 µs control where only pre-trigger ground samples were
available. The run scripts and compact outputs live in
`runs/radio_e125_584f356_aqnI7Ij8` on OLIVIA. The 200 µs window targets
the main pulse and cannot establish the full 3 kHz tail.

E90 controls 3336673/4, 100k resampled, signed ≥1 MeV plane multiplication
at 10 µs. The engineering cohort (0–2) gave 13.73 [13.58, 13.88] and the
confirmatory subset (100–105) 13.65 [13.53, 13.77] (95% Student t on log M).
References at 276 and 284 kV/m were 12.485 and 8.281. These are early
multiplication checks. Full-pulse convergence remains open.

## 2026-12-13 — Charged work at events, restart integrity and C&D grouping

The physical energy along each frozen leg now follows K(u) = K0 + u(W − D).
The analytic cutoff replaces the bisection and the corrections to split energy.
For a 1 MeV electron moving up in Ez = −125 kV/m, density ratio 0.25, dt 2.5 ns,
seed 918273, step 42, particle 16967543, the old brems photon plus losses exceeded
K0 + work by 4590.70 eV. The new photon carries 1001221.98 eV and losses account
for 1189.87 eV with 2411.86 eV of work. Maximum relative residual over 36 selected
histories (two keys, 1 and 5 MeV, both field signs and zero, three dt) was 1.9e−16.

Local CPU diagnostics on a 32 × 128 mesh, 10 µs, realization IDs 0–2, unit weights,
128 seeds at E90 and 24 at E105. M is geometric mean signed ≥1 MeV plane multiplication.
The other columns are arithmetic means per injected seed. Deposition uses W_air times
the recorded pair source. C&D references between the measured planes at 276 / 284 kV/m
are 12.254 / 8.259 and 315.59 / 188.72, respectively.

| Field | Engine | dt (ns) | M | Deposition (MeV) | Photons created |
|---|---|---:|---:|---:|---:|
| E90 | 0fd52c1 | 2.5 | 13.281 | 823.0 | 53.23 |
| E90 | revised | 2.5 | 13.229 | 817.4 | 52.32 |
| E90 | revised | 1.25 | 12.061 | 763.3 | 49.36 |
| E90 | revised | 0.625 | 12.089 | 770.3 | 49.61 |
| E105 | 0fd52c1 | 2.5 | 389.61 | 19598 | 1275 |
| E105 | revised | 2.5 | 325.03 | 16607 | 1085 |
| E105 | revised | 1.25 | 347.64 | 17461 | 1134 |
| E105 | revised | 0.625 | 373.32 | 17871 | 1170 |

Paired revised / prior M at 2.5 ns (95% Student-t intervals on log ratios) was
0.996 [0.979, 1.013] at E90 and 0.834 [0.450, 1.548] at E105. In the latter,
one pair rose and two fell. All six histories gave 54.3–55.5 MeV deposited and
3.51–3.61 photons created per net downstream crossing. The 1.25 / 0.625 ns M
ratios were 0.998 [0.758, 1.313] and 0.931 [0.421, 2.059]. These diagnostics
cannot establish production convergence. Sampled material continuity stayed
within 1.31e−15 relative on the revised engine.

Two E90 field shapes on a separate 32 × 64 mesh now give separate reference
pairs (12.003 / 8.200 and 9.849 / 6.729). Fresh captures have distinct case IDs.
Verified refusal of foreign checkpoints and undeclared cutoff changes before
trimming, legacy continuation, mixed-epoch rollback, relocation and 1→2→1 MPI
restarts. Both PARMA scenarios retained their seed prefixes across E105→E110.
Two legacy runs with the same case name but 80 and 100 injected seeds exposed
a late abort after trimming. Comparing the accompanying schedules rejected the
swap before either run changed, and the relocated original resumed correctly.
Full local WarpX RZ build, 29 native checks and 146 Python tests passed.
Relative to 0fd52c1, production source fell by 169 lines and tests grew by 81.

## 2026-12-12: Triplet final states close four-momentum between bank energies

Why: a Geant4 triplet record (gamma + e -> e+ e- e-) replayed at a photon energy k off
its bank energy k0 kept its directions and kinetic fractions, which closes energy but
not momentum: median 36-90 keV/c between banks, up to 82 keV/c at 7.071 MeV, against
0.01-0.03 eV/c on the banks themselves (Astra #6). `RreaTripletAtPhotonEnergy` boosts
the record to its centre-of-momentum frame, scales the three momenta by one factor
(Newton on the lab energy k + m) and boosts back: 0.022 eV/c at most at 7.071 MeV,
energy to 1e-8 eV. Between the 5 and 10 MeV banks the slowest lepton is above 100 keV
in 0.596 of triplets instead of 0.616 (0.848 -> 0.779 from the 5 MeV bank, 0.384 ->
0.413 from the 10 MeV one). Nuclear conversion is unchanged (the nucleus takes the
recoil). Paid for by deleting checks the loader or sampler already owns (channel,
phase space, lepton topology, empty block) and the ulp-level closure repair: a rounding
excess is scaled away and the remainder deposited. Production -21 lines, test +19.
ctest 29/29 (the new check fails at 81.9 keV/c without the remap); fixtures and a
200-seed C&D capture (3 nuclear pairs, no triplets) are unchanged.

## 2026-12-12: General Astra review of 789dbe7: verified fixes, net -19 code lines

GPT-6.3 Astra (xhigh) reviewed the whole tree; every claim was rechecked in the source.
Production code -30 lines, tests +11.
- *Fixed*: a history ending mid-chord (drag stop, in-flight annihilation) booked its
  Strang-split energy, off by (1/2 - f) W (e.g. 107 eV on a 2 keV positron); it now
  books `PhysicalEnergyOnKickedChord` at f. The new smoke case (20 keV electron, 10 kV/m)
  missed K0 + work-to-stop by 0.94 eV before the fix; a 200-seed C&D capture moved by
  +2e-7 in transport loss and -4.4e-5 in positron loss, counts unchanged. Lifetime
  ion-pair totals are Kahan-summed (a plain sum near 1e24 drops each 1e6-pair deposit);
  the carry is not checkpointed, so a restart differs by one ulp. A restart refuses an
  ambient field (profile, E0, density) other than the stored `ambient_field_audit.json`,
  which now holds the axial field and threshold samples (its extrema alone missed a
  10 % edit at 6.0-6.5 km); `--restart-epoch-break` declares the change. A rollback
  renames later `chkNNNNNN` to `*.discarded_by_<step>_<pid>`, so `auto` and rotation
  no longer pick a discarded trajectory. A restart drops completion markers and derived
  products (also the band series and `ion_current_rows.npz`) only after every check
  passes, and requires `rrea_reduced.csv`; the per-frame step comparison moved into the
  trim plan (net -27 lines). The renderer finds the five v4 grids by name (a misspelt name
  drew the positron grid as |E|); the EFCM low-pass runs at the resolved band, not 5 MHz
  (on 125 ns samples the FFT filter leaked a 14.4 % impulse precursor). Dead `length_m`
  and a one-pass k loop removed; four wrong sentences corrected.
- *Declined*: excluding photons from the continuity floor (a mid-step pair conversion
  moves charge at photon weight, `RreaAmrexAdvance.H`); optical boxcar vs altitude
  (< 7e-6 of the fluorescence), duplicate C&D plane indices (corrupt files only), pulse
  paraboloid (window 0 by default), LIP record-end level. Open: triplet momentum after
  bank interpolation (43.8 keV/c at 7.07 MeV, about 6 mrad).
- *Checks*: incremental production RZ build, ctest 29/29, pytest 140/140; fixtures equal
  to the baseline but for one-ulp pair totals. On 2 ranks a restart from `chk000200`
  with later checkpoints present renamed them and reproduced frames, moments and plane
  flux byte for byte; a changed E0 or profile was refused with no file modified and
  accepted under an epoch break; a stream mismatch was refused with no file modified.

## 2026-12-12: PARMA source table V8 stores and checks the atmospheric depth

Why: the restart cache check compared node density ratios only, but PARMA is
queried at the depth X(z) of the column above each node, which also depends on rho
between nodes, rho above the domain and T_top (Astra R12 #8). V8 tables store that
depth and a restart re-derives it from the profile (rel 1e-12). A 10 K warmer
profile top moves X by 2.80 g/cm^2 everywhere (2.5 % at the 16 km domain top) and
leaves every node ratio unchanged; it is now refused. V7 tables still load and keep
the ratio-only check. A fresh PARMA query (14 s) wrote V8 and its restart reloaded
it identically; pytest 140/140. Code +10 lines, test +13.

## 2026-12-12: R12 follow-up: verified Astra findings, net -11 code lines

Why: every claim of the GPT-6.3 Astra review of R12 was rechecked in the source; the
fixes keep the code line count non-increasing (17 files, +104/-115, tests +11).
- *Fixed*: the optical (and radio) readers accepted a reduced CSV restarted after a
  schema archive, inventing a mid-run (0,0) origin; `dedup_reduced_rows_by_step` now
  requires the run's first interval. Legacy `RREACR1` creation maps (history offset
  unknown, restore truncated the history) are rejected. An out-of-bounds write in
  `ElectronCreationMap::Add`, uint64 overflow in substep counts (one `capped_substeps`
  replaces two helpers), the radial clip missing exits from the outer wall (f = 0,
  tangency), a Replicated NaN passing the rank-state fold, and trailing bytes in the
  Maxwell state are fixed. Completion and radio outputs are invalidated before the
  restart trim, by exact name (a user's `rrea_em_off_axis_notes.txt` survives).
  `pull-capture` removes local sidecars absent remotely. One within-support comparator.
- *Declined or deferred* (no plausible production failure, or adds lines): node
  interpolation of interval rates (a 62.5 ns resolution effect under the 1 us boxcar),
  identical cross-rank corruption of counters/cursors, foreign-checkpoint dt, MPI count
  narrowing, unchecked stream close, `out_times`/NaN-time/irradiance input guards, C&D
  row-version checks, standalone-API layout checks (the PARMA depth check followed in V8).
- *Checks*: incremental production RZ build, `ctest -R '^rrea_'` 29/29, pytest 140/140,
  the four WarpX fixture CSVs bit-identical to R12. A 200-seed C&D capture restarted
  from `chk000200` on 2 ranks reproduced the uninterrupted run bit-for-bit (reduced CSV,
  video stream); on 1 rank (epoch break) it kept the frame prefix byte-identical, held
  continuity at 9e-17 and differed statistically (pairs -1.7 %), as a layout change does.

## 2026-12-12: Round R12 — Review fixes, transport/fluid cleanup, and radio O8+O9

Why: resolve the verified correctness, fail-closed restart, and physics-observable
defects identified by the independent GPT-6.3 Astra (`xhigh`) and Claude Opus 5.5
(`max`) reviews of `ef95254`, while landing the remaining profile-gated CPU and
radio optimizations without bloating the codebase (**$-7$ production LOC** across
33 files: $+444/-451$; $+130$ total LOC including 6 expanded test suites).

**Phases 1--3 (`2d52788`): fail-closed correctness, observables, and cleanup.**
- *Checkpoint & restart integrity*: removed the `saved_nprocs == nprocs` bypass
  so replicated rank-state consistency (`RreaFoldRankStateRow`) runs
  unconditionally; validated seed/video cursors against loaded schedules,
  required finite positive `ambient_charge_scale` on v3, aborted on late
  `ReadCheckpoint`, and checked `flush()`/`close()` on all four checkpoint
  writers. Driver restart checks now verify stored C&D plane `altitude_m` and
  `plane_index`, enforce matching `--dt-s`, run `trim_restart_capture` before
  rewriting audit/schedule artifacts, and invalidate stale `rrea_em_observer_*`
  and `rrea_em_{on,off}_axis*` outputs on relaunch. PARMA cache validation now
  verifies stored `density_ratio` against the requested profile.
- *Physics & fail-closed guards*: booked subcutoff photon energy into
  `photon_local_deposit_energy_eV`; subtracted the engine's exact scaled
  cell-centered ambient $E_z$ on C&D planes (deleting `EvaluateBackgroundEz`);
  prepended the implicit $(t=0,\mathrm{cum}=0)$ origin in optical
  `load_reduced()` to recover the first interval without rate inflation, and
  replaced instantaneous optical arrival mapping with vectorized
  fluence-conserving interval-overlap `free_space_arrival_irradiance`; rejected
  negative attachment/detachment frequencies, `margin < 1` on Maxwell records,
  late-start `rrea_em_boundary.bin`, null `density_ratio` closure cache hits,
  and cleared `m_jz_fluid_average` on non-diagnostic steps; returned $+\infty$
  Gauss residual when scale is zero; gated `RREA_HOST_OMP_*` on
  `!RREA_USE_CUDA && _OPENMP && AMREX_USE_OMP` with `<AMReX_Config.H>` included.
- *Dead-code deletions*: removed `selected_material_subcycles`,
  `max_uniform_subcycle_density_path_m`, `m_restored_from_checkpoint`,
  redundant substep `ComputeConductivity`, redundant crossing vector copies,
  and obsolete `invalidated`/`repositioned` log flags.

**Phase 4 (`2d52788`): profile-gated simulation & radio optimizations.**
- *Simulation (R12a)*: added `ClipRzTransportPathCartesian` with an interior
  convexity fast path across all three hot transport callers (O1); added a
  single-cell fast path and reusable cuts buffer to `RreaSegmentDepositionRZ.H`
  (O2); deleted `RreaEventAccumulator::m_scratch`, `FoldScratchIntoFields`,
  `m_local_fab_routes`, and two unused post-normalize `FillBoundary` calls in
  favor of direct cached `Array4` deposits + $O(1)$ `m_cell_route` (O3, with
  `GpuSynchronize()` moved after `setVal(0)` in `Reset()`); made
  `m_density_ratio_field` 1-grow-cell filled once and deleted
  `m_transport_den_g` plus its 3$\times$/step copy/`FillBoundary` calls (O6);
  replaced `maximum_represented_charge_e` with a single-pass `ReduceRealMax`
  (CR1); moved owned thinning slices by value and skipped sorting when already
  sorted (O7).
- *Same-node paired OLIVIA E130 $4\times8$ replay (`3326838`, `c1-2`, 32 EPYC 9745
  cores, `0f26b8b` vs `2d52788`, 400 steps from `chk001000`)*:
  - Steps 1006--1280 ($n=275$): `0.9923` $\to$ **`0.9137 s/step`** (**$1.086\times$**, $-7.93\%$).
  - Steps 1006--1400 ($n=395$): `0.9887` $\to$ **`0.9151 s/step`** (**$1.080\times$**, $-7.45\%$; total `398.5` $\to$ `369.1 s`, RSS `6.09` $\to$ `6.00 GiB`, $\sim3.3$ billing hr/$\mu$s on `c1-2`).
  - TinyProfiler max-rank reductions: `ElectronTransport` `103.10` $\to$ `92.87 s` ($-10.23$ s), `PositronTransport` `65.98` $\to$ `59.81 s` ($-6.17$ s), `PhotonTransport` `16.18` $\to$ `11.40 s` ($-4.78$ s, $-29.5\%$), `ValidateTransaction` barrier wait `152.20` $\to$ `137.70 s` ($-14.50$ s), `FillBoundary_{finish,nowait}` `21.54` $\to$ `15.18 s` ($-6.36$ s), `ApplyExplicitCarrierTransport` `6.24` $\to$ `4.99 s` ($-1.26$ s), `ComputeConductivity` `0.92` $\to$ `0.28 s` ($-69\%$), `EventSync` `1.76` $\to$ `1.24 s` ($-30\%$).
  - Step-1400 parity vs `0f26b8b`: exact `photon_macro_count` ($2{,}136{,}411$) and `positron_macro_count` ($201{,}583$), max physical observable relative diff $3.25\times10^{-11}$ (`N_kinetic_e_real` $2.93\times10^{-12}$, `maxwell_jz_moment_A_m` $1.71\times10^{-13}$), charge continuity $2.81\times10^{-16}$.
- *Coleman--Dwyer external anchor (`3326835`, `2d52788`, $4\times8$, `c1-2`)*:
  full-resolution 10 $\mu$s thinned E90 finished in **22.9 min** (vs 25.9 min on
  R11 `3319224`, 5.6 GiB RSS, continuity $7.14\times10^{-17}$, energy residual
  $-1.66\times10^{-17}$ J, max plane perturbation $1.92\times10^{-11}$):
  $M(\ge 1\text{ MeV}) = 13.6830$, $M/M_{276} = 1.0960$, $M/M_{284} = 1.6523$
  (matching R11 `13.6830` to all 4 decimals, and stored unit-weight
  $13.677\pm0.111$ and thinned $13.721\pm0.058$ anchors).
- *Radio reduction (R12b--c, `compute_rrea_em_radio.py`, O8+O9)*:
  preallocated slab staging arrays in-place (eliminating 7 concat lists + 2
  `column_stack` copies, O9), added $O(N)$ reverse-cumulative-min dedup, and
  reused the coarse $N$-node pass in `--convergence-check` via a half-shifted
  $N$-node pass $Q_{2N} = \tfrac12(Q_N + Q_N^{\mathrm{shift}})$ (O8). Same-node
  paired OLIVIA benchmark (`3326898`, `c1-2`, 12 threads, 6 alternating pairs,
  two 128-sample active windows on the $1992\times1424$ E125 record, stride 4,
  256 azimuth nodes):
  - Single-pass (O9): ground `0.019932` $\to$ **`0.015237 s/sample`** (**$1.307\times$**, 95% CI `[1.205, 1.419]`, max rel diff $3.1\times10^{-15}$); aircraft `0.018437` $\to$ **`0.014513 s/sample`** (**$1.271\times$**, 95% CI `[1.214, 1.332]`, max rel diff $3.7\times10^{-16}$).
  - `--convergence-check` (O8+O9): ground `0.049556` $\to$ **`0.031647 s/sample`** (**$1.566\times$**, 95% CI `[1.510, 1.624]`, fine-pass rel diff $E \le 6.7\times10^{-13}$, $B \le 6.2\times10^{-14}$); aircraft `0.043485` $\to$ **`0.028870 s/sample`** (**$1.507\times$**, 95% CI `[1.400, 1.622]`, fine-pass rel diff $E \le 1.2\times10^{-13}$, $B \le 1.5\times10^{-13}$).

**Checks.** Clean local WarpX RZ Release build (0 new warnings) + `ctest -R '^rrea_'`
29/29 (including new subcutoff photon ledger and negative reaction-rate pins;
the `OMP_NUM_THREADS=1` + `rrea.transport_omp_threads=4` CTest only checks the
continuity fixture's pass token, the fixture bypasses kinetic transport, and its
bit-for-bit CSV parity with the serial run was a one-off manual comparison),
live 2-rank checkpoint restore & corruption-abort checks, OLIVIA LTO build
`3326809` 29/29, Python `pytest` 140/140. Temporary OLIVIA `scratch_perf_r12_*`
directories deleted after recording results.

## 2026-12-10--11: Round R11 — CPU performance, layout retune, and radio folding

Why: cut OLIVIA CPU cost per microsecond and offline radio reduction time
without bloating the codebase or touching the pinned WarpX/AMReX forks.
All production edits stayed net negative in source lines (**$-64$ LOC** across
production C++/Python; $+3$ LOC total including a 67-line radio parity test).

**Stage 0+1 (R11a, `ce03ba1`, net $-120$ LOC).**
Added fine-grained `ABLASTR_PROFILE` scopes to transport, secondary commit, and
population control. Eliminated WarpX's discarded particle push and field gather
by enforcing `do_not_push=1` (all species) and `do_not_gather=1` (charged
species), deleting `RreaFieldHandoff.H`, `CopyAdaptersToWarpXFields`,
`m_native_er`/`m_native_ez`, and all six `rrea_prev_*` runtime particle
attributes (checkpoint handoff version bumped to
`rrea_owned_push_order1_event_deposition_v3`, failing closed on legacy v2).
Gated per-substep Maxwell energy/Poynting/Gauss/fluid-$J_z$-allreduce work to
diagnostic steps (49/50 steps skip the third `ez_faces` allreduce block and
energy scans; `VerifyMaterialContinuity` stays unconditional). Cached
step-start closure fields across steps, omitted the unused production
segment-$\rho$ allocation (~23 MB/rank), short-circuited `state_policy_at`
above `hard_threshold_eV`, and precomputed conditional-CDF trapezoid means in
`BuildKineticStorage()`.
- OLIVIA E130 PARMA+pulse ($2000\times1440$, 64-cell boxes, $\Delta t=2.5$ ns,
  $8\times4$, 32 CPUs): steps 1006--1280 dropped from `2.2629` (`b8a8016`,
  job `3316219`, 10.4 GiB) to `2.0596 s/step` (`ce03ba1`, job `3316214`,
  9.9 GiB; **$1.099\times$**, step-1250 bulk parity $2.5\times10^{-12}$,
  continuity $1.2\times10^{-15}$).
- Stage 0 profiling showed 55% of electrons, 73% of photons, and 90% of
  positrons sat in a single $64\times64$ box (`box 384`), capping $8\times4$ at
  29% CPU utilization while unthreaded fluid/Maxwell loops blocked rank-count
  reduction.

**Stage 2+3 (R11b--c, `0f26b8b`).**
Replaced linear `m_local_fab_routes` scans in `RreaEventAccumulator` with an
$O(1)$ 2D `m_cell_route` table (preserving exact grown-box precedence) plus
`AddIonizationPair`. Flattened `(tile, chunk)` across all tiles in
`TransportSpecies` (bitwise identical). Parallelized read-only
`ValidateTransaction` loops. Enabled scoped host OpenMP (`defined(_OPENMP)`
under `!RREA_USE_CUDA`) driven by `rrea.transport_omp_threads` across CPU
`GpuFor2D`/`GpuFor`/`GpuMax` and disjoint-tile fluid/Maxwell `MFIter` loops
(using `HostDevice::Atomic::Add` only on shared box-boundary faces in
`face_to_full_vector`; verified bitwise-identical CSV between 1 and 8 threads).
Dropped the redundant commit-level `Redistribute` in `RreaSecondaryCommit`.

OLIVIA 400-step mature replay from the common `chk001000` checkpoint (457k e-,
1.27M $\gamma$, 181k e+, 32 EPYC 9745 cores):

| Engine / layout | Steps 1006--1280 | Steps 1006--1400 | vs `b8a8016` $8\times4$ | Peak RSS | Billing hr/$\mu$s |
|---|---:|---:|---:|---:|---:|
| `b8a8016` $8\times4$ (`3316219`) | 2.2629 s/step | 2.2466* s/step | $1.00\times$ | 10.4 GiB | ~8.0 |
| `ce03ba1` $8\times4$ (`3316214`) | 2.0596 s/step | 1.9588 s/step | $1.10\times$ | 9.9 GiB | ~7.0 |
| `0f26b8b` $8\times4$ (`3316748`) | 1.4912 s/step | 1.4495 s/step | $1.52\times$ | 10.1 GiB | ~5.2 |
| `0f26b8b` $4\times8$ (`3319039`) | **1.1027 s/step** | **1.0749 s/step** | **$2.05\times$** | **6.8 GiB** | **~3.9** |
| `0f26b8b` $2\times16$ (`3316746`) | 1.3366 s/step | 1.3516 s/step | $1.69\times$ | 5.2 GiB | ~4.8 |
| `0f26b8b` $1\times32$ (`3316745`) | 3.0026 s/step | 3.0138 s/step | $0.75\times$ | 4.6 GiB | ~10.8 |

*`b8a8016` hit its 45 min walltime at step 1297 ($n=292$). All `0f26b8b` layouts
kept charge continuity $\le 2.26\times10^{-16}$ and step-1400 observables within
$<0.9\%$ realization scatter. At $1\times32$, AMReX's `OMP_NUM_THREADS=1`
`Redistribute` (279 s) and `FillBoundary`/`setVal`/`Copy` (217 s) plus serial
`ReplayInto` (226 s) serialize on one rank; $4\times8$ sits at the unimodal
optimum (8 threads inside one Zen 5 L3 CCX, 4 ranks splitting serial work).
Updated `config/rrea_defaults.json` `olivia_layout` from $8\times4$ to
$4\times8$.

**Coleman--Dwyer external anchor (`3319224`, `0f26b8b`, $4\times8$).**
Full-resolution E90 ($2000\times1440$, $\Delta t=2.5$ ns, 10 $\mu$s, 100k seeds,
thinned target 100k, 25.9 min, 4.3 GiB RSS, continuity $8.57\times10^{-17}$,
energy residual $-2.52\times10^{-17}$ J):
$M(\ge 1\text{ MeV}) = 13.6830$, $M/M_{276} = 1.0960$, $M/M_{284} = 1.6523$
(against stored unit-weight $13.677\pm0.111$ and thinned $13.721\pm0.058$).

**Stage 4 radio reduction (R11d, `compute_rrea_em_radio.py`).**
Folded $\pm\phi$ reflection symmetry onto $[0,\pi]$ ($N/2+1$ nodes with weights
`[1,2,...,2,1]`) and trimmed odd zero TM components $(E_y,B_x,B_z)$ to the
three surviving components $(E_x,E_z,B_y)$. Paired OLIVIA benchmark (`3316675`,
12 threads, six alternating pairs on 256-sample mid+end windows of the
$1992\times1424$ E125 record, including slab staging):
- Ground (100 km, 0 km MSL): `0.017376` $\to$ `0.013020 s/sample` (**$1.334\times$**,
  95% CI `[1.282, 1.389]`, max TM relative diff $1.1\times10^{-12}$, odd null
  $1.5\times10^{-16}$).
- Aircraft (5 km, 20 km MSL): `0.016158` $\to$ `0.012207 s/sample` (**$1.323\times$**,
  95% CI `[1.276, 1.373]`, max TM relative diff $2.5\times10^{-13}$, odd null
  $6.2\times10^{-18}$).
- Peak RSS fell from 11.6 to 6.5 GiB ($-44\%$); in-memory kernel speedup
  $1.89\times$.

**Checks.** Local clean WarpX RZ build + `ctest -R '^rrea_'` 28/28, OLIVIA LTO
build `3316658` 28/28, Python `pytest` 124/124 (plus optical suite untouched).
Temporary OLIVIA `scratch_perf_*` directories removed after recording results.

## 2026-11-25: Multi-pulse search with storm charging (OLIVIA, C20)

Why: find an FGF-like multi-pulse regime cheaply. Exe b8a8016, C20 (504 x
360 cells of 19.7 m x 27.8 m, dt 10 ns, electron target 50k), PARMA seeding,
single realizations unless stated.

**C20 qualification.** C&D E90 with resampling allowed, three realizations:
M = 13.70 (95% CI 13.55--13.84) against the 13.68 anchor. In the E125 pulse
the peak times match C10 and a 12.5k target, but C10's first and second
N>=1MeV peaks are 18% lower and 50% higher: C20 is fit for timing and
topology, not discharge amplitudes. C&D needs a target of at least 40,001
(electron ceiling 2.5 x target against 100k seeds).

**Feedback threshold.** In C&D impulse runs to 60 us the generation-2 to
generation-1 peak ratio of N>=1MeV is < 0.009 at E100, 0.026 at E105 and 0.153
at E110 (gen-3/gen-2 0.147). ln(ratio) extrapolates to 113--115 kV/m in the
default geometry. At E110 a PARMA column glows at 3--7e9 without running away.

**10 km domain: one pulse at every charging rate.** From E110 at 1e5, 3e4
and 1e4 A (`fgf_e110_i1e5`, `fgf_e110_i3e4_hr`, `fgf_e110_i1e4_hr`) the
runaway onset falls (s = 1.157, 1.11, 1.083) and the N>=1MeV peak drops
(5.4e17, about 2e17, 1e17), but every crossing collapses the 12.5--13 km band
to 40--57 kV/m, below the local RREA threshold (about 61). The lateral fringe
reaches threshold at E0 x s of about 130 kV/m (s <= 1.18), short of the
s = 1.22 a refire would need. With charging stopped at 210 us
(`fgf_e110_i1e5_hold`, to 500 us) N>=1MeV decays to the PARMA background
(3--10e9) by 340 us. The collapsed band relaxes with tau = 300--390 us (its
ions, about 1e11 m^-3, recombine over seconds); a one-cell conduction
enhancement below it (E/E_th 2.56) never fires.

**15 km domain** (`fgf_r15_e110_i225k`, jobs 3164757 and 3166714, 760 x 360
cells, taper 3--15 km, 2.25e5 A for the same ds/dt as i1e5, PARMA radius 10
km with 331k macros, to 875 us at s = 1.748). It ran from an OLIVIA-side copy,
`runs/fgf_keep/repo_r15km` (b8a8016 with only `domain_radius_m = 15000`),
where the fringe stays at 0.54 of threshold per unit s, so s can reach 1.75.
Five pulses (N>=1MeV from the 0.5 us CSV rows; the pulses are spiky and 1 us
sampling understates them):

| Pulse | Peak | t (us) | s | Next trough | t (us) | s |
|---|---|---|---|---|---|---|
| 1 | 1.2e18 | 195.5 | 1.167 | 7.3e15 | 295 | 1.252 |
| 2 | 9.5e17 | 420 | 1.359 | 1.5e16 | 460 | 1.393 |
| 3 | 9.3e17 | 549 | 1.469 | 4.6e15 | 614.5 | 1.525 |
| 4 | 8.9e17 | 706.5 | 1.604 | 1.5e16 | 763.5 | 1.653 |
| 5 | 7.6e17 | 869 | 1.743 | run end | | |

- Pulse 1 is one extended discharge (above 1e17 from 170 to 241 us, with 2x
  ripple at 8--20 us). It collapses 12.25--13.25 km and spreads outward as a
  front that stalls near the feedback radius, 6.4--6.5 km, where
  E0 x s x taper(r) = 113--115 kV/m.
- The later pulses fire in the layer below (11--12 km) at r = 3.5--6.5 km,
  moving down: the column-max E/E_th goes from 2.19 at 11.7 km (358 us) to
  2.82 at 11.0 km (869 us), about 30 Td, inside the 60 Td closure table.
  Pulse 5 starts in the core (0--2.5 km).
- The troughs are 40--200x below the peaks but stay about six decades above
  the PARMA background. Each cycle takes ds = 0.13--0.14 (34--37 C; 150--165
  us at this current).

**Charging, not conduction, re-arms the layer.** The control
`fgf_r15_e110_i225k_hold` restarts chk025000 (250 us) with I = 0; N>=1MeV
decays monotonically to 5.3e10 at 555 us. Conduction raises the bottom of
the 11--12 km layer (+5 kV/m from 300 to 550 us) but erodes its top
(12.0--12.25 km falls to E/E_th 1.01), so at 550 us the layer is still below
the charged run's at 330 us, just before pulse 2. Charging raises the whole
layer and keeps its top supercritical.

**Seed check.** `fgf_r15_e110_i225k_salt1` (chk025000, controller salt 1
against 0) was stopped at 346 us: its trough (8.9e15 at 291.5 us, against
7.3e15 at 295) and the rise into pulse 2 repeat. No C10 repeat was run.

**Conclusion.** The charged column is a relaxation oscillator: each pulse
drains about the charge the generator supplies per cycle, and pulsing goes on
as long as the charging does. At a real 1 A a cycle takes at least 34--37 s
(more, since residual ion conduction leaks current between pulses): flash
spacing, not FGF spacing (ms). Over such an interval the glow decays to the
background (the control fell four decades in 300 us), so each pulse would
restart from cosmic-ray seeding as a separate discharge; the shallow troughs
here come from the compressed current. Figures (local products, untracked):
`e110_videos/multipulse_N1MeV.png` (log) and `multipulse_N1MeV_linear.png`.

**Operational.** A restart may not stop before the copied video schedule, so
branches from chk025000 kept the 875 us stop and were cancelled by hand. The
controller salt is not checked on restart. Checkpoints worth keeping are in
`runs/fgf_keep/` (R15 chk025000; i1e5 at 80 and 100 us). The driver's restart
trim wrote CRLF rows ahead of the engine's LF rows (fixed).

## 2026-11-24: Optional storm charging current; first coarse-mesh timing

Why: every run so far gives one pulse, and nothing recharges the fixed
ambient after a discharge. `--charging-current-A` (default 0) scales the
ambient as s = 1 + I t/Q0 (architecture guide, imposed-background section).

**Checks.** ctest 28/28, with the new advance-smoke case (uniform-field Q0,
growth without a scattered field, restart order); it fails when the scale is
not applied. pytest 135 passed. End to end, E125 with 1e6 A on a coarse mesh
(504 x 360 cells, 19.8 m x 27.8 m, dt 10 ns, electron target 50k, PARMA only,
2 ranks x 3 threads):
- Engine Q0 = 132.96 C, as estimated by hand.
- s in the reduced CSV matches 1 + I t/Q0 within 1.5e-12 at every row.
- A restart from 1 us at 2e6 A restored s = 1.0075211 and reached 1.0225633
  at 2 us, as expected. No epoch flag was needed.
- Video |E| in r < 2 km rose by s(t)/s(10 ns) in every cell (1.007445,
  1.022486).

At 1 A the peak field rises 0.94 V/m per ms. Multi-pulse tests therefore need
compressed currents near the feedback onset, then extrapolation through the
1/I scaling of the pulse spacing.

**Coarse-mesh cost (quiet phase).** 2.2 s per step at 1.5 us on 6 local
cores, with 68k electron, 309k photon and 26k positron macros. That is 220 s
per simulated us, or about 2.5 days per ms locally. The PARMA bath (100k
macros per interval), not the electron target, sets the quiet-phase
population. The 10 ns step raised no transport-subcycle abort. Timestep and
mesh convergence of this configuration are not yet measured.

## 2026-11-23: Four production controls with the exact line

All four fresh V7 controls completed 20 us: full 10 GeV input and a 1 GeV
input taper, each with source IDs 0/1 and transport keys 7100001/7100002.
The mesh was 2000 x 1440 over r = 0-10 km and altitude 6-16 km, dt = 2.5 ns,
six MPI ranks with one OpenMP thread each, and a 10 km source radius for
every species. Charged/photon macro weights were about 7255/5657, matched
between inputs within 0.1%. The engine retained its 10 GeV transport range;
the taper zeros the input spectrum at 1 GeV and rebuilds all source channels.
Each run exited successfully with nine complete checkpoints, 21 frames at
the unchanged 1 us cadence, and no thinning or splitting. Maximum recorded
E/N was 5.963e-11 Td, so acceleration cannot explain the excess.

**Photons at 20 us / integrated target bath**, inside r < 4 km. Each cell
shows realization 0 / 1. This interior is outside the unfed wall's light
cone through 20 us; vertical transport and the fed endcaps remain active.

| Altitude (km) | Energy (MeV) | Full 10 GeV input | 1 GeV input taper |
|---|---|---:|---:|
| 6-8.5 | 0.100-0.172 | 1.628 / 1.669 | 1.070 / 1.191 |
| 6-8.5 | 0.172-0.486 | 1.646 / 1.848 | 1.165 / 1.150 |
| 6-8.5 | 1-3 | 1.339 / 1.605 | 1.063 / 1.014 |
| 11-13.5 | 0.100-0.172 | 1.183 / 1.249 | 1.014 / 1.102 |
| 11-13.5 | 0.172-0.486 | 1.293 / 1.278 | 1.104 / 1.173 |
| 11-13.5 | 1-3 | 1.071 / 1.098 | 0.924 / 1.079 |

At field altitude, all photons above 1 MeV are 17.3-18.0% above target in
the full runs, versus -4.3% to +5.1% with the taper. Full-run electron and
positron ratios there are 1.153-1.329 and 1.246-1.330; tapered ratios are
0.967-1.032 and 0.968-1.008. Initial sampling matters: the tapered bottom
1-3 MeV populations grow by 16.9% / 10.1% relative to their sampled starts,
but finish only 6.3% / 1.4% above target. The second full run is 12.5% below
target in that band at 10 us, then 60.5% above at 20 us. Its initial bath
inside 4 km has expected counts of only about 16 electron, 35 positron and
64 photon macros above 1 GeV. Keep the individual histories; two realizations
and the separately measured yield uncertainty do not calibrate a background.

**Angular evidence.** Exact-line photons (within 1e-4 eV of 510998.95 eV)
have whole-column mean downward cosines 0.0089 / 0.0045 in the full runs
and 0.0228 / 0.0136 with the taper, against the target 0.2459. This agrees
in direction with the independent first-moment calculation below. For
bottom-quarter 1-3 MeV photons, the actual mean cosine exceeds the source
law conditioned on each photon's energy and altitude by 0.129-0.142 in all
four runs. Spectral or altitude mixing alone therefore does not explain it.
The chosen local line strength and generic photon angular law remain model
assumptions, in the engine's scope without Rayleigh scattering.

The correction removes the grid-dependent line spike; the large late excess
survives it. The taper reduces the excess but also changes compensating
1-3 MeV photon injection from 0.230 to 1.463 cm^-2 s^-1, so it does not
uniquely isolate clipping. A small omitted incoming charged current at the
full input's 10 GeV edge is a deficit of 1.705 MeV cm^-2 s^-1, not a source
of the 217.287 projection-error power. No new cutoff or angular model was
adopted as a production default. The next physical source choice must address
angular consistency as well as the signed residual; a taper alone is insufficient.

**Reproduction and integration.** The executable used `4f15d5a`; the later
`50f9752` source guard only defines an otherwise singular plateau quantile.
The controls are under `~/rrea_runs/parma_line_v7_20261123` in WSL.
The existing investigation directory named below contains `line_v7_control.py`
and `line_v7_results.py`; its `line_v7/` subdirectory contains the full
checkpoint reductions, `control_counts.csv` (target and initial ratios),
`photon_directions.csv`, `line_photons.csv` and the six-panel comparison.
The GitLab video/current-diagnostic updates were merged with both histories
preserved; the 110 relevant Python checks pass on that merged checkout.
Its full local production RZ build succeeds with eight jobs, and all 28
native checks pass, including actual WarpX continuity and transport checks.
The PARMA source/probe change is net +50 lines including documentation,
with no new production module or dependency.

## 2026-11-23: Exact annihilation line and independent yield uncertainty

The user approved the line correction and a two-realization full/1 GeV
comparison after the two external reviews. The source now stores the
integrated 510998.95 eV line separately from PARMA's continuum. Two
coincident energy edges carry its inclusive/exclusive cumulative limits;
the existing native event-yield primitive evaluates the zero-width parent
interval. Losses, births, streaming, bath and faces use the same atom.
The volume CDF comes directly from the monotone envelope of Q, so its band
counts are preserved without differentiating and reintegrating. Altitude
interpolation acts on the CDF before inversion and cannot smear the line.
The strength is still the chosen local uncollided closure. Its comparison
with PARMA's line does not establish an atmospheric upper bound.

**Real-table convergence.** At 80,000 final states per channel and probe
seed 0, 256 / 512 / 1024 continuum nodes inject 0.2778 / 0.2768 / 0.2755
photons cm^-2 s^-1 in 0.486-0.531 MeV. The old 1024-node spike was 7.5163.
The corrected one-sided column Q values at the line converge from
2.6153 / 3.6697 to 2.6206 / 3.6748 cm^-2 s^-1. The line strength itself
is grid-independent. Both broad removal bands remain at every altitude.

Changing the probe's random key separately from the energy grid matters.
Four keys at 20,000 samples give projection-error power 227.6 +/- 10.2
MeV cm^-2 s^-1; at 80,000, 225.7 +/- 6.6. These are sample standard
deviations across four keys, not atmospheric uncertainties. Photon volume
injection in 1-3 MeV is 0.2547 +/- 0.0640 and 0.2597 +/- 0.0420 cm^-2 s^-1,
respectively. A small net source has much greater fractional uncertainty
than the individual event rates. Near-zero 3-10 MeV residuals change sign;
the broad sub-MeV and >10 MeV removal requirements do not.

The 1 GeV input taper still strongly reduces the table-derived excess
power: seed 0 gives 217.287 -> 18.667 MeV cm^-2 s^-1 at 20,000 samples and
219.151 -> 18.518 at 80,000. The 256-node production defaults are retained
for the matched controls; these checks support the large sensitivity, not
a percent-level calibration. The taper rebuilds the bath, faces and volume
source and cannot uniquely isolate clipping.

**Line angular closure.** The exact line inherits the continuum photon
zenith law. Its initial column mean downward cosine is 0.24585, whereas
rest-annihilation pairs have zero net first angular moment. With mu positive
downward, the external first moment required to preserve the target is
`Q1 = Phi_bottom <mu^2>_bottom - Phi_top <mu^2>_top + integral dz_cm chi Sigma_511_cm^-1 Phi_511 <mu>`.
The production cross section gives Q1 = 3.4621 cm^-2 s^-1; the projected
volume source supplies zero line photons. Including the initial number
growth gives d<mu>/dt = -0.21011 per us. Doubling deterministic angular
quadrature from 4096 to 8192 quantiles changes that slope by less than
1e-8 per us. The check also covers a uniform isotropic line, uniform
anisotropy damped at c Sigma, and transparent-column streaming. Thus exact
energy treatment does not make the prescribed line angular law stationary.
This uses the engine's scope without Rayleigh scattering and retains the
chosen local line strength; it does not establish an atmospheric line model.
`line_v7_audit.py:line_angular_balance` and `line_angular_balance.json`
preserve the calculation alongside the tables below.

**Checks and reproduction.** The full local production WarpX RZ target
builds with eight jobs; all 28 native smokes pass, including the added
exact-line energy in the analytic scattering checks. The source, restart,
C&D and transport Python suites pass 60 checks. Source-table V7 starts
fresh; its stored continuum and line regenerate continuations without a
probe or Fortran query. V6 tables have no migration path. The source and
probe reuse their existing owners; no dependency or compatibility layer
was added. The final sampler review also checks a vanishing density slope
and a quantile exactly on a zero-density plateau; the shared inverse avoids
cancellation and division by zero. The 22 source checks pass after that fix.
The one-investigation script `line_v7_audit.py`, twelve tables,
native rate arrays and numerical summaries are under
`C:\Users\david\rrea_session_recovery\parma_handoff\field_off_audit\line_v7`;
the script itself is in its parent directory. Earlier review archives are
unchanged. The completed production controls are recorded above.

## 2026-11-23: Where the field-off PARMA photon excess comes from

Both full-energy realizations developed a large late photon excess in the
lowest quarter. Removing parents above 10 MeV and recomputing their
replacement source suppressed the excess in both realizations. Photon
counts at 20 us divided by the sampled initial bath, inside 4 km, are
shown as source ID 0 / ID 1.

| Altitude (km) | 0.100–0.172 MeV, full | 10 MeV cap | 1–3 MeV, full | 10 MeV cap |
|---|---:|---:|---:|---:|
| 6–8.5 | 1.609 / 1.623 | 0.985 / 0.959 | 1.450 / 1.629 | 0.985 / 1.014 |
| 8.5–11 | 1.323 / 1.415 | 1.038 / 0.956 | 1.229 / 1.424 | 1.063 / 0.989 |
| 11–13.5 | 1.108 / 1.225 | 1.007 / 0.939 | 1.106 / 1.101 | 0.981 / 0.973 |
| 13.5–16 | 1.095 / 1.015 | 0.994 / 1.034 | 0.921 / 0.927 | 1.008 / 0.987 |

Bottom-quarter counting errors on the 1–3 MeV ratios are 0.10 and 0.12
for the full runs, and 0.07 and 0.08 for the caps. Shower fluctuations
also affect timing. At 10 us the full-run ratios there were 1.26 and 0.97.
At field altitude (11–13.5 km, r < 7 km), the first-to-last frames give
full-run increases above 1 MeV of 10.9–13.6% for photons, 17.1–25.7%
for electrons and 14.5–31.0% for positrons. The capped photon ratios
are 0.969 and 0.976. Capped charged ratios range from 0.853 to 1.041.
These ranges describe the two realizations. They do not determine a
percent-level calibration or an equilibrium.

**Geometry and streaming.**
The field-off control of 2026-11-11 has an interior excess even inside
`r < 4 km`, where the unfed wall is more than 20 light-microseconds away.
At 20 us the photon counts above 1 MeV, divided by their first frame,
are 1.51, 1.43, 1.14 and 1.02 from the bottom quarter to the top. At
5 us the bottom ratios are 1.15 and 1.06 in the two macro-weight runs.
Both runs have inward directions for every scheduled face entry. The
20 us schedule supplies 8.574 photons cm^-2 s^-1 through the top and
0.309 through the bottom. At 1–3 MeV the top admits 1.099 against a
requested 1.103 cm^-2 s^-1, with mean downward cosine 0.681 in both.
Integrating the streaming term gives the bottom minus top net downward
current to within 1e-10 cm^-2 s^-1 at every threshold for all species.
Refining the zenith grid from 33 energies × 129 cosines to 65 × 257
changes photon streaming by at most 0.009 cm^-2 s^-1 at 0.1, 0.172,
1 and 10 MeV. The largest archived field was below 9.3e-11 kV/m.

**Which energies need external particles?** A fresh PARMA and native yield
query at d9a5e6d (28.7° N, 80.8° W, 506–114 g/cm² from 6 to 16 km)
reproduces the archived V5 balance in all 22 species/energy bands
at the reported precision. On its nearest nodes the photon removal
terms are 5.538 and 1.500 cm^-2 s^-1 for the two bands around the line.
Differencing the signed cumulative source at fixed band edges gives the following volume
rates in photons cm^-2 s^-1. Positive rates supply photons. The faces
are accounted for separately.

| MeV | requested, 256 nodes | injected, 256 nodes | requested, 1024 nodes with exact line |
|---|---:|---:|---:|
| 0.100–0.172 | +4.43 | 0 | +4.51 |
| 0.172–0.486 | −5.41 | 0 | −5.44 |
| 0.486–0.531 | −1.45 | 0.075 | −1.63 |
| 0.531–1 | +2.87 | 2.90 | +3.04 |
| 1–3 | +1.18 | 0.24 | +1.19 |
| 3–10 | −0.009 | 0 | −0.007 |
| 10–10,000 | −1.00 | 0.004 | −1.00 |

With the exact line, both the 0.172–0.486 and the 10–10,000 MeV bands
require removal at all 29 heights on all three grids. A source that only
adds particles cannot hold this target with the specified collision
operator and zenith laws. The Geant4-informed photon transport excludes
coherent Rayleigh scattering throughout these controls.

**Line and energy resolution.** Only the spectral grid was changed.
At 256, 512 and 1024 nodes the triangle peaks at 508.02, 506.41 and
511.33 keV. The balance counts stopped-positron births at their exact
energy and integrates the triangle's losses across the threshold. The
cumulative column rate at its peak flips from −4.99 and −4.87 to +10.74.
The positive envelope turns the last spike into real injection. The
0.486–0.531 MeV band receives 0.075, 0.174 and 7.516 cm^-2 s^-1.
Giving the same integrated line its monoenergetic loss, event yields
and current at 510.999 keV gives 0.075, 0.174 and 0.272. Monoenergetic
line photons produce 3.88 recoil electrons cm^-2 s^-1 at 0.2–0.3 MeV
and 2.59 at 0.3–0.341 MeV. The effect on the electron source survives
the exact line. In the adjacent original grid bands (0.197–0.296 and
0.296–0.508 MeV), it requests 1.13 and 0.36 and injects 0.05 and 1.93.
Omitting just the line's electron births in the audit reduces each
injected-minus-requested difference to 0.02 cm^-2 s^-1 or less.
At the column density extremes, continuous slowing
from 100 to 1 keV takes at most 0.24–0.82 m of path and 1.9–6.6 ns
in zero field. The source's immediate at-rest treatment has little
distance over which to shift the line. Both the probe balance and the
transport multiply reference-density rates by the local density ratio.
Interpolating that ratio on the 29 source heights differs from the run
profile by at most 0.027% on a 1 m altitude grid.

Grouping four fine intervals and varying only the within-group continuum
flux weights isolates the error from multiplying a mean yield by the
total flux. At the 100 keV photon threshold it changes the column balance
by −0.096 cm^-2 s^-1 against an external term of +0.665. For electron
events crossing 5.75 MeV by less than one coarse interval, using either
edge of each fine cell for the incident energy gives 0.74–0.87 cm^-2 s^-1.
The flux-weighting bias for those crossings alone is −0.0084 against an
external term of −0.014. This exceeds the previous docstring's estimate
of a tenth of the external rate. The text was corrected. Above 10 MeV the
photon imbalance varies by less than 0.01 cm^-2 s^-1 across the three grids.

**Cascade response at 20 us.** Propagate each signed source error through
the native three-species yields and realised charged drag at fixed altitude.
In the bottom quarter inside 4 km the stream under-supplies both bands
below. The four contributions and their sum are percentage points of the
initial photon bath in each band. The last column is the archived control.

| MeV | sampled / wanted volume births per us | photons >10 MeV | photons 0.172–0.531 MeV | charged | other photons | sum | observed |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.100–0.172 | 0 / 311,000 | +28.6 | +10.8 | +0.6 | −7.8 | +32.2 | +65 ± 7 |
| 1–3 | 53,000 / 97,000 | +27.1 | 0.0 | +0.7 | −4.7 | +23.1 | +38 ± 10 |

Counting errors use the squared macro weights and omit shower correlations.
The initially empty 50–100 keV band holds 12.3, 26.8, 35.9 and 42.2
million photons from the bottom to the top quarter inside 4 km. At 6
and 16 km the mean time to the first interaction is 0.49 and 1.65 us
at 0.30 MeV, against 3.09 and 10.46 us at 102 MeV.

Going to 512 nodes moves the two calculated totals by less than one
point. Halving the 0.1 us integration step moves the 256-node photon-band
responses by less than 0.06 points. Vertical transport matters. The
fixed-altitude estimate gives +9% in the top 1–3 MeV band, where the
control gives −1 ± 3%. Its mean downward cosine rises from 0.41 to
0.50 at the top and from 0.55 to 0.69 at the bottom.
The 0.172–0.531 MeV photon error carries 2.77 MeV cm^-2 s^-1
on the production grid. Above 10 MeV it carries 208 MeV cm^-2 s^-1
on all three grids, or 23.6% of the predicted
three-species input including the faces (0.881 GeV cm^-2 s^-1, against
0.875 from the actual 20 us schedule). The earlier
27% used one representative energy per decade. Neither power fraction
measures how many descendants occupy a particular altitude or band.

**Production control, November 22–23.** Fresh E0 = 0 captures use the 10 km radius,
2.5 ns step and 20 us duration of the archived control. The four captures
are `~/rrea_runs/parma_fieldoff_20261122/{full,cap10}_r{0,1}`. The pairs
use source IDs 0 and 1 and transport seeds 7100001 and 7100002. The 10 MeV cap
retains the full run's spectral nodes below it and its zenith grid.
Tapering the target flux to zero over the last interval (9.56–10 MeV)
closes the incoming charged slowing current at the cap. Dropping the
tail at a nonzero endpoint would leave 5.66 electrons and 3.02 positrons
cm^-2 s^-1 of that current unspecified. The taper changes the inferred
1–3 MeV photon source by 0.7% relative to the abrupt cutoff.

Recomputing the bath, both faces and the volume source raises the requested
1–3 MeV photon volume supply from 1.18 to 9.53 cm^-2 s^-1. The fixed-altitude
calculation predicts less than 0.1 percentage point of 1–3 MeV drift in
each quarter with the cap. The full/capped comparison tests the consequence
of including hard parents and rebalancing the source. The signed-response
calculation isolates the clipping contribution. The two groups retain the
full-run macro weights (7,255 for charged particles and 5,657 for photons).
The production engine transports all descendants in both cases.

**Candidate remedy, pending the source-tail check below.** Retain the full parent
spectrum and use a measured field-off equilibrium as the field-on initial
condition. Supply the inward current at the cylindrical wall during
spin-up and subsequent field-on evolution, and measure the background's
altitude- and energy-resolved offset from PARMA. For a normalized zenith
law and uniform azimuth, the inward radial current weights the scalar
flux by the mean of sqrt(1 − mu²)/pi. On the 10 km cylinder this adds
6.39 photons, 0.31 electrons and 0.15 positrons cm^-2 s^-1 per unit
footprint. The photon rate is 53% of today's combined face and volume
photon stream. One 33.4 us light crossing costs about 4.8 local hours at
the measured full-run speed, before the extra particles. Determine the
spin-up time from successive stable spectra and vertical currents in the
field region across independent realizations. This
would establish an engine-consistent reference. Its accuracy against the
natural atmosphere and the equilibrium seed rate remain unmeasured.

**Independent website reviews.** ChatGPT Pro and Claude Fable 5.2 High
received the same review ZIP. Both reproduced the 256-node balance,
control ratios and local response. Pro favors spin-up as an operational
reference. Fable favors testing the GeV tail first. Their reviews used
the supplied aggregates and source, with no new production transport runs.
[Pro review](https://chatgpt.com/c/6b03fbe1-2af0-83ed-aaba-0717c42fb0a1)
[Fable review](https://claude.ai/chat/3a6285b6-f9c1-4cab-86a2-cc2e649573f3)

Fable's supplied table-arithmetic scan reproduces locally. Tapering the
inputs at 1 GeV and rebuilding the source reduces the total three-species
projection-error power from 217.2 to 18.7 MeV cm^-2 s^-1, while input
power falls from 881 to 662. Its local column prediction at 20 us for
1–3 MeV photons falls from +14.4% to +1.5%. A direct query of the vendored
Fortran evaluator gives e+/e- = 1.44, 2.30 and 3.78 at 11 km and 1, 3
and 9 GeV, rising to 6.82 at 16 km and 9 GeV. These ratios therefore
precede schedule sampling. Fable's suggested physical bound of about 1.3
was recalled from memory and remains unverified.

The column comparison strengthens the residual explanation. Locally
recomputed predictions versus the two observed changes inside 4 km are
+21.8% versus +18.5/+20.5% at 0.100–0.172 MeV, and +14.4% versus
+8.5/+12.7% at 1–3 MeV. It still leaves the altitude redistribution and
open end-face fluxes unresolved. Likewise, agreement of initial
deposition with the table-derived balance is a consistency check. An
absolute energy budget needs actual escape and changing stored energy.
The source's angular integral alone does not fix its directional balance.

The next discriminating production control is the same 1 GeV taper,
with independent realizations and a recomputed source. It would test
tail sensitivity before choosing spin-up. It retains the cap's source
confound, so a unique attribution to clipping would still need the
full spatial response to its signed residual at a fixed target.
The line strength also uses a local uncollided closure. Its comparison
with PARMA's line does not alone establish an atmospheric upper bound.

## 2026-11-23: Video strips back on one time axis

The cloud-scattered optical strip had its own observer-arrival axis (0 to
4.5 ms, from 2026-11-11), so its cursor and features did not line up with the
gamma and current strips. The user rejected that: all bottom strips share the
source-time span of the frames. The optical series drops the direct light
delay (25 us for an E125 source under a 20 km observer), as the radio figure
does, and its tail past the last frame is cut. With four strips, constrained
layout had also shrunk the map panels by 2 to 4%; the maps now sit in their own
subfigure, sized as without strips.

## 2026-11-20: Step cost on OLIVIA, population control and feedback tallies, PARMA photon spectrum

Asked for: whatever needs no more than a few hundred CPU hours on OLIVIA.
Used 12.6 billing hours (build 0.7, profile 11.9); the rest ran on the
workstation at nice 19. Analysis scripts were scratch and are not committed.

**Build.** a76f468: clean local production build (276 s at 12 jobs, ctest
28/28, 315 overlay warnings), then the OLIVIA build with its 28 smokes.

**Step cost on OLIVIA.** The 11 us checkpoint of `radio_noise_e125/long_s4`
(355d76a, 4 ranks) continued on a76f468 in the production layout, 8 ranks x
4 threads, 64-cell boxes, for 600 steps (restart epoch broken: rank count and
engine). 2.198 s per step over steps 6-600 (sd 0.10), rising from 2.16 to
2.23 s with the population (500k electron, 3.85M photon, 51k positron macros at
12.5 us): 7.8 billing hours per us. Peak memory 11.1 GiB; CPU use 32% of the
32 cores. Profile: transport 55%; the particle handshake 17% on the rank
that waits longest (0.5 to 226 s across ranks); MaxwellAdvance 2.6%,
CurrentAllreduce 2.2%, CommitMaxwellTotalField 0.6%. `FluidAndMaxwell` keeps
5.4% unattributed, which holds replicated whole-mesh passes (B restagger,
three field energies, current conversion and averages) with fluid set-up, so
the replicated Maxwell share is 5.2 to 10.6%. Photons still grow after
12.5 us, so the share falls through a pulse.
- Replicated Maxwell (act at 10% of the mature step, 2026-11-11): not acted
  on.
- CPU use fits eight polling ranks plus transport threads at the 1.6 times
  thread gain measured in August (the side-effect logs replay in order); the
  launch gives each rank its four cores. The transport region holds the
  collectives of the secondary commit and population control, so its equal
  time on every rank does not show balance: the cause of the handshake wait
  is not separated. 7.8 hours per us is what this layout delivered, not a
  floor.
- A 100 us pulse costs at least 780 billing hours at this rate, more as
  photons grow; the direct radio-noise check (two realizations through a
  pulse) at least 1,600. Not run.

**Population control and the feedback tallies** (open since 2026-11-14).
Six thinned twins of the six unthinned continuations of 2026-11-15: the same
8 us checkpoint of the E125 trunk, 355d76a binary, 4 ranks x 2 threads and
transport seeds 7100021-26, with production control (electron target 400k,
positrons split) against target 4M and no split. 400 steps (1 us) each.
Electrons are thinned about 12 times per twin from the eleventh step,
positrons split from the first; photons are thinned in neither (2.6-3.0M
macros at 9 us, band 8M). The
split positrons change annihilation photons within two steps, so the pairing
removes only about half of the natural variance. Paired relative difference,
mean and standard error over six pairs, and the spread of the thinned
realizations over the unthinned:

| over 8-9 us | thinned / unthinned - 1 | spread ratio |
|---|---|---|
| photon-seeded electron weight | -0.05% +/- 0.11% | 1.01 |
| pair production weight | -0.2% +/- 1.9% | 0.63 |
| positron creation weight | -0.4% +/- 1.7% | 0.69 |
| positrons at 9 us | +1.2% +/- 2.4% | 0.42 |
| electrons >= 1 MeV at 9 us | -0.01% +/- 0.06% | 1.05 |
| M at 9 us | -0.01% +/- 0.02% | 1.41 |

- None of the 23 tallies compared moved by more than 1.2 standard errors.
  95% bounds on a bias: 0.3% for photon-seeded electrons, 0.15% for
  electrons above 1 MeV, 0.05% for M, 5% for pairs, 6% for positrons.
- With six runs a side a ratio of spreads is uncertain by a factor of 2.7 at
  95%, so the spread column is an indication only. Established: splitting
  keeps 4.4 times the positron sample size (N_eff 2,952 against 666 at 9 us).
- The twins create 38% fewer photon macros at the same photon weight, so
  pair events fall 4% in count.
- After four pairs pair production read -2.3% (t = -2.8, 3 dof); the last two
  took it to -0.2%. Four runs do not decide a 2% question here.
- Not covered: photon thinning (inactive at production settings; whether a
  pulse reaches 8M photon macros is unknown), times beyond 1 us, escaping
  spectra.

**PARMA photon spectrum.** The 20 us field-off control of 2026-11-11: photons
of its checkpoints against the t = 0 bath of its seed schedule, weighted
number inside r < 5 km per band and quarter of the column, at 20 us:

| z (km) | 0.1-0.3 MeV | 0.3-1 | 1-3 | 3-10 | 10-30 | 30-100 | 100-1000 |
|---|---|---|---|---|---|---|---|
| 0-2.5 | 1.7-2.0 | 1.80 | 1.60 | 1.74 | 1.57 | 2.08 | 2.65 |
| 2.5-5 | 1.4-1.5 | 1.36 | 1.22 | 1.34 | 1.28 | 1.39 | 1.52 |
| 5-7.5 | 1.1-1.2 | 1.14 | 1.07 | 1.15 | 1.13 | 1.29 | 1.23 |
| 7.5-10 | 1.0-1.1 | 1.08 | 0.96 | 1.02 | 0.95 | 1.02 | 1.09 |

Counting errors 2-10% up to 100 MeV, 7-25% above; they understate the
scatter of showers, and there is one seed. The same reader gives 1.157 for
all photons above 1 MeV inside r < 5 km, the 1.16 of 2026-11-11. At 10 us
the lowest quarter is already at 1.1-2.0. The excess is in every band, not
only above 10 MeV where the source cannot remove photons; in the lower half
it is larger above 30 MeV. A high-energy surplus cascading down the
column would look like this; one run cannot tell it from an imbalance at
lower energy. The remedy stays a decision.

## 2026-11-19: External bloat audit

A read-only audit listed code, memory and document bloat in five areas. Each
claim was checked at 1f47c27. Its largest item was real and was listed as not
done on 2026-11-10: the GPU kinetic backend went that day, its support layer
stayed. Several savings were overstated: the 351 device annotations are tokens,
not lines (700 to 1,000 lines expected from that item, 320 found); deleting
tracked papers does not shrink the Git history; moving guide sections here
relocates text.

Done, 433 code lines fewer:

- **Tables without the copy** (fbb012b). `BuildKineticStorage` copied every
  loaded table into a second store. The views now span the loaded arrays. The
  audit put the saving at 55 to 60 MB per rank; the table probe measures
  24.5 MB of live memory (276.4 to 251.9 MB, allocator set to return freed
  pages). The resident size right after loading does not move (302.5 MB):
  glibc keeps the heap freed by the JSON parse.
- **Kinetic kernels on the standard library** (2bb747a, 320 lines).
  `RreaKineticSupport.H` held a hand-written vector, a heapsort, bounds and
  min/max, and 31 host-only files carried 351 `RREA_HOST_DEVICE`. Now
  `std::vector` and `<algorithm>`; the header keeps the failure exit, the span,
  the mixer and the particle key (236 to 62 lines). Three structs templated on
  a container with one instantiation, the copy-in/copy-out overloads of the CIC
  plan, two functor structs, `RreaPopulationParticles.H` and three ledger
  parameters that nothing read went with it. The ten files with device kernels
  keep their annotations.
- **Write-only diagnostics and RZ guards** (dca734a, 100 lines).
  `max_normalized_reaction_charge_residual` copied a residual the fluid gates
  itself; `max_drift_speed_m_per_s`, `cfl_dt_s` and `substeps` cost a device
  reduction on every material substep and were read by one smoke. Thirteen
  `WARPX_DIM_RZ` blocks in eight overlay files aborted at run time; one
  `#error` in `RreaWarpXCoupling.H` stops a non-RZ build at compile time.
- **One ring list for the Huygens surface** (ee9348e, 18 lines). Both radio
  observers enumerated the surface rings and trapezoid weights; they share
  `_surface_rings`. The reduction outputs of `long_s4` for the nadir observer
  and for one at 30 km are byte-identical before and after.
- Two guide pointers said job IDs are in this file; they are not kept.

At the next checkpoint format change, not now:
`m_positron_annihilation_weight`, `m_positron_annihilation_local_deposit_eV`
and `m_ledger.max_transport_subcycles` are written and checkpointed and read
by nothing in production. Three scalars do not justify ending the local E125
and C&D checkpoints. The audit's 78 unread reduced columns were not checked
and belong to the same batch.

Left, real but not worth the change: the photon `rrea_prev_ux/uy/uz`
attributes (unused, 24 bytes per photon, under 1% of a job; removing them
splits one three-species path in four places and changes the particle
checkpoint layout); `m_netchord_grid.rho` (23 MB per rank, read by a smoke);
five setup path strings; the smoke-only witnesses.

Rejected: the continuity fixture in the production library (the test runs the
production executable); fusing the diagnostics sweeps (one estimator per
function); a bidirectional checkpoint visitor (restore carries checks capture
has not); the two buffers of `AppendMaterialSource` (closure check and ordered
replay are two owners); the two `load_reduced` (different columns and checks);
moving the SI constants (saves no line); removing `docs/papers` and the GIF
(no history saving; the 18.6 MB PDF is the Dutton 1975 source of the closure
anchors); the table metadata files; moving guide sections here; halving this
file. Not examined: driver provenance files, the C&D CPU planner, the Markdown
overlaps, the explainer.

Checks, for each engine commit: production build with unchanged warnings,
ctest 28/28, and three E125 launches compared cell by cell with the binary of
3c4537a in the 116 reduced columns: 25 steps from `chk004400` of `long_s4`
(a thinning round removes 37,498 electron macros and splits 5,131), a fresh
launch to step 150 through a restart at 100, the same at a 40,000 electron
target. Every cell is equal outside the continuity statistics below. Step
time on the mature checkpoint, old and new kinetic binary alternated three
times: new/old 0.996 (0.991 to 1.001). pytest 117. On the final binary 120
steps from `chk004400` (five thinning rounds, 180,743 macros removed, 19,016
splits) equal the 120 steps of the 3c4537a engine cell by cell.

The local hybrid CUDA build (nvcc 12.6, MPI off, host calls from device code
are errors) passes its 24 native tests at 3c4537a and after. At dca734a nvcc
printed a warning the old tree had not, "long double is treated as double in
device code", five times in each of the five units that use the photoelectron
angle sampler. nvcc compiles lambdas for the device as well, the primitive of
the Sauter-Gavrila density was a lambda in extended precision, and the removed
layer had switched that type to double for the device pass. The primitive is
now the function `RreaSauterGavrilaPrimitive` (5 lines more): the warning is
gone, the host arithmetic is the same, and 25 mature steps with 7,166
photoelectric events equal the reference.

**The continuity statistics follow thread timing, not the binary.** With
two threads per rank `em_charge_continuity_signed_accum_e` differs at every
step between two runs of the same executable: by 3e-9 to 4e-7 of its value on
the mature checkpoint (-1.7e-3 e), by up to 18% on a fresh launch, where the
sum is 1e-8 e. In two
of five fresh launches (the binaries of the first two commits, not the
reference run twice nor the last binary) `em_charge_continuity_max_abs_e_per_cell`
took a second value at one step of 150 (1.6e-4). The other columns are
identical. With one thread per rank the first and last binaries agree in all
116 columns over 110 steps through a restart, that step included. WarpX adds
the per-thread charge buffers in the order the threads arrive (`lockAdd` in
`WarpXParticleContainer::DepositCharge`), and only the continuity and Gauss
diagnostics read that density; the Maxwell source is the segment-deposited
current. A refactor check therefore compares the other columns, or runs one
thread per rank. The size is rounding of the particle density: the largest
cell residual is 1e-8 e.

The OLIVIA build is still 355d76a; the next campaign needs a clean local
build and a new OLIVIA build.

## 2026-11-19: Second external review of d295dba

A second model reviewed d295dba plus a working-tree diff that is not in this
tree. Each claim was checked at 70a6926. Fixed:

- **Pair recombination lost its reaction term to rounding.** The survivor was
  written (L-S) r/(1-r), r = (S/L) exp(-x), x = alpha (L-S) dt; below
  x ~ 1e-13 the reaction sits in the last bits of r. It is now
  k S L/(1 + k S), k = alpha dt (1 - exp(-x))/x through `expm1`, the same
  solution. On the E125 checkpoints at 10 and 11 us (`radio_noise_e125/long_s4`,
  355d76a, 2.88 M cells) the summed ion-ion loss was 1.3% and 1.1% high at a
  0.625 ns call and 1.9 times too large at 0.02 ns, with all but 0.05% of
  the cells off by more than 0.1%. The reaction removes 2e-15 of the ion
  content per call there, so the error was a few ulp of density and no
  stored number moves. Cells neutral to better
  than 1e-7 hold 1.5e-6 of the ion content. A mature pulse was not checked:
  the local checkpoints end at 11 us.
- **Stop on the leading half-kick.** A particle taken under the cutoff by the
  leading half-kick stopped where the chord began with its energy after the
  kick, so up to |W|/2 (5 keV by the impulse floor) went neither to the field,
  no chord being flown, nor to ion pairs. Its energy before the kick now
  thermalizes. The stop is right: at the top of the domain (16 km, density
  ratio 0.191) the drag at 10 keV is 0.45 MeV/m against 0.13 MeV/m for
  130 kV/m.
- **Newborn guard.** The commit skipped `AdvanceNewborn` at a birth fraction
  of exactly 1. A charged secondary gets there by rounding only (about 1e-16
  per birth), and would then have been counted as an injected electron one
  step late. The guard is gone; annihilation photons of an end-of-step stop
  now take a zero-length history, one subcycle count each.
- **Scripts.** `--optical-distance-km` rescaled the free-space curves of the
  irradiance panel and not the CloudScat ones on the same axis; nothing used
  it and it is removed (figure of `long_s4` identical pixel for pixel). The
  submitter passes `CPUS_PER_TASK` as the transport thread count, so the
  layout lost a key. The guide names the photon container for seeds.

Left as it is:

- The substep count is set once per step from the starting energy and kept
  after a hard loss. Only the bremsstrahlung tip removes more than half of K,
  and resizing would re-index every random stream.
- One seed-energy bound for the three species (PARMA seeds span 100 keV to
  10 GeV; a seed under a cutoff thermalizes in place); the elastic table's
  interpolation label; no echo of the density profile in the PARMA table (a
  path echo would refuse a moved run).
- The review's video-strip finding belongs to the diff: the strips have had
  separate axes since e9df968.

Local production build, ctest 28/28, pytest 117. Both new smoke pins fail on
the old code, the stop pin for each charged species separately. A copy of
`long_s4` restarted from `chk004400` on the new binary ran 120 production
steps without abort: charge continuity 3e-16, energy residual 1e-11 J against
0.028 J of Joule work, Gauss residual 4.5e-5, all at the level of the 120
steps before. The OLIVIA build is still 355d76a.

## 2026-11-17: External review of d295dba

Six script defects fixed, no engine change. Sizes of what was left as it is:

- A seed born inside a step flies the whole step: up to dt early, once per
  seed, +0.04% on a fixed-time amplitude at e-fold 3.3 us. Stated at
  `RreaSeedEventWindowClass`; the exact route is the transient FIFO.
- Charged seeds are created in place: 4.7 nC in 1 ms over the 5.7 km disc
  against 0.91 C for 1 kV/m (5e-9). No screening or radio term.
- Optical totals start at the first diagnostic row (0.125 us): 0.6% of a flat
  20 us source, nothing for a discharge.

## 2026-11-16: Thinned C&D bridge on the current code

Asked for: the bridge on the workstation, CPU only, at the lowest priority.

E0 = 90 kV/m, dt 2.5 ns, 10 us, 100k unit-weight seeds, electron target 100k,
at 355d76a, 4 ranks x 2 threads at nice 19, 1.7-2.7 h each
(`~/rrea_runs/cd_bridge_355d76a`). Nine realizations: ids 0-2, then 100-105
because three left the answer open. Reference: the stored unit-weight cohort
`gsfix_mott_50cdaca` (OLIVIA, 16 ranks, so other realizations of the same
seeds).

| M(>= 1 MeV) | runs | mean | sd per run | 95% half-width | /M276 | /M284 |
|---|---|---|---|---|---|---|
| unit weight | 3 | 13.677 | 0.33% | 0.111 | 1.096 | 1.651 |
| thinned | 9 | 13.721 | 0.55% | 0.058 | 1.099 | 1.657 |

Thinned: 13.7837, 13.7589, 13.8611 (ids 0-2), 13.6885, 13.6277, 13.6804,
13.6592, 13.6630, 13.7630. Unit weight: 13.7275, 13.6609, 13.6431.

- Thinned minus unit weight is +0.043 (+0.32%) against an allowance of 0.125
  (quadrature sum of the two half-widths); Welch p = 0.27, 95% interval of
  the difference -0.32% to +0.96%. The bridge holds.
- Three runs were not enough. Ids 0-2 alone gave +0.91%, inside their
  allowance of 0.172 but with all three above all three unit-weight values
  (Welch p about 0.04). The next six came out between 13.63 and 13.76.
- Thinning proper. The first round comes at 0.63-0.75 us, with the front
  180 m from the injection; all 12-13 rounds act between there and the end
  plane at 1474 m. The growth from the 200 m plane to the end plane is 11.913
  thinned against 11.908 unit weight: +0.04% with a standard error of 0.17%.
  The +0.28% the thinned runs carry at 200 m predates thinning: it is the
  scatter of the first e-folding (the unit-weight runs differ among
  themselves by 0.4% at 100 m).
- Thinning costs scatter: that growth varies by 0.50% from run to run
  thinned, 0.08% at unit weight (three runs); M by 0.55% against 0.33%.
- Rounds: 12-13 per run removed 314k-337k electron macros, weight conserved
  to 7e-15. N_eff per electron macro 0.22-0.82 while thinned (median 0.54);
  largest weight 119-209 against a mean of 15 at the peak (1.59M electrons on
  105k macros). Photons (peak 571k macros) and positrons (peak 1.1k) stayed
  under their bands. Positrons born with weight above one were split from
  1 us on. Electrons were split 280k-290k times, nearly all after 7 us, when
  the avalanche had passed the end plane and their count fell under half the
  target.
- Charge continuity was at most 3.5e-15. The Gauss diagnostic reads 0.26 in
  the thinned and the unit-weight runs alike.
- Both references: 1.099 times the 276 kV/m prediction and 1.657 times the
  284 one, as for unit weight. 276 is nearer; neither fits.

The unit-weight side now limits the comparison: three runs, each 4.1 h on 32
OLIVIA cores, about 15 h on the workstation at this layout.

## 2026-11-15: Radio-current noise of population control, measured

Asked for: the item left open twice on 2026-11-14, "the radio-current noise
of resampling is unmeasured". No engine or script change; the analysis was
scratch and is not committed. Done on a side branch, since removed.

**Setup.** E125, production defaults read back from `command.json` (PARMA
source, electron target 400k, photon target 6.4M, interval 10, dt 2.5 ns),
4 ranks, private build of 355d76a (ctest 28/28), all runs local with exit 0.
One trunk from 0 to 8 us writing every step. Its checkpoints are continued
with different `--population-controller-rng-salt`: such branches are
bit-identical until the first thinning event after the checkpoint.
M is `maxwell_jz_moment_A_m`. Noise is quoted as the relative rate
x = d(ln M)/dt minus its ensemble mean, with one-sided spectrum S_x in 1/s:
the noise energy spectrum of a pulse is S_x times the integral of M^2 dt,
to set against 2 |FT(dM/dt)|^2. A random walk of ln M with variance D t has
S_x = 2 D.

**Null test.** Two continuations with the same salt, 30 steps: every numeric
column of the reduced rows is identical.

**Regime found.** Electron thinning starts at 4.0 us, not near 7 us as noted
on 2026-11-14. It fires when the count passes the 500k band, every 30-80
steps, and removes 9-22% of the macros down to the geometric floor, which is
above the target from 4.4 us (452k-462k from 5.6 us). No split refill acts,
the count never being below the target. The effective sample size of the
kinetic electrons, (sum w)^2 / sum w^2, is 469k of 511k macros before the
first event, 284k after it, 137k at 5.6 us, 76k at 8 us and 64k-67k from 9 to
11 us: 13% of the macro count.

**1. One thinning event.** Spread across salts at the event step, where all
branches hold the same particles (17 salts at 4.0 us, 112,770 of 512,770
macros removed; 16 salts at 8.0 us, 46,855 of 509.5k):
- kinetic-electron current moment: 5.1e-4 and 3.7e-4 of itself; its part at
  or above 1 MeV 8.5e-4 and 3.8e-4;
- M one step later: 1.9e-5 and 1.2e-5, against 1.2e-5 to 1.4e-5 for the
  natural change of M in one step. In the trunk the one-step change of M has
  2.7-3.2 times the variance at thinning steps (33 events): 4-5% more white
  noise.
- The offset persists. The fluid current (97% of M) integrates it: after the
  4 us event the spread of the fluid moment grows by 1.9e-6 of M per step.

**2. Noise of thinned production, 8 to 11 us.** Four salt branches of 1200
steps (38 thinning events each, growth e-fold 3.6 us).
- Spread of ln M: 2.7e-4 at 0.25 us, 1.3e-3 at 0.75 us, 2.6e-3 at 2.5 us;
  from 0.75 us on a random walk with D = 2.2-2.7 1/s.
- S_x: 5.6 at 0.36-0.55 MHz, 0.9 at 0.55-0.84 MHz, 0.33-0.41 at 0.84-3 MHz,
  0.15 at 3-4.5 MHz and 0.10-0.16 from 4.5 to 200 MHz. The white part is the
  kinetic chord current (3% of M, S_x 85-240 of itself).
- Salt branches share one transport stream, so part of the natural noise is
  common to them and not counted: 10-40% of the white level and more at
  1-5 MHz. Members with independent transport seeds show no common part.
- Differences between branches are independent between 100 m rings (variance
  of the total over the sum of ring variances 3.3, 1.6 and 1.3 at 1, 2 and
  3 us after branching, from the positive-ion frames) and between 78 m bins
  along z (0.4-1.1).

**3. Thinning's share.** Six continuations of the same 8 us checkpoint with
thinning and splitting off (`--population-target-electron-macros 4000000
--population-split-min-weight 1e30`, independent transport seeds, 400 steps:
macros 496k to 1.43M, N_eff 76k to 144k) against the first 400 steps of the
four salt branches (12 events):
- variance of the increments of ln M, thinned over unthinned: 1.4 over one
  step, 2.1 over 25 ns, 2.9 over 75 ns, 3.4 over 0.25 us, 2.8 over 0.5 us.
  S_x is 0.68 against 0.43 at 1.2-1.7 MHz and equal within a third above
  2 MHz.
- Unthinned, ln M diffuses with D = 0.37 1/s over 0.25 us and 0.6 over
  0.5-1 us; thinned, with 1.3, 1.7 and 2.2-3.4.
- 12.7 events per us that each leave 3.7e-4 give D = 1.7 1/s if the offsets
  never decay, which is the size of the excess. Below about 1 MHz thinning
  makes about two thirds of the noise; above 5 MHz it adds a third, mostly
  through N_eff.
- No bias is seen: the two ensemble means of M agree within 2e-4 from 0.25 to
  1 us (one standard error is 3e-4 to 1e-3).

**4. Against the signal: the current moment.** No full pulse exists on the
current code. With the pulse shape of the archived E130 run (September code,
peak 1.2e9 A m at 83 us; shape only) and the spectrum of item 2, noise over
signal energy is -44 dB in VLF (3-30 kHz), -34 dB in LF (30-300 kHz) and
-24 dB at 0.3-0.9 MHz; per frequency 0.01 at 0.5-0.8 MHz, 0.07 at 0.8-1 MHz
and 0.2 at 1-1.25 MHz. The archived spectrum itself flattens from 1.1 MHz at
S_x 0.3-0.7, where this estimate puts the crossing. The VLF and LF numbers
assume the random walk keeps its D below 0.36 MHz, which 3 us branches cannot
show.

**5. Against the signal: the 100 km ground receiver.** The source is not
compact there (rms radius 2.4 km at 8 us). Rings that fluctuate independently
add in power, factor B(f): 0.31 at 30 kHz, 0.06 at 100 kHz, 0.024 at 300 kHz,
0.012 at 600 kHz, 0.007 at 1 MHz. A coherent signal cancels more. Both were
checked on the September E120 capture (standard reduction with 1024 azimuth
samples, source time 36-72 us):
- the ground ripple at 2.5-4 MHz is B times a white S_x of 0.3-0.4, against
  0.24-0.31 in that run's M;
- a real feature of that run's M, a dip of the growth rate at 54.6-55.5 us,
  reaches the ground with 4 to 110 times less power than B at 0.33-1.05 MHz.
With these, noise over signal at the ground is -26 dB or lower in LF (bound
from a separable source profile), 0.01 at 0.31-0.39 MHz, 0.03 at 0.39-0.49,
0.13 at 0.49-0.62, 0.5 at 0.62-0.79 and above 1 from 0.8 MHz. Noise meets
signal at 0.7-0.9 MHz, where `resolved_max_hz` (0.8-0.9 MHz) already ends
the spectrum. With the separable profile as the signal, a lower bound, they
would meet at 0.35 MHz.

**Scope.** E125, default target, growth phase at 8-11 us. Items 4 and 5
combine three runs on different code and are indications. Not measured: peak
and decay of a pulse, VLF directly, other fields and targets, the aircraft.
The Huygens record of a short branch does not hold the answer: the wave takes
up to 34 us from the source to the recording surface, so every branch would
have to run that long past its window. A direct check needs two realizations
carried through a pulse.

**Dead ends.** A natural reference from fresh transport seeds (the few-macro
start is remembered until 2.75 us: ln M differs by 9.4e-3 at 2 us). The
archived E130 boundary record (version 3; the reducer reads version 4).
Checkpoints are pruned by the engine, so branch points must be copied aside.

**Open, for a decision.** None is taken here.
- Direct check on the figure: continue an early checkpoint of the next full
  production pulse a second time with another salt and reduce both. Their
  difference is the noise at the receiver, their mean the signal. One more
  production run, no code.
- The thinning move could also preserve the vertical current of each block:
  one more constraint, and the floor rises from four to five macros per
  support. It would remove the kick at its origin. Untested.
- A higher target lowers the noise power as 1/N_eff at proportional cost.
  N_eff is 13% of the macro count, so a control that also evens the weights
  could gain up to 8 in the transport noise at the same cost.
- A noise limit on the ground spectrum beside `resolved_max_hz`, if the
  direct check puts the crossing below it.

## 2026-11-15: Population-control tests: mutation audit and a second review

Asked for: positron thinning and split tests, any other missing test, a check
of the existing ones, and a GPT-6-Astra review.

**Added.**
- Continuity fixture (one and four ranks), each species with its own target
  (electrons 6, positrons 10, photons 8):
  - Step 0: two live and 22 staged pair positrons on one support are thinned
    to 10 while the electrons split. The 24 exceed the positron ceiling of 20,
    so the run passes only if thinning is counted before the ceiling. The
    electron clones must carry the off-axis momentum of their parents.
  - Step 1: ten electrons on two supports of five are thinned to their floor
    of 8, above their band of 7, the regime production electrons run in; the
    step tail must then leave the thinned species alone. Two newborn positrons
    split in the step that thins electrons and photons (12 to 8).
  - Capacity and floor are checked by value. The earlier check, capacity plus
    floor equals the count, held by construction.
- Smoke: the blocks of a pass are momentum neighbours spread from the drawn
  offset; the charged momentum key orders by the sign of uz, the sign of the
  radial component and |u| across a binade; draws differ by seed, support,
  step and reduction; photon strata with all three momentum components; the
  request share.
- The request share is now `RreaShareThinningRequest`, a header primitive in
  integer arithmetic. It was inline in the controller with no test, although
  the guide listed it, the block order and the momentum key as pinned.
- pytest: the driver gives positrons the electron target and photons the
  configured factor.

**Mutation audit.** 44 distinct mutants, each rebuilt and run against the
committed smokes, the fixture on one and four ranks, or pytest; those tried
before the review changes were run again against the final tests. 41 fail.
Two were equivalent: a rescaled or recombined column leaves the same four
moments exact; their replacements that break a moment fail. One survived: the
removed-parent filter below. The positron mutants could not have failed
before: the fixture's positron target was zero, every species sat on one
support, and all momenta were axial. Surviving staged positrons that keep
their old weight, with every count right, are stopped by the Maxwell
continuity gate alone: residual 6.2e-4 against 1e-10.

**Review by GPT-6-Astra (Codex, max effort, read-only, from reading a
snapshot).** Its hand checks of the block-order and share pins agree with the
code. Taken: draws were pinned by species only; nothing checked a clone's
momentum; every photon in the tests had uy = 0; the driver's targets had no
test; the share was tested but not its use across supports; offset and spread
of the blocks were unpinned; no thinned species ended above its band, so the
guard against refilling it could be deleted unnoticed; the fixture's targets
could not tell species apart; the capacity check was an identity; the share
in floating point failed above 2^53 macros.

Not taken: a rank-dependent draw in the engine callback (the kernel pins cover
the key) and the split-weight diagnostic.

**Ceiling between control steps (review finding; fixed on the user's
decision).** Thinning was planned every tenth step while the ceiling is checked
at every step, so a species that passed its ceiling inside one interval
stopped the run although it could be thinned. Now a species above its band is
also planned at any step once it is nearer its ceiling than its target
(`RreaThinningPlanDue`): above 700k electrons, 16M photons and 5M positrons at
the defaults.
- The midpoint and not the ceiling: the scheduled seed source checks the
  ceiling outside the thinning transaction, so a trigger at the ceiling would
  leave that path able to stop the run.
- A species whose floor holds it above the midpoint is planned at every step
  and still stops at the ceiling when the floor reaches it. Both pair runs of
  2026-11-14 stopped that way, with under 2% of the count removable.
- Fixture: a step between two control steps (interval 2, three steps). 13
  photons (target 8, ceiling 16, midpoint 12) are thinned to 8; positrons
  above their band and under their midpoint are not. Smoke: the decision at
  the band and at the midpoint. The first version of the step failed the
  continuity gate at 4e-6: the pusher had moved charged macros for which the
  fixture recorded no current.
- 14 mutants, all failing: trigger at the ceiling only, no ceiling passed,
  control step ignored, every step or no step a control step, photon plan
  given another species' ceiling, band edges moved.
- Production path, E125, 6 ranks, for these runs only: target 60k, photon
  ceiling 240k, control interval 100000, so that only step 0 is a control
  step. Photons grew from 60k to the midpoint 150k three times in 850 steps
  and were thinned to 60k each time (90,174, 90,174 and 90,431 macros; the
  repeat is a coincidence of the first count past 150,000). With per-step
  output, another realization: 149,817 photons at step 212, 60,000 at step
  213. Electrons passed their midpoint (105k) at step 685 and were planned at
  every step from then on, 100 to 220 removable against a floor of 108k to
  140k; time per step went from 1.76 s to 1.9-2.0 s while the population
  grew. Charge continuity stayed below 4.1e-16; no gate tripped.
- ctest 28/28, pytest 114 passed. Source lines: tests +11, engine +8.

**Removed.** The filter that skipped removed parents when the plan gathers
live macros, with its plumbing: transport invalidates a terminal parent before
the plan runs and the sweep visits valid macros only, the mutant that pointed
it at another species survived, and the review read it as unreachable. A loop
that checked a const argument for changes. A 1000-weight split sweep whose
total followed from the per-weight identity.

**Production path, E125, 6 ranks.**
- Restart from a rank-state 11 checkpoint, steps 50 to 100.
- After the filter was removed: 600 steps with one restart, a 60k target and
  the photon factor at 1 for this run only, so that every species is thinned
  early. 31 thinning rounds removed 288k macros; photons from the first
  control steps, electrons from step 440. No gate tripped; charge continuity
  stayed below 2e-16. At step 600 the electron floor was 98.9k of 101.0k
  macros: 125 removable.

ctest 28/28, pytest 114 passed. Source lines: tests +81, engine and kernel -2.

## 2026-11-14: Population control for all three species

User decisions: photons are thinned; positrons are controlled like electrons,
split included. The driver first gave the three species one target; after the
pair below the photon target became 16 times the electron target.

**Design.** Photons reuse the null-space kernel unchanged, on strata in place
of cell supports (definition and conserved moments: guide, fail-closed
section). The two kernel fractions are E inside its binade (linear in E) and
|uz|/E. Per-cell groups would leave nothing removable. Photons are never
split. A species that cannot be above its band is no longer gathered.
Rank-state version 11: older checkpoints cannot be continued.

**Checks.** Smoke: stratum moments through the production planner to 1e-12,
strata separation, Morton order, RNG channel, a two-weight tie. Engine fixture,
one and four ranks: six live and six staged photons thinned together under the
photon ledger gate. Mutants, all failing: energy fraction not linear in E
(smoke, and the ledger gate at 5.0e-5 against 1e-8), uz sign dropped, binade
dropped, photon RNG channel shared, Morton spread zeroed, planned weights not
applied to staged candidates. ctest 28/28, pytest 113 passed.

**Same-seed pair on the production path.** E0 = 125 kV/m, default PARMA
source, 6 ranks, dt 2.5 ns, at 540615e. Target 100k, chosen low so that photon
thinning starts early: A with the three targets, B with the electron target
only (`~/rrea_runs/photon_thin_all`, `photon_thin_eonly`). Both stopped on the
electron ceiling (steps 1578 and 1559, see below); compared to 3.875 us.

| t (us) | 0.5 | 1.25 | 2.0 | 2.75 | 3.5 | 3.875 |
|---|---|---|---|---|---|---|
| photon macros, A | 121k | 111k | 118k | 108k | 131k | 122k |
| photon macros, B | 120k | 152k | 196k | 270k | 403k | 490k |
| photon N_eff, A | 106k | 64k | 51k | 34k | 27k | 24k |
| photon N_eff, B | 105k | 115k | 129k | 153k | 205k | 240k |
| positron macros, A / B | 8.0k / 6.4k | 9.8k / 6.4k | 11.3k / 6.6k | 12.7k / 7.2k | 13.4k / 7.7k | 13.6k / 7.9k |
| positron N_eff, A / B | 6.4k / 2.5k | 7.9k / 2.6k | 9.0k / 2.8k | 8.6k / 3.1k | 9.0k / 3.3k | 9.7k / 3.4k |

- The photon ledger gate (1e-8) held through about 18 photon rounds with
  staged candidates; charge continuity stayed below 7e-16.
- Photon thinning holds the count and costs sample size: N_eff per macro fell
  to 0.20 in A against 0.49 unthinned, ten times fewer effective photons for
  four times fewer macros, and it had not levelled off. The largest photon
  weight is 5.6 times that of B. Each move removes one of five and shifts
  weight among the other four in both directions, which is the price of four
  exact moments.
- Positron N_eff is 2.9 times that of B. Clones are identical at birth, so
  this overstates the gain until transport separates them.
- Totals, A over B at 3.875 us: photons 1.009, electrons 1.029 (>= 1 MeV
  1.026), positrons 0.995, Compton weight 0.996, pair weight 0.997 (5996
  events in A), photoelectric weight 0.966 (7809 events in A), Jz moment
  1.027. The electron ratio rises steadily from 1.005 at 0.5 us. One pair does
  not separate these from the spread between realizations.
- Both runs took the same time per step (1.83 s in A, 1.81 s in B): 370k more
  photon macros in B and 6k more positron macros in A did not show.

**Electron floor.** In both runs the electron count passed the 125k band at
2.7 us and could not be brought down: capacity 4.5k against a floor of 218k at
3.6 us, so the 250k ceiling stopped the runs. Stored runs at the 400k default:
floor 432k at 7 us (E125), peak 477k at 23 us with 515k macros (E130, 200 us).
The source radius is 5.7 km at 125 kV/m, so the electrons are spread over 1e5
or more cell supports, and up to four per support cannot be removed. The
electron count therefore rides at floor plus capacity. A target under the
floor is not held, and a ceiling under it stops the run: with the 2.5 ceiling
factor that is a target below about 190k at E130.

**Review by GPT-6-Astra (Codex, max effort) of 4f44508..540615e.** It
confirmed unbiasedness, the four photon moments, the binade edges, the
stratum packing, the ledger argument and that no collective call sits behind a
rank-local branch. Taken: the plan guard `removed > capacity` could reject a
valid plan (a tie zeroes two weights: three unit photons of equal energy with
|uz|/E = 0, 1, 1/2 end as (0, 0, 3) with probability 1/3; capacity is a rank
bound, not a limit); the fixture did not thin staged photons; negative targets
were accepted; the floor is now derived and unused plan state, two overflow
guards and one reduction are gone. Not taken: reading version-10 checkpoints
(no migration paths), and zeroing three targets in strict mode (no deck sets
one; the electron zero line went instead).

**Photon target (user decision after the pair).** At a shared 400k target
photons pass the 500k band near 3.9 us at E125 (B) and would be thinned
repeatedly from then on, at a tenfold N_eff for no time saved. The photon
target is now `population_target_photon_factor` = 16 times the electron
target: 6.4M at the default, thinning above 8M, ceiling 25.6M. The stored E130
200 us checkpoint holds 3.43M photon macros at a 400k electron target (499k
electrons, 3.7k positrons), so production photons stay unthinned and thinning
is a memory backstop below the ceiling. The peak photon count of that run is
not recorded; the reduced CSV carries it from now on.

Open:
- Feedback observables (backward photons, returning positrons, pairs: the
  0.52-1.05 MeV binade straddles the pair threshold) and escaping spectra
  under photon thinning need several controller salts against an unthinned
  reference. The radial direction of motion is not in the stratum.
- Still open from the entry below: thinned C&D bridge, radio-current noise.

## 2026-11-14: Disjoint-block CIC thinning

Taken from `origin/population-control-v2` (261fc43, e8c039a; that branch sits
on the history from before the squash, on the 2026-11-03 code).

The sliding-window `RreaThinCicWeights` kept its survivors, so after R removals
a support's first R+4 macros in phase order sat on four survivors: one 20% pass
over 1000 unit weights left ESS/L = 0.086, and the September C&D runs thinned
at N_eff/n of about 0.003. Each pass now reduces disjoint five-particle blocks
spread from a random cyclic offset over a momentum order (signs of uz and ur,
then |u|); the charge-exact null-space move and its E[alpha] = 0 draw are
unchanged. The same pass gives 0.79, thinning 500 to 29 gives 0.71 (old 0.12).
The reduced CSV gains `<species>_macro_count`.

C&D bridge at 90 kV/m on the 2026-11-03 code, 100k seeds, 100k-macro target,
three realizations: M = 11.205 (11.200, 11.170, 11.245; 95% CI +/-0.84%)
against the September unit-weight 11.189 +/-0.31%, +0.15%. Per-realization
spread 0.34% (September resampled: ~1.8%). Each run thinned 12 times with
weight conserved to 1e-14; N_eff/macro_count 0.41-0.82 (median 0.58) while
thinned. These M predate the GS and plane-energy fixes and do not compare with
today's 13.68.

On main: the smoke fails on the old window and on a swapped endpoint
probability; ctest 28/28, pytest 113 passed.

Open: no thinned C&D run on the current code; the radio-current noise of
resampling is unmeasured; supports near the geometric floor stay
target-limited.

## 2026-11-14: Same-seed C&D check of the plane-energy fix; formats trimmed

**C&D plane-crossing energy.** E90, dt 2.5 ns, seed cohort 100000, r00, on
OLIVIA at 67e5a74 (`planefix_67e5a74`) against the stored r00 of
`gsfix_mott_50cdaca`, both reduced by the 67e5a74 report. The all-tracked
multiplier is equal to the last digit (13.637929450201645), so the
trajectories are the same and only the classification at the planes moved:
M(>= 1 MeV) 13.72750 -> 13.72700 (-3.7e-5; the late-plane flux differs by
three crossings in 1.2 million, the rest is the start plane). 1.0995 M276 and 1.6576 M284, unchanged at four digits. The
stored C&D numbers stand.

**Formats.** PARMA table V6 and adapter output V4 drop the fields nothing
read; the seed schedule keeps the columns the engine reads plus
`source_region`, and its ux, uy, uz are a direction (a98f7a7, 587e58e). Run
directories written before cannot be continued. One primitive,
`RreaMomentumAlong`, gives the momentum of seeds and secondaries. A fresh
table query reproduces the stored 20 us control table exactly; E125, 100
steps, before against after is equal to rounding.

## 2026-11-11: Field-off control to 20 us: the source does not hold the PARMA bath

E0 = 0, three species over 10 km, 20 us, one seed
(`~/rrea_runs/parma_e0_control_20us`; charged weight 7255 with 15.5k bath
macros, photon weight 5656 with 250k). Stopped at step 2022 for a rebuild and
continued from the 5 us checkpoint; the frames show no step there.

Counts above 1 MeV from the frames, relative to t = 0:

| r < 5 km | 5 us | 10 us | 15 us | 20 us | counting error |
|---|---|---|---|---|---|
| electrons | 1.06 | 1.09 | 1.18 | 1.17 | 3% |
| positrons | 1.04 | 1.12 | 1.17 | 1.15 | 4% |
| photons | 1.027 | 1.054 | 1.124 | 1.158 | 1% |

| photons, r < 7 km, altitude | 5 us | 10 us | 15 us | 20 us |
|---|---|---|---|---|
| 13.5-16 km | 1.00 | 1.00 | 0.97 | 0.97 |
| 11-13.5 km | 1.05 | 1.06 | 1.05 | 1.13 |
| 8.5-11 km | 1.04 | 1.18 | 1.32 | 1.16 |
| 6-8.5 km | 1.13 | 1.41 | 1.55 | 1.72 |

- No limit within 20 us. The excess grows downward: the top quarter holds,
  the lowest has 1.7 times its photons, 1.85 times its electrons and 1.97
  times its positrons, and still gains about 3% per us.
- It is not sampling. The 5 us control at weights 1.6 and 3 times smaller gave
  1.091, 1.070, 1.022 inside r < 8.5 km at 5 us; this run gives 1.103, 1.073,
  1.037. The table ends at 10 GeV, and the ten most energetic of the 384,350
  stream macros carry 1.3% of the injected energy (the first thousand 54%).
- Energy. The stream brings 2.75e15 eV per us, 0.87 GeV cm-2 s-1: positrons
  47%, photons 29%, electrons 24%; the bath holds 11 us of it. Deposition (ion
  pairs times 33.97 eV, the optical script's measure) is 1.98e15 eV in the
  first us and 2.13e15 from 7 us on. So the PARMA bath deposits 69% of what
  the source injects, and bath + injected - deposited (alive plus escaped)
  grows from 3.10e16 to 4.39e16 eV. No escape tally is written, so how much
  of that leaves through the bottom is not known.
- The audit has a surplus of that size: above 10 MeV the photon balance asks
  for -1.00 cm-2 s-1 (-0.45 above 100 MeV, -0.033 above 1 GeV) and the source
  injects none. At the mean energies of the stream's photon classes (31 MeV,
  270 MeV, 3.0 GeV) that is 0.24 GeV cm-2 s-1, 27% of the injected power:
  energy the PARMA fluxes say leaves the column and the run keeps. High
  energy deposits deep and late, which is where and when the excess appears.
  Size, place and delay agree; a spectrum above 10 MeV has not been looked at.
- The unfed side now reaches 3 km in: the outer 500 m holds 0.57-0.63, the
  ring 8.5-9.5 km 0.80-0.91, and 7-8.5 km peaks at 1.06-1.20 near 6-7 us and is
  below 1 at 20 us. Domain totals stay flat by cancellation (electrons
  >= 1 MeV +2%, pair-production rate -5%).
- Light crosses the column in 33 us and the side leak reaches the centre on
  the same time scale, so a longer run in this geometry cannot give a clean
  limit either.
- `transport_energy_loss_eV` is not a deposit: it books a tracked secondary's
  energy at its event and again where it stops (1.19e17 eV here, more than
  the 8.6e16 eV ever available).

Consequence for runs with a field: between 11 and 13.5 km, where the E125
field sits, the background above 1 MeV is 13% (photons) to 21-29% (electrons,
positrons) above PARMA after 20 us and rising. The seed rate of a long run is
therefore the engine's own steady state under this source, not PARMA's, and
that state is not measured.

Not tuned. The choices are to remove particles where the balance is negative
(holds PARMA, adds a sink with no physical process behind it), or to start
runs from the engine's own steady state (a spin-up, needing a fed side), or to
accept and quantify the excess.

## 2026-11-11: Cosmic-ray source as a three-species balance, with a photon bath

The stream was chi [phi S - knock-ons] for electrons and positrons and carried
no photons: the bath's photons built up from zero and the electrons they made
were born twice (8% per us with the field off). It is now the external term of
the number balance above E for electrons, positrons and photons (equation and
terms in the docstring of `scripts/rrea_parma_source.py`; yields from
`RreaEventYieldsAbove`, pinned against closed forms within 2% of the total rate).

**Balance above E** (default column, lat 28.7, 6-16 km; cm^-2 s^-1, loss /
births / streaming / external / injected, at 0.1, 1, 10, 100 MeV):
- electrons 722.9 / 696.0 / -0.47 / 26.41 / 26.41; 341.6 / 339.5 / -0.44 /
  1.63 / 1.63; 184.8 / 184.3 / -0.31 / 0.15 / 0.51; 52.19 / 51.76 / -0.11 /
  0.32 / 0.32.
- positrons 193.8 / 192.0 / -0.32 / 1.46 / 1.46; 187.5 / 186.4 / -0.32 /
  0.85 / 0.85; 146.5 / 145.8 / -0.27 / 0.46 / 0.56; 53.21 / 52.88 / -0.12 /
  0.21 / 0.21.
- photons 375.5 / 370.6 / -4.28 / 0.61 / 3.21; 45.44 / 42.27 / -3.00 / 0.17 /
  0.24; 10.14 / 9.72 / -1.41 / -1.00 / 0.004; 1.47 / 1.63 / -0.29 / -0.45 /
  0.004.

Faces, top / bottom: electrons 0.62 / 0.006, positrons 0.37 / 0.001, photons
8.57 / 0.31. Stream with faces: electrons 27.0, positrons 1.83, photons 12.1,
against 132.3 and 8.48 before on the same PARMA flux: photons make 113 of the
electron births above 100 keV, which the old stream injected a second time.

**Continuous slowing down against jumps.** Net loss of a species above E less
the births from the other charged species, against the old phi S_ens - B:
electrons 140.4 / 30.4 / 7.17 against 132.3 / 29.5 / 6.84 at 0.1 / 1 / 10 MeV
(+6, +3, +5%); positrons 8.93 against 8.50 at 0.1 MeV.

**Positron drag.** Continuous drag e+/e-: 1.0004, 0.9966, 0.9995, 1.0000,
1.0000 from 0.1 MeV to 1 GeV. The 10-15% of the external review is not in the
continuous part; the species differ in their events (Bhabha, annihilation),
which the yields carry. Each species now has its own drag and events.

**511 keV line.** PARMA's `get511flux` is 2.30 (506 g/cm2) to 2.04 (114 g/cm2)
times 2 S_+ phi_+ / Sigma_gamma, the uncollided flux of the photons its own
positron flux can emit by stopping, while its 170-485 keV photon continuum and
170-340 keV electrons agree with the weaker line. PARMA's line made a photon
source bump of 18 cm^-2 s^-1 between 0.1 and 1 MeV. The line is derived from
the positron flux; PARMA's line table is not read.

**PARMA against the engine's cascade at high energy.** The photon external
term is negative above 1.2 MeV (-0.36 at 1.25 MeV, -1.03 at 4.6, -0.97 at 14,
-0.72 at 44, -0.35 at 137 MeV): PARMA's e+-/gamma ratio above 44 MeV is about
25% above the engine's cascade equilibrium. The engine's rates there are as
expected (photon 2.011e-3, 2.369e-3, 2.443e-3 per m at 0.1, 1, 5.2 GeV against
7/(9 X0) = 2.559e-3 for complete screening). No particle is removed, so the
run keeps about 1.0 photon, 0.35 electron and 0.10 positron per cm2 s above
10 MeV that a consistent balance would not have.

**Field-off control** (E0 = 0, three species over 10 km, 5 us, one seed,
`~/rrea_runs/parma_e0_control_photon_bath`; charged weight 4534 with 24.8k
bath macros, photon weight 1900 with 744k). First row 0.997 of the audit bath.
Rates of the first 0.125 us against the audit: photon interactions 1.20e15
against 1.18e15 per s, pair production 2.10e13 (2.29e13 over 0.125-1 us)
against 2.25e13.
- Domain totals at 1 / 2.5 / 5 us: electrons >= 100 keV 1.007 / 1.000 / 1.026,
  >= 1 MeV 1.002 / 0.992 / 1.024, positrons 1.000 / 1.004 / 1.019 (old source
  1.29, 1.29, 1.20 at 5 us).
- The totals hide two opposite errors. From the frames (>= 1 MeV), inside
  r < 8.5 km at 0 ... 5 us: electrons 1.001, 1.021, 1.032, 1.043, 1.055, 1.091
  (1% per value); positrons 1.003, 1.000, 1.010, 1.032, 1.051, 1.070 (1.3%);
  photons 1.001, 1.002, 1.002, 1.008, 1.015, 1.022 (0.2%). Flat for 1-2 us,
  then 1.5-2% per us in e+- and still accelerating: the acceptance of 1% per
  us is not met in the interior.
- The outer 500 m empties through the unfed side: photons 0.87, 0.75, 0.69,
  0.65, 0.64 at 1 ... 5 us, electrons to 0.70, positrons to 0.71; the ring
  8.5-9.5 km reaches 0.91-0.95 at 5 us.
- By altitude (r < 7 km, 5 us): photons 1.03, 1.06, 1.03, 0.98 and electrons
  1.06, 1.13, 1.10, 1.04 from the lowest to the highest quarter. The top
  quarter, which the face feeds, holds; light crosses 1.5 km in 5 us, so the
  rise below is local, not something arriving from a face.
- The delay, the order (positrons and electrons before photons >= 1 MeV) and
  the sign are those of the high-energy excess above working down the
  cascade. Not proven: no diagnostic above 10 MeV. The limit needs a longer
  control.
- N_photon_real rises 37%: the bath starts at 100 keV and the engine tracks
  photons to 50 keV, so that band fills from zero (photon interactions rise
  from 1.20e15 to 2.02e15 per s, photons made by charged particles stay at
  2.36-2.38e14 per s).

**Macro budget.** One macro count per interval gave the 5 us control 744k
photon bath macros (the photon bath is 37 us of its stream) and a 0.25 us
E125 start 336k bath electrons, which a 100k ceiling refuses at step 0.
`macro_count` now counts the macros of a bath when the bath holds more than
an interval brings, for the charged pair and for photons alike. At 200 us and
the E125 radius the charged pair is unaffected (weight 5.9e4, 620 bath
macros); photons get weight 7.6e4 and 18.6k bath macros.

**Engine checks.** The binary with photon seeds, on the stored e-/e+ schedule
of the previous E125 check, reproduces all 222 reduced-CSV values. With the
new source at E125 (6 ranks, 0.25 us interval), fresh 100 steps, the extension
to 150 and a thinning run (target 40000: 8 rounds, 29 killed by step 100)
complete with the photon ledger closed: N(>= 1 MeV) 2.48e7, 3.01e7, 3.41e7 at
steps 50, 100, 150 and 3.00e7 thinned at 100. The same start at a five times
smaller charged weight (74 against 367, before the budget rule) gave 2.51e7,
2.98e7, 3.37e7: the populations do not depend on the macro weight. A restart
from step 50 is another realization of steps 51-100, not a copy (cumulative
event counts within 1e-4 to 1e-3); the committed source does the same, so
that is not from this change. The trimmed source module regenerates the
control's 124,844 electron and positron rows and its audit identically.
ctest 28/28, pytest 113 passed, 19 source-model mutations killed.

Stated limits: side not fed; shared e+- zenith law; nothing below 100 keV;
interval quadrature first order where a yield steps inside an interval (about
-2% of that part of the crossing rate). The same-seed C&D check and any OLIVIA
run wait for network access from WSL.

## 2026-11-11: Fixes after an external code review

A second-model review of a3fc111 was checked claim by claim against the tree.
About half of its line references and figures were wrong; these items were
real and are fixed (059f70c and the two commits after it):

- **Dead code.** Escape ownership had one reachable value (RREA always removes
  the escaper); the renderer's field spike mask flagged 0 of 2.88 M cells on a
  current capture; the capture job's node-local scratch staging was used by no
  submitter; three `source_schedule_*` deck keys were read by nothing; one
  `ReduceRealMax` reduced an already reduced value. All deleted, no number moved.
- **PARMA split floor.** The driver divided stream plus bath by the stream
  macro count, so the floor was the seed weight times (1 + bath replacement
  time / window), 1.036 at 7 us. It is now the weight the schedule injects.
- **C&D plane-crossing energy.** The plane diagnostic used the energy after
  the whole leading half-kick; the 1 MeV first passage already used the
  physical energy K_split + (f - 1/2) W. Both now call one primitive. The
  error was (1/2 - f) W per crossing, at most 2.5% of K and zero-mean in f, so
  the expected shift of a >= 1 MeV plane count is second order (about 1e-5).
  Confirmed on OLIVIA with the same seed (entry of 2026-11-14).
- **Video strips.** The optical strip after cloud transport is in observer
  arrival time and lasts milliseconds, yet shared one axis with the source
  lightcurve, which squeezed a 200 us source into the left 5% of the strip.
  Each strip now has its own axis; the optical cursor marks the direct-light
  arrival of the frame, t + (z_observer - z_source)/c (25 us for E130), and
  the arrival axis is trimmed to the samples above 1e-3 of the peak.
- **olivia.py.** `sync` left files a commit had deleted in the cluster copy;
  `build` cloned a branch tip and then required the pinned commit.

Checked and left: the terminal-substep half-kick (zero-mean, bounded by the 5%
impulse cap), the ambient-field audit's threshold constant (the caller passes
the 276 kV/m profile it assumes), and items no configuration reaches (index
origin, negative z, bitwise mesh header, a maximum over an empty set).
Positron drag (shared electron ensemble drag) is taken up with the photon bath.

## 2026-11-11: Local CPU against the hybrid CUDA build at a mature population

Question: on this PC (Ryzen 9 7900, 12 cores; RTX 4060 Ti 8 GB; WSL2; shared
with other work) does GPU fluid + Maxwell with host kinetics beat pure CPU once
the population is large? Code a3fc111, production driver and deck, E125.

State: 7 us (step 2800), 4.4e5 live electron macros, photon N_eff 2.5e5,
thinning active since 5 us, generated at `max_grid_size` 512 (12 boxes, since
the CUDA build needs few boxes: at the production 736 boxes it took 240 s per
step). Every arm restarts from that checkpoint; three rounds in rotated order,
25 steps each, first five discarded.

| Arm | s/step, three rounds | time / (12 ranks), per round |
|---|---|---|
| CPU 12 ranks x 1 thread | 3.44, 3.40, 3.27 | 1 |
| CPU 6 ranks x 2 threads | 2.18, 2.26, 2.17 | 0.64, 0.67, 0.66 |
| CPU 4 ranks x 3 threads | 2.52, 2.55, 2.48 | 0.73, 0.75, 0.76 |
| CPU 1 process x 12 threads | 5.18, 5.19, 5.15 | 1.51, 1.53, 1.58 |
| CUDA, GPU fluid + Maxwell, 12 host threads | 18.4, 36.1, 18.7 | 5.4, 10.6, 5.7 |

**Answer: no.** The hybrid is 5.4-5.7 times slower than 12 CPU ranks and 8.5
times slower than the best CPU layout; one round took twice as long again
(cause not identified; the GPU is shared). At low population (60 fresh steps)
the ratio was 6.3, and the CUDA binary with both device switches off took the
same time as with them on (15.0 against 15.6 s/step): the cost is not the
solver. Profile per step, hybrid against one CPU process with 12 threads:
particle redistribution 3.14 against 0.13 s, boundary fills 1.14 against 0.01,
the coupling's own time (Maxwell and current assembly) 2.15 against 0.27, fluid
face transport 1.23 against 0.62. The single-process CUDA build pays for host
particle bookkeeping and for fields that the host kinetics and the device both
touch; why each routine is slower was not isolated. This says nothing about
the GH200, which has 48 host threads and a different memory system.

**Second result: 6 ranks x 2 threads beats 12 x 1 by 1.53** (paired 95%
interval 1.43-1.63, three rounds) at this state and box layout. Two causes in
the profile. With 12 boxes on 12 ranks the avalanche sits on a few ranks.
And every rank solves the whole Maxwell mesh: the coupling's own time is 1.17,
0.64, 0.43 and 0.27 s per step at 12, 6, 4 and 1 ranks, a third of the step at
12 ranks. Limit: the production 64-cell boxes cannot be replayed from this
checkpoint, so the ranking is established for 512-cell boxes only.

**Split of the coupling's own time** (58a52ec, profiler regions added in
059f70c, same checkpoint, two rounds, seconds per step, rank average):

| ranks x threads | step | current Allreduce | Maxwell advance | field commit | rest |
|---|---|---|---|---|---|
| 12 x 1 | 3.3 | 0.37 | 0.27 | 0.04 | 0.47 |
| 6 x 2 | 2.2 | 0.21 | 0.15 | 0.04 | 0.29 |
| 4 x 3 | 2.6 | 0.11 | 0.10 | 0.03 | 0.23 |
| 1 x 12 | 5.4 | none | 0.06 | 0.03 | 0.19 |

One Maxwell solve costs 0.06 s; twelve simultaneous ones cost 0.27 s each
(memory bandwidth), and the 69 MB reduction costs more than the solves.
Reduction plus replicated solve is 19%, 16% and 8% of the step at 12, 6 and 4
ranks; the excess over one process, including the rest column, is 26%, 18% and
7%. So on this PC an owner-rank solve would pay at 6 ranks and above. The rule
set beforehand was 10% in the production layout (OLIVIA, 8 ranks x 4 threads,
64-cell boxes), which this PC cannot reproduce: read it from the profiler
table of the next OLIVIA production run before designing anything.

## 2026-11-10: Test de-bloat; WarpX hooks on a fork branch

**Tests.** ctest stays at 28; pytest 136 -> 114. Removed: echoes of constants,
CLI and launcher strings, copies of what another smoke or a loader already
refuses, and the three periodic-z fluid fixtures' periodicity (the coupling
refuses periodic z; no expected value changed). Each removal was backed by
breaking the covered code once and seeing a remaining test fail: chord radial
exit (transport-path), escape/terminal precedence (interleave), closure
interpolation and held-below status (gpu-primitives), linearised attachment
decay (fluid and advance), seed-charge floor (advance), vacuum-density freeze
(face transport).

Tests that could not fail, now able to: the `CommitMaxwellTotalField`/gather
pin compared 0 with 0 (zero default field; it now uses a tapered field); the
continuity check saw no current; a residual tolerance was 35,000 times the
residual; the Huygens inset test interpolated its own field; four Maxwell
tolerances were absolute through a `max(scale, 1)` floor.

One gap found by mutation: routing the positron bremsstrahlung sampler to the
electron table passed every native test, since the cross-species check only
bounded the difference from above. It now also requires a difference (measured
4.0%, 0.65%, 0.84% at 1, 5, 20 MeV).

Kept against the review: the photon-channel boundary block (its proposed
mutation, `<` for `<=`, moves a measure-zero set and cannot fail any sweep),
the campaign-grid guard, and the brems holdout in pytest (the guide now says
where it lives).

**WarpX hooks.** The build-time string patcher is gone. The fork branch
`rrea-hooks-26.06` is the 26.06 release (`rrea-pinned-26.06`, unmoved) plus one
commit, 7a92a16, whose sources equal the patcher's output file by file; its
CMake compiles the overlay in place from this repository, so there is no
prepared tree and no copy. A fresh build on that checkout passes ctest 28/28,
and the E125 production launch (6 ranks, 100 steps, restart to 150) reproduces
every reduced-CSV cell of the previous build. The ordering of the hooks in
`WarpXEvolve.cpp` and the RZ staggering are no longer asserted at each build;
they are fixed by the commit and must be re-verified by hand if WarpX is ever
moved to another release. The OLIVIA build has not been rerun on the new source.

## 2026-11-10: De-bloat after the 2026-11-09 review

Code removed with no intended change to any number. Against 2973eb0, without
this journal and the PDFs: about 7,300 lines out and 2,300 in (engine 3,490
out, scripts and cluster 3,550 out), physics fixes of the same plan included.

| commit | removed |
|---|---|
| 0b66bb6 | C&D report gates, recommendation and status classification |
| ed2426e | debug transport-sensitivity knobs (the driver already refused them) |
| 054c9b4 | diagnostics nothing read: reduced CSV 139 -> 111 columns, EM observer CSV down to time, Ex, Ez; rank-state version 9 -> 10 |
| 0ad0ce7 | GPU kinetic backend; kinetics are host-only, device Maxwell and fluid stay |
| 1c649af, 3c17e94, 31500a0 | inert deck checks, seven keys nothing set, copy-paste (Moller/Bhabha tail, angle tables, secondary buffers), non-production smoke states |
| 3212330 .. dd3a3f2 | renderer time warp, previews and row layout; driver knob table; campaign restart stage; uncalled CLIs; per-file ssh probes |

How each step was checked: clean WSL production build, ctest, pytest, and the
E125 production launch (6 ranks, 100 steps, restart to 150, and once with the
population target at 40000 so thinning fires) against the previous engine.
Every surviving reduced-CSV cell is identical in every step. The video of the
E130 200 us archive is pixel-identical over all 201 frames and the multiband
figure of the E120 capture is pixel-identical. ctest went 29 -> 28 and pytest
155 -> 136, by removed GPU, launcher-identity, byte-identity and lint tests.

Found on the way:
- The event-accumulator off-rank case returned early on one rank, so it had
  never run; on 4 ranks it expected 3 deferred deposits where the code makes
  2 (a leftover of the removed negative-ion source). Now registered at 4 ranks.
- The closure-anchor verifier compared attachment values of order 1e-38 with
  an absolute tolerance of 1e-30, so that column always passed. It is now
  relative (2e-12) and does match.
- The PARMA quantile test drew zero bath macros. It now draws 59 and 20.

Consequences: checkpoints written before 054c9b4 and PARMA tables before V4
are refused. The closure abort no longer names its worst cell. The campaign
planner no longer checks that the executable exists; the driver does at job
start. The E130 archive's EM boundary record is version 3, which the current
radio reduction refuses, so its radio figure cannot be regenerated.

Not done: the CUDA build ran one local host-kinetics capture after 0ad0ce7
(a different realization from the matched CPU run, bulk within 1e-4 to 1e-2
at step 100) but was not rebuilt after the later engine commits, and GH200
was not built. `KineticVector` and the host/device annotations remain. The QR
and migration code in `olivia_askpass.py` stays: it may be the live TOTP
path.

## 2026-11-10: Coleman-Dwyer E90 across the scattering changes

E0 = 90 kV/m, dt 2.5 ns, seed 100000, plane multiplier of electrons >= 1 MeV,
the same realizations on each engine (OLIVIA `rrea_cd_campaign_work/gsfix_*`).
References: M276 = 12.4847, M284 = 8.2814.

| engine | r00 | r01 | r02 | geometric mean | M/M276 | M/M284 |
|---|---|---|---|---|---|---|
| 99df6fb, before | 11.1681 | 11.1816 | 11.1101 | 11.1532 | 0.893 | 1.347 |
| 0b66bb6, leg-energy scattering + analytic tail | 11.1367 | | | | 0.892 | 1.345 |
| 50cdaca, Mott ratio | 13.7275 | 13.6609 | 13.6431 | 13.6771 | 1.096 | 1.651 |

Scattering each leg at its own energy does not move M: -0.28% on one
realization, inside the 0.3% scatter between realizations. The Mott ratio
raises it by 22.9%, 22.2% and 22.8% on the three paired realizations.

Why 23% from a law that lowers the first moment per collision by 3-7%: at
2.5 ns an electron has 100-350 elastic collisions per step in this column
(lambda_el = 1.0 mm at 1 MeV and STP), so the Geant4 angle table does nearly
all the scattering, and the table did not change. What changed is the tail
beyond its first node, the 1/256 most deflected histories per substep, which
is where the Mott ratio acts (R = 1 - beta^2 = 0.11 at 180 degrees and 1 MeV).
Bare screened Rutherford there overshot the table's own first node (table over
chain 0.88 and 0.84 at 32 and 100 collisions, 1.03 and 1.01 with the ratio),
so the engine had been scattering harder than the Geant4 model it tabulates.

In the exponent ln M goes 2.412 -> 2.616, +8.5%. Read through the
Coleman-Dwyer form (ln M 2.524 at 276 and 2.114 at 284 kV/m, interpolated
linearly; an inference, not a second measurement) the engine's effective
threshold moves from 278.2 to 274.2 kV/m, about 1 kV/m of E0 at this column's
density. 276 fits better than 284 before and after; the engine was 11% under
it and is now 10% over. Every multiplication and feedback onset recorded
before 50cdaca belongs to the earlier law.

## 2026-11-10: PARMA seed radius from the field; E125 pair

The source cylinder had a 2 km default (the flat-field core). It is now the
outermost radius where the ambient |E| reaches the local threshold, at least
the taper start (ed29da5): 2.0 km below threshold, 4.63 km at 90, 5.71 km at
125 and 5.79 km at 130 kV/m, to one 42 m scan step. At 125 kV/m the bath and
stream are 8.15 times those of a 2 km source and uniform in area (schedule of
a short production launch; its restart kept the stored radius).

Pair at E0 = 125 kV/m, same realization, 100k macros over 12 us, OLIVIA
(`runs/scratch_seedradius_e125_derived_ed29da5`, `..._r2km_ed29da5`, 1.7 h
and 58 billing hours each). Electrons >= 1 MeV, derived over 2 km:

| t (us) | 0.5 | 2 | 4 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|
| ratio | 7.35 | 4.49 | 3.40 | 3.03 | 2.98 | 3.07 | 3.14 | 2.96 | 2.64 | 2.32 |

It starts at the bath ratio, holds near 3.0 from 6 to 10 us and is still
falling at 12 us (4.4e10 electrons in the 2 km run, still growing 10% per
0.5 us), so the asymptote is not reached; the review's estimate was 2.5.
Positrons go 8.2 -> 2.8. The rms radius of the fluid current is 1.41-1.51 km
with the 2 km source and falls from 3.8 to 2.34 km with the derived one, a
broadside radial corner c/(2 pi rms_r) of 31.5 against 20.4 kHz at 12 us
(estimate: 34 -> about 20). Inferred, not tested: the outer shell has a
shorter super-threshold column and saturates first, while the core keeps
growing. Both runs hold a checkpoint at 12 us.

Not changed: the default of 100k PARMA macros now covers 8 times the area, so
the core gets an eighth of the seed macros it had.

## 2026-11-10: PARMA stream minus the engine's own knock-ons

The stream was chi phi S, every birth that holds phi against slowing down, but
the engine makes part of them itself: the bath's hard Moller and hard Bhabha
knock-ons were born twice, and positrons annihilated in flight were not
replaced. The stream is now the external remainder,
Q_s(>E) = chi [phi_s S - B_s(>E)], with
B_-(>E) = int phi_- Sigma_M(>E; E') dE' + int phi_+ Sigma_B(>E; E') dE' and
B_+(>E) = -int_E phi_+ Sigma_ann dE'. Sigma(>T; E') = Sigma_hard(E') [1 - F(T|E')]
is `HardKnockOnInverseLengthAbove`, read off the quantile function the samplers
draw from: within 0.8% of the analytic Moller and Bhabha CDFs over 0.3-100 MeV
(sampler smoke). The source table (V4) stores B per altitude; a V3 table is
refused, so a PARMA capture starts from zero.

Size at 11 km: B_- is 0.63 / 0.35 / 0.10 / 0.014 of phi_- S at 0.1 / 1 / 10 /
100 MeV (0.60-0.66 at 100 keV over 6-16 km), a third to two fifths of it
Bhabha; annihilation adds 0.15 / 0.13 / 0.07 / 0.03 of phi_+ S. Default column:
electrons 4.54e13 -> 1.66e13 per s, positrons 9.24e11 -> 1.07e12 per s, bath
unchanged. Q stays positive and non-increasing at all 29 altitudes.

Field-off control repeated with the same arguments (50cdaca plus this change,
`~/rrea_runs/parma_e0_control_knockon`), ratio to the t = 0 bath at 0.125 /
0.5 / 1 / 2.5 / 5 us, before -> after:
electrons >= 100 keV 1.140 / 1.194 / 1.241 / 1.303 / 1.503 -> 0.997 / 1.007 /
1.009 / 1.154 / 1.294; electrons >= 1 MeV 1.051 / 1.096 / 1.169 / 1.199 /
1.391 -> 1.000 / 0.991 / 0.989 / 1.131 / 1.289; positrons >= 100 keV 0.997 /
0.956 / 0.941 / 1.068 / 1.214 -> 1.002 / 1.018 / 1.021 / 1.082 / 1.199.
The step is gone: the ten rows to 1.25 us average 1.000 / 0.993 / 1.017 (were
1.203 / 1.119 / 0.960), one seed, rows scattering 1%. Engine tallies of the
first 0.5 us against the kernel's rates for the bath: hard Moller 1.00 (23349
events), Bhabha 1.03 (11787), annihilation in flight 71 against 80.

The photon cascade is not subtracted and remains: flat to 1.2 us, then 8% per
us (positrons 5%). Tallied pair births times one residence time (0.60 us,
least squares over the 40 rows) reproduce the positron excess to 1.7% rms and
its mean to 1.25 us, +1.8% against +1.7% measured; the old run has no such fit
(-4.0% against +1.4%). Electron births by photons are tallied only at all
energies. That shape with a fitted share and residence time leaves 1.7% rms
(>= 100 keV) and 1.8% (>= 1 MeV); a free step fits -2.1% and -2.5% at 1.5%
rms, where the old run gives +15.7% and +11.3%. One seed does not resolve a
2% step. Not measured: the column has no inflow through its 16 km face, which
acts with that sign.

Correction to the entry of 2026-11-09: the double count was not only the fast
step. The kernel alone (CSDA, no cascade) puts the old run at 1.145 / 1.053 /
0.991 at 0.125 us (measured 1.140 / 1.051 / 0.997) and at 1.204 / 1.111 / 0.953
by 2.5 us, knock-ons above 10 MeV taking microseconds to stop.

Left as they were: S is the electron ensemble drag for both species; phi S
stands in for the rate at which hard Moller (within 0.7% of phi S over
0.2-100 MeV, computed from the kernel) and bremsstrahlung (not computed) drop
primaries through E.

## 2026-11-10: Mott ratio and nuclear-size limit in elastic scattering

The Geant4 Goudsmit-Saunderson table carries the Mott correction; the
single-collision sampler (legs under ten collisions) and the tail beyond the
table's first node were bare screened Rutherford. Test: Poisson chains of
single collisions against the table at its own quantiles (0.1, 1, 10 MeV;
n = 10, 32, 100; both species; a numpy analysis, not kept). The body (u >= 1/4)
agrees to 1% for either law, so the tables' lambda_el and eta are Geant4's
collision parameters. At the most deflected node the table holds 0.71-0.89 of
the screened-Rutherford chain's histories for n >= 32 at 0.1 and 1 MeV, and
0.88-1.13 of the chain with the McKinley-Feshbach ratio
R = 1 - beta^2 s^2 +- pi Z alpha beta s (1 - s), Z = 7.56. Mean over the six
energy and species cases, the node itself known to 6% per case: 0.97 / 0.88 /
0.84 of the bare chain at n = 10 / 32 / 100, and 1.05 / 1.03 / 1.01 with the
ratio. The n = 10 node alone does not separate the two laws.

That law now drives both branches (`ElasticCollisionLaw`). Its first moment per
collision against screened Rutherford: electrons 0.972 / 0.931 / 0.940 at
0.1 / 1 / 7.2 MeV, positrons 0.948 / 0.900 / 0.916. Table mean deflection
against the law's chain is 0.97-1.04 (was 0.92-1.03 against the bare chain);
five of the six n = 10 rows read 2-4% high, table noise in the node that
scales the tail. Engine pin at 1 MeV: single collisions give 1.2% more
-ln<cos> than the table branch with 640k electrons, as the sampler smoke
predicts (table 1.0% under the chain at n = 16).

Correction to the entry below: the WentzelVI table is not in excess. Above
100 MeV the tables' lambda_el is the WentzelVI transport mean free path times
the unrestricted G1, while that model scatters only up to
1 - cos = 3283 MeV^2 / (pc)^2 (nuclear size). The true collision count is
G1(2)/G1(x_max) = 1.14-1.64 times n over 0.13-10 GeV; chains with that count
and cut reproduce the table's three outermost nodes to 0.94-1.09. The excess
came from the tail of the entry below running to backscatter. Mean deflection
is now 1.00-1.07 of the chain. WentzelVI samples an exponential core, so its
exceedance runs from 24% under the exact convolution at the 1/16 quantile to
25% over it at the median; the table reproduces that and is left alone.

The transport inverse length in the coefficient table is the bare
screened-Rutherford moment; nothing in the engine reads it. Captures continued
across this commit need `--restart-epoch-break`.

## 2026-11-09: Elastic scattering at the leg energy; single-scatter tail

Review finding: Goudsmit-Saunderson deflection was applied once per substep at
the post-drag energy. Measured in `rrea_kinetic_engine_smoke` (100 keV, 120
collisions, 40k electrons): -ln<cos> was 0.452 in one substep against 0.382 in
eight, 18% apart, so about +4% scattering power at the production cap of 32
collisions per substep, and invisible to a dt scan. Scattering now belongs to
each event-free leg at the leg's frozen (midpoint) energy: 0.370 against 0.371.
The old code fails the new pin.

The angle sampler's tail below its first node (the 1/256 most deflected
histories) was a power law through two nodes, clamped at backscatter. It now
keeps the screened-Rutherford shape through the first node. The smoke's
integrator was also wrong there (uniform midpoints on a 1/u tail) and is fixed.
Mean deflection against the single-scatter chain, n = 10/40/160 collisions:
0.1-7.2 MeV 0.92-1.03 (was 0.85-1.04 with slope errors to 0.14, now <= 0.05);
0.15-5 GeV 1.17-1.66 at every n (was 0.93-1.43 at random, slope errors to
0.29). Found, not changed: the Geant4 GS table carries the Mott suppression
(its first node implies 0.70-0.90 of the chain's collisions at 1 MeV, n >= 40)
while the single-collision sampler, the tail and the tabulated transport mean
free path do not; and the WentzelVI table above 100 MeV holds 1.2-1.7 times
the chain's collisions at its first node, which the old tail hid. Both are in
the guide's limitations. Captures continued across this commit need
`--restart-epoch-break`.

PARMA field-off control (E0 = 0, default profile, 100k macros per interval,
5 us, engine 99df6fb, `~/rrea_runs/parma_e0_control_e789181`), populations
against the t = 0 bath of the seed schedule. Nothing is stationary. Electrons
step up within 0.125 us to 1.14 (>= 100 keV) and 1.05 (>= 1 MeV), then rise
about 7% per us to 1.50 and 1.39 at 5 us; positrons dip to 0.94 and reach 1.21.
The fast step is the knock-on double count (born sub-MeV, short-lived). The
slow rise follows the photons: there is no photon bath, so their number grows
linearly from zero (4.5e7 at 5 us, slope down only 10%), and photon-seeded
electron births grow as t^2 and by 5 us equal the PARMA stream (4.8e7 against
4.5e7 per us). The 5 us excess is a lower bound on a long run. Compare with the
t = 0 bath, not the first CSV row.

## 2026-10-28: Energetic-electron first-passage map

The history-enabled production build passed 29 native and 25 delivery tests;
splitting and a two-to-four-rank restart retained 10.75 physical electrons.
OLIVIA build 2665210 and capture 2665235 replaced the single-map build 2663525
and capture 2663574 (cancelled before starting). The E125 pulse-plus-PARMA
repeat targets 1 ms in `runs/scratch_e125_pulse_parma_creation_1ms_20261028`.
Observable and usage: architecture and rerun guides.

## 2026-10-28: Radio reduction

OLIVIA benchmark 2660207 measured a 5x radio speedup with unchanged sampling;
48 physics/delivery tests passed. Random-read advice remained filesystem-latency
bound and was rejected. Benchmark source and raw timings:
`warpx_rrea_smoke/tmp/radio_production_benchmark_20261028.{py,json}`.
Measurements and scope are in the architecture guide's performance tables.

The direct C++/OpenMP port failed the 50% time-saving requirement; Numba stays.
Screen 2664522 ran on `devel`; source and all paired timings remain in
`warpx_rrea_smoke/tmp/radio_cpp_20261028/` (`screening.json`). No production
C++ implementation or dependency was added; R9 records the comparison.

## 2026-10-27: Molecular optical assessment and cutoff study

Findings and retained physics are in the architecture guide's optical and
Coleman-Dwyer sections. In OLIVIA's `warpx_rrea_smoke`, the raw charged
references and study bundles are in `molecular_20261027/`, and captures in
`runs/scratch_molecular_unit_*`. The local MCAIR diagnostics (unrecorded source
revision, exploratory) were deleted on 2026-12-15. No native correction was adopted from them.

## 2026-09-28: Bloat, staleness and second-owner cleanup

Removed dead code and restated facts across docs, launchers and engine (net
about 4.1k lines, 2.4k of them unread generator contracts in
`transport_physics.json`, plus 11 unread holdout files). Interface change: the OLIVIA capture sbatch,
`submit_profiled_video.sh` and the C&D planner now pass driver flags verbatim
instead of ~45 `PROFILED_*` variables; restart is `--restart-checkpoint auto`
with the same `RUN_TAG`, and the credential helpers read only the private
state directory. Engine: dead direct negative-ion source channel, one
reduced-CSV column list, RZ-only build. Checked locally: all 28 RREA smokes and
128 Python tests pass; a 40-step E120 capture has the same reduced-CSV header
and bit-identical values as the pre-cleanup engine. A checkpoint written by the
old engine restarts under the new one at 2 ranks (bit-identical endpoint) and
at 3 ranks with an epoch break (new realization, same-scale energy residual,
all conservation gates passed). Observed, not fixed:
`em_charge_continuity_signed_accum_e` is a process-lifetime sum absent from the
checkpoint, so after a restart it covers only the post-restart steps.
Fixed the same day: it now travels in `maxwell_tm_state.bin` (a trailing
double; older checkpoints load and restart it at 0). `global_jz_fluid_A_m` and
the fluid bins of `current_profile.csv` switched from the diagnostic cell
sigma*Ez to the step-averaged fluid face current Maxwell receives; fluid plus
net-chord now equals `maxwell_jz_moment_A_m` to 1e-14, and the radio figure's
bin gate no longer refuses short captures (residual 0.7%, kinetic sampling).
Captures continued across this change mix the two fluid definitions at the
restart. An empty species now renders as an empty panel.

## 2026-09-28: Storage cleanup under PRDR

User-authorized deletions in `warpx_rrea_smoke` (118 paths, about 190 GiB):
the archive copies and scratch runs of the August and early-September
development engines, the pre-PARMA E130 run, the second copy of the E130
PARMA run (`scratch_parma_e130_200us` stays) and the raw benchmark captures
(their timings live in the guide and this file). Kept: the E120 PARMA and
pulse runs, the E130 PARMA run, both C&D ensembles, the referenced GPU
benchmark runs, builds, sources, the products venv and logs.

## 2026-09-26: Radio review against the E120 capture (main 8850c69)

Kernel signs checked by hand; recorder samples lie exactly on the surface. E120
at the 100 km ground receiver: E_y, B_x, B_z at round-off; E_theta against
cB_phi correlation 0.9994; late static field -0.143 V/m against -0.148 V/m from
the Ampere-sourced moment M(t); 3-12 kHz surface/dipole amplitude 0.97-0.99.
98% of peak M (139 kA km) is fluid conduction with rms_r 1.88 km, so above the
26 kHz radial corner the ratio falls (0.47 at 25-50 kHz, 0.28 at 100-200 kHz)
and the LF dipole overlay (14.7 against 6.8 V/m) is now drawn only below it.
LF content depends on unconverged source structure (macro count, dt).
Negligible: escaped charge at most 0.5 mC against |p| = 1.3e4 C m; Gauss
residual 2e-12 at the M peak; stride-4 aliasing at most 4e-6 of band energy.
Aircraft azimuth check (N 256 vs 512, job 2364493, 11 billing h): E 0.63%,
B 1.8%, each half the field's content above the 1.23 MHz trapezoid limit, where
the field is numerical anyway; N = 256 stands. The delivered E120 figure
predated 91ce0a8 on OLIVIA (Hann-doubled spectrum, zero-phase filters) and was
redrawn: LF peak 5.8 V/m, VLF 2.7 against dipole 2.8 V/m, nadir record-end
level -512 V/m still moving -38 V/m over the last 51 us.

## 2026-09-25: Coleman-Dwyer check at bounded population (main 51c8c72)

Production GH200 path (host kinetics, GPU fluid/Maxwell), 100k C&D seeds,
10 us, dt 2.5 ns, engineering realizations 0-2. Unit weight costs scale with
M: 90 kV/m took ~1 GPU-h per realization, 105 kV/m was cancelled at 3.5 h
(extrapolated ~75 h), 119 kV/m cannot fit one GH200. With the production
controller at 100k electron macros every case took 23-29 min (~4 GPU-h for
nine). Bridge at 90 kV/m: M = 11.189 (unit, CI +/-0.31%) vs 11.166
(resampled, +/-4.5%), -0.21%: no controller bias on M. Thinning noise is ~1.8%
per realization, so three realizations miss the 3% CI gate; it changes no
class. Results (ratio to the 276 curve, 95% CI; the 284 class):
90 kV/m M = 11.17, 0.894 [0.855, 0.936] consistent (284 high);
105 kV/m M = 280.5, 0.865 [0.831, 0.900] consistent (284 consistent);
119 kV/m M = 9146, 0.857 [0.767, 0.959] consistent (284 consistent).
In avalanche lengths the runs sit 4.4, 2.5 and 1.7% below the 276 curve,
between 276 and 284. Core field perturbation <= 2.2e-4. Timestep convergence
(dt 1.25/0.625 ns) not run.

## 2026-09-23: Staleness and second-owner audit

Docs, docstrings and code checked against the tree; about -1,500 lines. Bugs
found: `olivia.py build` ran its smokes on the `sync` copy's tables, not the
built commit's; three tiled diagnostic loops summed `validbox()` per tile (right
only while the 2D tile size never splits a box). Second owners removed: the C&D
planner's seed, ceiling and radius exports (the driver derives them), the
engine's `rrea.transport_model` key (the table owns the model), sbatch re-checks
of driver rules. Reduced CSV loses `ionization_event_count` (a sum of densities,
unread), so a running capture continues only with `--restart-epoch-break`. A
40-step 2-rank capture and its restart from step 20 ran clean (continuity 1e-16).

## 2026-09-23 -- Engine bloat pass (commits after aaf5695)

About -4,700 native lines in 30 commits; physics unchanged (a 20-step 2-rank
run before and after matches in every physics column, EM monitors to
round-off). Checkpoint break: rank-state v9 (38 unread ledger fields, retired
counters and the stored Maxwell time dropped), so a pre-v9 capture continues
only with the engine that wrote it. Output changes: reduced CSV loses its
constant, derived and zero columns (rng_seed, table class, N_inst/N_cumulative,
hook counts, min_tau_m, orphan weight); rrea_video loses
field_direction_moments.csv and unread frame/moment columns. Deck keys that
restated the tables (photon cutoff, hard-Moller threshold) or another key are
gone. Found, not changed: at 100 MeV the median multiple-scattering 1-cos
jumps 47% (1.01e-7 GS to 1.48e-7 WentzelVI at n=10) across the model switch;
few runaway electrons reach it.

## 2026-09-23 -- Review fixes (commits 3589364..a982ed0)

A full review found result-changing defects; all are fixed on gpu-cuda, net
about -2,900 lines. Physics changes that make E120/E130 non-comparable with new
runs: PARMA stream is the CSDA birth rate phi*S*chi (4.6e13 /s over 6-16 km,
was 1.7e11 /s from phi/H); thinning spread by capacity (was axis-first);
three-body attachment below 1 Td from Kossyi(Te) (was 9x high at 0.1 Td);
closure capped at 60 Td; drag frozen at the substep midpoint; one charged and
one photon history (newborn exit/demotion order fixed). Rejected: moving the
top boundary above 16 km. The curl-free taper's fringe field then exceeds the
thin air's threshold (1.03-1.34x at 16.5-18 km, thousands of pockets), so only
the bottom moved (9 -> 6 km). Not yet done: a CUDA build and an OLIVIA C&D
engineering cohort at 90/105/119 kV/m to confirm the merge leaves M unchanged.

## 2026-09-20..21 -- E120 to 200 us on one GH200; final products

E120 continued from chk043080 (107.7 us) to step 80000 / 200 us on one GH200
with 48 host transport threads (retained R6 configuration, job 2295447,
20.0 GPU h); final continuity residual 1.18e-16, Gauss residual 1.14e-11.
Capture: `$PRDR/dsarria/warpx_rrea_smoke/runs/scratch_e120_gh200/capture`.
The final video and multiband radio figure (1681 frames through 199.92 us;
2.1 GPU h) were removed on 2026-11-17, locally and on OLIVIA; the capture
remains. ARM product setup is in `docs/OLIVIA_GPU.md`.

A first attempt failed at 108 us with ENOSPC writing a checkpoint on the work
filesystem; another GPU node reproduced it despite ample reported space, and
PRDR writes succeeded. Cause unresolved.

User-authorized deletions under PRDR on 2026-09-20: old `gpu_cuda` and `opt`
builds, `dsarria/backups_20260714`, the superseded two-stage CORSIKA archive,
two old RREA runs, and 25 GiB of superseded pinhole results and caches. Old
CPU replays may require rebuilding.

## 2026-09-19 -- GH200 optimization rounds (Round 7 complete)

One mature E120 checkpoint (local chk042480) replayed on OLIVIA GH200 nodes.
Every timing is six counterbalanced pairs of 20-step replays with the first
five steps discarded; the pair, not the step, is the unit of the 95% CI, and
the CI is not an across-node uncertainty. Ratios from different rounds used
different allocations and must not be multiplied. Every kept round also passed
eight matched continuation seeds against the local six-rank CPU run: 76
comparisons, 1% bounds on bulk quantities and 5% on sampled energy bands and
feedback counts, intervals inside the bounds. These are implementation
equivalence checks on sampled observables, not validation of the model or of
rare tails. The evidence (patches, scripts, summaries) was removed on
2026-11-17, its OLIVIA mirror being gone already. Total cost about 4.1 GPU
hours.

Times, speedups and intervals per round are in the guide's table of
optimization and scaling rounds. Kept: R1 (host kinetics), R2 (try the last
valid box before scanning), R4 (48 host threads), R6 (two-entry valid-box
cache). Rejected: R3 (reuse of phase-local buffers, measured with GPU
kinetics; removed) and R5 (`GOMP_SPINCOUNT=0`). R7: one GPU stays the default.

- **R0, profiling.** 65% of user CPU samples (31394 of 48309) were in the
  local-box scan of `AddToRecipientCell`; that is what R2 removed. The 13 KiB
  per-history arena never spilled on the mature workload and was about four
  times faster than heap-only. Arena request counts are not CUDA API call
  counts, and overlapping Nsight durations are not a wall-time partition.
- **R1.** GPU kinetics never beat host kinetics: with the R2 cache they took
  3.04 and 3.01 s/step against 2.05 for host kinetics. (The GPU kinetic
  backend was removed in November 2026.)
- **R2.** Valid boxes are disjoint and immutable, so the shortcut cannot change
  the recipient; grown-box precedence, off-rank routing, arithmetic and RNG are
  untouched. Largest interval endpoints of the equivalence check: 0.285% bulk,
  2.84% feedback; continuity <= 2.1e-16, Gauss <= 3.0e-8. A fresh 40-step
  capture was downloaded and continued on the local CPU.
- **R3.** The interval does not reach the required 1.02; this rejects that
  patch, not every allocation change.
- **R4.** On a fixed 48-core allocation 6/12/24/48 threads gave 2.432, 2.055,
  1.894, 1.811 s/step; 72 threads on 72 cores gave 1.760 against 1.780 for 48,
  so 48 was chosen. Thread count does not enter history assignment, RNG keys,
  newborn lineage or ordered replay. Equivalence endpoints: 0.313% bulk, 2.23%
  bands/feedback. Accepted launch: `CPUS=48 --transport-omp-threads 48`
  (`docs/OLIVIA_GPU.md`).
- **R5.** A fresh profile of the R4 configuration: 27% of main-thread samples
  in `AddToRecipientCell`, 7% in `AddToField`; a third of worker samples in
  libgomp barriers (on-CPU samples, not wall time). Serial deposition and many
  small fluid kernels remain leads, not proven fixes.
- **R6.** Avoids scans when CIC recipients alternate across a box boundary.
  Equivalence endpoints: 0.303% bulk, 2.58% bands/feedback. A 100-step replay
  ran at 1.639 s/step.
- **R7.** Two ranks, each with one GPU and 48 threads: 7.4% more throughput at
  53.7% efficiency, 1.671 -> 3.112 GPU-s/step. Equivalence endpoints: 0.303%
  bulk, 2.65% bands/feedback.

CPU references on one AMD EPYC 9745 node, one thread per rank, code before the
R2 cache: 16 ranks 3.491 s/step, 32 ranks 1.866, 64 ranks 2.184 (17% slower
than 32; no continued scaling). CPU and multi-GPU timings were not refreshed
with the cache; do not combine code versions.

## 2026-09-19 -- Olivia GPU deployment and scaling

First MPI+CUDA build on GH200 nodes (25 native checks passed there, 28 in the
local production build) and a 1/2/3-GPU replay of the E120 checkpoint, two
repeats each, 20 steps, distinct GPU per rank; the four-GPU job was cancelled
while pending. The scaling numbers and their interpretation are in the
architecture guide (section "Execution backend and measured GPU scaling");
the raw timings, commands, telemetry and conservation diagnostics were removed
on 2026-11-17, their OLIVIA mirror being gone already.

An earlier non-MPI GH200 run averaged 10.056 s/step against 6.968 on the local
CPU over steps 42486-42510 (another timing window and executable than the
scaling table). Transport took 93% of the first GPU profile, which names the
expensive path, not a kernel. A short GH200 capture wrote `chk000040`, which
was downloaded and continued through step 41 on the local CPU.

## 2026-09-17 -- GPU performance campaign, rounds 1-8

RTX 4060 Ti / WSL2 / CUDA 12.6, with the GPU kinetic backend that was removed
in November 2026. Kept for its dead ends and method failures.

**Where it started.** The first two dozen rounds benchmarked a configuration
that did not ship (fluid, Maxwell and kinetics all on the host inside a CUDA
build), and the equivalence gate pinned the same switches, so its "passed"
covered a CUDA arm nobody ran. The real deficit against the single-core CPU
build was 6.7x, not the quoted 2.8x.

**What worked.** Host kinetics: GPU kinetics cost +12.1 s of a 22.4 s run at
256x128 and never won at any measured scale; switching took the shipping
configuration from 24.70 s to 11.92 s (2.07x). A per-history device arena
(13 KiB bump-pointer slice in place of ~35 in-kernel heap allocations per
history) took GPU kinetics from 25.40 +/- 0.28 s to 16.74 +/- 0.25 s (1.52x),
still slower than host kinetics.

**Ruled out, with measurements.** Kinetic batch size (19.88 s at 32768 against
10.8-11.3 s at 8192). Launch overhead, host repatriation and the population
branch: the excess sat in the wait for the advance kernel (+8.752 s of
+8.763 s). `ComputeSpaceChargeField` is not a wasted solve: `BeforeFieldSolve`
returns true and the ordinary solver is skipped. A four-field transport-scratch
device arena was a null (1.005, CI 0.932-1.078).

**Method failures worth remembering.** A particle-scaling test measured
nothing for a full round: it varied a constant the deck defines and never
reads, and reading it back from `warpx_job_info` proved only that it was
passed. Assert on an observable. `tiny_profiler.print_threshold` defaults to
1.0 and folds cheap regions into `Other`, so an absent region establishes
nothing; pass 0 before reading a call count. A gate whose command line carried
literal `\n` sequences passed two stray arguments for a whole acceptance round.
