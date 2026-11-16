# Journal

Chronological record of campaigns. What the code *is* lives in `docs/`; this
file records what was tried, what it measured, and what was rejected, so a
later session does not repeat a dead end. Newest first.

Commit hashes quoted in entries up to and including 2026-11-10 belong to a
history that was squashed to ten dated commits on that day; they no longer
resolve and serve only as labels.

## 2026-11-16: Side branches brought to main

- `worktree-radio-noise-check`: its one commit is on main (entry of
  2026-11-15 below); the analysis scripts were scratch and stay out.
- `quiz` (2026-11-12): the corrections its review found in the guide and in
  comments, each checked against today's code: the transport runs from the
  pre-push snapshot and does not read WarpX's pushed chord; photons do not
  annihilate; the drag minimum that sets the threshold is at 1.16 MeV
  (scattering smoke), not 1.7; the C&D integral clamps at zero; a
  strict-ceiling abort can be any species; the closure range gate fires after
  the coefficient fields are filled. The quiz itself (6.7k lines) stays on
  its branch.
- `population-control-v2`: nothing left; main took both commits on 2026-11-14.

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
scratch and is not committed. Work on branch `worktree-radio-noise-check`.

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

**Design.** Photons reuse the null-space kernel unchanged. A photon deposits
nothing on the grid, so its group is a stratum: a block of 128x128 cells
(640 m), the sign of uz and the binade of E. The two kernel fractions are E
inside its binade (linear in E) and |uz|/E, so every thinning event keeps a
stratum's photon number, energy, sum of w mu_z and sum of w E mu_z, and E[w]
of every photon. The photon energy ledger needs no new term: created energy is
tallied from the birth payloads, and thinning acts on live photons and
transported newborns together. A stratum is ordered by the Morton index of the
cell. Per-cell groups would leave nothing removable. Photons are never split.
A species that cannot be above its band is no longer gathered. Rank-state
version 11: older checkpoints cannot be continued.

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
`runs/scratch_molecular_unit_*`. Local MCAIR diagnostic scripts/results are in
`.codex_tmp/molecular/`; their source revision was not recorded, so those
comparisons remain exploratory. No native correction was adopted from them.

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

User-authorized deletions in `warpx_rrea_smoke` (118 paths, about 190 GiB): 98
`runs/profiled_video_schema6_*` archive copies from August to 3 September
(superseded development engines), the August scratch development runs
(`scratch_maxwell_e125_200us*`, `scratch_mgs*_probe`, `scratch_e125_*`,
`scratch_cd_e90_r0`, `e125_v4_handoff_test`) and the pre-PARMA
`scratch_e130_200us`; the second copy of the E130 PARMA run
(`profiled_video_schema6_2129357` and its `_latest` link; the working copy
`scratch_parma_e130_200us` stays); and the raw benchmark captures
`runs/cpu_gpu_20260921`, `gpu_route_candidate`, `cpu_optimization_20260921`
and `cpu_reference_20260919` (their timings live in the guide and this file).
Kept: the E120 PARMA and pulse runs, the E130 PARMA run, both C&D ensembles,
the referenced GPU benchmark runs, builds, sources, the products venv and logs.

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

## 2026-09-21 -- E120 final products at 200 us

Final video and multiband radio figure: `results/e120_gh200_final_200us_20260921/`;
remote `runs/scratch_e120_gh200/products/final_200us`. Video: 1681 frames through
199.92 us (the last scheduled frame), 70.042 s, 5868x2880, 24 fps; full decode
and middle/final-frame visual checks passed. All three observer traces have
finite physical fields and increasing times; optical normalization, arrival
and scaling checks passed. Radio figure visually checked; short-record VLF
and cloud-delay qualifications remain on the figure.
Products cost 2.085 GPU h: radio 2297775 (stopped after the figure to avoid a
duplicate render), video 2297868, caption correction 2298019.
The rerun guide records the standard commands without another wrapper;
ARM CloudScat selection is automatic and sub-unity ratios no longer print as
zero. Validation: 53 focused Python checks and Ruff E9/F passed.

## 2026-09-20 -- Documentation and test audit

Reviewed the 18 tracked Markdown/TeX files and 248 Python docstrings, with
implementation/reference checks and native-test review. Corrected CUDA status,
arena ownership, Gauss/injection and boundary caveats, Huygens versus fallback
products, and the index's 7300-kV avalanche-integral denominator. Removed
unreferenced phase instrumentation and duplicate GPU campaign narrative.
Replaced self-derived geometry/closure assertions and local-capture-dependent
optical checks; added band-volume, codec-layout/corruption, source-coupling
units and missing-smoke-output coverage. Missing tracked tables now fail tests.
Validation: 138 WSL Python tests, 28 existing native smokes, Ruff E9/F,
and both TeX builds; edited pages visually checked. Numerical runtime unchanged.

## 2026-09-20 -- Storage cleanup and E120 continuation

User-authorized deletions under PRDR: old `warpx_rrea_smoke/gpu_cuda` and
`opt` builds, `dsarria/backups_20260714`, the two-stage CORSIKA
`output/SUPERSEDED_pre_gulf_14km_20260915` archive, and RREA runs
`branches_b950577_chk016160` and `scratch_maxwell_e125_200us_03bb285`.
Old CPU replays may require rebuilding. Pinhole cleanup removed 16.14 GiB of
superseded results and old event files covered by retained response databases;
newer campaigns and shared libraries remain. Cache cleanup saved 8.80 GiB.

Job 2295447 completed E120 from chk043080 (107.7 us) to step 80000 / 200 us,
one GH200 + 48 host transport threads, retained R6 configuration and unchanged
epoch/capture schedule. Full local production build and 28 native checks passed.
Complete chk080000 and native exit 0 confirmed September 21. Final continuity
residual 1.18e-16, Gauss residual 1.14e-11; recent diagnostics finite.
Capture: `$PRDR/dsarria/warpx_rrea_smoke/runs/scratch_e120_gh200/capture`.
Command and launch script: `tmp/olivia_gpu_rounds_20260919/e120_200us_command.json`
and `e120_to_200us.sh`, mirrored in remote `runs/gpu_rounds_20260919`.

Attempt 2295170 failed at 108 us with ENOSPC writing chk043200, costing
0.2033 GPU h. Diagnostics remained finite (continuity 1.91e-16, Gauss 2.55e-8,
energy residual 6.15e-11 J). Another GPU node reproduced the work-filesystem
write failure despite ample reported space; PRDR writes succeeded. Cause
remains unresolved. The incomplete checkpoint was excluded on transfer.
The obsolete work copy at `/cluster/work/projects/nn9526k/dsarria/e120_200us_20260920`
can be removed once its replacement PRDR checkpoints are confirmed.

Continuation cost: 19.9736 GPU h (71905 s), within the initial 18--20 h estimate.
Use `sacct -X -j 2295170,2295442,2295443,2295445,2295447 --format=JobID,State,ElapsedRaw,AllocTRES`;
GPU h = allocated GPUs times ElapsedRaw / 3600. Storage probes cost 0.00083 GPU h.
No further optimization round started.

## 2026-09-20 -- E120 preview products complete

Job 2293277 continued chk042480 (106.2 us) to clean stop chk042842 (107.105 us),
one GH200/host48, preserving the 200 us capture schedule and original local run.
Cost 0.1875 GPU h; native exit 0. Seven new diagnostic rows were finite:
max continuity 2.06e-16, Gauss 3.00e-8, energy residual 4.63e-11 J.

Standard video/radio products: `results/e120_gh200_preview_20260920/`;
remote `runs/scratch_e120_gh200/products`. Video: 901 frames through 107.1 us,
37.542 s, 5868x2880, fully decoded and visually checked. Radio fields were finite
with increasing time; optical fluence (2.22e-16 relative error), arrival-time
and scaling checks passed. Short-record VLF/optical-delay qualifications remain.
ARM product setup is in `docs/OLIVIA_GPU.md`. Preview/setup/products cost
1.371 GPU h including retries; commands/accounting in `tmp/olivia_gpu_rounds_20260919/`.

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
rare tails. Evidence (patches, scripts, summaries `rN_*.json`):
`tmp/olivia_gpu_rounds_20260919/`, mirrored on OLIVIA under
`warpx_rrea_smoke/runs/gpu_rounds_20260919/`. Total cost about 4.1 GPU hours.

| round | change | s/step before -> after | speedup, 95% CI | verdict |
|---|---|---|---|---|
| R1 | host kinetics (12 threads) instead of GPU kinetics; GPU fluid/Maxwell | 10.198 -> 9.172 | 1.112 [1.110, 1.114] | kept |
| R2 | try the last valid box before scanning (9 lines) | 8.439 -> 2.051 | 4.115 [4.107, 4.123] | kept |
| R3 | reuse of phase-local count/offset/summary buffers | 3.007 -> 3.041 (GPU kinetics) | 0.989 [0.967, 1.011] | rejected, removed |
| R4 | 48 host transport threads instead of 12 | 2.049 -> 1.802 | 1.137 [1.111, 1.164] | kept |
| R5 | `GOMP_SPINCOUNT=0` | 1.830 -> 1.828 | 1.001 [0.988, 1.014] | rejected |
| R6 | two-entry valid-box cache (8 lines) | 1.868 -> 1.705 | 1.095 [1.063, 1.128] | kept |
| R7 | two GH200s instead of one | 1.671 -> 1.556 | 1.074 [1.066, 1.083] | one GPU stays the default |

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
raw timings, commands, telemetry and conservation diagnostics are in
`tmp/olivia_gpu_scaling_20260919/` and remote
`warpx_rrea_smoke/runs/gpu_scaling_20260919/`.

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
