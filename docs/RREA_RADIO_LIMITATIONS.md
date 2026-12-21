# Physical limitations affecting radio interpretation

These are open consistency issues, unquantified numerical uncertainties and
declared model assumptions. The [architecture guide](RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex)
defines the full model, including transport, chemistry and optical limitations;
this note focuses on interpreting the radio and screening results.

## 1. Charge injection

Scheduled charged seeds use the field of neutral pairs created in place,
including current turn-on (see the architecture guide). This represents local
production, but PARMA endcap arrivals use it too: their incoming current at
and before entry is not modeled. The material-continuity check starts after
injection. `em_gauss_residual_rel` measures the implied counter-charge; it does
not bound the missing radio signal.

## 2. Sources outside the Huygens surface

The recording surface is inset from the computational boundary, while the
default PARMA column reaches the domain endcaps. Physical currents can therefore
exist outside the reconstruction surface, and the surface-only free-space
integral omits them entirely: a synthetic dipole placed 1 km outside the
surface contributes 0.25 V/m of its 210 V/m direct field at 100 km. The
integral returns the enclosed sources only, so charge crossing the surface is
seen to vanish there. Their particle-weight fraction is not a bound on their
radio contribution. `netchord_escaped_charge_e` is the signed escape of the one
reported step (1 in 50), so it flags escape but cannot integrate it.
The enclosed-charge diagnostic of the observer metadata (architecture guide)
lets opposing currents cancel. Compare surfaces only within a source-free
region.

## 3. Assumed zero prehistory

[The reducer](../scripts/compute_rrea_em_radio.py) sets each contribution to zero
before its first recorded E or B sample. Fresh captures include the initial
zero scattered state; older captures may start at step one. Omitted history must
be negligible on each field's own time axis. A nonzero initial field introduces
a discontinuity relative to that assumed history; the interval-slope operator
does not include its impulsive derivative, and no record can recover the
unrecorded history. Establish initial-state compatibility or supply the
missing history before interpreting the onset.

## 4. Production resolution and boundary reflections

The numerical frequency limit uses two estimates in addition to each
observer's Nyquist frequency.
They are the Yee dispersion budget (0.1 rad accumulated phase error
across the grid) and the azimuthal quadrature scale k r_side ≈ N.
`compute_rrea_em_radio.resolved_max_hz` returns the smaller, about 0.8-0.9 MHz
for the production grids. Peaks can still include higher frequencies through
the Butterworth roll-off. The aircraft panels quantify this contribution to
derivative power. Source timestep and
output cadence still need refinement checks in the relevant regime. The
optional azimuth check reports E/B refinement differences; it does not
establish convergence of the complete simulation or its band energies.

Macroparticle noise is measured in one regime (E125, default 400k target,
growth phase at 8-11 us; journal, 2026-11-15). Realizations that differ only
in the thinning draws separate as a random walk of ln M with D = 2.2-2.7 1/s.
Below about 1 MHz thinning, not transport, makes about two thirds of it: 2 to
3.4 times the noise power of unthinned continuations of the same checkpoint.
Set against
the pulse shape of an archived E130 run, noise over signal energy in the
current moment is -44 dB in VLF, -34 dB in LF and -24 dB at 0.3-0.9 MHz. At
the 100 km ground receiver the extended source cancels a coherent signal more
than noise that is independent between rings, so the two meet near
0.7-0.9 MHz, at the resolved limit: the top of the plotted ground spectrum is
noise-limited. Peak and decay of a pulse, VLF directly, other fields and
targets are not measured; a direct check needs two realizations carried
through one pulse. Particle weights also enter the nonlinear density-conductivity-field
coupling: over 1 us the thinned and unthinned ensemble means of M agree within
2e-4 (one standard error is 3e-4 to 1e-3), which tests the growth phase only.

Reflections from the first-order Silver-Mueller boundary are source-free inside
the Huygens surface, so the equivalence integral removes them for exterior
observers to discretisation accuracy. The boundary's real effect is on the
fields themselves: for a static field it drives the tangential scattered E to
zero within a light-crossing time, i.e. it acts as a grounded surface whose
image charges weaken the screening field. The production domain spans
6-16 km: the bottom plane is 4.9 km below the runaway layer and the top
2.8 km above it (a higher top puts the curl-free taper's fringe field above
the thinner air's runaway threshold), so a top-plane bias of a few percent
remains unquantified.

## 5. Geometry, propagation and instrument scope

The simulation is axisymmetric (`m=0`) and omits the geomagnetic field. It cannot
represent azimuthally localized avalanches, asymmetric feedback or general
three-dimensional magnetic deflection. The radio reconstruction assumes free
space: ground reflection, ionosphere, terrain and antenna gain are absent. For
a vertical-dipole far-field scenario, a perfectly conducting ground image
doubles the vertical E and horizontal B (four times the plane-wave spectral
energy); this is not a universal correction for arbitrary sources. At the 100 km receiver the first ionospheric hop
arrives about 0.2-0.3 ms after the direct wave (reflection height 70-85 km,
source near 12 km), inside a sub-millisecond event. Band and instrument filters are causal Butterworth
responses, so filtered waveforms carry a real receiver's delay.
Aircraft plate projections and nominal filter responses are instrument scenarios,
not a calibration. These are declared model choices.

## 6. Spectral fluence and finite records

The architecture guide (radio scope) defines the signed radial fluence and
each receiver's supported window. The fluence is not an integral over all
emission directions, and nadir has zero axial flux. Peaks and spectra describe
only the supported window: a 100 µs capture can end around 65 µs on the ground
panel. A late pulse, a persistent change of static field, or cancellation in
the net moment can defeat the endpoint test. Check stability under extension.

## 7. Charge-pocket captures

Captures driven by Gaussian charge pockets (`--charge-pockets`) do not have
the taper's zero ambient at the walls. On the design of
`EFIELD_profile/charge_pockets_d4km_318MV.csv`, the field at r = 10 km is about 1 kV/m.
Their domain spans 6–20 km MSL (taper runs keep 6–16 km), so the upper pocket
lies inside the Huygens surface; the video frames keep 6–16 km. The axis field
reverses above 15.4 km (below 0.8 times the local threshold) and is still
+10 kV/m at the C20 recording face (19.78 km) and +9 kV/m at 20 km, so current
it drives above the recording face is outside the surface (section 2). The
field is exact, because the potential is analytic. Storm charging scales the
pockets quasi-statically and carries no generator current, so it adds no
radio source.
Where the fluid sees 40–100 Td, its two-body attachment and ionization rest on
the Morrow–Lowke fit, which dry-air data test only from 120 Td, and the missing
detachment may matter (architecture guide, closure); compare
`closure_realized_max_en_td` with 40 Td.

## Scientific priority

Source convergence sets the LF content, which the fluid conduction current
dominates. At E125 the timestep is benign; population, material targets and
mesh spacing remain unresolved at about ±15% (journal, 2026-12-15). Resolve
them, then assess exterior sources per run, startup sensitivity and boundary
effects.
Use governing constraints and independent physical checks; agreement with an
older waveform or a successful cluster job is not a substitute.
