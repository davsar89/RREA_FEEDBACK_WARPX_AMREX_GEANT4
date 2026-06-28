Below is a practical staged plan. The main message is: **WarpX is a good relativistic PIC framework for particle pushing, external fields, diagnostics, and parallel scaling, but RREA in air is mostly a high-energy Monte Carlo transport problem**, so a publishable RREA model will likely need a custom collision/secondary-production module or careful validation against REAM, Geant4, CORSIKA, or GRRR-style benchmarks.

## 1. Decide the simulation level first

Use two stages.

**Stage A — demonstrator in WarpX:**
Run relativistic electrons in a uniform electric field, include a neutral-background Monte Carlo collision model, generate secondary electrons by impact ionization, and measure whether the number of electrons above a cutoff grows approximately exponentially. WarpX has a `background_mcc` model for collisions with a neutral background gas and built-in full/openPMD diagnostics, so this is feasible as a first implementation. ([WarpX][1])

**Stage B — research-grade RREA:**
Replace or extend the built-in collision physics with RREA-specific electron-air physics: Møller ionization, elastic/multiple scattering, continuous and stochastic ionization losses, bremsstrahlung photon production, and possibly photon/positron feedback. The reason is important: the current WarpX background-MCC impact ionization implementation gives each outgoing electron half the excess energy and scatters them isotropically, which is too simplified for high-energy RREA spectra. ([WarpX][2])

Your stated **10 keV–100 MeV** energy range is sensible. RREA benchmarking work finds that electrons below roughly **10 keV** have negligible probability to run away for fields below the classical breakdown field, while simulations and benchmarks commonly treat high-energy atmospheric electrons, photons, and positrons from hundreds of keV to tens of MeV. ([GMD][3])

## 2. Choose a simple physical setup

Start with a **homogeneous dry-air slab** and a **constant vertical electric field**.

Use a coordinate convention like this:

```text
z = avalanche direction
E = (0, 0, Ez)
electron charge = -e
```

If you want electrons accelerated toward **+z**, set **Ez < 0**, because the force is ( \mathbf{F} = q\mathbf{E} ).

For field strength, start with something clearly above the runaway threshold, for example:

```text
|E| = 0.5–1.5 MV/m at sea-level density
```

Recent threshold discussions put the sea-level dry-air theoretical RREA threshold near **2.7–2.8 kV/cm**, i.e. about **270–280 kV/m**, scaled by relative air density; simulations often require fields about **10–20% above** the theoretical threshold because scattering and secondary electron directions are not perfectly field-aligned. ([GMD][4])

For a benchmark-style first case, use something close to:

```text
E = 0.8 MV/m
seed electrons = 100 keV, 1 MeV, or a monoenergetic scan
record distance = tens to ~100 m
low-energy cutoff = 10 keV
```

A published RREA code comparison used **E = 0.80 MV/m**, **200 seed electrons of 100 keV**, and recorded electron spectra at **z = 128 m**, so this is a useful reference case for later validation. ([GMD][3])

## 3. Install WarpX

For a first run, use the conda package. WarpX 26.06 is available on conda-forge, and the package page describes WarpX as an electromagnetic/electrostatic PIC code with particle collisions, PML, and mesh refinement. ([Anaconda][5])

```bash
conda create -n warpx-rrea -c conda-forge \
    warpx openpmd-api openpmd-viewer numpy scipy matplotlib yt mpi4py

conda activate warpx-rrea

# See which dimensional executables were installed:
warpx<TAB>
```

For research-grade RREA, build from source with Python enabled so you can inspect, modify, and extend the collision routines. The official source build starts by cloning the WarpX repository, and the CMake workflow can build Python support with `-DWarpX_PYTHON=ON`. ([WarpX][6])

```bash
git clone https://github.com/BLAST-WarpX/warpx.git $HOME/src/warpx
cd $HOME/src/warpx

conda create -n warpx-dev -c conda-forge \
    blaspp boost ccache cmake compilers git lapackpp \
    openpmd-api openpmd-viewer packaging pytest python \
    numpy pandas scipy setuptools yt fftw pkg-config \
    matplotlib ninja pip virtualenv wheel

conda activate warpx-dev

cmake -S . -B build_py -DWarpX_DIMS="1;2;3" -DWarpX_PYTHON=ON
cmake --build build_py -j 4 --target pip_install
```

## 4. Use particle-applied external fields, not grid fields

For this problem, prefer:

```text
particles.E_ext_particle_init_style = constant
particles.E_external_particle = 0.0 0.0 -8.0e5
```

WarpX has two different external-field mechanisms. Grid-applied external fields are visible in field diagnostics, but the documentation warns that constant grid fields are used by the field solver and should not be used with non-periodic boundaries. Particle-applied external fields are applied directly to particles at every timestep; they are ideal for this constant-field test-particle problem, but they do not appear in grid-field diagnostics. ([WarpX][1])

For a first RREA transport calculation, you can set:

```text
algo.maxwell_solver = none
```

WarpX supports `algo.maxwell_solver = none`, meaning no self-consistent field solve is performed; this is appropriate if the electric field is prescribed and you are not yet modeling avalanche space-charge feedback. ([WarpX][1])

## 5. Convert electron kinetic energy to WarpX momentum

WarpX’s `SingleParticle` and `MultipleParticles` injection use normalized momentum (u = \gamma \beta = p/(mc)). The input parameter is called `single_particle_u` or `multiple_particles_ux/uy/uz`. ([WarpX][1])

Use:

[
\gamma = 1 + \frac{K}{m_ec^2},
\qquad
u = \sqrt{\gamma^2 - 1},
\qquad
m_ec^2 = 511,\mathrm{keV}.
]

For a particle initially moving in +z:

```text
single_particle_u = 0.0 0.0 u
```

Useful values:

| Kinetic energy | (u=\gamma\beta) |
| -------------: | --------------: |
|         10 keV |          0.1988 |
|        100 keV |          0.6555 |
|          1 MeV |          2.7827 |
|         10 MeV |          20.545 |
|        100 MeV |          196.69 |

## 6. Build a minimal WarpX input deck

Start with a **3D slab**, even if the transverse size is small. RREA angular scattering is intrinsically 3D, so 3D is the safer target for real results. For fast debugging, you can also do 1D/2D tests first.

This is an **illustrative starting input file**, not yet a validated RREA model:

```ini
# inputs_rrea_minimal_3d

# ----------------------------
# Numerical controls
# ----------------------------
max_step = 20000
amr.max_level = 0

# Small transverse box, long z direction.
# Adjust z length after estimating avalanche length.
amr.n_cell = 8 8 1024
geometry.prob_lo = -0.05 -0.05 0.0
geometry.prob_hi =  0.05  0.05 128.0
geometry.is_periodic = 0 0 0

# Particle boundaries: delete particles that leave the box.
boundary.particle_lo = absorbing absorbing absorbing
boundary.particle_hi = absorbing absorbing absorbing

# No self-consistent Maxwell solve for the first transport test.
algo.maxwell_solver = none

# Relativistic pusher options include boris, vay, higuera.
# Higuera-Cary is a good relativistic choice to test.
algo.particle_pusher = higuera

# Required when particles are present.
algo.particle_shape = 1

# ----------------------------
# Constant external electric field
# ----------------------------
# Negative Ez accelerates electrons toward +z.
particles.E_ext_particle_init_style = constant
particles.E_external_particle = 0.0 0.0 -8.0e5   # V/m

# ----------------------------
# Species
# ----------------------------
particles.species_names = electrons air_ions

electrons.species_type = electron
electrons.injection_style = SingleParticle
electrons.single_particle_pos = 0.0 0.0 0.01
electrons.single_particle_u = 0.0 0.0 2.7827     # 1 MeV seed
electrons.single_particle_weight = 1.0

# Ion bookkeeping species for impact ionization products.
# Do not use species_type = nitrogen or oxygen unless you really want
# fully ionized atomic ions; WarpX treats element species as fully ionized.
air_ions.charge = q_e
air_ions.mass = 4.81e-26
air_ions.injection_style = none

# ----------------------------
# Neutral-background Monte Carlo collisions
# ----------------------------
collisions.collision_names = e_air

e_air.type = background_mcc
e_air.species = electrons

# Example STP-like dry-air values. Replace with your altitude density.
e_air.background_density = 2.5e25       # m^-3
e_air.background_temperature = 293.15   # K
e_air.background_mass = 4.81e-26        # kg, effective air molecule mass

# WarpX background_mcc cross-section files must be prepared carefully.
e_air.scattering_processes = elastic ionization
e_air.elastic_cross_section = cross_sections/e_air_elastic.dat
e_air.ionization_cross_section = cross_sections/e_air_ionization.dat
e_air.ionization_energy = 34.0          # eV, effective air ionization cost
e_air.ionization_species = air_ions

# ----------------------------
# Diagnostics
# ----------------------------
diagnostics.diags_names = diag1
diag1.intervals = 100
diag1.diag_type = Full
diag1.format = openpmd
diag1.fields_to_plot = none

diag1.species = electrons air_ions
diag1.electrons.variables = x y z ux uy uz w
diag1.air_ions.variables = x y z ux uy uz w
```

WarpX’s particle boundary options include absorbing, periodic, reflecting, thermal, and none; absorbing is the natural first choice for an open avalanche slab. ([WarpX][1])

For particle initialization, `particles.species_names` defines the species names, `species_type = electron` sets physical electron charge and mass, and explicit `charge`/`mass` can be used for custom species. Note that WarpX treats element species such as `oxygen` or `nitrogen` as fully ionized ions, so define an effective air-ion product manually if you only need bookkeeping. ([WarpX][1])

## 7. Prepare electron-air cross-section tables

WarpX `background_mcc` expects cross-section files with **two columns**: energy in eV and cross section in m²; the energy grid must be equally spaced. The background gas density, temperature, and mass are set with `background_density`, `background_temperature`, and `background_mass`. ([WarpX][1])

For a first crude model, prepare effective dry-air tables:

```text
cross_sections/e_air_elastic.dat
cross_sections/e_air_ionization.dat
```

A practical construction is:

[
\sigma_{\rm air}(E) = 0.78,\sigma_{\rm N_2}(E)

* 0.21,\sigma_{\rm O_2}(E)
* 0.01,\sigma_{\rm Ar}(E)
  ]

Then interpolate onto a uniformly spaced energy grid in eV.

For data sources:

Use **LXCat** for low-energy electron-neutral scattering data, but note that many LXCat datasets mainly cover thermal energies to about **1 keV**, so they are not enough by themselves for a 100 MeV RREA model. ([Lxcat][7])

Use **NIST ESTAR** for electron stopping power, range, and radiation-yield reference data in dry air; ESTAR covers electrons from 0.001 MeV to 10000 MeV and includes dry air. ([NIST][8])

Use **NIST XCOM** for photon attenuation and interaction data if you add bremsstrahlung photons; XCOM covers photon scattering, photoelectric absorption, and pair production for materials up to Z ≤ 100 over 1 keV–100 GeV. ([NIST][9])

## 8. Be careful with built-in bremsstrahlung

WarpX has a `bremsstrahlung` collision type, but the current parameter documentation says the supported target atomic numbers are only **Z = 1, 2, 5, 6**. That does not directly represent air, whose main atomic components are nitrogen and oxygen. ([WarpX][1])

So for RREA:

```text
Do not assume built-in bremsstrahlung = validated air bremsstrahlung.
```

For a research-grade RREA model, add or modify a bremsstrahlung operator for N₂/O₂ or couple WarpX output to a validated photon-transport tool.

This matters because RREA benchmarks show that high-energy electron spectra above several MeV are sensitive to bremsstrahlung straggling and stochastic losses, even when average ionization loss dominates radiative loss. ([GMD][3])

## 9. Run the minimal case

Create a run directory and launch the executable. WarpX’s run guide recommends creating a simulation directory, putting the input file there, and running the dimension-specific executable; MPI runs use the pattern `mpirun -np <n_ranks> ./warpx <input_file>`. ([WarpX][10])

Example:

```bash
mkdir -p run_rrea_minimal
cd run_rrea_minimal

cp ../inputs_rrea_minimal_3d .
mkdir -p cross_sections
cp ../cross_sections/e_air_*.dat cross_sections/

# The executable name depends on your installation.
warpx<TAB>

# Example:
mpirun -np 4 warpx.3d inputs_rrea_minimal_3d
```

WarpX also writes a `warpx_used_inputs` file, which is useful for reproducibility because it records the actual parameters used, including defaults and command-line overrides. ([WarpX][10])

## 10. Analyze the output

Use openPMD output and compute kinetic energy from particle momentum:

[
K_{\rm eV} = 511000\left(\sqrt{1+u_x^2+u_y^2+u_z^2}-1\right).
]

Minimal Python analysis logic:

```python
import numpy as np
from openpmd_viewer import OpenPMDTimeSeries

ts = OpenPMDTimeSeries("diags/diag1")

for it in ts.iterations:
    ux, uy, uz, z, w = ts.get_particle(
        ["ux", "uy", "uz", "z", "w"],
        species="electrons",
        iteration=it
    )

    K_eV = 511000.0 * (np.sqrt(1.0 + ux**2 + uy**2 + uz**2) - 1.0)

    runaway = K_eV > 1.0e4       # 10 keV cutoff
    n_runaway = np.sum(w[runaway])

    print(it, n_runaway, np.mean(K_eV[runaway]) if np.any(runaway) else np.nan)
```

Track these quantities:

```text
N_e(K > 10 keV) versus time
N_e(K > 100 keV) versus z
energy spectrum at fixed z
mean energy versus z
angular spread: p_perp / p_z
secondary production rate
particle losses at boundaries
```

For avalanche growth, fit:

[
N(z) = N_0 \exp\left(\frac{z-z_0}{\lambda}\right),
]

where (\lambda) is the avalanche length. Fit only the self-similar region, not the initial seed transient or the end of the domain.

## 11. Validate in layers

Do not start by trusting the full avalanche. Validate each piece separately.

**Test 1: no collisions.**
Set `collisions.collision_names` empty. A single electron in constant E should follow the analytic relativistic acceleration:

[
p_z(t) = p_z(0) - eE_z t.
]

This checks sign, units, timestep, and momentum output.

**Test 2: collisions but no field.**
Set `E = 0`, launch monoenergetic electrons, and compare stopping/range trends to ESTAR in dry air. ESTAR gives electron stopping powers and ranges, but its own documentation warns that low-energy stopping-power uncertainty increases near 10 keV and below. ([NIST][11])

**Test 3: field but simplified ionization.**
Enable `background_mcc`, check that electron multiplication occurs only above threshold-like fields, and verify that growth strengthens with E and with air density scaling.

**Test 4: compare with literature cases.**
Use benchmark-like conditions such as 100 keV seed electrons, E = 0.80 MV/m, and spectra at z = 128 m. Published comparisons found broad agreement between Geant4 and REAM in much of the electron spectrum, but significant differences at high energies when bremsstrahlung straggling was treated differently. ([GMD][3])

**Test 5: convergence.**
Vary timestep, cell size, collision cross-section interpolation, low-energy cutoff, initial seed number, and particle weights. RREA benchmark work explicitly found that stepping methodology can strongly affect results, so timestep and collision-step convergence are not optional. ([GMD][3])

## 12. Upgrade to a real RREA collision module

Once the demonstrator works, implement a custom RREA process. WarpX Python bindings allow access to and modification of particle and field data, and are explicitly intended for adding custom physics modules such as collision models. ([WarpX][12])

A good custom operator should do this each timestep:

1. For each electron, compute (K), (v), (\gamma), and direction.
2. Apply continuous stopping for sub-cutoff soft collisions using ESTAR-like stopping power.
3. Sample hard Møller ionization events:
   [
   P = 1 - \exp[-N_{\rm air}\sigma_{\rm ion}(K)v\Delta t].
   ]
4. For an ionization event, sample secondary electron energy from the correct differential cross section, not a 50/50 energy split.
5. Sample angular scattering from elastic and inelastic scattering models.
6. Add the new secondary electron if (K_{\rm secondary} > 10,\mathrm{keV}); otherwise include its energy as local loss.
7. Add bremsstrahlung photon production for high-energy electrons.
8. Optionally track photons through Compton scattering, photoelectric absorption, and pair production if you need gamma-ray spectra or feedback.
9. Use particle splitting/thinning or WarpX resampling to control particle explosion; WarpX has species resampling intended for continuous particle creation cases such as ionization or QED processes. ([WarpX][1])

The final production model should probably be in C++ for performance, but Python is useful for a first prototype and for validating the event logic.

## 13. Recommended project sequence

A clean workflow would be:

```text
Week 1-level task:
    Install WarpX.
    Run one electron in constant E.
    Verify analytic acceleration.

Next:
    Add 10 keV, 100 keV, 1 MeV, 10 MeV, 100 MeV seed electrons.
    Verify energy gain and boundary behavior.

Next:
    Add background_mcc with simple air tables.
    Confirm secondary creation and exponential-like multiplication.

Next:
    Build diagnostics:
        N(K > 10 keV)
        energy spectra
        avalanche length
        angular spread

Next:
    Compare with published E = 0.8 MV/m benchmark-like cases.

Then:
    Replace simplified ionization with RREA-specific collision physics.
    Add bremsstrahlung/photon transport if spectra matter.

Finally:
    Perform convergence and uncertainty scans:
        E field
        air density / altitude
        cutoff energy
        timestep
        cross-section set
        seed energy
        seed angle
        domain length
```

## 14. The main scientific caveat

A WarpX-only input deck with `background_mcc` can demonstrate avalanche-like multiplication, but it should not be presented as a validated RREA simulation until the collision physics is benchmarked. The built-in MCC framework is useful, but the default impact-ionization energy sharing and isotropic scattering are not the same as a validated 10 keV–100 MeV atmospheric electron transport model.

[1]: https://warpx.readthedocs.io/en/latest/usage/parameters.html "Inputs: Parameter List — WarpX 26.06 documentation"
[2]: https://warpx.readthedocs.io/en/25.10/_static/doxyhtml/_impact_ionization_8_h_source.html "WarpX: /home/docs/checkouts/readthedocs.org/user_builds/warpx/checkouts/25.10/Source/Particles/Collision/BackgroundMCC/ImpactIonization.H Source File"
[3]: https://gmd.copernicus.org/articles/11/4515/2018/ "GMD - Evaluation of Monte Carlo tools for high-energy atmospheric physics II: relativistic runaway electron avalanches"
[4]: https://gmd.copernicus.org/articles/19/621/2026/ "GMD - Threshold atmospheric electric fields for initiating relativistic runaway electron avalanches: theoretical estimates and CORSIKA simulations"
[5]: https://anaconda.org/conda-forge/warpx "warpx - conda-forge | Anaconda.org"
[6]: https://warpx.readthedocs.io/en/latest/install/cmake.html "Build from Source — WarpX 26.06 documentation"
[7]: https://nl.lxcat.net/notes/ "Scientific publications"
[8]: https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html "physics.nist.gov"
[9]: https://www.nist.gov/pml/xcom-photon-cross-sections-database "XCOM: Photon Cross Sections Database | NIST"
[10]: https://warpx.readthedocs.io/en/latest/usage/how_to_run.html "Run WarpX — WarpX 26.06 documentation"
[11]: https://physics.nist.gov/PhysRefData/Star/Text/method.html "NIST: Description of the ESTAR database"
[12]: https://warpx.readthedocs.io/en/26.02/usage/workflows/python_extend.html "Extend a Simulation with Python — WarpX 26.02 documentation"
