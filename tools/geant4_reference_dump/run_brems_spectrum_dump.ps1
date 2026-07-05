# Run the GEANT4 bremsstrahlung photon-energy spectrum dump for the positron
# brems upgrade (Part B).  Fires e- and e+ at a fixed energy ladder and records
# every primary brems emission (parent_energy_eV, photon_energy_eV) so the
# offline generator can build the e+/e- shape ratio rho(E,kappa).
#
# NEVER source the install's geant4.sh -- it hardcodes a stale Desktop data path.
# G4LEDATA (G4EMLOW7.13) is MANDATORY: option4's eBrem = G4SeltzerBergerModel
# reads its scaled DCS tables (brem_SB) from it.
#
# Primary counts scale steeply with energy because the radiative yield collapses
# at low energy; -Scale multiplies every count for cheap calibration passes
# (e.g. -Scale 0.02 to size the yields before the full run).
param(
    [string]$Exe = "F:/WarpX/tmp/build_g4_reference_dump/g4_brems_spectrum_dump.exe",
    [string]$OutDir = "F:/WarpX/tmp/scattering_validation",
    [double]$FloorFrac = 0.5,
    [long]$Seed = 1234,
    [double]$Scale = 1.0,
    [string[]]$Particles = @("e-", "e+")
)

$data = "F:/GEANT4/geant4-v10.7.4-install/share/Geant4-10.7.4/data"
$env:G4LEDATA          = "$data/G4EMLOW7.13"
$env:G4ENSDFSTATEDATA  = "$data/G4ENSDFSTATE2.3"
$env:G4LEVELGAMMADATA  = "$data/PhotonEvaporation5.7"
$env:G4RADIOACTIVEDATA = "$data/RadioactiveDecay5.6"
$env:G4PARTICLEXSDATA  = "$data/G4PARTICLEXS3.1.1"
$env:G4NEUTRONHPDATA   = "$data/G4NDL4.6"
$env:G4PIIDATA         = "$data/G4PII1.3"
$env:G4REALSURFACEDATA = "$data/RealSurface2.2"
$env:G4SAIDXSDATA      = "$data/G4SAIDDATA2.0"
$env:G4ABLADATA        = "$data/G4ABLA3.1"
$env:G4INCLDATA        = "$data/G4INCL1.0"

# MSYS2 MinGW runtime DLLs (toolchain that built the GEANT4 install).
$env:PATH = "C:\tools\msys64\mingw64\bin;" + $env:PATH

if (-not (Test-Path $OutDir)) { New-Item -ItemType Directory -Force $OutDir | Out-Null }

# Energy ladder (MeV) -> base primary count.  Low energies need vastly more
# primaries because the radiative yield ~ E/(E+E_crit), E_crit(air) ~ 88 MeV.
$ladder = [ordered]@{
    0.05 = 8000000
    0.1  = 6000000
    0.2  = 4000000
    0.5  = 2000000
    1.0  = 1500000
    2.0  = 1000000
    5.0  =  600000
    10.0 =  400000
    20.0 =  250000
    50.0 =  150000
    100.0 = 100000
}

foreach ($p in $Particles) {
    $species = if ($p -eq "e+") { "positron" } else { "electron" }
    foreach ($mev in $ladder.Keys) {
        $n = [long]([math]::Max(1000, [math]::Round($ladder[$mev] * $Scale)))
        $tag = ([double]$mev).ToString("0.0###").Replace(".", "p")
        $out = "$OutDir/g4_brems_spectrum_${species}_${tag}MeV.csv"
        & $Exe --particle $p --energy-MeV $mev --events $n --seed $Seed --floor-frac $FloorFrac --out $out
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    }
}
exit 0
