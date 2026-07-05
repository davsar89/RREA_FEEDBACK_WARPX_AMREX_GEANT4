# Run the GEANT4 photon cross-section dump (Tier 1) and, when requested, the
# photon final-state dump (Tier 2) with explicit data-set environment variables.
# NEVER source the install's geant4.sh -- it hardcodes a stale Desktop data path.
#
# G4LEDATA (G4EMLOW7.13) is MANDATORY here: option4 uses the Livermore
# photoelectric/Rayleigh models, which read their shell/form-factor data from it.
param(
    [string]$XsecExe = "F:/WarpX/tmp/build_g4_reference_dump/g4_photon_dump.exe",
    [string]$XsecOut = "F:/WarpX/tmp/scattering_validation/geant4_photon_xsec_air.csv",
    [string]$XsecMidOut = "F:/WarpX/tmp/scattering_validation/geant4_photon_xsec_air_midpoints.csv",
    [string]$GridCsv = "F:/WarpX/rrea_transport_tables/source_data/nist_xcom_air.csv",
    # Final-state dump (optional; skipped if the exe is absent).
    [string]$FinalExe = "F:/WarpX/tmp/build_g4_reference_dump/g4_photon_finalstate.exe",
    [string]$FinalOutDir = "F:/WarpX/tmp/scattering_validation",
    [int]$FinalEvents = 400000,
    [long]$Seed = 1234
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

if (-not (Test-Path $FinalOutDir)) { New-Item -ItemType Directory -Force $FinalOutDir | Out-Null }
$xsecDir = Split-Path -Parent $XsecOut
if (-not (Test-Path $xsecDir)) { New-Item -ItemType Directory -Force $xsecDir | Out-Null }

# Tier 1: cross-section dump on the XCOM 82-point grid (+ off-grid midpoints).
& $XsecExe --grid-csv $GridCsv --out $XsecOut --midpoints-out $XsecMidOut
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

# Tier 2: final-state dump (Compton recoil+cosTheta, photoelectron polar, pair
# electron-energy fraction) at a fixed incident-energy ladder.  Low energies
# (10-100 keV) give photoelectric statistics; >=1.5 MeV gives pair statistics;
# the whole range exercises Compton.  Cap at 100 MeV (dense-air LPM-safe).
if (Test-Path $FinalExe) {
    foreach ($mev in @(0.01, 0.03, 0.1, 0.3, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0)) {
        $tag = ($mev.ToString("0.0###")).Replace(".", "p")
        & $FinalExe --energy-MeV $mev --events $FinalEvents --seed $Seed `
            --out-compton   "$FinalOutDir/g4_compton_finalstate_${tag}MeV.csv" `
            --out-photo     "$FinalOutDir/g4_photo_finalstate_${tag}MeV.csv" `
            --out-pair      "$FinalOutDir/g4_pair_finalstate_${tag}MeV.csv"
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    }
}
exit 0
