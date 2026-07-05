# Run the GEANT4 reference dump with explicit data-set environment variables.
# NEVER source the install's geant4.sh -- it hardcodes a stale Desktop data path.
param(
    [string]$Exe = "F:/WarpX/tmp/build_g4_reference_dump/g4_reference_dump.exe",
    [string]$Out = "F:/WarpX/tmp/scattering_validation/ref_emcalc_air.csv",
    [double]$EminKeV = 10.0,
    [double]$EmaxMeV = 1000.0,
    [double]$Ppd = 20.0,
    [double]$CutKeV = 100.0,
    [double]$KappaMin = 0.05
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

$outDir = Split-Path -Parent $Out
if (-not (Test-Path $outDir)) { New-Item -ItemType Directory -Force $outDir | Out-Null }

& $Exe --out $Out --emin-keV $EminKeV --emax-MeV $EmaxMeV --ppd $Ppd --cut-keV $CutKeV --kappa-min $KappaMin
exit $LASTEXITCODE
