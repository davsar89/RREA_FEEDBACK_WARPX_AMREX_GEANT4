# Run the GEANT4 elastic multiple-scattering slab benchmark used to validate the
# RREA Goudsmit-Saunderson (GS) angle tables (scripts/validate_rrea_gs_vs_
# geant4_slab.py, Part 2).  Fires a pencil e-/e+ beam through an STP dry-air slab
# with G4EmStandardPhysics_option4 and a 100 km production cut (no secondaries):
# the primary undergoes elastic multiple scattering + continuous energy loss only.
#
# Default matrix generates the {100, 500} MeV rows that LOCK the F1 eta-scaling
# fix above the ~81 MeV GS saturation boundary (the pre-existing 0.3-50 MeV slabs
# only exercise the saturated GS path).  Two slab thicknesses per energy give
# s/lambda_el ~ {30, 3000} (lambda_el ~ 9.726e-4 m STP, flat above ~50 MeV):
#   t = 0.03 m -> ~31 collisions (tail / few-scatter regime)
#   t = 3.0  m -> ~3086 collisions (developed multiple-scattering core)
#
# NOTE (option4 model transition): GS msc is used below 100 MeV; at/above 100 MeV
# option4 switches to WentzelVI + single Coulomb scattering.  The 100 MeV primary
# straddles the boundary and drops into GS as it slows; the 500 MeV reference is
# WentzelVI -- both are Geant4's best MSC and the GS-table walk must still match.
#
# NEVER source the install's geant4.sh -- it hardcodes a stale Desktop data path.
# G4LEDATA (G4EMLOW7.13) is MANDATORY for option4's EM models.
param(
    [string]$Exe = "F:/WarpX/tmp/build_g4_reference_dump/g4_msc_slab.exe",
    [string]$OutDir = "F:/WarpX/tmp/scattering_validation",
    [long]$Seed = 1234,
    [long]$Events = 100000,  # match the existing 0.3-50 MeV slab statistics (consistent chi2/dof gate)
    [double[]]$EnergiesMeV = @(100.0, 500.0),
    [double[]]$ThicknessesM = @(0.03, 3.0),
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

foreach ($p in $Particles) {
    $sp = if ($p -eq "e+") { "e+_" } else { "" }
    foreach ($mev in $EnergiesMeV) {
        $estr = ("{0:0.####}" -f $mev)
        foreach ($t in $ThicknessesM) {
            $tstr = ("{0:0.####}" -f $t)
            $out = "$OutDir/msc_slab_${sp}E${estr}MeV_t${tstr}m.csv"
            Write-Host "==> $p  E=$estr MeV  t=$tstr m  ($Events events) -> $out"
            & $Exe --particle $p --energy-MeV $mev --thickness-m $t --events $Events --seed $Seed --out $out
            if ($LASTEXITCODE -ne 0) { Write-Host "FAILED (exit $LASTEXITCODE)"; exit $LASTEXITCODE }
        }
    }
}
Write-Host "msc_slab matrix complete."
exit 0
