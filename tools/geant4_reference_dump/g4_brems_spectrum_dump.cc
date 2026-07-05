// Reference bremsstrahlung photon-energy spectrum dump for the RREA
// positron-brems upgrade (2026-07 GS + positron-brems migration, Part B).
//
// Fires a mono-energetic pencil e- OR e+ beam along +z into a compact block of
// DENSE dry air (G4_AIR composition, density scaled up so the full slow-down is
// contained in a small volume) and records the emitted-photon fraction
// kappa = k / E_parent of EVERY discrete bremsstrahlung emission from the
// primary while the parent kinetic energy stays in the top window
// [floor_frac * E_nominal, E_nominal].
//
// Why this is unbiased for the e+/e- SHAPE ratio rho(E,kappa) that Part B needs:
//   * The competition brems-vs-ionization per unit ENERGY LOSS is density
//     independent (both dP_brems/dx and dE_ion/dx scale with density), so the
//     dense-air proxy leaves the emission physics identical to STP while making
//     the geometry compact.  LPM is density dependent but its onset at 1 g/cm3
//     stays far above the 100 MeV ladder cap.
//   * kappa is formed from the ACTUAL pre-step parent energy, so the ionization
//     degradation between emissions does not bias kappa at a given E_parent.
//   * Recording every emission (not only the first) maximises statistics.  The
//     dwell-time weight (1/(dE/dx_total)) that this introduces is a
//     kappa-INDEPENDENT factor per energy, so it cancels exactly when each
//     species' per-energy kappa histogram is normalised to a PDF and the
//     positron/electron ratio is taken bin by bin.  Part B uses that normalised
//     ratio (positron DCS = electron Seltzer-Berger DCS x rho), so the absolute
//     scale comes from the repo SB table, not from this dump.
//
// Uses G4EmStandardPhysics_option4 (eBrem = G4SeltzerBergerModel below 1 GeV,
// identical to the runtime table set) with a low production threshold so the
// discrete channel reaches down to kappa ~ 0.01 * E.
//
// Output CSV (one row per recorded emission; energies in eV):
//   parent_energy_eV, photon_energy_eV
//
// Usage:
//   g4_brems_spectrum_dump.exe --particle e- --energy-MeV 10 --events 2000000 \
//       --seed 1234 --floor-frac 0.5 --out g4_brems_spectrum_e-_10p0MeV.csv

#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>

#include "G4Box.hh"
#include "G4Electron.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Event.hh"
#include "G4Gamma.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4ParticleGun.hh"
#include "G4Positron.hh"
#include "G4ProductionCutsTable.hh"
#include "G4PVPlacement.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UserSteppingAction.hh"
#include "G4RunManager.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VProcess.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

namespace {

double g_half_m = 5.0;
double g_floor_mev = 0.0;  // primary killed (no further records) below this KE
std::ofstream g_out;
long g_n_emissions = 0;
long g_n_events = 0;

constexpr double kEvPerMeV = 1.0e6;

class BremsDetector : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    // Dense air proxy: identical composition/I-value to G4_AIR, density scaled
    // up so a compact block contains the full slow-down.  The brems emission
    // SHAPE is density independent (see file header); LPM onset at 1 g/cm3 is
    // well above the 100 MeV ladder cap.
    auto* air = nist->BuildMaterialWithNewDensity("AIR_DENSE", "G4_AIR", 1.0 * g / cm3);
    const double half = g_half_m * m;
    auto* solid = new G4Box("World", half, half, half);
    auto* logical = new G4LogicalVolume(solid, air, "World");
    return new G4PVPlacement(nullptr, {}, logical, "World", nullptr, false, 0);
  }
};

class BremsPhysics : public G4VModularPhysicsList {
 public:
  BremsPhysics() {
    RegisterPhysics(new G4EmStandardPhysics_option4());
    SetDefaultCutValue(0.001 * mm);  // low threshold: keep soft brems photons
  }
};

class BremsPrimary : public G4VUserPrimaryGeneratorAction {
 public:
  BremsPrimary(double energy_mev, bool positron) : gun_(1) {
    gun_.SetParticleDefinition(positron
                                   ? static_cast<G4ParticleDefinition*>(G4Positron::Positron())
                                   : static_cast<G4ParticleDefinition*>(G4Electron::Electron()));
    gun_.SetParticleEnergy(energy_mev * MeV);
    gun_.SetParticlePosition({0.0, 0.0, -0.9 * g_half_m * m});
    gun_.SetParticleMomentumDirection({0.0, 0.0, 1.0});
  }
  void GeneratePrimaries(G4Event* event) override { gun_.GeneratePrimaryVertex(event); }

 private:
  G4ParticleGun gun_;
};

class BremsStepping : public G4UserSteppingAction {
 public:
  void UserSteppingAction(const G4Step* step) override {
    auto* track = step->GetTrack();
    // Kill any secondary (brems gamma, delta ray) as soon as it starts stepping;
    // its contribution was already read from the primary's emission step.
    if (track->GetParentID() != 0) {
      track->SetTrackStatus(fStopAndKill);
      return;
    }
    const double pre_e = step->GetPreStepPoint()->GetKineticEnergy();
    const auto* post = step->GetPostStepPoint();
    const auto* proc = post->GetProcessDefinedStep();
    if (proc != nullptr && proc->GetProcessName() == "eBrem") {
      // The emitted photon is a secondary created on this step.  eBrem produces
      // a single gamma; take the highest-energy gamma to be safe.
      const auto* secs = step->GetSecondaryInCurrentStep();
      double k = -1.0;
      if (secs != nullptr) {
        for (const auto* sec : *secs) {
          if (sec->GetDefinition() == G4Gamma::Gamma()) {
            const double ke = sec->GetKineticEnergy();
            if (ke > k) k = ke;
          }
        }
      }
      if (k > 0.0 && pre_e > 0.0) {
        char line[96];
        std::snprintf(line, sizeof(line), "%.8e,%.8e\n", pre_e * kEvPerMeV, k * kEvPerMeV);
        g_out << line;
        ++g_n_emissions;
      }
    }
    // Stop tracking once the parent leaves the top energy window: below the
    // floor the near-mono-energetic slice this run targets is exhausted.
    if (track->GetKineticEnergy() < g_floor_mev * MeV) {
      track->SetTrackStatus(fStopAndKill);
    }
  }
};

double arg_double(int argc, char** argv, const char* name, double fallback) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (std::strcmp(argv[i], name) == 0) return std::atof(argv[i + 1]);
  }
  return fallback;
}

std::string arg_string(int argc, char** argv, const char* name, const std::string& fallback) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
  }
  return fallback;
}

}  // namespace

int main(int argc, char** argv) {
  const double energy_mev = arg_double(argc, argv, "--energy-MeV", 10.0);
  const int events = static_cast<int>(arg_double(argc, argv, "--events", 2000000.0));
  const long seed = static_cast<long>(arg_double(argc, argv, "--seed", 1234.0));
  const double floor_frac = arg_double(argc, argv, "--floor-frac", 0.5);
  const std::string particle = arg_string(argc, argv, "--particle", "e-");
  const std::string out_path = arg_string(argc, argv, "--out", "g4_brems_spectrum.csv");
  const bool positron = (particle == "e+");

  g_floor_mev = std::max(0.0, floor_frac) * energy_mev;
  g_out.open(out_path);
  g_out << "parent_energy_eV,photon_energy_eV\n";
  g_out << std::scientific;

  // Allow discrete photon production down to ~100 eV so kappa reaches ~0.01*E
  // even at the 0.05 MeV ladder point (0.01 * 0.05 MeV = 500 eV).
  G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(100.0 * eV, 1.0 * GeV);
  CLHEP::HepRandom::setTheSeed(seed);

  auto* run_manager = new G4RunManager();
  run_manager->SetVerboseLevel(0);
  run_manager->SetUserInitialization(new BremsDetector());
  run_manager->SetUserInitialization(new BremsPhysics());
  run_manager->SetUserAction(new BremsPrimary(energy_mev, positron));
  run_manager->SetUserAction(new BremsStepping());
  run_manager->Initialize();
  g_n_events = events;
  run_manager->BeamOn(events);

  g_out.close();
  std::printf("%s E=%.4f MeV: %ld emissions / %ld primaries (%.3f/primary, floor=%.4f MeV)\n",
              particle.c_str(), energy_mev, g_n_emissions, g_n_events,
              static_cast<double>(g_n_emissions) / std::max(1L, g_n_events), g_floor_mev);
  delete run_manager;
  return 0;
}
