// Reference photon final-state dump for the RREA photon-transport
// sampler validation (2026-07 Geant4-driven photon migration, Tier 2).
//
// Fires a mono-energetic pencil gamma beam along +z into a compact block of
// DENSE dry air (G4_AIR composition, density scaled up so every primary
// interacts within the volume).  Final-state distributions -- Compton
// Klein-Nishina angle/energy, Sauter-Gavrila photoelectron angle,
// Bethe-Heitler 5D pair energy sharing -- depend only on Z and photon energy,
// NOT on density, so the dense proxy leaves the physics unchanged while making
// the sampling statistically efficient.
//
// Uses G4EmStandardPhysics_option4 (identical to the cross-section dump and the
// runtime table set).  Its default gamma models are exactly the ones the
// runtime samplers approximate:
//   conv  : G4BetheHeitler5DModel       (the reference for the runtime pair
//                                        energy-share CDF table -- the Tier-2
//                                        deliverable)
//   phot  : G4LivermorePhotoElectricModel (SauterGavrila photoelectron angle --
//                                        the reference for the runtime
//                                        Sauter-Gavrila sampler)
//   compt : LowEPComptonModel below 20 MeV, G4KleinNishinaModel above.  The
//           runtime uses a free-electron Klein-Nishina (Khan) sampler; its
//           authoritative reference is the ANALYTIC KN CDF (see the C++
//           sampler smoke and the Python comparator).  This G4 Compton dump is
//           a cross-check -- cleanest at >= 20 MeV, where option4 is pure KN;
//           below 20 MeV the reference carries Doppler/binding (LowEP).
//
// Each event is tracked until the FIRST discrete gamma interaction, whose
// final state is recorded, then the primary and its secondaries are killed.
// One sample per event.
//
// Outputs (one row per event, energy in eV, angles as cos(theta) vs +z):
//   --out-compton : scattered_cos_theta, scattered_photon_eV, recoil_electron_eV
//   --out-photo   : photoelectron_cos_theta, photoelectron_eV
//   --out-pair    : electron_eV, positron_eV, electron_cos_theta, positron_cos_theta
//
// Usage:
//   g4_photon_finalstate.exe --energy-MeV 10 --events 400000 --seed 1234 \
//       --out-compton c.csv --out-photo p.csv --out-pair pair.csv

#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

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
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

namespace {

double g_half_m = 50.0;
std::ofstream g_out_compton;
std::ofstream g_out_photo;
std::ofstream g_out_pair;
long g_n_interactions = 0;
long g_n_events = 0;

constexpr double kEvPerMeV = 1.0e6;

class FinalStateDetector : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    // Dense air proxy: identical composition/I-value to G4_AIR, density scaled
    // up so a compact block is many mean free paths thick at every energy.
    // Final-state distributions are density-independent EXCEPT LPM suppression,
    // which scales with density; 1 g/cm3 (~830x STP) keeps the LPM onset well
    // above the 100 MeV ladder cap while still giving ~100% interaction in a
    // 100 m block.
    auto* air = nist->BuildMaterialWithNewDensity("AIR_DENSE", "G4_AIR", 1.0 * g / cm3);
    const double half = g_half_m * m;
    auto* solid = new G4Box("World", half, half, half);
    auto* logical = new G4LogicalVolume(solid, air, "World");
    return new G4PVPlacement(nullptr, {}, logical, "World", nullptr, false, 0);
  }
};

class FinalStatePhysics : public G4VModularPhysicsList {
 public:
  FinalStatePhysics() {
    RegisterPhysics(new G4EmStandardPhysics_option4());
    SetDefaultCutValue(0.001 * mm);  // low threshold: keep soft secondaries
  }
};

class FinalStatePrimary : public G4VUserPrimaryGeneratorAction {
 public:
  explicit FinalStatePrimary(double energy_mev) : gun_(1) {
    gun_.SetParticleDefinition(G4Gamma::Gamma());
    gun_.SetParticleEnergy(energy_mev * MeV);
    gun_.SetParticlePosition({0.0, 0.0, -0.98 * g_half_m * m});
    gun_.SetParticleMomentumDirection({0.0, 0.0, 1.0});
  }
  void GeneratePrimaries(G4Event* event) override { gun_.GeneratePrimaryVertex(event); }

 private:
  G4ParticleGun gun_;
};

class FinalStateStepping : public G4UserSteppingAction {
 public:
  void UserSteppingAction(const G4Step* step) override {
    auto* track = step->GetTrack();
    // Kill any secondary as soon as it starts stepping -- its final state was
    // already recorded from the primary's interaction step.
    if (track->GetParentID() != 0) {
      track->SetTrackStatus(fStopAndKill);
      return;
    }
    const auto* post = step->GetPostStepPoint();
    const auto* proc = post->GetProcessDefinedStep();
    if (proc == nullptr) return;
    const G4String& name = proc->GetProcessName();

    const double pre_e = step->GetPreStepPoint()->GetKineticEnergy();
    if (name == "compt") {
      const auto dir = post->GetMomentumDirection();
      const double scattered = post->GetKineticEnergy();
      char line[192];
      std::snprintf(line, sizeof(line), "%.8e,%.8e,%.8e\n", dir.z(), scattered * kEvPerMeV,
                    std::max(0.0, (pre_e - scattered) * kEvPerMeV));
      g_out_compton << line;
      ++g_n_interactions;
      track->SetTrackStatus(fStopAndKill);
      return;
    }
    if (name == "phot") {
      RecordPhotoOrPair(step, /*is_pair=*/false);
      track->SetTrackStatus(fStopAndKill);
      return;
    }
    if (name == "conv") {
      RecordPhotoOrPair(step, /*is_pair=*/true);
      track->SetTrackStatus(fStopAndKill);
      return;
    }
  }

 private:
  void RecordPhotoOrPair(const G4Step* step, bool is_pair) {
    const auto* secs = step->GetSecondaryInCurrentStep();
    if (secs == nullptr) return;
    double e_ke = -1.0, p_ke = -1.0, e_cos = 0.0, p_cos = 0.0;
    double photo_ke = -1.0, photo_cos = 0.0;
    for (const auto* sec : *secs) {
      const auto* def = sec->GetDefinition();
      const double ke = sec->GetKineticEnergy();
      const double cz = sec->GetMomentumDirection().z();
      if (def == G4Electron::Electron()) {
        if (e_ke < 0.0 || ke > e_ke) {  // photoelectron / pair electron
          e_ke = ke;
          e_cos = cz;
        }
        if (photo_ke < 0.0 || ke > photo_ke) {
          photo_ke = ke;
          photo_cos = cz;
        }
      } else if (def == G4Positron::Positron()) {
        p_ke = ke;
        p_cos = cz;
      }
    }
    if (is_pair) {
      if (e_ke < 0.0 || p_ke < 0.0) return;  // need both leptons
      // x uses TOTAL energies (kinetic + rest) to match the runtime's
      // electron_energy_fraction convention.
      char line[256];
      std::snprintf(line, sizeof(line), "%.8e,%.8e,%.8e,%.8e\n", e_ke * kEvPerMeV,
                    p_ke * kEvPerMeV, e_cos, p_cos);
      g_out_pair << line;
      ++g_n_interactions;
    } else {
      if (photo_ke < 0.0) return;
      char line[128];
      std::snprintf(line, sizeof(line), "%.8e,%.8e\n", photo_cos, photo_ke * kEvPerMeV);
      g_out_photo << line;
      ++g_n_interactions;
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
  const int events = static_cast<int>(arg_double(argc, argv, "--events", 400000.0));
  const long seed = static_cast<long>(arg_double(argc, argv, "--seed", 1234.0));
  const std::string out_compton = arg_string(argc, argv, "--out-compton", "g4_compton.csv");
  const std::string out_photo = arg_string(argc, argv, "--out-photo", "g4_photo.csv");
  const std::string out_pair = arg_string(argc, argv, "--out-pair", "g4_pair.csv");

  g_out_compton.open(out_compton);
  g_out_compton << "scattered_cos_theta,scattered_photon_eV,recoil_electron_eV\n";
  g_out_photo.open(out_photo);
  g_out_photo << "photoelectron_cos_theta,photoelectron_eV\n";
  g_out_pair.open(out_pair);
  g_out_pair << "electron_eV,positron_eV,electron_cos_theta,positron_cos_theta\n";
  g_out_compton << std::scientific;
  g_out_photo << std::scientific;
  g_out_pair << std::scientific;

  G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(250.0 * eV, 1.0 * GeV);
  CLHEP::HepRandom::setTheSeed(seed);

  auto* run_manager = new G4RunManager();
  run_manager->SetVerboseLevel(0);
  run_manager->SetUserInitialization(new FinalStateDetector());
  run_manager->SetUserInitialization(new FinalStatePhysics());
  run_manager->SetUserAction(new FinalStatePrimary(energy_mev));
  run_manager->SetUserAction(new FinalStateStepping());
  run_manager->Initialize();
  g_n_events = events;
  run_manager->BeamOn(events);

  g_out_compton.close();
  g_out_photo.close();
  g_out_pair.close();
  std::printf("E=%.4f MeV: %ld interactions / %ld events (%.2f%%)\n", energy_mev, g_n_interactions,
              g_n_events, 100.0 * static_cast<double>(g_n_interactions) /
                              std::max(1L, g_n_events));
  delete run_manager;
  return 0;
}
