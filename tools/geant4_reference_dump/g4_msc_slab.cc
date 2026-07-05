// Elastic multiple-scattering slab benchmark for the RREA Highland
// model validation (2026-07 scattering review).
//
// Fires a pencil e- beam along +z through an STP dry-air (G4_AIR) slab of the
// requested thickness embedded in a vacuum world, with
// G4EmStandardPhysics_option4 (Goudsmit-Saunderson msc below 100 MeV) and a
// huge production cut so no secondaries are generated: the primary undergoes
// elastic multiple scattering + continuous energy loss only. The slab is a
// real geometric volume, so G4 transportation truncates every step (and its
// msc angle) exactly at the exit face; the projected exit angles are recorded
// when the primary leaves through the downstream boundary.
//
// Output CSV: one row per event: theta_x_rad, theta_y_rad, kinetic_MeV.
//
// Usage:
//   g4_msc_slab.exe --energy-MeV 10 --thickness-m 1 --events 100000 \
//       --out msc_slab_10MeV_1m.csv [--seed 1234]

#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>

#include "G4Box.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Electron.hh"
#include "G4Positron.hh"
#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4ParticleGun.hh"
#include "G4PVPlacement.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UserSteppingAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

namespace {

double g_thickness_mm = 1000.0;
std::ofstream g_out;
G4VPhysicalVolume* g_slab_pv = nullptr;

class SlabDetector : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    auto* air = nist->FindOrBuildMaterial("G4_AIR");
    auto* vac = nist->FindOrBuildMaterial("G4_Galactic");
    const double half_z = std::max(2.0 * g_thickness_mm, 1000.0);
    const double half_xy = std::max(20.0 * g_thickness_mm, 1000.0);
    auto* world_s = new G4Box("World", half_xy, half_xy, half_z);
    auto* world_l = new G4LogicalVolume(world_s, vac, "World");
    auto* world_pv = new G4PVPlacement(nullptr, {}, world_l, "World", nullptr, false, 0);
    // Slab occupies z in [0, thickness]; beam starts just upstream in vacuum.
    auto* slab_s = new G4Box("Slab", 0.9 * half_xy, 0.9 * half_xy, 0.5 * g_thickness_mm);
    auto* slab_l = new G4LogicalVolume(slab_s, air, "Slab");
    g_slab_pv = new G4PVPlacement(nullptr, {0.0, 0.0, 0.5 * g_thickness_mm * mm},
                                  slab_l, "Slab", world_l, false, 0);
    return world_pv;
  }
};

class SlabPhysics : public G4VModularPhysicsList {
 public:
  SlabPhysics() {
    RegisterPhysics(new G4EmStandardPhysics_option4());
    SetDefaultCutValue(100.0 * km);  // suppress all secondaries
  }
};

class SlabPrimary : public G4VUserPrimaryGeneratorAction {
 public:
  SlabPrimary(double energy_mev, bool positron) : gun_(1) {
    gun_.SetParticleDefinition(positron
                                   ? static_cast<G4ParticleDefinition*>(G4Positron::Positron())
                                   : static_cast<G4ParticleDefinition*>(G4Electron::Electron()));
    gun_.SetParticleEnergy(energy_mev * MeV);
    gun_.SetParticlePosition({0.0, 0.0, -1.0 * mm});
    gun_.SetParticleMomentumDirection({0.0, 0.0, 1.0});
  }
  void GeneratePrimaries(G4Event* event) override { gun_.GeneratePrimaryVertex(event); }

 private:
  G4ParticleGun gun_;
};

class SlabStepping : public G4UserSteppingAction {
 public:
  void UserSteppingAction(const G4Step* step) override {
    auto* track = step->GetTrack();
    if (track->GetParentID() != 0) {
      track->SetTrackStatus(fStopAndKill);
      return;
    }
    const auto* post = step->GetPostStepPoint();
    // Record on the geometric exit through the downstream slab face.
    if (post->GetStepStatus() == fGeomBoundary &&
        step->GetPreStepPoint()->GetPhysicalVolume() == g_slab_pv) {
      const auto dir = post->GetMomentumDirection();
      if (dir.z() > 0.0 && post->GetPosition().z() >= (g_thickness_mm - 1.0e-3) * mm) {
        char line[128];
        std::snprintf(line, sizeof(line), "%.6e,%.6e,%.6e\n", std::atan2(dir.x(), dir.z()),
                      std::atan2(dir.y(), dir.z()), post->GetKineticEnergy() / MeV);
        g_out << line;
      }
      track->SetTrackStatus(fStopAndKill);  // done either way (exit or side/backscatter)
      return;
    }
    if (track->GetKineticEnergy() < 0.05 * MeV) {
      track->SetTrackStatus(fStopAndKill);  // ranged out inside the slab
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
  const double thickness_m = arg_double(argc, argv, "--thickness-m", 1.0);
  const int events = static_cast<int>(arg_double(argc, argv, "--events", 100000.0));
  const long seed = static_cast<long>(arg_double(argc, argv, "--seed", 1234.0));
  const std::string particle = arg_string(argc, argv, "--particle", "e-");
  const std::string out_path = arg_string(argc, argv, "--out", "msc_slab.csv");
  const bool positron = (particle == "e+");

  g_thickness_mm = thickness_m * 1000.0;
  g_out.open(out_path);
  g_out << "theta_x_rad,theta_y_rad,exit_kinetic_MeV\n";

  CLHEP::HepRandom::setTheSeed(seed);
  auto* run_manager = new G4RunManager();
  run_manager->SetVerboseLevel(0);
  run_manager->SetUserInitialization(new SlabDetector());
  run_manager->SetUserInitialization(new SlabPhysics());
  run_manager->SetUserAction(new SlabPrimary(energy_mev, positron));
  run_manager->SetUserAction(new SlabStepping());
  run_manager->Initialize();
  run_manager->BeamOn(events);
  g_out.close();
  std::printf("wrote %s (%d events, %s E=%.3f MeV, slab=%.3f m STP air)\n", out_path.c_str(),
              events, particle.c_str(), energy_mev, thickness_m);
  delete run_manager;
  return 0;
}
