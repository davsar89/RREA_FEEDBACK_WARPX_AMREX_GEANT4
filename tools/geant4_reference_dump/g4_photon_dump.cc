// Reference photon cross-section dump for the RREA photon-transport
// table set (2026-07 Geant4-driven photon migration, Tier 1).
//
// Builds the same minimal GEANT4 session as g4_reference_dump.cc
// (G4EmStandardPhysics_option4 + G4_AIR: identical composition/density/I-value
// to the RREA v4 table set) and uses G4EmCalculator to dump the macroscopic
// photon cross sections that drive the runtime photon tables:
//
//   compt : Compton scattering        (option4 LowEP/KN)
//   phot  : photoelectric absorption  (G4LivermorePhotoElectricModel)
//   conv  : gamma -> e+e- conversion  (nuclear + triplet COMBINED total; Geant4
//           exposes no separate triplet cross section, so the generator anchors
//           this TOTAL and splits it with the XCOM triplet fraction)
//   Rayl  : Rayleigh/coherent scatter (informational; not a charged channel)
//
// ComputeCrossSectionPerVolume returns 1/mm; we emit 1/m (x1000).  Energy is
// emitted in eV.
//
// GRID (revised plan): reuse the exact 82-point XCOM energy grid from
// nist_xcom_air.csv (1 keV -> 1e11 eV) so (a) the runtime guard band is covered,
// (b) the mfp table stays aligned with the photoelectric subshell CDF grid, and
// (c) the photoelectric absorption edges (e.g. Ar K ~3.2 keV) are preserved.
// Duplicated edge energies are evaluated at E*(1-/+1e-6) but written at the
// original energy so the loader's edge-aware duplicate handling is unchanged.
// A separate midpoints CSV (geometric midpoints of adjacent DISTINCT energies)
// is emitted purely for the Tier-1 comparator's off-grid interpolation check.
//
// Output CSV columns (both main and midpoints):
//   energy_eV, compton_inverse_m, photoelectric_inverse_m,
//   pair_conversion_inverse_m, rayleigh_inverse_m
//
// Usage:
//   g4_photon_dump.exe --grid-csv nist_xcom_air.csv --out geant4_photon_xsec_air.csv
//       --midpoints-out geant4_photon_xsec_air_midpoints.csv

#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "G4Box.hh"
#include "G4EmCalculator.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Gamma.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4ParticleGun.hh"
#include "G4PVPlacement.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"

namespace {

class DumpDetector : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* air = G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
    auto* solid = new G4Box("World", 5.0 * m, 5.0 * m, 5.0 * m);
    auto* logical = new G4LogicalVolume(solid, air, "World");
    return new G4PVPlacement(nullptr, {}, logical, "World", nullptr, false, 0);
  }
};

class DumpPhysics : public G4VModularPhysicsList {
 public:
  DumpPhysics() { RegisterPhysics(new G4EmStandardPhysics_option4()); }
};

class DumpPrimary : public G4VUserPrimaryGeneratorAction {
 public:
  DumpPrimary() : gun_(1) {
    gun_.SetParticleDefinition(G4Gamma::Gamma());
    gun_.SetParticleEnergy(10.0 * MeV);
    gun_.SetParticleMomentumDirection({0.0, 0.0, 1.0});
  }
  void GeneratePrimaries(G4Event* event) override { gun_.GeneratePrimaryVertex(event); }

 private:
  G4ParticleGun gun_;
};

std::string arg_string(int argc, char** argv, const char* name, const std::string& fallback) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
  }
  return fallback;
}

constexpr double kEvPerMeV = 1.0e6;
constexpr double kMmPerM = 1.0e3;

// Read the photon_energy_MeV column (2nd field) of nist_xcom_air.csv, preserving
// order and duplicated edge energies.
std::vector<double> read_grid_MeV(const std::string& path) {
  std::vector<double> energies;
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);  // header
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    std::stringstream ss(line);
    std::string edge, mev;
    std::getline(ss, edge, ',');
    if (!std::getline(ss, mev, ',')) continue;
    energies.push_back(std::stod(mev));
  }
  return energies;
}

void write_row(std::ofstream& out, G4EmCalculator& calc, G4Material* air, G4ParticleDefinition* ph,
               double energy_eV_label, double eval_MeV) {
  const double e = eval_MeV * MeV;
  const double s_compt = calc.ComputeCrossSectionPerVolume(e, ph, "compt", air, 0.0);
  const double s_phot = calc.ComputeCrossSectionPerVolume(e, ph, "phot", air, 0.0);
  const double s_conv = calc.ComputeCrossSectionPerVolume(e, ph, "conv", air, 0.0);
  const double s_rayl = calc.ComputeCrossSectionPerVolume(e, ph, "Rayl", air, 0.0);
  char line[320];
  std::snprintf(line, sizeof(line), "%.8e,%.8e,%.8e,%.8e,%.8e\n", energy_eV_label,
                (s_compt / (1.0 / mm)) * kMmPerM, (s_phot / (1.0 / mm)) * kMmPerM,
                (s_conv / (1.0 / mm)) * kMmPerM, (s_rayl / (1.0 / mm)) * kMmPerM);
  out << line;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string grid_path = arg_string(argc, argv, "--grid-csv", "nist_xcom_air.csv");
  const std::string out_path = arg_string(argc, argv, "--out", "geant4_photon_xsec_air.csv");
  const std::string mid_path =
      arg_string(argc, argv, "--midpoints-out", "geant4_photon_xsec_air_midpoints.csv");

  const std::vector<double> grid = read_grid_MeV(grid_path);
  if (grid.size() < 10) {
    std::fprintf(stderr, "grid too short (%zu) from %s\n", grid.size(), grid_path.c_str());
    return 1;
  }

  auto* run_manager = new G4RunManager();
  run_manager->SetVerboseLevel(0);
  run_manager->SetUserInitialization(new DumpDetector());
  run_manager->SetUserInitialization(new DumpPhysics());
  run_manager->SetUserAction(new DumpPrimary());
  run_manager->Initialize();
  run_manager->BeamOn(1);  // force physics-table construction

  auto* air = G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
  G4EmCalculator calc;
  calc.SetVerbose(0);
  auto* ph = G4Gamma::Gamma();

  const char* header =
      "energy_eV,compton_inverse_m,photoelectric_inverse_m,pair_conversion_inverse_m,"
      "rayleigh_inverse_m\n";

  std::ofstream out(out_path);
  out << header;
  const int n = static_cast<int>(grid.size());
  for (int i = 0; i < n; ++i) {
    const double e_mev = grid[i];
    double eval_mev = e_mev;
    const bool dup_prev = (i > 0 && grid[i - 1] == e_mev);
    const bool dup_next = (i + 1 < n && grid[i + 1] == e_mev);
    if (dup_prev) {
      eval_mev = e_mev * (1.0 + 1.0e-6);  // high side of the absorption edge
    } else if (dup_next) {
      eval_mev = e_mev * (1.0 - 1.0e-6);  // low side of the edge
    }
    write_row(out, calc, air, ph, e_mev * kEvPerMeV, eval_mev);
  }
  out.close();

  std::ofstream mid(mid_path);
  mid << header;
  int n_mid = 0;
  for (int i = 0; i + 1 < n; ++i) {
    if (grid[i] == grid[i + 1]) continue;  // skip degenerate duplicated-edge midpoints
    const double mid_mev = std::sqrt(grid[i] * grid[i + 1]);
    write_row(mid, calc, air, ph, mid_mev * kEvPerMeV, mid_mev);
    ++n_mid;
  }
  mid.close();

  std::printf("wrote %s (%d energies on XCOM grid) and %s (%d midpoints)\n", out_path.c_str(), n,
              mid_path.c_str(), n_mid);
  std::printf("material %s: density %.6e g/cm3, I = %.2f eV\n", air->GetName().c_str(),
              air->GetDensity() / (g / cm3), air->GetIonisation()->GetMeanExcitationEnergy() / eV);
  delete run_manager;
  return 0;
}
