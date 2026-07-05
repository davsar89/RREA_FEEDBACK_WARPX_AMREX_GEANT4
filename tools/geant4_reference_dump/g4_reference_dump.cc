// Reference cross-section / stopping-power dump for the RREA
// scattering-table validation (2026-07 scattering review).
//
// Builds a minimal GEANT4 session with G4EmStandardPhysics_option4 and G4_AIR
// (NIST dry air: identical composition/density/I-value to the RREA v4
// table set) and uses G4EmCalculator to dump, on a log energy grid:
//
//   e-  : restricted ionisation dE/dx (delta cut = --cut-keV),
//         unrestricted ionisation dE/dx,
//         hard-delta production Sigma for eIoni above the cut  (= 1/lambda_Moller),
//         bremsstrahlung Sigma above a fractional photon cut kappa_min*E
//         (= 1/lambda_brems for the RREA fractional cutoff convention)
//   e+  : the same four quantities (eIoni Sigma = 1/lambda_Bhabha) plus the
//         in-flight annihilation Sigma.
//
// Output CSV units: eV/m and 1/m in STP dry air (G4_AIR at NIST density).
//
// Usage:
//   g4_reference_dump.exe --out ref_emcalc_air.csv [--emin-keV 10]
//       [--emax-MeV 1000] [--ppd 20] [--cut-keV 100] [--kappa-min 0.05]

#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include "G4Box.hh"
#include "G4EmCalculator.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4Electron.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4ParticleGun.hh"
#include "G4Positron.hh"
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
    gun_.SetParticleDefinition(G4Electron::Electron());
    gun_.SetParticleEnergy(1.0 * MeV);
    gun_.SetParticleMomentumDirection({0.0, 0.0, 1.0});
  }
  void GeneratePrimaries(G4Event* event) override { gun_.GeneratePrimaryVertex(event); }

 private:
  G4ParticleGun gun_;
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

constexpr double kEvPerMeV = 1.0e6;
constexpr double kMmPerM = 1.0e3;

}  // namespace

int main(int argc, char** argv) {
  const std::string out_path = arg_string(argc, argv, "--out", "ref_emcalc_air.csv");
  const double emin_kev = arg_double(argc, argv, "--emin-keV", 10.0);
  const double emax_mev = arg_double(argc, argv, "--emax-MeV", 1000.0);
  const double ppd = arg_double(argc, argv, "--ppd", 20.0);
  const double cut_kev = arg_double(argc, argv, "--cut-keV", 100.0);
  const double kappa_min = arg_double(argc, argv, "--kappa-min", 0.05);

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

  std::ofstream out(out_path);
  out << "energy_MeV,"
      << "el_dedx_ioni_restricted_eV_per_m,el_dedx_ioni_unrestricted_eV_per_m,"
      << "el_sigma_eioni_inverse_m,el_sigma_ebrem_inverse_m,el_dedx_brem_soft_eV_per_m,"
      << "po_dedx_ioni_restricted_eV_per_m,po_dedx_ioni_unrestricted_eV_per_m,"
      << "po_sigma_eioni_inverse_m,po_sigma_ebrem_inverse_m,po_dedx_brem_soft_eV_per_m,"
      << "po_sigma_annihil_inverse_m\n";

  const double emin_mev = emin_kev * 1.0e-3;
  const double cut = cut_kev * keV;
  const int n = static_cast<int>(std::round(ppd * std::log10(emax_mev / emin_mev))) + 1;
  auto* el = G4Electron::Electron();
  auto* po = G4Positron::Positron();

  for (int i = 0; i < n; ++i) {
    const double e_mev =
        emin_mev * std::pow(10.0, std::log10(emax_mev / emin_mev) * i / (n - 1));
    const double e = e_mev * MeV;
    const double gamma_cut = kappa_min * e;

    // ComputeDEDX on the "eIoni" process specifically: restricted collisional
    // stopping power (ComputeElectronicDEDX would sum ALL energy-loss
    // processes including eBrem). cut >= E gives the unrestricted value.
    const double el_dedx_r = calc.ComputeDEDX(e, el, "eIoni", air, cut);
    const double el_dedx_u = calc.ComputeDEDX(e, el, "eIoni", air, e);
    const double po_dedx_r = calc.ComputeDEDX(e, po, "eIoni", air, cut);
    const double po_dedx_u = calc.ComputeDEDX(e, po, "eIoni", air, e);
    // Restricted brems dE/dx with the fractional gamma cut = the soft
    // radiative loss below the RREA discrete-photon cutoff (the term the
    // runtime currently omits; cross-checks B1 stage S5).
    const double el_dedx_bs = calc.ComputeDEDX(e, el, "eBrem", air, gamma_cut);
    const double po_dedx_bs = calc.ComputeDEDX(e, po, "eBrem", air, gamma_cut);

    const double el_s_ioni = calc.ComputeCrossSectionPerVolume(e, el, "eIoni", air, cut);
    const double po_s_ioni = calc.ComputeCrossSectionPerVolume(e, po, "eIoni", air, cut);
    const double el_s_brem = calc.ComputeCrossSectionPerVolume(e, el, "eBrem", air, gamma_cut);
    const double po_s_brem = calc.ComputeCrossSectionPerVolume(e, po, "eBrem", air, gamma_cut);
    const double po_s_anni = calc.ComputeCrossSectionPerVolume(e, po, "annihil", air, 0.0);

    // Convert G4 internal units (MeV/mm, 1/mm) to eV/m and 1/m.
    char line[640];
    std::snprintf(line, sizeof(line),
                  "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n", e_mev,
                  (el_dedx_r / (MeV / mm)) * kEvPerMeV * kMmPerM,
                  (el_dedx_u / (MeV / mm)) * kEvPerMeV * kMmPerM,
                  (el_s_ioni / (1.0 / mm)) * kMmPerM,
                  (el_s_brem / (1.0 / mm)) * kMmPerM,
                  (el_dedx_bs / (MeV / mm)) * kEvPerMeV * kMmPerM,
                  (po_dedx_r / (MeV / mm)) * kEvPerMeV * kMmPerM,
                  (po_dedx_u / (MeV / mm)) * kEvPerMeV * kMmPerM,
                  (po_s_ioni / (1.0 / mm)) * kMmPerM,
                  (po_s_brem / (1.0 / mm)) * kMmPerM,
                  (po_dedx_bs / (MeV / mm)) * kEvPerMeV * kMmPerM,
                  (po_s_anni / (1.0 / mm)) * kMmPerM);
    out << line;
  }
  out.close();
  std::printf("wrote %s (%d energies, cut=%.1f keV, kappa_min=%.3f)\n", out_path.c_str(), n,
              cut_kev, kappa_min);

  const auto* mat = air;
  std::printf("material %s: density %.6e g/cm3, I = %.2f eV\n", mat->GetName().c_str(),
              mat->GetDensity() / (g / cm3), mat->GetIonisation()->GetMeanExcitationEnergy() / eV);
  delete run_manager;
  return 0;
}
