#pragma once
#include "Defaults.hh"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <Garfield/ComponentAnsys123.hh>
#include <Garfield/GarfieldConstants.hh>
#include <Garfield/MediumMagboltz.hh>

namespace b2b {
namespace fs = std::filesystem;
inline bool isAnodeHit(int status, double z_cm, double anodeZ_cm) {
  // The model uses a complete Ge-equivalent plane; an exit into the PCB must
  // also be within the configured tolerance (nominally 2 um) of that plane.
  return status == Garfield::StatusLeftDriftMedium &&
         std::abs(z_cm - anodeZ_cm) < defaults::collectionTolerance_cm;
}
struct Geometry {
  double pitch_cm, amplificationGapA_cm, amplificationGapB_cm;
  double driftGapA_cm, driftGapB_cm, pcbThickness_cm, meshWireDiameter_cm;
  explicit Geometry(const fs::path& directory) {
    // Geometry comes from the exported finite-element data, not an independent
    // runtime parameter set. The nine fields in geometry.txt are in mm (except
    // the two mesh counts); Garfield++ lengths in every following method are cm.
    double nodes = 0, elements = 0;
    std::ifstream input(directory / "geometry.txt");
    if (!(input >> pitch_cm >> amplificationGapA_cm >> amplificationGapB_cm
          >> driftGapA_cm >> driftGapB_cm >> pcbThickness_cm >> nodes >> elements >> meshWireDiameter_cm))
      throw std::runtime_error("Cannot read geometry.txt");
    std::string extra;
    if (input >> extra) throw std::runtime_error("geometry.txt must contain exactly nine values");
    for (double value : {pitch_cm, amplificationGapA_cm, amplificationGapB_cm, driftGapA_cm,
                         driftGapB_cm, pcbThickness_cm, meshWireDiameter_cm, nodes, elements}) {
      if (!std::isfinite(value) || value <= 0.) throw std::runtime_error("Invalid geometry value");
    }
    if (pitch_cm <= meshWireDiameter_cm || std::floor(nodes) != nodes || std::floor(elements) != elements)
      throw std::runtime_error("Invalid geometry");
    constexpr double mm_to_cm = 0.1;
    pitch_cm *= mm_to_cm;
    amplificationGapA_cm *= mm_to_cm; amplificationGapB_cm *= mm_to_cm;
    driftGapA_cm *= mm_to_cm; driftGapB_cm *= mm_to_cm;
    pcbThickness_cm *= mm_to_cm; meshWireDiameter_cm *= mm_to_cm;
  }
  // sign = +1 (A), -1 (B); local distance away from the PCB increases
  // toward each side's cathode. The amplification gap ends at the closest wire surface.
  double amplificationGap_cm(int sign) const { return sign > 0 ? amplificationGapA_cm : amplificationGapB_cm; }
  double driftGap_cm(int sign) const { return sign > 0 ? driftGapA_cm : driftGapB_cm; }
  double anodeZ_cm(int sign) const { return sign * pcbThickness_cm / 2; }
  double meshInnerZ_cm(int sign) const { return anodeZ_cm(sign) + sign * amplificationGap_cm(sign); }
  double meshOuterZ_cm(int sign) const {
    return anodeZ_cm(sign) + sign * (amplificationGap_cm(sign) + meshWireDiameter_cm);
  }
  double cathodeZ_cm(int sign) const {
    return meshOuterZ_cm(sign) + sign * driftGap_cm(sign);
  }
};

// Microscopic collision rates are distinct from a macroscopic gas transport
// table. Only initialise the former for studies that transport electrons.
inline void setupGas(Garfield::MediumMagboltz& gas, bool initialiseGas) {
  if (!gas.SetComposition("ar", defaults::gasAr_percent, "co2", defaults::gasCO2_percent,
                          "cf4", defaults::gasCF4_percent))
    throw std::runtime_error("Cannot configure project gas mixture");
  gas.SetTemperature(defaults::temperature_K);
  gas.SetPressure(defaults::pressure_Torr);
  // A fresh gas starts with Penning disabled. No fitted Penning probability
  // exists, so the configuration validator forbids enabling it.
  if (initialiseGas) {
    gas.SetMaxElectronEnergy(defaults::collisionTableMaxEnergy_eV);
    if (!gas.Initialise(false)) throw std::runtime_error("Magboltz initialisation failed");
  }
}

inline void setupField(Garfield::ComponentAnsys123& field, Garfield::MediumMagboltz& gas,
                       const fs::path& basis, const fs::path& solution) {
  if (!field.Initialise((basis / "ELIST.lis").string(), (basis / "NLIST.lis").string(),
                        (basis / "MPLIST.lis").string(), solution.string(), "mm"))
    throw std::runtime_error("ComponentAnsys123 could not import the field map");
  // ANSYS material 1 is gas; the Garfield++ material index is zero-based.
  // compose_field.py validates the matching material markers before importing.
  field.SetMedium(0, &gas);
  field.EnableMirrorPeriodicityX();
  field.EnableMirrorPeriodicityY();
}

inline void setup(Garfield::MediumMagboltz& gas, Garfield::ComponentAnsys123& field,
                  const fs::path& basis, const fs::path& solution, bool initialiseGas) {
  setupGas(gas, initialiseGas);
  setupField(field, gas, basis, solution);
}
inline void parentDirectory(const fs::path& path) {
  if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
}
}  // namespace b2b
