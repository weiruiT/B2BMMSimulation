#pragma once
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
inline bool isAnodeHit(int status, double z, double anodeZ) {
  // Garfield coordinates are in cm; the nominal anode tolerance is 2 µm.
  return status == Garfield::StatusLeftDriftMedium && std::abs(z - anodeZ) < 2.e-4;
}
struct Geometry {
  double pitch, gapA, gapB, driftA, driftB, pcb, wire;
  explicit Geometry(const fs::path& directory) {
    double nodes = 0, elements = 0;
    std::ifstream input(directory / "geometry.txt");
    if (!(input >> pitch >> gapA >> gapB >> driftA >> driftB >> pcb >> nodes >> elements >> wire))
      throw std::runtime_error("Cannot read geometry.txt");
    if (!(pitch > wire && wire > 0 && gapA > 0 && gapB > 0 &&
          driftA > 0 && driftB > 0 && pcb > 0 && nodes > 0 && elements > 0))
      throw std::runtime_error("Invalid geometry");
    // ANSYS files and geometry.txt use mm. Garfield coordinates use cm.
    pitch *= 0.1; gapA *= 0.1; gapB *= 0.1;
    driftA *= 0.1; driftB *= 0.1; pcb *= 0.1; wire *= 0.1;
  }
  double anode(int sign) const { return sign * pcb / 2; }
  double meshOuter(int sign) const {
    return anode(sign) + sign * ((sign > 0 ? gapA : gapB) + wire);
  }
  double cathode(int sign) const {
    return meshOuter(sign) + sign * (sign > 0 ? driftA : driftB);
  }
};
inline void setup(Garfield::MediumMagboltz& gas, Garfield::ComponentAnsys123& field,
                  const fs::path& basis, const fs::path& solution, bool initialiseGas) {
  gas.SetComposition("ar", 45., "co2", 15., "cf4", 40.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  // No fitted Penning probability is available; leave transfer disabled.
  if (initialiseGas) {
    gas.SetMaxElectronEnergy(200.);
    if (!gas.Initialise(false)) throw std::runtime_error("Magboltz initialisation failed");
  }
  if (!field.Initialise((basis / "ELIST.lis").string(), (basis / "NLIST.lis").string(),
                        (basis / "MPLIST.lis").string(), solution.string(), "mm"))
    throw std::runtime_error("ComponentAnsys123 could not import the field map");
  field.SetMedium(0, &gas);
  field.EnableMirrorPeriodicityX();
  field.EnableMirrorPeriodicityY();
}
inline void parentDirectory(const fs::path& path) {
  if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
}
}  // namespace b2b
