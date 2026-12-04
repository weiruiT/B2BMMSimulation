#include "Simulation.hh"

#include <array>
#include <iomanip>
#include <iostream>

namespace {
struct Probe {
  double ex = 0, ey = 0, ez = 0, voltage = 0;
  int status = 0;
  Garfield::Medium* medium = nullptr;
};

Probe sample(Garfield::ComponentAnsys123& field, double x, double y, double z) {
  Probe probe;
  field.ElectricField(x, y, z, probe.ex, probe.ey, probe.ez, probe.voltage,
                      probe.medium, probe.status);
  return probe;
}

bool inGas(const Probe& probe, const Garfield::MediumMagboltz& gas) {
  return probe.status == 0 && probe.medium == &gas && std::isfinite(probe.ex) &&
         std::isfinite(probe.ey) && std::isfinite(probe.ez) &&
         std::isfinite(probe.voltage);
}

double parseDriftField(const std::string& value) {
  std::size_t parsed = 0;
  const double expected = std::stod(value, &parsed);
  if (parsed != value.size() || !std::isfinite(expected) || expected <= 0.)
    throw std::runtime_error("Expected a positive nominal drift field in V/cm");
  return expected;
}

void checkPotentialClosure(Garfield::ComponentAnsys123& field,
                           const Garfield::MediumMagboltz& gas, double x, double y,
                           double zStart, double zEnd, const std::string& label) {
  constexpr int intervals = 64;
  std::array<double, intervals + 1> ez{};
  const double dz = (zEnd - zStart) / intervals;
  double startVoltage = 0, endVoltage = 0;
  for (int point = 0; point <= intervals; ++point) {
    const Probe probe = sample(field, x, y, zStart + point * dz);
    if (!inGas(probe, gas) || probe.ez * dz <= 0.)
      throw std::runtime_error(label + " closure path has invalid gas or field direction");
    ez[point] = probe.ez;
    if (point == 0) startVoltage = probe.voltage;
    if (point == intervals) endVoltage = probe.voltage;
  }
  const double drop = startVoltage - endVoltage;
  std::array<double, 3> integrals{};
  const std::array<int, 3> strides{4, 2, 1};
  for (std::size_t i = 0; i < strides.size(); ++i) {
    const int stride = strides[i];
    double sum = (ez.front() + ez.back()) / 2.;
    for (int point = stride; point < intervals; point += stride) sum += ez[point];
    integrals[i] = sum * stride * dz;
  }
  const double residual = integrals.back() - drop;
  const double refinement = std::abs(integrals.back() - integrals[1]);
  const double residualLimit = 0.05 + 0.01 * drop;
  const double refinementLimit = 0.01 + 0.002 * drop;
  std::cout << label << " field/potential closure: z=" << zStart << " to " << zEnd
            << " cm, drop=" << drop << " V, integrals (17/33/65 points)="
            << integrals[0] << '/' << integrals[1] << '/' << integrals[2]
            << " V, residual=" << residual << " V, last refinement=" << refinement
            << " V\n";
  if (!(drop > 0.) || std::abs(residual) > residualLimit || refinement > refinementLimit)
    throw std::runtime_error(label + " field/potential closure failed");
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc != 4 && argc != 6) {
      std::cerr << "Usage: check_field BASIS PRNSOL OUTPUT.csv [ED_A_VCM ED_B_VCM]\n";
      return 2;
    }
    std::array<double, 2> expectedDrift{};
    if (argc == 6) expectedDrift = {parseDriftField(argv[4]), parseDriftField(argv[5])};

    const b2b::fs::path basis = argv[1], solution = argv[2], output = argv[3];
    const b2b::Geometry g(basis);
    Garfield::MediumMagboltz gas;
    Garfield::ComponentAnsys123 field;
    b2b::setup(gas, field, basis, solution, false);
    b2b::parentDirectory(output);
    std::ofstream out(output);
    if (!out) throw std::runtime_error("Cannot write output");
    out << std::setprecision(17) << "side,region,x_cm,y_cm,z_cm,Ex_Vcm,Ey_Vcm,Ez_Vcm,V,status,is_gas\n";
    const double x = g.pitch / 4, y = g.pitch / 4;
    for (int sign : {1, -1}) {
      const char side = sign > 0 ? 'A' : 'B';
      const double gap = sign > 0 ? g.gapA : g.gapB;
      for (bool drift : {false, true}) {
        const double inner = drift ? g.meshOuter(sign) : g.anode(sign);
        const double outer = drift ? g.cathode(sign) : g.anode(sign) + sign * gap;
        const double span = outer - inner;
        const double z = inner + span / 2;
        const char* region = drift ? "drift" : "amplification";
        const std::string label = std::string(1, side) + ' ' + region;
        const Probe probe = sample(field, x, y, z);
        out << side << ',' << region << ',' << x << ',' << y << ',' << z << ','
            << probe.ex << ',' << probe.ey << ',' << probe.ez << ',' << probe.voltage << ','
            << probe.status << ',' << (probe.medium == &gas) << '\n';
        if (!inGas(probe, gas) || sign * probe.ez <= 0.)
          throw std::runtime_error(label + " probe has invalid gas or field direction");
        if (drift && argc == 6) {
          const double expected = expectedDrift[sign > 0 ? 0 : 1];
          if (std::abs(sign * probe.ez - expected) > expected * 0.05)
            throw std::runtime_error(label + " field differs from nominal by more than 5 percent");
        }
        for (bool mirrorX : {true, false}) {
          const Probe reflected = sample(field, mirrorX ? -x : x, mirrorX ? y : -y, z);
          const double expectedEx = mirrorX ? -probe.ex : probe.ex;
          const double expectedEy = mirrorX ? probe.ey : -probe.ey;
          const double tolerance = 1e-5 * (1 + std::abs(probe.ez));
          if (!inGas(reflected, gas) || std::abs(reflected.ex - expectedEx) > tolerance ||
              std::abs(reflected.ey - expectedEy) > tolerance ||
              std::abs(reflected.ez - probe.ez) > tolerance ||
              std::abs(reflected.voltage - probe.voltage) > 1e-6)
            throw std::runtime_error(label + (mirrorX ? " X" : " Y") + " mirror probe failed");
        }
        // Stay away from the electrode and mesh boundaries when testing the interpolant.
        checkPotentialClosure(field, gas, x, y, inner + span / 4, inner + 3 * span / 4, label);
      }
    }
    out.close();
    if (!out) throw std::runtime_error("Cannot finish writing output");
    std::cout << "PASS: gas, field directions, X/Y mirrors and bulk potential closure checked.\n";
    return 0;
  } catch (const std::exception& exc) {
    std::cerr << "ERROR: " << exc.what() << '\n';
    return 1;
  }
}
