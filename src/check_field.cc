#include "Simulation.hh"

#include <algorithm>
#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <vector>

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

double parseMagnitude(const std::string& value) {
  std::size_t parsed = 0;
  const double expected = std::stod(value, &parsed);
  if (parsed != value.size() || !std::isfinite(expected) || expected < 0.)
    throw std::runtime_error("Expected a finite nonnegative HV (V) or Ed (V/cm)");
  return expected;
}

struct Closure {
  double voltageDrop_V = 0;
  std::array<double, 3> integrals_V{};
  double residual_V = 0, refinement_V = 0;
};

Closure checkPotentialClosure(Garfield::ComponentAnsys123& field,
                           const Garfield::MediumMagboltz& gas, double x, double y,
                           double zStart, double zEnd, const std::string& label,
                           bool requireDirection) {
  constexpr int intervals = 64;
  std::array<double, intervals + 1> ez{};
  const double dz = (zEnd - zStart) / intervals;
  double startVoltage = 0, endVoltage = 0;
  for (int point = 0; point <= intervals; ++point) {
    const Probe probe = sample(field, x, y, zStart + point * dz);
    if (!inGas(probe, gas) || (requireDirection && probe.ez * dz <= 0.))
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
  const double residualLimit = 0.05 + 0.01 * std::abs(drop);
  const double refinementLimit = 0.01 + 0.002 * std::abs(drop);
  std::cout << label << " field/potential closure: z=" << zStart << " to " << zEnd
            << " cm, drop=" << drop << " V, integrals (17/33/65 points)="
            << integrals[0] << '/' << integrals[1] << '/' << integrals[2]
            << " V, residual=" << residual << " V, last refinement=" << refinement
            << " V\n";
  if ((requireDirection && !(drop > 0.)) || std::abs(residual) > residualLimit ||
      refinement > refinementLimit)
    throw std::runtime_error(label + " field/potential closure failed");
  return {drop, integrals, residual, refinement};
}

constexpr double driftRelativeTolerance = 0.05;
// For a completely unpowered side, the two grounded planes screen opposite-side
// excitations exactly in this model. These absolute floors avoid relative 0/0.
constexpr double offFieldTolerance_Vcm = 1.e-4;
constexpr double offPotentialTolerance_V = 1.e-6;

struct RegionCheck {
  char side;
  const char* region;
  std::optional<double> nominalField_Vcm;
  bool requireDirection;
  bool sideOff;
  std::vector<Probe> probes;
  double meanOutwardEz_Vcm = 0;
  double meanFieldMagnitude_Vcm = 0;
  double maxFieldMagnitude_Vcm = 0;
  double maxAbsVoltage_V = 0;
  Closure closure;
};

double magnitude(const Probe& p) { return std::hypot(p.ex, p.ey, p.ez); }

void sampleRegion(Garfield::ComponentAnsys123& field, const Garfield::MediumMagboltz& gas,
                  RegionCheck& result, double pitch_cm, double inner, double outer,
                  int sign, std::ostream& samples) {
  // Central half of each gap; all these points should be gas. This is a
  // sampled bulk mean, not a whole-gap or near-wire field integral.
  for (double fractionZ : {0.25, 0.375, 0.5, 0.625, 0.75}) {
    for (int ix = 0; ix < 4; ++ix) {
      for (int iy = 0; iy < 4; ++iy) {
        const double x = (ix + 0.5) * pitch_cm / 4;
        const double y = (iy + 0.5) * pitch_cm / 4;
        const double z = inner + fractionZ * (outer - inner);
        const Probe probe = sample(field, x, y, z);
        if (!inGas(probe, gas)) throw std::runtime_error("Bulk sample is not valid gas");
        samples << result.side << ',' << result.region << ',' << x << ',' << y << ',' << z << ','
                << probe.ex << ',' << probe.ey << ',' << probe.ez << ',' << probe.voltage << ','
                << probe.status << ',' << (probe.medium == &gas) << '\n';
        const double fieldMagnitude = magnitude(probe);
        result.probes.push_back(probe);
        result.meanOutwardEz_Vcm += sign * probe.ez;
        result.meanFieldMagnitude_Vcm += fieldMagnitude;
        result.maxFieldMagnitude_Vcm = std::max(result.maxFieldMagnitude_Vcm, fieldMagnitude);
        result.maxAbsVoltage_V = std::max(result.maxAbsVoltage_V, std::abs(probe.voltage));
      }
    }
  }
  result.meanOutwardEz_Vcm /= result.probes.size();
  result.meanFieldMagnitude_Vcm /= result.probes.size();
}

struct SymmetryCheck {
  bool performed = false;
  double maxFieldDifference_Vcm = 0;
  double maxPotentialDifference_V = 0;
  double fieldLimit_Vcm = 0;
  double potentialLimit_V = 0;
};

SymmetryCheck compareSides(const RegionCheck& a, const RegionCheck& b, double voltageScale) {
  SymmetryCheck check;
  check.performed = true;
  // Independent tetrahedral meshes need not have identical sampled interpolants.
  // This screening threshold is 5% of the nominal region field/voltage scale;
  // the absolute floors have units and also handle a fully unpowered detector.
  check.fieldLimit_Vcm = std::max(offFieldTolerance_Vcm,
                                 driftRelativeTolerance * *a.nominalField_Vcm);
  check.potentialLimit_V = std::max(offPotentialTolerance_V,
                                    driftRelativeTolerance * voltageScale);
  for (std::size_t i = 0; i < a.probes.size(); ++i) {
    const auto& p = a.probes[i];
    const auto& q = b.probes[i];
    check.maxFieldDifference_Vcm = std::max(check.maxFieldDifference_Vcm,
        std::hypot(p.ex - q.ex, p.ey - q.ey, p.ez + q.ez));
    check.maxPotentialDifference_V = std::max(check.maxPotentialDifference_V,
                                               std::abs(p.voltage - q.voltage));
  }
  return check;
}

void writeReport(const b2b::fs::path& path, const std::vector<RegionCheck>& checks,
                 const std::array<SymmetryCheck, 2>& symmetry, bool passed) {
  std::ofstream out(path);
  if (!out) throw std::runtime_error("Cannot write runtime field validation report");
  out << std::setprecision(17) << std::boolalpha
      << "{\n  \"status\": \"" << (passed ? "passed" : "failed") << "\",\n"
      << "  \"mesh_convergence\": \"not_tested_no_independent_mesh\",\n"
      << "  \"sample_definition\": \"4x4 transverse cell centers, 5 z samples in central half of each gap\",\n"
      << "  \"amplification_nominal_definition\": \"HV / geometric gap; actual nonuniform sampled mean is diagnostic\",\n"
      << "  \"regions\": [\n";
  for (std::size_t i = 0; i < checks.size(); ++i) {
    const auto& r = checks[i];
    out << (i ? ",\n" : "") << "    {\"side\": \"" << r.side << "\", \"region\": \""
        << r.region << "\", \"sample_count\": " << r.probes.size()
        << ", \"nominal_field_V_per_cm\": ";
    if (r.nominalField_Vcm) out << *r.nominalField_Vcm; else out << "null";
    out << ", \"mean_outward_Ez_V_per_cm\": " << r.meanOutwardEz_Vcm
        << ", \"mean_field_magnitude_V_per_cm\": " << r.meanFieldMagnitude_Vcm
        << ", \"max_sampled_field_magnitude_V_per_cm\": " << r.maxFieldMagnitude_Vcm
        << ", \"max_abs_sampled_potential_V\": " << r.maxAbsVoltage_V
        << ", \"positive_axial_direction_required\": " << r.requireDirection
        << ", \"side_off_checked\": " << r.sideOff
        << ", \"closure_voltage_drop_V\": " << r.closure.voltageDrop_V
        << ", \"closure_integrals_V\": [" << r.closure.integrals_V[0] << ','
        << r.closure.integrals_V[1] << ',' << r.closure.integrals_V[2] << ']'
        << ", \"closure_residual_V\": " << r.closure.residual_V
        << ", \"closure_refinement_V\": " << r.closure.refinement_V << '}';
  }
  out << "\n  ],\n  \"AB_z_reflection\": {\n";
  for (std::size_t i = 0; i < symmetry.size(); ++i) {
    const auto& s = symmetry[i];
    out << (i ? ",\n" : "") << "    \"" << (i ? "drift" : "amplification") << "\": ";
    if (!s.performed) {
      out << "{\"status\": \"skipped_nonidentical_or_unknown_geometry_and_working_point\"}";
    } else {
      const bool ok = s.maxFieldDifference_Vcm <= s.fieldLimit_Vcm &&
                      s.maxPotentialDifference_V <= s.potentialLimit_V;
      out << "{\"status\": \"" << (ok ? "passed" : "failed")
          << "\", \"max_vector_difference_V_per_cm\": " << s.maxFieldDifference_Vcm
          << ", \"max_potential_difference_V\": " << s.maxPotentialDifference_V
          << ", \"field_limit_V_per_cm\": " << s.fieldLimit_Vcm
          << ", \"potential_limit_V\": " << s.potentialLimit_V << '}';
    }
  }
  out << "\n  }\n}\n";
  out.close();
  if (!out) throw std::runtime_error("Cannot finish writing runtime field validation report");
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc != 4 && argc != 6 && !(argc == 9 && std::string(argv[4]) == "--working-point")) {
      std::cerr << "Usage: check_field BASIS PRNSOL OUTPUT.csv [ED_A_VCM ED_B_VCM]\n"
                << "       check_field BASIS PRNSOL OUTPUT.csv --working-point HV_A_V ED_A_VCM HV_B_V ED_B_VCM\n";
      return 2;
    }
    std::array<std::optional<double>, 2> driftField_Vcm{}, meshHv_V{};
    if (argc == 6) driftField_Vcm = {parseMagnitude(argv[4]), parseMagnitude(argv[5])};
    if (argc == 9) {
      meshHv_V = {parseMagnitude(argv[5]), parseMagnitude(argv[7])};
      driftField_Vcm = {parseMagnitude(argv[6]), parseMagnitude(argv[8])};
    }

    const b2b::fs::path basis = argv[1], solution = argv[2], output = argv[3];
    const b2b::Geometry g(basis);
    Garfield::MediumMagboltz gas;
    Garfield::ComponentAnsys123 field;
    b2b::setup(gas, field, basis, solution, false);
    b2b::parentDirectory(output);
    std::ofstream out(output);
    std::ofstream samples(output.parent_path() / "field_samples.csv");
    if (!out || !samples) throw std::runtime_error("Cannot write output");
    const char* header = "side,region,x_cm,y_cm,z_cm,Ex_Vcm,Ey_Vcm,Ez_Vcm,V,status,is_gas\n";
    out << std::setprecision(17) << header;
    samples << std::setprecision(17) << header;
    const double x = g.pitch_cm / 4, y = g.pitch_cm / 4;
    std::vector<RegionCheck> checks;
    std::vector<std::string> failures;
    for (int sign : {1, -1}) {
      const char side = sign > 0 ? 'A' : 'B';
      const int sideIndex = sign > 0 ? 0 : 1;
      const double gap = g.amplificationGap_cm(sign);
      const auto hv = meshHv_V[sideIndex];
      const auto ed = driftField_Vcm[sideIndex];
      const bool sideOff = hv && ed && *hv == 0. && *ed == 0.;
      for (bool drift : {false, true}) {
        const double inner = drift ? g.meshOuterZ_cm(sign) : g.anodeZ_cm(sign);
        const double outer = drift ? g.cathodeZ_cm(sign) : g.anodeZ_cm(sign) + sign * gap;
        const double span = outer - inner;
        const double z = inner + span / 2;
        const char* region = drift ? "drift" : "amplification";
        const std::string label = std::string(1, side) + ' ' + region;
        // A single zero setting does not guarantee a zero local field: the
        // neighbouring powered gap contributes fringing fields through holes.
        const auto nominal = drift ? ed : (hv ? std::optional<double>(*hv / gap) : std::nullopt);
        const bool requireDirection = !nominal || *nominal > 0.;
        RegionCheck check{side, region, nominal, requireDirection, sideOff};
        const Probe probe = sample(field, x, y, z);
        out << side << ',' << region << ',' << x << ',' << y << ',' << z << ','
            << probe.ex << ',' << probe.ey << ',' << probe.ez << ',' << probe.voltage << ','
            << probe.status << ',' << (probe.medium == &gas) << '\n';
        if (!inGas(probe, gas) || (requireDirection && sign * probe.ez <= 0.))
          throw std::runtime_error(label + " probe has invalid gas or field direction");
        if (drift && ed && *ed > 0.) {
          if (std::abs(sign * probe.ez - *ed) > *ed * driftRelativeTolerance)
            failures.push_back(label + " midpoint field differs from nominal by more than 5 percent");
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
        check.closure = checkPotentialClosure(field, gas, x, y, inner + span / 4,
                                              inner + 3 * span / 4, label, requireDirection);
        sampleRegion(field, gas, check, g.pitch_cm, inner, outer, sign, samples);
        if (requireDirection && check.meanOutwardEz_Vcm <= 0.)
          failures.push_back(label + " average field direction is wrong");
        if (drift && ed && *ed > 0. &&
            std::abs(check.meanOutwardEz_Vcm - *ed) > *ed * driftRelativeTolerance)
          failures.push_back(label + " bulk average field differs from nominal by more than 5 percent");
        if (sideOff && (check.maxFieldMagnitude_Vcm > offFieldTolerance_Vcm ||
                        check.maxAbsVoltage_V > offPotentialTolerance_V ||
                        magnitude(probe) > offFieldTolerance_Vcm || std::abs(probe.voltage) > offPotentialTolerance_V))
          failures.push_back(label + " unpowered side has unexpected gas field or potential");
        checks.push_back(std::move(check));
      }
    }
    out.close();
    samples.close();
    if (!out || !samples) throw std::runtime_error("Cannot finish writing output");
    std::array<SymmetryCheck, 2> symmetry;
    if (meshHv_V[0] && meshHv_V[1] && driftField_Vcm[0] && driftField_Vcm[1] &&
        *meshHv_V[0] == *meshHv_V[1] && *driftField_Vcm[0] == *driftField_Vcm[1] &&
        std::abs(g.amplificationGap_cm(1) - g.amplificationGap_cm(-1)) < 1.e-12 &&
        std::abs(g.driftGap_cm(1) - g.driftGap_cm(-1)) < 1.e-12 &&
        ((*meshHv_V[0] > 0. && *driftField_Vcm[0] > 0.) || checks[0].sideOff)) {
      symmetry[0] = compareSides(checks[0], checks[2], *meshHv_V[0]);
      symmetry[1] = compareSides(checks[1], checks[3], *meshHv_V[0] +
                                 *driftField_Vcm[0] * g.driftGap_cm(1));
      for (const auto& check : symmetry) {
        if (check.maxFieldDifference_Vcm > check.fieldLimit_Vcm ||
            check.maxPotentialDifference_V > check.potentialLimit_V)
          failures.push_back("A/B z reflection differs beyond screening tolerance");
      }
    }
    writeReport(output.parent_path() / "field_runtime_validation.json", checks, symmetry,
                failures.empty());
    if (!failures.empty()) {
      for (const auto& failure : failures) std::cerr << "ERROR: " << failure << '\n';
      return 1;
    }
    std::cout << "PASS: gas, field directions, X/Y mirrors and bulk potential closure checked.\n";
    return 0;
  } catch (const std::exception& exc) {
    if (argc >= 4) {
      const b2b::fs::path report = b2b::fs::path(argv[3]).parent_path() / "field_runtime_validation.json";
      if (!b2b::fs::exists(report)) {
        std::ofstream failed(report);
        if (failed) failed << "{\"status\":\"failed\",\"reason\":\"see stderr for field validation error\"}\n";
      }
    }
    std::cerr << "ERROR: " << exc.what() << '\n';
    return 1;
  }
}
