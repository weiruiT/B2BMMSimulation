#include "Simulation.hh"

#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

namespace {
struct TransportPoint {
  double field_V_per_cm = 0;
  double driftVelocity_cm_per_ns = 0, longitudinalDiffusion_sqrt_cm = 0;
  double transverseDiffusion_sqrt_cm = 0, townsend_per_cm = 0, attachment_per_cm = 0;
  double velocityError_pct = 0, longitudinalError_pct = 0, transverseError_pct = 0;
  double townsendError_pct = 0, attachmentError_pct = 0;
};

double positiveNumber(const std::string& text) {
  std::size_t used = 0;
  const double value = std::stod(text, &used);
  if (used != text.size() || !std::isfinite(value) || value <= 0)
    throw std::runtime_error("Expected a finite positive electric field in V/cm: " + text);
  return value;
}

int collisionUnits(const std::string& text) {
  std::size_t used = 0;
  const long value = std::stol(text, &used);
  if (used != text.size() || value <= 0 || value > std::numeric_limits<int>::max())
    throw std::runtime_error("Collision units must be a positive integer (multiples of 10^7)");
  return static_cast<int>(value);
}

TransportPoint runMagboltz(Garfield::MediumMagboltz& gas, double field_V_per_cm, int collisions) {
  TransportPoint point;
  point.field_V_per_cm = field_V_per_cm;
  // RunMagboltz returns transport data for a uniform field. B=0; the field
  // direction is its local longitudinal axis, so vz is a speed here, not
  // the signed derivative of the global B2B z coordinate.
  double vx = 0, vy = 0, flux = 0, bulk = 0, ionRate = 0, attachmentRate = 0, lorentz = 0;
  double vxerr = 0, vyerr = 0, fluxerr = 0, bulkerr = 0, ionRateerr = 0, attachmentRateerr = 0;
  double lorentzerr = 0, effectiveTownsendTOF = 0;
  std::array<double, 6> diffusionTensor{};
  gas.RunMagboltz(field_V_per_cm, 0., Garfield::HalfPi, collisions, false,
                  vx, vy, point.driftVelocity_cm_per_ns, flux, bulk,
                  point.longitudinalDiffusion_sqrt_cm, point.transverseDiffusion_sqrt_cm,
                  point.townsend_per_cm, point.attachment_per_cm, ionRate, attachmentRate, lorentz,
                  vxerr, vyerr, point.velocityError_pct, fluxerr, bulkerr,
                  point.longitudinalError_pct, point.transverseError_pct,
                  point.townsendError_pct, point.attachmentError_pct, ionRateerr, attachmentRateerr,
                  lorentzerr, effectiveTownsendTOF, diffusionTensor);
  // Garfield returns diffusion D in sqrt(cm): sigma = D sqrt(L_cm),
  // Townsend/attachment coefficients per cm and percentage Monte Carlo errors.
  // The TOF effective Townsend result has a different estimator and may be
  // unavailable. Report alpha-eta of the returned spatial coefficients instead.
  for (double value : {point.driftVelocity_cm_per_ns, point.longitudinalDiffusion_sqrt_cm,
                       point.transverseDiffusion_sqrt_cm, point.townsend_per_cm,
                       point.attachment_per_cm}) {
    if (!std::isfinite(value) || value < 0.) throw std::runtime_error("Invalid Magboltz transport result");
  }
  if (!(point.driftVelocity_cm_per_ns > 0.) || !(point.longitudinalDiffusion_sqrt_cm > 0.) ||
      !(point.transverseDiffusion_sqrt_cm > 0.))
    throw std::runtime_error("No positive velocity/diffusion returned by Magboltz");
  return point;
}

void writeRelativeError(std::ostream& out, double coefficient, double error_pct) {
  // A relative uncertainty is undefined for a zero measured rate. Magboltz
  // can also return a missing/zero error; do not claim an exact measurement.
  if (coefficient > 0. && std::isfinite(error_pct) && error_pct > 0.) out << error_pct;
  else out << "nan";
}

void writePoint(std::ostream& out, const TransportPoint& p, int collisions) {
  out << p.field_V_per_cm << ',' << p.driftVelocity_cm_per_ns << ','
      << p.longitudinalDiffusion_sqrt_cm << ',' << p.transverseDiffusion_sqrt_cm << ','
      << p.townsend_per_cm << ',' << p.attachment_per_cm << ','
      << p.townsend_per_cm - p.attachment_per_cm << ',' << collisions << ',';
  writeRelativeError(out, p.driftVelocity_cm_per_ns, p.velocityError_pct);
  out << ',';
  writeRelativeError(out, p.longitudinalDiffusion_sqrt_cm, p.longitudinalError_pct);
  out << ',';
  writeRelativeError(out, p.transverseDiffusion_sqrt_cm, p.transverseError_pct);
  out << ',';
  writeRelativeError(out, p.townsend_per_cm, p.townsendError_pct);
  out << ',';
  writeRelativeError(out, p.attachment_per_cm, p.attachmentError_pct);
  out << '\n';
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 4) {
      std::cerr << "Usage: gas_transport OUTPUT.csv COLLISION_UNITS E1_VCM [E2_VCM ...]\n";
      return 2;
    }
    const b2b::fs::path output = argv[1];
    const int collisions = collisionUnits(argv[2]);
    std::vector<double> fields;
    for (int i = 3; i < argc; ++i) {
      const double field = positiveNumber(argv[i]);
      if (!fields.empty() && !(field > fields.back()))
        throw std::runtime_error("Electric field scan must be strictly increasing (stable Magboltz RNG call order)");
      fields.push_back(field);
    }
    Garfield::MediumMagboltz gas;
    // Do not initialise or use microscopic collision rates here. This is a
    // separate macroscopic swarm experiment for the configured mixture.
    b2b::setupGas(gas, false);
    b2b::parentDirectory(output);
    std::ofstream out(output);
    if (!out) throw std::runtime_error("Cannot write gas transport table");
    out << std::setprecision(17)
        << "electric_field_V_per_cm,drift_velocity_cm_per_ns,longitudinal_diffusion_sqrt_cm,"
           "transverse_diffusion_sqrt_cm,townsend_per_cm,attachment_per_cm,effective_townsend_per_cm,"
           "magboltz_collision_units,drift_velocity_error_pct,longitudinal_diffusion_error_pct,"
           "transverse_diffusion_error_pct,townsend_error_pct,attachment_error_pct\n";
    for (double field : fields) {
      std::cout << "Magboltz swarm: E = " << field << " V/cm, B = 0 T, collision units = "
                << collisions << std::endl;
      writePoint(out, runMagboltz(gas, field, collisions), collisions);
      out.flush();
      if (!out) throw std::runtime_error("Cannot write gas transport point");
    }
    out.close();
    if (!out) throw std::runtime_error("Cannot close gas transport output");
    return 0;
  } catch (const std::exception& exc) {
    std::cerr << "ERROR: " << exc.what() << '\n';
    return 1;
  }
}
