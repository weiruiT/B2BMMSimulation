#include "PrimaryIonisation.hh"
#include <Garfield/FundamentalConstants.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineSTL.hh>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>

namespace {
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
struct TrackLine {
  double x, y, z, dx, dy, dz, beta;
};
double finiteNumber(const char* text) {
  std::size_t n = 0;
  const double v = std::stod(text, &n);
  if (n != std::string(text).size() || !std::isfinite(v)) throw std::runtime_error("Invalid numeric argument");
  return v;
}
void minimum(double& value, double candidate) {
  if (!std::isfinite(value) || candidate < value) value = candidate;
}
void generateSide(b2b::DriftSlab& slab, const TrackLine& line, double meshZ, double halfWidth,
                  int event, unsigned int seed, std::ostream& events,
                  std::ostream& clusters, std::ostream& electrons) {
  const double entryZ = slab.entrance();
  const double flight_cm = (entryZ - line.z) / line.dz;
  const double x = line.x + line.dx * flight_cm, y = line.y + line.dy * flight_cm;
  const double entry_ns = flight_cm / (line.beta * Garfield::SpeedOfLight);
  const double path_cm = (slab.zmin - entryZ) / line.dz;
  // Require a full traversal of the z gap. Clipping at lateral edges would
  // change the path-length denominator; reject rather than mislabel it.
  if (std::max(std::abs(x), std::abs(x + line.dx * path_cm)) >= halfWidth ||
      std::max(std::abs(y), std::abs(y + line.dy * path_cm)) >= halfWidth)
    throw std::runtime_error("Track intersects transverse slab boundary");
  if (!slab.track.NewTrack(x, y, entryZ, entry_ns, line.dx, line.dy, line.dz))
    throw std::runtime_error("HEED NewTrack failed");
  const auto& cls = slab.track.GetClusters();
  std::size_t nElectrons = 0, nInside = 0;
  double transferred_eV = 0., nearestCluster_cm = nan, nearestElectron_cm = nan;
  for (std::size_t ic = 0; ic < cls.size(); ++ic) {
    const auto& c = cls[ic];
    const double s_cm = (c.x - x) * line.dx + (c.y - y) * line.dy + (c.z - entryZ) * line.dz;
    const double d_cm = slab.sign * (c.z - meshZ);
    if (s_cm < -1.e-7 || s_cm > path_cm + 1.e-7 || d_cm < -1.e-7)
      throw std::runtime_error("Cluster outside prescribed straight gas path");
    transferred_eV += c.energy;
    minimum(nearestCluster_cm, d_cm);
    clusters << event << ',' << slab.label() << ',' << ic << ',' << c.x << ',' << c.y << ','
             << c.z << ',' << c.t << ',' << s_cm << ',' << d_cm << ',' << c.energy
             << ',' << c.extra << ',' << c.electrons.size() << '\n';
    nElectrons += c.electrons.size();
    for (std::size_t ie = 0; ie < c.electrons.size(); ++ie) {
      const auto& e = c.electrons[ie];
      const bool inside = e.z >= slab.zmin && e.z <= slab.zmax &&
                          std::abs(e.x) < halfWidth && std::abs(e.y) < halfWidth;
      const double de = slab.sign * (e.z - meshZ);
      if (inside) { ++nInside; minimum(nearestElectron_cm, de); }
      // With delta transport enabled, HEED fills conduction electron position
      // and time. e and direction are value-initialised placeholders in this API.
      electrons << event << ',' << slab.label() << ',' << ic << ',' << ie << ','
                << e.x << ',' << e.y << ',' << e.z << ',' << e.t << ',' << de << ',' << inside
                << ',' << e.e << ',' << e.dx << ',' << e.dy << ',' << e.dz << '\n';
    }
  }
  events << event << ',' << slab.label() << ',' << seed << ',' << x << ',' << y << ',' << entryZ
         << ',' << entry_ns << ',' << line.dx << ',' << line.dy << ',' << line.dz << ',' << path_cm
         << ',' << cls.size() << ',' << nElectrons << ',' << nInside << ',' << transferred_eV
         << ',' << nearestCluster_cm << ',' << nearestElectron_cm << ','
         << slab.track.GetClusterDensity() << ',' << slab.track.GetStoppingPower() << '\n';
}
}

int main(int argc, char** argv) {
  try {
    if (argc != 11 && argc != 13) {
      std::cerr << "Usage: primary_heed BASIS EVENTS RUN_DIR MOMENTUM_EV_C SEED A|B|AB GAP_A_MM GAP_B_MM THETA_DEG PHI_DEG [ANCHOR_X_CM ANCHOR_Y_CM]\n";
      return 2;
    }
    const b2b::Geometry g(argv[1]);
    const double countValue = finiteNumber(argv[2]), seedValue = finiteNumber(argv[5]);
    if (countValue < 1 || countValue > 2147483647. || countValue != std::floor(countValue) ||
        seedValue < 1 || seedValue > 4294967295. || seedValue != std::floor(seedValue))
      throw std::runtime_error("Invalid event count or seed");
    const int count = static_cast<int>(countValue);
    const auto seed = static_cast<unsigned int>(seedValue);
    const b2b::fs::path run = argv[3];
    const double momentum = finiteNumber(argv[4]), gapA = finiteNumber(argv[7]) * .1,
                 gapB = finiteNumber(argv[8]) * .1;
    const std::string sides = argv[6];
    // Preserve the original muon default. A signed pion alias is mandatory
    // for pion production, so charge cannot be inferred from an unlabeled run.
    const char* requested = std::getenv("B2B_PRIMARY_PARTICLE");
    const std::string particle = requested ? requested : "muon";
    if (particle!="muon" && particle!="mu-" && particle!="mu+" &&
        particle!="pi-" && particle!="pi+")
      throw std::runtime_error("Use muon, mu-, mu+, pi- or pi+ (explicit pion charge)");
    const double theta_deg = finiteNumber(argv[9]), phi_deg = finiteNumber(argv[10]);
    if (momentum <= 0. || gapA <= 0. || gapB <= 0. || theta_deg < 0. || theta_deg >= 90. ||
        (sides != "A" && sides != "B" && sides != "AB")) throw std::runtime_error("Invalid slab/track parameters");
    const double rad = std::acos(-1.) / 180., theta = theta_deg * rad, phi = phi_deg * rad;
    Garfield::MediumMagboltz gas;
    b2b::setupGas(gas, false);
    const double halfWidth = b2b::defaults::sensorHalfWidth_pitch * g.pitch_cm;
    // Changing the gap here only changes independent gas slabs. Full transport
    // later requires matching, validated ANSYS geometry and electrodes.
    b2b::DriftSlab a(1, g.meshOuterZ_cm(1), g.meshOuterZ_cm(1) + gapA, halfWidth, gas, particle, momentum);
    b2b::DriftSlab b(-1, g.meshOuterZ_cm(-1) - gapB, g.meshOuterZ_cm(-1), halfWidth, gas, particle, momentum);
    const double beta = a.track.GetBeta();
    if (!(beta > 0. && beta <= 1.)) throw std::runtime_error("Invalid incident particle beta");
    TrackLine line{0., 0., a.entrance(), std::sin(theta)*std::cos(phi), std::sin(theta)*std::sin(phi), -std::cos(theta), beta};
    std::mt19937_64 positions(seed);
    std::uniform_real_distribution<double> transverse(0., g.pitch_cm);
    std::seed_seq sideSequence{seed, 1U};
    std::mt19937_64 sideSeeds(sideSequence);
    Garfield::RandomEngineSTL engine;
    b2b::fs::create_directories(run / "csv");
    std::ofstream events(run / "csv/primary_events.csv"), clusters(run / "csv/primary_clusters.csv"),
                  electrons(run / "csv/primary_electrons.csv"), settings(run / "primary_settings.json");
    if (!events || !clusters || !electrons || !settings) throw std::runtime_error("Cannot create primary output tables");
    events << std::setprecision(17) << "event,side,side_seed,entry_x_cm,entry_y_cm,entry_z_cm,entry_t_ns,dx,dy,dz,path_length_cm,n_clusters,n_electrons,n_inside,energy_transfer_eV,nearest_cluster_cm,nearest_electron_cm,heed_density_per_cm,heed_stopping_eV_per_cm\n";
    clusters << std::setprecision(17) << "event,side,cluster,x_cm,y_cm,z_cm,t_ns,track_s_cm,mesh_distance_cm,energy_transfer_eV,secondary_energy_eV,n_electrons\n";
    electrons << std::setprecision(17) << "event,side,cluster,electron,x_cm,y_cm,z_cm,t_ns,mesh_distance_cm,in_drift,heed_energy_placeholder_eV,heed_dx_placeholder,heed_dy_placeholder,heed_dz_placeholder\n";
    const auto start = std::chrono::steady_clock::now();
    for (int event = 0; event < count; ++event) {
      line.x = argc == 13 ? finiteNumber(argv[11]) : transverse(positions);
      line.y = argc == 13 ? finiteNumber(argv[12]) : transverse(positions);
      for (auto* slab : {&a, &b}) {
        const auto stream = static_cast<unsigned int>(sideSeeds());
        if (sides.find(slab->label()) == std::string::npos) continue;
        engine.SetSeed(stream); Garfield::Random::SetEngine(engine);
        generateSide(*slab, line, g.meshOuterZ_cm(slab->sign), halfWidth, event, stream, events, clusters, electrons);
      }
      if ((event + 1) % 1000 == 0 || event + 1 == count) std::cout << "Primary events " << event + 1 << '/' << count << std::endl;
    }
    const double elapsed_s = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    settings << std::setprecision(17) << "{\n\"events\":" << count << ",\"seed\":" << seed
             << ",\"sides\":\"" << sides << "\",\"particle\":\"" << (particle=="muon"?"mu-":particle)
             << "\",\"charge_e\":" << a.track.GetCharge() << ",\"mass_eV_c2\":" << a.track.GetMass()
             << ",\"momentum_eV_c\":" << momentum << ",\"beta\":" << beta
             << ",\"theta_deg\":" << theta_deg << ",\"phi_deg\":" << phi_deg
             << ",\"anchor_z_cm\":" << a.entrance() << ",\"anchor_position_mode\":\"" << (argc == 13 ? "fixed" : "uniform_pitch") << "\""
             << ",\"gap_a_cm\":" << gapA << ",\"gap_b_cm\":" << gapB
             << ",\"mesh_a_z_cm\":" << g.meshOuterZ_cm(1) << ",\"mesh_b_z_cm\":" << g.meshOuterZ_cm(-1)
             << ",\"elapsed_s\":" << elapsed_s << ",\"delta_transport\":true,\"photon_reabsorption\":true,\"coulomb_scattering\":false\n}\n";
    if (!events || !clusters || !electrons || !settings) throw std::runtime_error("Primary table write failed");
    return 0;
  } catch (const std::exception& error) { std::cerr << "ERROR: " << error.what() << '\n'; return 1; }
}
