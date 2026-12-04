#include "Simulation.hh"
#include "TransportObservables.hh"
#include <Garfield/AvalancheMicroscopic.hh>
#include <Garfield/FundamentalConstants.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineSTL.hh>
#include <Garfield/Sensor.hh>
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>

namespace {
struct Injection {
  double z_cm;
  double preMeshZ_cm;
  double postMeshZ_cm;
  bool transmissionApplicable;
};

Injection injectionPlan(const b2b::Geometry& g, int sign, const std::string& mode,
                        double driftFraction) {
  const double offset_cm = b2b::defaults::meshPlaneOffset_cm;
  if (!(offset_cm > 0. && offset_cm < g.driftGap_cm(sign) &&
        offset_cm < g.amplificationGap_cm(sign)))
    throw std::runtime_error("Statistics plane offset must lie inside both gas gaps");
  const double preMeshZ_cm = g.meshOuterZ_cm(sign) + sign * offset_cm;
  const double postMeshZ_cm = g.meshInnerZ_cm(sign) - sign * offset_cm;
  if (mode == "amp_entry") return {postMeshZ_cm, preMeshZ_cm, postMeshZ_cm, false};
  // Local drift depth is measured AWAY from mesh, sign converts to global z.
  double z_cm = (g.cathodeZ_cm(sign) + g.meshOuterZ_cm(sign)) / 2.;
  if (mode == "drift") z_cm = g.cathodeZ_cm(sign) - sign * b2b::defaults::driftStartOffset_cm;
  if (mode == "mesh") z_cm = g.meshOuterZ_cm(sign) + sign * b2b::defaults::meshStartOffset_cm;
  if (mode == "depth") z_cm = g.meshOuterZ_cm(sign) + sign * driftFraction * g.driftGap_cm(sign);
  if (sign * (z_cm - preMeshZ_cm) <= 0. || sign * (g.cathodeZ_cm(sign) - z_cm) <= 0.)
    throw std::runtime_error("Drift injection must be inside drift gas and upstream of pre-mesh statistics plane");
  return {z_cm, preMeshZ_cm, postMeshZ_cm, true};
}

// Garfield++ ionisation callback is called for all electron lineages, not in
// global chronological order. Take a minimum over times, not first callback.
struct IonisationObservables {
  int sign;
  double anodeZ_cm, meshInnerZ_cm, postMeshZ_cm;
  double firstAmp_ns = b2b::noTime_ns;
  std::size_t upstreamPost = 0;
};
thread_local IonisationObservables* ionisationRecord = nullptr;
thread_local std::vector<Garfield::Point>* stepRecord = nullptr;
void recordStep(double x, double y, double z, double t, double e,
                double kx, double ky, double kz, bool hole) {
  if (hole) throw std::runtime_error("Hole callback is unsupported in this electron-only study");
  if (!stepRecord) return;
  Garfield::Point p;
  p.x = x; p.y = y; p.z = z; p.t = t; p.energy = e;
  p.kx = kx; p.ky = ky; p.kz = kz;
  stepRecord->push_back(p);
}
void recordIonisation(double, double, double z_cm, double t_ns, int, int, Garfield::Medium*) {
  if (!ionisationRecord) return;
  auto& r = *ionisationRecord;
  if (r.sign * (z_cm - r.postMeshZ_cm) > 0.) ++r.upstreamPost;
  if (r.sign * (z_cm - r.anodeZ_cm) >= 0. &&
      r.sign * (z_cm - r.meshInnerZ_cm) < 0. &&
      (!std::isfinite(r.firstAmp_ns) || t_ns < r.firstAmp_ns)) r.firstAmp_ns = t_ns;
}
}

int main(int argc, char** argv) {
  try {
    if (argc < 6 || argc > 10) {
      std::cerr << "Usage: single_electron BASIS PRNSOL A|B EVENTS OUTPUT.csv [SEED] "
                   "[mid_drift|drift|mesh|amp_entry|depth] [summary|standard|debug] [DRIFT_FRACTION]\n";
      return 2;
    }
    const b2b::fs::path basis = argv[1], solution = argv[2], output = argv[5];
    const std::string side = argv[3], mode = argc > 7 ? argv[7] : b2b::defaults::defaultStartMode;
    if ((side != "A" && side != "B") || (mode != "mid_drift" && mode != "drift" &&
        mode != "mesh" && mode != "amp_entry" && mode != "depth"))
      throw std::runtime_error("Invalid side or start mode");
    const std::string outputLevel = argc > 8 ? argv[8] : b2b::defaults::defaultOutputLevel;
    if (outputLevel != "summary" && outputLevel != "standard" && outputLevel != "debug")
      throw std::runtime_error("Invalid output level");
    std::size_t countEnd = 0, seedEnd = 0, fractionEnd = 0;
    const int count = std::stoi(argv[4], &countEnd);
    const unsigned long seedArg = argc > 6 ? std::stoul(argv[6], &seedEnd) : b2b::defaults::seedA;
    const double driftFraction = argc > 9 ? std::stod(argv[9], &fractionEnd) : b2b::defaults::defaultDriftFraction;
    if (count <= 0 || seedArg == 0 || seedArg > std::numeric_limits<unsigned int>::max())
      throw std::runtime_error("EVENTS and SEED must be positive; seed must fit unsigned int");
    if (countEnd != std::string(argv[4]).size() || (argc > 6 && seedEnd != std::string(argv[6]).size()) ||
        (argc > 9 && fractionEnd != std::string(argv[9]).size()) ||
        !std::isfinite(driftFraction) || !(driftFraction > 0. && driftFraction < 1.))
      throw std::runtime_error("Invalid numeric input; drift fraction must be strictly between zero and one");
    const auto seed = static_cast<unsigned int>(seedArg);
    Garfield::RandomEngineSTL collisionEngine;
    collisionEngine.SetSeed(seed);
    Garfield::Random::SetEngine(collisionEngine);
    std::mt19937_64 positionEngine(seed);
    std::uniform_real_distribution<double> positionFraction(0., 1.);
    const b2b::Geometry g(basis);
    Garfield::MediumMagboltz gas;
    Garfield::ComponentAnsys123 field;
    b2b::setup(gas, field, basis, solution, true);
    Garfield::Sensor sensor;
    sensor.AddComponent(&field);
    const double transverseHalfWidth_cm = b2b::defaults::sensorHalfWidth_pitch * g.pitch_cm;
    sensor.SetArea(-transverseHalfWidth_cm, -transverseHalfWidth_cm, g.cathodeZ_cm(-1),
                    transverseHalfWidth_cm, transverseHalfWidth_cm, g.cathodeZ_cm(1));
    Garfield::AvalancheMicroscopic avalanche;
    avalanche.SetSensor(&sensor);
    // Keep legacy microscopic stepping. The native fine drift-line storage
    // resets an internal counter that also controls direction normalisation.
    // Instead capture native pre-step states and match against ordered seeds.
    avalanche.EnableDriftLines(false);
    avalanche.SetUserHandleStep(recordStep);
    avalanche.SetUserHandleIonisation(recordIonisation);
    // No avalanche-size or time cut: preserve gain and collection statistics.
    const int sign = side == "A" ? 1 : -1;
    const auto injection = injectionPlan(g, sign, mode, driftFraction);
    const double z0_cm = injection.z_cm;
    constexpr double creationTime_ns = 0.;
    b2b::parentDirectory(output);
    std::ofstream out(output), endpoints, debugPath;
    const bool saveEndpoints = outputLevel != "summary";
    const bool saveDebug = outputLevel == "debug";
    if (saveEndpoints) endpoints.open(output.string() + ".endpoints.csv");
    if (saveDebug) debugPath.open(output.string() + ".primary_path.csv");
    if (!out || (saveEndpoints && !endpoints) || (saveDebug && !debugPath))
      throw std::runtime_error("Cannot open event/endpoint output");
    out << std::setprecision(17)
        << "event,side,seed,start_mode,x0_cm,y0_cm,z0_cm,ne,ni,n_endpoints,n_collected,t_first_ns,t_mean_ns,t_last_ns"
        << ",initial_electron_id,creation_time_ns,initial_energy_eV,initial_kx,initial_ky,initial_kz"
        << ",pre_mesh_z_cm,post_mesh_z_cm,transmission_applicable,primary_reached_pre,primary_reached_post,primary_status,primary_loss_type"
        << ",pre_mesh_time_ns,post_mesh_time_ns,pre_cross_bracket_ns,post_cross_bracket_ns,first_ionization_amp_ns"
        << ",n_ionizations_upstream_post,descendants_crossed_post,descendants_born_downstream_post"
        << ",drift_time_ns,mesh_transit_time_ns,first_anode_minus_primary_post_ns,first_ionization_amp_minus_primary_post_ns"
        << ",anode_time_spread_ns,anode_arrival_range_ns,effective_gain,collected_electron_charge_magnitude_fC\n";
    if (saveEndpoints) endpoints << std::setprecision(17)
        << "event,endpoint,x0_cm,y0_cm,z0_cm,t0_ns,e0_eV,x1_cm,y1_cm,z1_cm,t1_ns,e1_eV,status,collected\n";
    if (saveDebug) debugPath << std::setprecision(17) << "event,point,x_cm,y_cm,z_cm,t_ns,energy_eV,kx,ky,kz\n";
    for (int event = 0; event < count; ++event) {
      const double x_cm = g.pitch_cm * positionFraction(positionEngine);
      const double y_cm = g.pitch_cm * positionFraction(positionEngine);
      double ex = 0, ey = 0, ez = 0;
      Garfield::Medium* medium = nullptr;
      int initialStatus = 0;
      field.ElectricField(x_cm, y_cm, z0_cm, ex, ey, ez, medium, initialStatus);
      if (initialStatus != 0 || medium != &gas)
        throw std::runtime_error("Initial electron is outside active gas");
      // A zero direction vector requests Garfield++ random initial direction.
      // A single continuous microscopic call preserves the electron at the mesh.
      IonisationObservables ionisations{sign, g.anodeZ_cm(sign), g.meshInnerZ_cm(sign), injection.postMeshZ_cm};
      std::vector<Garfield::Point> stepTrace;
      ionisationRecord = &ionisations;
      stepRecord = &stepTrace;
      if (!avalanche.AvalancheElectron(x_cm, y_cm, z0_cm, creationTime_ns,
                                      b2b::defaults::initialElectronEnergy_eV, 0., 0., 0.)) {
        throw std::runtime_error("Avalanche failed at event " + std::to_string(event));
      }
      ionisationRecord = nullptr;
      stepRecord = nullptr;
      int ne = 0, ni = 0;
      avalanche.GetAvalancheSize(ne, ni);
      const auto nend = avalanche.GetNumberOfElectronEndpoints();
      if (nend == 0) throw std::runtime_error("Avalanche produced no endpoint records");
      const auto& electrons = avalanche.GetElectrons();
      if (electrons.size() != nend || electrons.front().path.empty())
        throw std::runtime_error("Cannot identify primary trajectory");
      const auto stepPaths = b2b::reconstructStepPaths(electrons, stepTrace);
      // Checked against installed AvalancheMicroscopic CPU Normal implementation:
      // the input seed is transported and appended before any secondary stack.
      // Verify its start coordinates/time/energy rather than blindly trusting order.
      const auto& primary = electrons.front();
      const auto& initial = primary.path.front();
      const auto& primarySteps = stepPaths.front();
      if (std::abs(initial.x - x_cm) > 1.e-10 || std::abs(initial.y - y_cm) > 1.e-10 ||
          std::abs(initial.z - z0_cm) > 1.e-10 || std::abs(initial.t - creationTime_ns) > 1.e-10 ||
          std::abs(initial.energy - b2b::defaults::initialElectronEnergy_eV) > 1.e-10 || primary.weight != 1)
        throw std::runtime_error("Primary path identity failed; do not infer transmission");
      b2b::Crossing pre, post;
      if (injection.transmissionApplicable) {
        pre = b2b::firstForwardCrossing(primarySteps, sign, injection.preMeshZ_cm);
        post = b2b::firstForwardCrossing(primarySteps, sign, injection.postMeshZ_cm);
        if (post.reached() && (!pre.reached() || post.time_ns < pre.time_ns))
          throw std::runtime_error("Primary post-mesh crossing has no preceding pre-mesh crossing");
      }
      std::size_t descendantsCrossedPost = 0, descendantsBornDownstreamPost = 0;
      for (std::size_t i = 1; i < electrons.size(); ++i) {
        const auto& child = electrons[i];
        if (child.path.empty() || child.weight != 1)
          throw std::runtime_error("Unresolved descendant trajectory or multiplicity");
        if (sign * (child.path.front().z - injection.postMeshZ_cm) > 0.) {
          if (b2b::firstForwardCrossing(stepPaths[i], sign, injection.postMeshZ_cm).reached())
            ++descendantsCrossedPost;
        } else ++descendantsBornDownstreamPost;
      }
      if (saveDebug) {
        for (std::size_t i = 0; i < primarySteps.size(); ++i) {
          const auto& p = primarySteps[i];
          debugPath << event << ',' << i << ',' << p.x << ',' << p.y << ',' << p.z
                    << ',' << p.t << ',' << p.energy << ',' << p.kx << ',' << p.ky << ',' << p.kz << '\n';
        }
      }
      unsigned int collected = 0;
      double first = std::numeric_limits<double>::infinity(), last = 0, sum = 0;
      b2b::ArrivalMoments moments;
      for (std::size_t i = 0; i < nend; ++i) {
        double xa = 0, ya = 0, za = 0, ta = 0, ea = 0;
        double xb = 0, yb = 0, zb = 0, tb = 0, eb = 0;
        int status = 0;
        avalanche.GetElectronEndpoint(i, xa, ya, za, ta, ea, xb, yb, zb, tb, eb, status);
        const bool hit = b2b::isAnodeHit(status, zb, g.anodeZ_cm(sign));
        if (saveEndpoints) endpoints << event << ',' << i << ',' << xa << ',' << ya << ',' << za << ',' << ta
                  << ',' << ea << ',' << xb << ',' << yb << ',' << zb << ',' << tb << ','
                  << eb << ',' << status << ',' << hit << '\n';
        if (hit) { ++collected; first = std::min(first, tb); last = std::max(last, tb); sum += tb; moments.add(tb); }
      }
      out << event << ',' << side << ',' << seed << ',' << mode << ',' << x_cm << ',' << y_cm << ','
          << z0_cm << ',' << ne << ',' << ni << ',' << nend << ',' << collected << ',';
      if (collected) out << first << ',' << sum / collected << ',' << last;
      else out << "nan,nan,nan";
      // Primary timing estimates are distinct from event-wide (all descendants)
      // ionisation/arrival minima. The latter signed differences can be negative.
      out << ",0," << creationTime_ns << ',' << b2b::defaults::initialElectronEnergy_eV
          << ',' << initial.kx << ',' << initial.ky << ',' << initial.kz
          << ',' << injection.preMeshZ_cm << ',' << injection.postMeshZ_cm << ',' << injection.transmissionApplicable
          << ',' << pre.reached() << ',' << post.reached() << ',' << primary.status << ','
          << b2b::primaryLossType(g, sign, primary.status, primary.path.back())
          << ',' << pre.time_ns << ',' << post.time_ns << ',' << pre.bracket_ns << ',' << post.bracket_ns
          << ',' << ionisations.firstAmp_ns << ',' << ionisations.upstreamPost
          << ',' << descendantsCrossedPost << ',' << descendantsBornDownstreamPost
          << ',' << (pre.time_ns - creationTime_ns) << ',' << (post.time_ns - pre.time_ns)
          << ',' << (collected ? first - post.time_ns : b2b::noTime_ns)
          << ',' << (ionisations.firstAmp_ns - post.time_ns)
          << ',' << moments.spread_ns() << ',' << (collected ? last - first : b2b::noTime_ns)
          << ',' << collected << ',' << collected * Garfield::ElementaryCharge;
      out << '\n';
      out.flush();
      if (saveEndpoints) endpoints.flush();
      if (saveDebug) debugPath.flush();
      std::cout << side << ' ' << event + 1 << '/' << count << " ne=" << ne
                << " collected=" << collected << std::endl;
    }
    if (!out || (saveEndpoints && !endpoints) || (saveDebug && !debugPath))
      throw std::runtime_error("Writing outputs failed");
    return 0;
  } catch (const std::exception& exc) {
    std::cerr << "ERROR: " << exc.what() << '\n';
    return 1;
  }
}
