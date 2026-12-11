#include "Simulation.hh"
#include "TransportObservables.hh"
#include "ElectronTransport.hh"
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
#include <cstdlib>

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
    b2b::ElectronTransport transport(avalanche);
    // No avalanche-size or time cut: preserve gain and collection statistics.
    const int sign = side == "A" ? 1 : -1;
    const auto injection = injectionPlan(g, sign, mode, driftFraction);
    const double z0_cm = injection.z_cm;
    constexpr double creationTime_ns = 0.;
    b2b::parentDirectory(output);
    std::ofstream out(output), endpoints, debugPath;
    const char* phase2Flag=std::getenv("B2B_PHASE2_DIAGNOSTICS");
    const bool phase2=phase2Flag && std::string(phase2Flag)=="1";
    std::ofstream meshOutput, ionisationOutput;
    if (phase2) {
      meshOutput.open(output.string()+".mesh_planes.csv");
      ionisationOutput.open(output.string()+".ionisations.csv");
      if (!meshOutput||!ionisationOutput) throw std::runtime_error("Cannot open Phase 2 diagnostic output");
      meshOutput << std::setprecision(17) << "event,side,offset_um,pre_z_cm,post_z_cm,pre_eligible,post_eligible,primary_pre,primary_post,descendants_post,descendants_born_downstream,any_post,post_yield,primary_pre_ns,primary_post_ns,any_pre_ns,any_post_ns,pre_bracket_ns,post_bracket_ns\n";
      ionisationOutput << std::setprecision(17) << "event,side,ionisation,region,x_cm,y_cm,z_cm,t_ns,field_magnitude_Vcm,field_status\n";
    }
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
      const auto observation=transport.simulate(x_cm,y_cm,z0_cm,creationTime_ns);
      const int ne=observation.ne, ni=observation.ni;
      const auto nend = avalanche.GetNumberOfElectronEndpoints();
      const auto& electrons = avalanche.GetElectrons();
      // Checked against installed AvalancheMicroscopic CPU Normal implementation:
      // the input seed is transported and appended before any secondary stack.
      // Verify its start coordinates/time/energy rather than blindly trusting order.
      const auto& primary = electrons.front();
      const auto& initial = primary.path.front();
      const auto& primarySteps = observation.paths.front();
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
          if (b2b::firstForwardCrossing(observation.paths[i], sign, injection.postMeshZ_cm).reached())
            ++descendantsCrossedPost;
        } else ++descendantsBornDownstreamPost;
      }
      // Keep legacy definitions for the configured plane. Regional ionisation
      // diagnostics use the physical mesh envelope, independent of its offset.
      std::size_t upstreamPost=0;
      double firstAmp_ns=b2b::noTime_ns;
      for (const auto& ion:observation.ionisations) {
        if (sign*(ion.z_cm-injection.postMeshZ_cm)>0.) ++upstreamPost;
        if (sign*(ion.z_cm-g.anodeZ_cm(sign))>=0. && sign*(ion.z_cm-g.meshInnerZ_cm(sign))<0.)
          b2b::retainEarliest(firstAmp_ns,ion.t_ns);
      }
      if (phase2) {
        for (double offset:{2.,5.,10.,20.}) {
          const auto p=b2b::measurePlanes(g,sign,observation,offset);
          meshOutput << event << ',' << side << ',' << offset << ',' << p.preZ_cm << ',' << p.postZ_cm
                     << ',' << p.preEligible << ',' << p.postEligible << ',' << p.primaryPre.reached()
                     << ',' << p.primaryPost.reached() << ',' << p.descendantsPost << ',' << p.descendantsBornDownstream
                     << ',' << (p.yield()>0) << ',' << p.yield() << ',' << p.primaryPre.time_ns << ',' << p.primaryPost.time_ns
                     << ',' << p.anyPre_ns << ',' << p.anyPost_ns << ',' << p.primaryPre.bracket_ns << ',' << p.primaryPost.bracket_ns << '\n';
        }
        // Query the field only after the native avalanche has completed. No
        // field or RNG calls are inserted into microscopic callbacks.
        for (std::size_t i=0;i<observation.ionisations.size();++i) {
          const auto& ion=observation.ionisations[i];
          double ex=0.,ey=0.,ez=0.;int status=0;Garfield::Medium* m=nullptr;
          field.ElectricField(ion.x_cm,ion.y_cm,ion.z_cm,ex,ey,ez,m,status);
          double magnitude=status==0&&m==&gas?std::sqrt(ex*ex+ey*ey+ez*ez):b2b::noTime_ns;
          ionisationOutput << event << ',' << side << ',' << i << ',' << b2b::ionisationRegion(g,sign,ion.z_cm)
                           << ',' << ion.x_cm << ',' << ion.y_cm << ',' << ion.z_cm << ',' << ion.t_ns
                           << ',' << magnitude << ',' << status << '\n';
        }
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
          << ',' << firstAmp_ns << ',' << upstreamPost
          << ',' << descendantsCrossedPost << ',' << descendantsBornDownstreamPost
          << ',' << (pre.time_ns - creationTime_ns) << ',' << (post.time_ns - pre.time_ns)
          << ',' << (collected ? first - post.time_ns : b2b::noTime_ns)
          << ',' << (firstAmp_ns - post.time_ns)
          << ',' << moments.spread_ns() << ',' << (collected ? last - first : b2b::noTime_ns)
          << ',' << collected << ',' << collected * Garfield::ElementaryCharge;
      out << '\n';
      out.flush();
      if (saveEndpoints) endpoints.flush();
      if (saveDebug) debugPath.flush();
      std::cout << side << ' ' << event + 1 << '/' << count << " ne=" << ne
                << " collected=" << collected << std::endl;
    }
    if (!out || (saveEndpoints && !endpoints) || (saveDebug && !debugPath) || (phase2 && (!meshOutput||!ionisationOutput)))
      throw std::runtime_error("Writing outputs failed");
    return 0;
  } catch (const std::exception& exc) {
    std::cerr << "ERROR: " << exc.what() << '\n';
    return 1;
  }
}
