#include "Simulation.hh"
#include <Garfield/AvalancheMicroscopic.hh>
#include <Garfield/ComponentConstant.hh>
#include <Garfield/FundamentalConstants.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineSTL.hh>
#include <Garfield/Sensor.hh>
#include <Garfield/TrackHeed.hh>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

namespace {
constexpr double electronEnergy_eV = b2b::defaults::initialElectronEnergy_eV;
constexpr double noArrival = std::numeric_limits<double>::quiet_NaN();

struct DriftSlab {
  int sign;
  double zmin, zmax;
  Garfield::ComponentConstant component;
  Garfield::Sensor sensor;
  Garfield::TrackHeed track{&sensor};

  DriftSlab(int side, const b2b::Geometry& g, double transverseHalfWidth,
            Garfield::MediumMagboltz& gas, const std::string& particle, double momentum)
      : sign(side), zmin(std::min(g.meshOuterZ_cm(side), g.cathodeZ_cm(side))),
        zmax(std::max(g.meshOuterZ_cm(side), g.cathodeZ_cm(side))) {
    component.SetArea(-transverseHalfWidth, -transverseHalfWidth, zmin,
                      transverseHalfWidth, transverseHalfWidth, zmax);
    component.SetMedium(&gas);
    component.SetElectricField(0., 0., 0.);
    sensor.AddComponent(&component);
    sensor.SetArea(-transverseHalfWidth, -transverseHalfWidth, zmin,
                   transverseHalfWidth, transverseHalfWidth, zmax);
    track.SetParticle(particle);
    track.SetMomentum(momentum);
    track.EnableDeltaElectronTransport();
    track.EnablePhotonReabsorption(true);
  }

  char label() const { return sign > 0 ? 'A' : 'B'; }

  // For an incoming particle moving along -z, both slabs start at their +z edge.
  double entrance() const { return zmax - std::min(1.e-6, 0.01 * (zmax - zmin)); }
};

struct Arrival {
  std::size_t collected = 0;
  double first = noArrival;

  void add(double time) {
    if (collected++ == 0 || time < first) first = time;
  }

  void merge(const Arrival& other) {
    if (other.collected == 0) return;
    if (collected == 0 || other.first < first) first = other.first;
    collected += other.collected;
  }
};

Arrival transportElectron(Garfield::AvalancheMicroscopic& avalanche,
                          const Garfield::TrackHeed::Electron& electron, double anodeZ) {
  if (!avalanche.AvalancheElectron(electron.x, electron.y, electron.z, electron.t,
                                   electronEnergy_eV, 0., 0., 0.)) {
    throw std::runtime_error("Microscopic transport failed for a HEED electron");
  }
  const auto& endpoints = avalanche.GetElectrons();
  if (endpoints.empty()) throw std::runtime_error("Microscopic transport returned no endpoints");
  Arrival result;
  for (const auto& endpoint : endpoints) {
    if (endpoint.path.empty()) throw std::runtime_error("Empty electron endpoint path");
    const auto& point = endpoint.path.back();
    if (b2b::isAnodeHit(endpoint.status, point.z, anodeZ)) result.add(point.t);
  }
  return result;
}

void simulateSide(DriftSlab& slab, const b2b::Geometry& g, Garfield::Sensor& transportSensor,
                  Garfield::AvalancheMicroscopic& avalanche, Garfield::MediumMagboltz& gas,
                  bool transport, int event, double x, double y, double entryTime,
                  std::ostream& events, std::ostream& clusters, std::ostream& electrons) {
  const char side = slab.label();
  const double entryZ = slab.entrance();
  if (!slab.track.NewTrack(x, y, entryZ, entryTime, 0., 0., -1.)) {
    throw std::runtime_error(std::string("HEED could not generate track on side ") + side);
  }
  const auto& trackClusters = slab.track.GetClusters();
  std::size_t nElectrons = 0;
  std::size_t nTransported = 0;
  Arrival eventArrival;
  for (std::size_t ic = 0; ic < trackClusters.size(); ++ic) {
    const auto& cluster = trackClusters[ic];
    clusters << event << ',' << side << ',' << ic << ',' << cluster.x << ',' << cluster.y
             << ',' << cluster.z << ',' << cluster.t << ',' << cluster.energy
             << ',' << cluster.electrons.size() << '\n';
    nElectrons += cluster.electrons.size();
    for (std::size_t ie = 0; ie < cluster.electrons.size(); ++ie) {
      const auto& e = cluster.electrons[ie];
      const bool accepted = transport && e.z >= slab.zmin && e.z <= slab.zmax &&
                            transportSensor.IsInArea(e.x, e.y, e.z) &&
                            transportSensor.GetMedium(e.x, e.y, e.z) == &gas;
      Arrival arrival;
      if (accepted) {
        arrival = transportElectron(avalanche, e, g.anodeZ_cm(slab.sign));
        eventArrival.merge(arrival);
        ++nTransported;
      }
      electrons << event << ',' << side << ',' << ic << ',' << ie << ',' << e.x << ','
                << e.y << ',' << e.z << ',' << e.t << ',' << accepted << ',' << arrival.collected
                << ',' << arrival.first << '\n';
    }
  }
  events << event << ',' << side << ',' << x << ',' << y << ',' << entryZ << ',' << entryTime
         << ',' << trackClusters.size() << ',' << nElectrons << ',' << nTransported
         << ',' << eventArrival.collected << ',' << eventArrival.first << '\n';
  events.flush();
  clusters.flush();
  electrons.flush();
  std::cout << "Event " << event + 1 << ' ' << side << ": " << trackClusters.size()
            << " clusters, " << nElectrons << " electrons, " << eventArrival.collected
            << " collected" << std::endl;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc != 9) {
      std::cerr << "Usage: heed_track BASIS PRNSOL EVENTS RUN_DIR PARTICLE MOMENTUM_EV_C SEED "
                   "avalanche|ionization\n";
      return 2;
    }
    const b2b::fs::path basis = argv[1], potential = argv[2], run = argv[4];
    std::size_t countEnd = 0, momentumEnd = 0, seedEnd = 0;
    const int count = std::stoi(argv[3], &countEnd);
    const double momentum = std::stod(argv[6], &momentumEnd);
    const unsigned long seedInput = std::stoul(argv[7], &seedEnd);
    if (countEnd != std::string(argv[3]).size() || momentumEnd != std::string(argv[6]).size() ||
        seedEnd != std::string(argv[7]).size() || count <= 0 || !std::isfinite(momentum) ||
        momentum <= 0. || seedInput == 0 || seedInput > std::numeric_limits<unsigned int>::max()) {
      throw std::runtime_error("Expected positive EVENTS, MOMENTUM_EV_C and a positive 32-bit SEED");
    }
    const auto seed = static_cast<unsigned int>(seedInput);
    const std::string particle = argv[5], mode = argv[8];
    const std::vector<std::string> allowed = {"muon", "mu-", "mu+", "pion", "pi-", "pi+",
                                              "proton", "p", "electron", "e-", "e+"};
    if (std::find(allowed.begin(), allowed.end(), particle) == allowed.end()) {
      throw std::runtime_error("Select a muon, pion, proton or electron (signed aliases accepted)");
    }
    if (mode != "avalanche" && mode != "ionization") {
      throw std::runtime_error("Mode must be avalanche or ionization");
    }
    const bool transport = mode == "avalanche";
    const b2b::Geometry g(basis);
    Garfield::MediumMagboltz gas;
    Garfield::ComponentAnsys123 field;
    b2b::setup(gas, field, basis, potential, transport);
    const double transverseHalfWidth = b2b::defaults::sensorHalfWidth_pitch * g.pitch_cm;
    Garfield::Sensor transportSensor;
    transportSensor.AddComponent(&field);
    transportSensor.SetArea(-transverseHalfWidth, -transverseHalfWidth, g.cathodeZ_cm(-1),
                            transverseHalfWidth, transverseHalfWidth, g.cathodeZ_cm(1));
    Garfield::AvalancheMicroscopic avalanche(&transportSensor);
    DriftSlab a(1, g, transverseHalfWidth, gas, particle, momentum);
    DriftSlab b(-1, g, transverseHalfWidth, gas, particle, momentum);
    const double beta = a.track.GetBeta();
    if (!(beta > 0. && beta <= 1.)) throw std::runtime_error("Invalid incident particle velocity");
    const double timeAtB = (a.entrance() - b.entrance()) / (beta * Garfield::SpeedOfLight);

    b2b::fs::create_directories(run / "csv");
    std::ofstream settings(run / "heed_settings.json");
    std::ofstream events(run / "csv/heed_events.csv");
    std::ofstream clusters(run / "csv/heed_clusters.csv");
    std::ofstream electrons(run / "csv/heed_electrons.csv");
    if (!settings || !events || !clusters || !electrons) throw std::runtime_error("Cannot open HEED output files");
    settings << std::setprecision(17)
             << "{\n  \"events\": " << count << ",\n  \"particle\": \"" << particle
             << "\",\n  \"momentum_eV_c\": " << momentum << ",\n  \"beta\": " << beta
             << ",\n  \"seed\": " << seed << ",\n  \"transport\": " << std::boolalpha << transport
             << ",\n  \"direction\": [0, 0, -1],\n  \"delta_transport\": true,"
                "\n  \"photon_reabsorption\": true,\n  \"conduction_start_energy_eV\": "
              << electronEnergy_eV << ",\n  \"drift_bounds_cm\": {\n    \"A\": [" << a.zmin << ", " << a.zmax
             << "],\n    \"B\": [" << b.zmin << ", " << b.zmax << "]\n  }\n}\n";
    settings.close();
    events << std::setprecision(17)
           << "event,side,track_x_cm,track_y_cm,entry_z_cm,entry_t_ns,n_clusters,n_electrons,n_transported,n_collected,t_first_ns\n";
    clusters << std::setprecision(17) << "event,side,cluster,x_cm,y_cm,z_cm,t_ns,energy_eV,n_electrons\n";
    electrons << std::setprecision(17)
              << "event,side,cluster,electron,x_cm,y_cm,z_cm,t_ns,transported,n_collected,t_first_ns\n";

    std::seed_seq sideSequence{seed, 1U};
    std::mt19937_64 eventSeeds(sideSequence);
    std::mt19937_64 positions(seed);
    std::uniform_real_distribution<double> transverse(0., g.pitch_cm);
    Garfield::RandomEngineSTL engine;
    for (int event = 0; event < count; ++event) {
      const double x = transverse(positions);
      const double y = transverse(positions);
      // Give each side its own stream so microscopic transport does not change
      // ionisation in later events or in the other slab.
      engine.SetSeed(static_cast<unsigned int>(eventSeeds()));
      Garfield::Random::SetEngine(engine);
      simulateSide(a, g, transportSensor, avalanche, gas, transport, event, x, y, 0.,
                   events, clusters, electrons);
      engine.SetSeed(static_cast<unsigned int>(eventSeeds()));
      Garfield::Random::SetEngine(engine);
      simulateSide(b, g, transportSensor, avalanche, gas, transport, event, x, y, timeAtB,
                   events, clusters, electrons);
    }
    if (!settings || !events || !clusters || !electrons) throw std::runtime_error("Failed writing HEED outputs");
    return 0;
  } catch (const std::exception& exception) {
    std::cerr << "ERROR: " << exception.what() << '\n';
    return 1;
  }
}
