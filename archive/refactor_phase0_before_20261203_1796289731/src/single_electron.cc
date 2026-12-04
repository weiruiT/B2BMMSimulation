#include "Simulation.hh"
#include <Garfield/AvalancheMicroscopic.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineSTL.hh>
#include <Garfield/Sensor.hh>
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>

int main(int argc, char** argv) {
  try {
    if (argc < 6 || argc > 8) {
      std::cerr << "Usage: single_electron BASIS PRNSOL A|B EVENTS OUTPUT.csv [SEED] [mid_drift|drift|mesh]\n";
      return 2;
    }
    const b2b::fs::path basis = argv[1], solution = argv[2], output = argv[5];
    const std::string side = argv[3], mode = argc > 7 ? argv[7] : "mid_drift";
    if ((side != "A" && side != "B") || (mode != "mid_drift" && mode != "drift" && mode != "mesh"))
      throw std::runtime_error("Invalid side or start mode");
    const int count = std::stoi(argv[4]);
    const unsigned long seedArg = argc > 6 ? std::stoul(argv[6]) : 20261202UL;
    if (count <= 0 || seedArg == 0 || seedArg > std::numeric_limits<unsigned int>::max())
      throw std::runtime_error("EVENTS and SEED must be positive; seed must fit unsigned int");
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
    sensor.SetArea(-1000 * g.pitch, -1000 * g.pitch, g.cathode(-1),
                    1000 * g.pitch, 1000 * g.pitch, g.cathode(1));
    Garfield::AvalancheMicroscopic avalanche;
    avalanche.SetSensor(&sensor);
    // No avalanche-size or time cut: preserve gain and collection statistics.
    const int sign = side == "A" ? 1 : -1;
    double z0 = (g.cathode(sign) + g.meshOuter(sign)) / 2.;
    if (mode == "drift") z0 = g.cathode(sign) - sign * 0.001;
    if (mode == "mesh") z0 = g.meshOuter(sign) + sign * 0.005;
    if (sign * (z0 - g.meshOuter(sign)) <= 0. ||
        sign * (g.cathode(sign) - z0) <= 0.) {
      throw std::runtime_error("Start mode places the electron outside the drift gap");
    }
    b2b::parentDirectory(output);
    std::ofstream out(output), endpoints(output.string() + ".endpoints.csv");
    if (!out || !endpoints) throw std::runtime_error("Cannot open event/endpoint output");
    out << std::setprecision(17)
        << "event,side,seed,start_mode,x0_cm,y0_cm,z0_cm,ne,ni,n_endpoints,n_collected,t_first_ns,t_mean_ns,t_last_ns\n";
    endpoints << std::setprecision(17)
        << "event,endpoint,x0_cm,y0_cm,z0_cm,t0_ns,e0_eV,x1_cm,y1_cm,z1_cm,t1_ns,e1_eV,status,collected\n";
    for (int event = 0; event < count; ++event) {
      const double x = g.pitch * positionFraction(positionEngine);
      const double y = g.pitch * positionFraction(positionEngine);
      double ex = 0, ey = 0, ez = 0;
      Garfield::Medium* medium = nullptr;
      int initialStatus = 0;
      field.ElectricField(x, y, z0, ex, ey, ez, medium, initialStatus);
      if (initialStatus != 0 || medium != &gas)
        throw std::runtime_error("Initial electron is outside active gas");
      if (!avalanche.AvalancheElectron(x, y, z0, 0., 0.1, 0., 0., 0.)) {
        throw std::runtime_error("Avalanche failed at event " + std::to_string(event));
      }
      int ne = 0, ni = 0;
      avalanche.GetAvalancheSize(ne, ni);
      const auto nend = avalanche.GetNumberOfElectronEndpoints();
      if (nend == 0) throw std::runtime_error("Avalanche produced no endpoint records");
      unsigned int collected = 0;
      double first = std::numeric_limits<double>::infinity(), last = 0, sum = 0;
      for (std::size_t i = 0; i < nend; ++i) {
        double xa = 0, ya = 0, za = 0, ta = 0, ea = 0;
        double xb = 0, yb = 0, zb = 0, tb = 0, eb = 0;
        int status = 0;
        avalanche.GetElectronEndpoint(i, xa, ya, za, ta, ea, xb, yb, zb, tb, eb, status);
        const bool hit = b2b::isAnodeHit(status, zb, g.anode(sign));
        endpoints << event << ',' << i << ',' << xa << ',' << ya << ',' << za << ',' << ta
                  << ',' << ea << ',' << xb << ',' << yb << ',' << zb << ',' << tb << ','
                  << eb << ',' << status << ',' << hit << '\n';
        if (hit) { ++collected; first = std::min(first, tb); last = std::max(last, tb); sum += tb; }
      }
      out << event << ',' << side << ',' << seed << ',' << mode << ',' << x << ',' << y << ','
          << z0 << ',' << ne << ',' << ni << ',' << nend << ',' << collected << ',';
      if (collected) out << first << ',' << sum / collected << ',' << last;
      else out << "nan,nan,nan";
      out << '\n';
      out.flush(); endpoints.flush();
      std::cout << side << ' ' << event + 1 << '/' << count << " ne=" << ne
                << " collected=" << collected << std::endl;
    }
    if (!out || !endpoints) throw std::runtime_error("Writing outputs failed");
    return 0;
  } catch (const std::exception& exc) {
    std::cerr << "ERROR: " << exc.what() << '\n';
    return 1;
  }
}
