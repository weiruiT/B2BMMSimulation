#include "TransportObservables.hh"
#include "ElectronTransport.hh"
#include <iostream>

namespace {
Garfield::Point point(double z_cm, double t_ns) {
  Garfield::Point p;
  p.z = z_cm;
  p.t = t_ns;
  return p;
}
void check(bool valid, const char* message) {
  // Do not use assert(): Release builds define NDEBUG.
  if (!valid) throw std::runtime_error(message);
}
}

int main() {
  try {
    const std::vector<Garfield::Point> a{point(2., 0.), point(0., 2.),
      point(2., 4.), point(0., 6.)};
    const auto hitA = b2b::firstForwardCrossing(a, 1, 1.);
    check(hitA.reached() && hitA.time_ns == 1. && hitA.bracket_ns == 2.,
          "A first forward crossing and no repeated count");
    const std::vector<Garfield::Point> b{point(-2., 0.), point(0., 2.)};
    const auto hitB = b2b::firstForwardCrossing(b, -1, -1.);
    check(hitB.time_ns == 1. && hitB.bracket_ns == 2., "B sign convention");
    check(!b2b::firstForwardCrossing({point(0., 0.), point(2., 2.)}, 1, 1.).reached(),
          "reverse crossing must not count");
    check(!b2b::firstForwardCrossing({point(1., 0.), point(0., 2.)}, 1, 1.).reached(),
          "injection on plane does not count as transmission");
    check(!b2b::firstForwardCrossing({point(2., 0.)}, 1, 1.).reached(), "no segment");
    const auto exact = b2b::firstForwardCrossing({point(2., 0.), point(1., 3.)}, 1, 1.);
    check(exact.time_ns == 3., "point on plane at segment end");
    bool threw = false;
    try { b2b::firstForwardCrossing({point(2., 1.), point(0., 0.)}, 1, 1.); }
    catch (const std::runtime_error&) { threw = true; }
    check(threw, "nonchronological path must fail");
    b2b::ArrivalMoments m;
    check(std::isnan(m.spread_ns()), "missing arrival is NaN");
    m.add(10.); check(m.spread_ns() == 0., "one arrival has zero within-event spread");
    m.add(12.); check(m.spread_ns() == 1., "population RMS for two arrivals");
    // Two carrier histories overlap in absolute time. They must be split by
    // the exact seed state, not by globally sorting callbacks.
    Garfield::Electron primary, secondary;
    auto p0 = point(2., 0.), p1 = point(1., 1.), p2 = point(0., 2.);
    auto child0 = p1, child1 = point(0., 1.5);
    child0.energy = 2.;
    primary.path = {p0, p2}; secondary.path = {child0, child1};
    const auto paths = b2b::reconstructStepPaths({primary, secondary}, {p0, p1, child0});
    check(paths.size() == 2 && paths[0].size() == 3 && paths[1].size() == 2,
          "callback partitions preserve seed order and native endpoints");
    threw = false;
    try { b2b::reconstructStepPaths({primary, secondary}, {p0, p1}); }
    catch (const std::runtime_error&) { threw = true; }
    check(threw, "missing secondary callback must fail");
    const b2b::Geometry g(b2b::fs::path(__FILE__).parent_path()/"fixtures/phase2_geometry");
    b2b::TransportObservation synthetic;
    synthetic.paths={{point(.2,0),point(.111,1)},
                     {point(.111,.5),point(.109,1),point(.111,2),point(.109,3)},
                     {point(.109,.8),point(.111,2),point(.108,3)}};
    const auto planes=b2b::measurePlanes(g,1,synthetic,5.);
    check(planes.primaryPre.reached()&&!planes.primaryPost.reached()&&planes.yield()==1&&planes.descendantsPost==1&&planes.descendantsBornDownstream==1,
          "Primary loss, descendant transmission, repeated crossing and downstream birth distinguished");
    check(std::isfinite(planes.anyPost_ns),"Any-lineage crossing exists without primary crossing");
    check(std::string(b2b::ionisationRegion(g,1,.2))=="drift"&&std::string(b2b::ionisationRegion(g,1,.111))=="mesh"&&std::string(b2b::ionisationRegion(g,1,.105))=="amplification",
          "Ionisation classification uses physical mesh envelope");
    std::cout << "PASS transport observable unit checks\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n'; return 1;
  }
}
