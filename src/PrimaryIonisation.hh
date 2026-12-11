#pragma once
#include "Simulation.hh"
#include <Garfield/ComponentConstant.hh>
#include <Garfield/Sensor.hh>
#include <Garfield/TrackHeed.hh>
#include <algorithm>

namespace b2b {
// Independent finite gas volumes. The incoming particle is propagated along
// one prescribed straight line between their entrances. Solid interactions
// are absent; delta electrons and photons are transported within each slab.
struct DriftSlab {
  int sign;
  double zmin, zmax;
  Garfield::ComponentConstant component;
  Garfield::Sensor sensor;
  Garfield::TrackHeed track{&sensor};

  DriftSlab(int side, double lowZ, double highZ, double halfWidth,
            Garfield::MediumMagboltz& gas, const std::string& particle, double momentum)
      : sign(side), zmin(lowZ), zmax(highZ) {
    if (!(zmax > zmin) || !(halfWidth > 0.)) throw std::runtime_error("Invalid HEED slab");
    component.SetArea(-halfWidth, -halfWidth, zmin, halfWidth, halfWidth, zmax);
    component.SetMedium(&gas);
    component.SetElectricField(0., 0., 0.);
    sensor.AddComponent(&component);
    sensor.SetArea(-halfWidth, -halfWidth, zmin, halfWidth, halfWidth, zmax);
    track.SetParticle(particle);
    track.SetMomentum(momentum);
    track.EnableDeltaElectronTransport();
    track.EnablePhotonReabsorption(true);
  }
  DriftSlab(int side, const Geometry& g, double halfWidth,
            Garfield::MediumMagboltz& gas, const std::string& particle, double momentum)
      : DriftSlab(side, std::min(g.meshOuterZ_cm(side), g.cathodeZ_cm(side)),
                  std::max(g.meshOuterZ_cm(side), g.cathodeZ_cm(side)),
                  halfWidth, gas, particle, momentum) {}
  char label() const { return sign > 0 ? 'A' : 'B'; }
  // Both tracks enter from the +z edge when the prescribed direction has dz<0.
  double entrance() const { return zmax - std::min(1.e-6, 0.01 * (zmax - zmin)); }
};
}  // namespace b2b
