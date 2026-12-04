#pragma once

#include "Simulation.hh"
#include <Garfield/AvalancheMicroscopicTypes.hh>
#include <algorithm>
#include <limits>
#include <vector>

namespace b2b {
inline constexpr double noTime_ns = std::numeric_limits<double>::quiet_NaN();

struct Crossing {
  double time_ns = noTime_ns;
  double bracket_ns = noTime_ns;
  bool reached() const { return std::isfinite(time_ns); }
};

// Primary trajectories are sampled at native pre-step callbacks and at
// termination. A sign change brackets a forward crossing of a virtual plane.
// Interpolation is an estimator, not an exact Garfield++ plane intersection:
// an excursion returning to the same side within one step is not resolved.
inline Crossing firstForwardCrossing(const std::vector<Garfield::Point>& path,
                                     int sideSign, double planeZ_cm) {
  for (std::size_t i = 1; i < path.size(); ++i) {
    const auto& a = path[i - 1];
    const auto& b = path[i];
    if (!std::isfinite(a.z) || !std::isfinite(b.z) ||
        !std::isfinite(a.t) || !std::isfinite(b.t) || b.t < a.t) {
      throw std::runtime_error("Invalid chronological microscopic trajectory");
    }
    const double upstream_cm = sideSign * (a.z - planeZ_cm);
    const double downstream_cm = sideSign * (b.z - planeZ_cm);
    if (upstream_cm > 0. && downstream_cm <= 0.) {
      const double fraction = upstream_cm / (upstream_cm - downstream_cm);
      return {a.t + fraction * (b.t - a.t), b.t - a.t};
    }
  }
  return {};
}

inline bool sameStepState(const Garfield::Point& a, const Garfield::Point& b) {
  return a.x == b.x && a.y == b.y && a.z == b.z && a.t == b.t &&
         a.energy == b.energy && a.kx == b.kx && a.ky == b.ky && a.kz == b.kz;
}

// The current CPU Normal transport appends complete native endpoint records in
// seed-processing order. SetUserHandleStep emits each step's starting state in
// this same order, but has no explicit carrier ID. Match the exact starting
// state (position, time, energy and randomised direction) of each native seed.
// Reject missing or inconsistent partitions rather than attribute a child
// crossing to the injected electron. Zero-step seeds have a one-point native
// path. For an unsupported callback from such a seed, fail closed.
// Do not use EnableDriftLines/SetCollisionSteps(1): this installed Garfield++
// resets nColl on saving a point, changing its normalisation every 100 steps.
inline std::vector<std::vector<Garfield::Point>> reconstructStepPaths(
    const std::vector<Garfield::Electron>& electrons,
    const std::vector<Garfield::Point>& steps) {
  std::vector<std::vector<Garfield::Point>> paths(electrons.size());
  std::size_t cursor = 0;
  for (std::size_t i = 0; i < electrons.size(); ++i) {
    const auto& native = electrons[i].path;
    if (native.empty() || electrons[i].weight != 1)
      throw std::runtime_error("Missing native trajectory or unresolved multiplicity");
    if (native.size() == 1) {
      if (cursor < steps.size() && sameStepState(steps[cursor], native.front()))
        throw std::runtime_error("Cannot attribute callbacks to a zero-step native trajectory");
      paths[i] = native;
      continue;
    }
    if (cursor >= steps.size() || !sameStepState(steps[cursor], native.front()))
      throw std::runtime_error("Step callback does not match native seed state");
    std::size_t next = i + 1;
    while (next < electrons.size() && electrons[next].path.size() == 1) ++next;
    if (next < electrons.size() && electrons[next].path.empty())
      throw std::runtime_error("Missing next native seed state");
    const std::size_t begin = cursor++;
    const double tEnd = native.back().t;
    while (cursor < steps.size()) {
      if (next < electrons.size() && sameStepState(steps[cursor], electrons[next].path.front())) break;
      for (std::size_t skipped = i + 1; skipped < next; ++skipped) {
        if (sameStepState(steps[cursor], electrons[skipped].path.front()))
          throw std::runtime_error("Ambiguous callback from a zero-step seed");
      }
      if (!std::isfinite(steps[cursor].t) || steps[cursor].t < steps[cursor - 1].t || steps[cursor].t > tEnd)
        throw std::runtime_error("Native endpoint and callback chronology disagree");
      ++cursor;
    }
    if (next < electrons.size() && cursor == steps.size())
      throw std::runtime_error("Missing callback seed boundary");
    if (steps[cursor - 1].t > tEnd)
      throw std::runtime_error("Callback after native endpoint");
    paths[i].assign(steps.begin() + begin, steps.begin() + cursor);
    if (!sameStepState(paths[i].back(), native.back())) paths[i].push_back(native.back());
  }
  if (cursor != steps.size()) throw std::runtime_error("Unassigned step callbacks");
  return paths;
}

// The present ANSYS geometry uses two coplanar orthogonal round wires (not
// woven wires). A left-medium status alone cannot identify the conductor.
// Infer wire contact only near the model's cylindrical surfaces; keep the
// native status and an explicit uncertain/other class. This is not a material ID.
inline bool nearMeshSurface(const Geometry& g, int sign,
                            const Garfield::Point& end) {
  const double centerZ_cm = (g.meshInnerZ_cm(sign) + g.meshOuterZ_cm(sign)) / 2.;
  const double radius_cm = g.meshWireDiameter_cm / 2.;
  const double dx_cm = std::remainder(end.x - g.pitch_cm / 2., g.pitch_cm);
  const double dy_cm = std::remainder(end.y - g.pitch_cm / 2., g.pitch_cm);
  const double dz_cm = end.z - centerZ_cm;
  const double distance_cm = std::min(std::hypot(dx_cm, dz_cm), std::hypot(dy_cm, dz_cm));
  return std::abs(distance_cm - radius_cm) < defaults::collectionTolerance_cm;
}

inline const char* primaryLossType(const Geometry& g, int sign, int status,
                                   const Garfield::Point& end) {
  if (isAnodeHit(status, end.z, g.anodeZ_cm(sign))) return "anode";
  if (status == Garfield::StatusAttached) {
    if (sign * (end.z - g.meshOuterZ_cm(sign)) > 0.) return "drift_attachment";
    return "mesh_or_amp_attachment";
  }
  if (status == Garfield::StatusLeftDriftMedium && nearMeshSurface(g, sign, end))
    return "mesh_boundary_inferred";
  if ((status == Garfield::StatusLeftDriftMedium || status == Garfield::StatusLeftDriftArea) &&
      std::abs(end.z - g.cathodeZ_cm(sign)) < defaults::collectionTolerance_cm)
    return "cathode_boundary";
  return "other_status";
}

// Population RMS within ONE avalanche; not the event-to-event timing jitter.
struct ArrivalMoments {
  std::size_t count = 0;
  double mean_ns = 0.;
  double m2_ns2 = 0.;
  void add(double time_ns) {
    const double diff = time_ns - mean_ns;
    mean_ns += diff / ++count;
    m2_ns2 += diff * (time_ns - mean_ns);
  }
  double spread_ns() const {
    return count ? std::sqrt(std::max(0., m2_ns2 / count)) : noTime_ns;
  }
};
}  // namespace b2b
