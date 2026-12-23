#pragma once
#include "TransportObservables.hh"
#include <Garfield/AvalancheMicroscopic.hh>
#include <Garfield/FundamentalConstants.hh>
#include <Garfield/Medium.hh>

namespace b2b {
struct IonisationPoint { double x_cm, y_cm, z_cm, t_ns; };
struct TransportObservation {
  int ne=0, ni=0;
  std::vector<std::vector<Garfield::Point>> paths;
  std::vector<IonisationPoint> ionisations;
};

// Both fixed-seed injection and HEED response use this one physical transport
// operation. Callbacks have no carrier ID, so the Phase 1 exact seed-state
// partition is checked after the uninterrupted native avalanche.
class ElectronTransport {
  Garfield::AvalancheMicroscopic& avalanche_;
  inline static thread_local std::vector<Garfield::Point>* stepRecord_=nullptr;
  inline static thread_local std::vector<IonisationPoint>* ionRecord_=nullptr;
  static void step(double x,double y,double z,double t,double e,double kx,double ky,double kz,bool hole) {
    if (hole) throw std::runtime_error("Hole callback unsupported for gas electron study");
    if (!stepRecord_) return;
    Garfield::Point p; p.x=x;p.y=y;p.z=z;p.t=t;p.energy=e;p.kx=kx;p.ky=ky;p.kz=kz;
    stepRecord_->push_back(p);
  }
  static void ionisation(double x,double y,double z,double t,int,int,Garfield::Medium*) {
    if (ionRecord_) ionRecord_->push_back({x,y,z,t});
  }
 public:
  explicit ElectronTransport(Garfield::AvalancheMicroscopic& avalanche):avalanche_(avalanche) {
    avalanche_.EnableDriftLines(false);
    avalanche_.SetUserHandleStep(step);
    avalanche_.SetUserHandleIonisation(ionisation);
  }
  TransportObservation simulate(double x,double y,double z,double t) {
    TransportObservation result;
    std::vector<Garfield::Point> trace;
    stepRecord_=&trace; ionRecord_=&result.ionisations;
    try {
      // HEED conduction electrons have already deposited the delta energy.
      // Inject the configured thermalised seed energy, with isotropic direction.
      if (!avalanche_.AvalancheElectron(x,y,z,t,defaults::initialElectronEnergy_eV,0.,0.,0.))
        throw std::runtime_error("Microscopic avalanche failed");
    } catch (...) { stepRecord_=nullptr; ionRecord_=nullptr; throw; }
    stepRecord_=nullptr; ionRecord_=nullptr;
    avalanche_.GetAvalancheSize(result.ne,result.ni);
    const auto& electrons=avalanche_.GetElectrons();
    if (electrons.empty() || electrons.size()!=avalanche_.GetNumberOfElectronEndpoints() || electrons.front().path.empty())
      throw std::runtime_error("Cannot identify native primary trajectory");
    const auto& p=electrons.front().path.front();
    if (std::abs(p.x-x)>1e-10 || std::abs(p.y-y)>1e-10 || std::abs(p.z-z)>1e-10 || std::abs(p.t-t)>1e-10 ||
        std::abs(p.energy-defaults::initialElectronEnergy_eV)>1e-10 || electrons.front().weight!=1)
      throw std::runtime_error("Native primary seed identity failed");
    result.paths=reconstructStepPaths(electrons,trace);
    return result;
  }
};

inline const char* ionisationRegion(const Geometry& g,int sign,double z) {
  const double u=sign*(z-g.anodeZ_cm(sign));
  const double inner=g.amplificationGap_cm(sign), outer=inner+g.meshWireDiameter_cm;
  if (u<0. || u>outer+g.driftGap_cm(sign)) return "outside";
  if (u<inner) return "amplification";
  if (u<=outer) return "mesh";
  return "drift";
}
inline void retainEarliest(double& t,double candidate) {
  if (std::isfinite(candidate) && (!std::isfinite(t)||candidate<t)) t=candidate;
}
struct PlaneObservation {
  double offset_um, preZ_cm, postZ_cm;
  bool preEligible=false, postEligible=false;
  Crossing primaryPre, primaryPost;
  std::size_t descendantsPost=0, descendantsBornDownstream=0;
  double anyPre_ns=noTime_ns, anyPost_ns=noTime_ns;
  std::size_t yield() const { return static_cast<std::size_t>(primaryPost.reached())+descendantsPost; }
};
inline PlaneObservation measurePlanes(const Geometry& g,int sign,const TransportObservation& obs,double offset_um) {
  const double offset=offset_um*1.e-4;
  if (!(offset>0. && offset<g.driftGap_cm(sign) && offset<g.amplificationGap_cm(sign)))
    throw std::runtime_error("Statistics plane outside gas gap");
  PlaneObservation p{offset_um,g.meshOuterZ_cm(sign)+sign*offset,g.meshInnerZ_cm(sign)-sign*offset};
  p.preEligible=sign*(obs.paths.front().front().z-p.preZ_cm)>0.;
  p.postEligible=sign*(obs.paths.front().front().z-p.postZ_cm)>0.;
  for (std::size_t i=0;i<obs.paths.size();++i) {
    const auto& path=obs.paths[i];
    const bool startsBeforePre=sign*(path.front().z-p.preZ_cm)>0.;
    const bool startsBeforePost=sign*(path.front().z-p.postZ_cm)>0.;
    const Crossing pre=startsBeforePre?firstForwardCrossing(path,sign,p.preZ_cm):Crossing{};
    const Crossing post=startsBeforePost?firstForwardCrossing(path,sign,p.postZ_cm):Crossing{};
    if (startsBeforePre && post.reached() && (!pre.reached() || post.time_ns<pre.time_ns))
      throw std::runtime_error("Post-plane crossing without preceding pre-plane crossing");
    retainEarliest(p.anyPre_ns,pre.time_ns); retainEarliest(p.anyPost_ns,post.time_ns);
    if (i==0) {p.primaryPre=pre;p.primaryPost=post;}
    else if (startsBeforePost) {if (post.reached()) ++p.descendantsPost;}
    else ++p.descendantsBornDownstream;
  }
  return p;
}

// Sum ordered native endpoint arrival times and stable central moments. The
// charge centroid is the electron-count weighted time (all unit charges).
struct CollectedArrival {
  ArrivalMoments moments;
  double first_ns=noTime_ns,last_ns=noTime_ns,sum_ns=0.;
  void add(double t) {
    retainEarliest(first_ns,t);
    if (!std::isfinite(last_ns)||t>last_ns) last_ns=t;
    sum_ns+=t; moments.add(t);
  }
  double mean_ns() const { return moments.count?sum_ns/moments.count:noTime_ns; }
};
inline CollectedArrival collectArrival(const Garfield::AvalancheMicroscopic& avalanche,double anodeZ) {
  CollectedArrival a;
  for (const auto& electron:avalanche.GetElectrons()) {
    if (electron.path.empty()) throw std::runtime_error("Missing native electron endpoint");
    const auto& p=electron.path.back();
    if (isAnodeHit(electron.status,p.z,anodeZ)) a.add(p.t);
  }
  return a;
}
} // namespace b2b
