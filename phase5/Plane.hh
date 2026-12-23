#pragma once
#include "InducedSignal.hh"

namespace p5 {
using namespace b2b;
using Path = std::vector<Garfield::Point>;

struct Hit {
  Crossing clock;
  size_t right=0, count=0;
  bool direct=false, eligible=false;
  Garfield::Point point{};
};

inline Hit inspect(const Path& path, int s, double z) {
  Hit hit;
  const auto& start=path.at(0);
  const double delta=s*(start.z-z);
  hit.direct=std::abs(delta)<1.e-12;
  hit.eligible=delta>=1.e-12;
  if (hit.direct) {
    hit.point=start;
    hit.clock={start.t,0.};
  }
  if (!hit.eligible) return hit;
  hit.clock=firstForwardCrossing(path,s,z);
  for (size_t j=1;j<path.size();++j) {
    const auto& a=path[j-1];
    const auto& b=path[j];
    if (s*(a.z-z)<=0 || s*(b.z-z)>0) continue;
    if (++hit.count!=1) continue;
    hit.right=j;
    const double f=(z-a.z)/(b.z-a.z);
    hit.point.x=a.x+f*(b.x-a.x);
    hit.point.y=a.y+f*(b.y-a.y);
    hit.point.z=z;
    hit.point.t=hit.clock.time_ns;
  }
  return hit;
}

inline double phase(double x,double pitch) {return x/pitch-std::floor(x/pitch);}

// Same bin telescoping as the reference engine, evaluated AFTER transport.
// Rebin from the original vertices on a new relative clock. The first primary
// vertex is the interpolated surface point. Never insert it into the avalanche.
inline void downstream(Garfield::ComponentAnsys123& field,const TransportObservation& obs,
                       const Hit& h,const fs::path& file) {
  Garfield::Sensor sensor;
  sensor.AddComponent(&field);
  for (auto k:weightingLabels) sensor.AddElectrode(&field,k);
  sensor.SetTimeWindow(-50.125,.25,3401);
  sensor.ClearSignal();
  sensor.NewSignal();
  const auto bin=[](double t){return int((t+50.125)*4);};
  for (size_t i=0;i<obs.paths.size();i++) {
    const auto& p=obs.paths[i];
    std::vector<double> time;
    std::vector<std::array<double,3>> xyz;
    auto add=[&](const Garfield::Point& x) {
      double t=x.t-h.point.t;
      if (t<0. || t>=800.125) throw std::runtime_error("Relative signal outside window");
      std::array<double,3> v{x.x,x.y,x.z};
      if (time.empty() || t!=time.back() || xyz.back()!=v) {
        time.push_back(t);
        xyz.push_back(v);
      }
    };
    add(i?p.front():h.point);
    for (size_t j=i?1:std::max(size_t(1),h.right);j<p.size();j++) {
      if (bin(time.back())==bin(p[j].t-h.point.t)) continue;
      if (i || j>h.right) add(p[j-1]);
      add(p[j]);
    }
    add(p.back());
    if (time.size()>1) sensor.AddSignalWeightingPotential(-1.,time,xyz);
  }
  std::ofstream out(file);
  out<<std::setprecision(17)<<"t_rel_ns,A_fC_ns,B_fC_ns,AB_fC_ns\n";
  for (int j=0;j<3401;++j) {
    out<<-50.+j*.25;
    for (auto k:weightingLabels) out<<','<<sensor.GetElectronSignal(k,j);
    out<<'\n';
  }
  if (!out.flush()) throw std::runtime_error("Kernel output failed");
}

inline void observe(const fs::path& output, const Geometry& g,int s,
                    const TransportObservation& obs, Garfield::ComponentAnsys123& field) {
  std::ofstream out(output.string()+".ref.csv");
  out<<std::setprecision(17)
     <<"ref_cm,z_ref_cm,eligible,direct,forward_count,child_cross,upstream_births,prior_births,"
       "t_ns,bracket_ns,x_cm,y_cm,dx_cm,dy_cm,phase_x,phase_y,"
       "t_left_ns,E_left_eV,kx_left,ky_left,kz_left,t_right_ns,E_right_eV,kx_right,ky_right,kz_right,kernel\n";
  const auto& p=obs.paths.at(0);
  for (double u:{.015,.020,.030}) {
    const double z=g.meshOuterZ_cm(s)+s*u;
    const auto h=inspect(p,s,z);
    size_t children=0, upstream=0, prior=0;
    for (size_t i=1;i<obs.paths.size();i++)
      if (firstForwardCrossing(obs.paths[i],s,z).reached()) ++children;
    for (auto& ion:obs.ionisations) {
      upstream+=s*(ion.z_cm-z)>0;
      prior+=ion.t_ns<h.clock.time_ns;
    }
    const bool valid=h.clock.reached();
    const bool kernel=valid && u==.020 && !prior;
    if (kernel) downstream(field,obs,h,output.string()+".kernel.csv");
    const double x=valid?h.point.x:noTime_ns, y=valid?h.point.y:noTime_ns;
    out<<u<<','<<z<<','<<h.eligible<<','<<h.direct<<','<<h.count<<','<<children
       <<','<<upstream<<','<<prior<<','<<h.clock.time_ns<<','<<h.clock.bracket_ns
       <<','<<x<<','<<y<<','<<x-p.front().x<<','<<y-p.front().y
       <<','<<phase(x,g.pitch_cm)<<','<<phase(y,g.pitch_cm);
    for (auto j:{h.right?h.right-1:0,h.right}) {
      const auto& q=p[j];
      for (double v:{q.t,q.energy,q.kx,q.ky,q.kz}) out<<','<<(valid?v:noTime_ns);
    }
    out<<','<<kernel<<'\n';
  }
  if (!out.flush()) throw std::runtime_error("Observation output failed");
}
} // namespace p5
