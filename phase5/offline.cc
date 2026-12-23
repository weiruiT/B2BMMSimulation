// Separate executable. No microscopic transport or collision table.
#include "TransportObservables.hh"
#include <Garfield/AvalancheMC.hh>
#include <Garfield/ComponentConstant.hh>
#include <Garfield/FundamentalConstants.hh>
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineSTL.hh>
#include <Garfield/Sensor.hh>
#include <array>
#include <iomanip>
#include <iostream>
#include <sstream>
using namespace Garfield;
namespace fs=std::filesystem;
using Vec=std::array<double,3>;
constexpr const char* labels[]={"A","B","AB"};
constexpr double left=-50.125;
void require(bool v,const char* msg) { if(!v) throw std::runtime_error(msg); }

// Only the positive-ion law is replaced. Keep the original gas T, p, composition.
// Interpolate K0 itself, avoiding a second interpolation of velocity on the
// default Medium grid. Follow MediumGas::LoadMobility for Td and STP scaling.
struct OfflineGas : MediumMagboltz {
  double constantMu = 0., densityRatio = 0.;
  std::vector<double> td, reduced;
  double minField = INFINITY, maxField = 0.;
  OfflineGas() {
    b2b::setupGas(*this,false);
    densityRatio = (GetPressure()/AtmosphericPressure)*(ZeroCelsius/GetTemperature());
  }
  void loadArgon(const fs::path& path) {
    std::ifstream in(path);
    require(in.good(),"cannot open Ar+ in Ar table");
    std::string line;
    while (std::getline(in,line)) {
      std::istringstream row(line);
      row >> std::ws;
      if (row.eof() || row.peek()=='#') continue;
      double field, k;
      require(bool(row>>field>>k) && std::isfinite(field) && std::isfinite(k)
              && k>0 && (td.empty() ? field==0 : field>td.back()),"invalid Ar mobility row");
      td.push_back(field);
      reduced.push_back(k);
    }
    require(td.size()>1 && in.eof(),"incomplete Ar mobility table");
  }
  double townsend(double field) const {
    return field/(1.e-17*LoschmidtNumber*densityRatio);
  }
  double mobility(double field) const {
    if (td.empty()) return constantMu;
    const double x=townsend(field);
    require(x>=td.front() && x<=td.back(),"E/N outside Ar table");
    const auto j=std::lower_bound(td.begin(),td.end(),x)-td.begin();
    if (!j) return reduced.front()*1.e-9/densityRatio;
    const double fraction=(x-td[j-1])/(td[j]-td[j-1]);
    return (reduced[j-1]+fraction*(reduced[j]-reduced[j-1]))*1.e-9/densityRatio;
  }
  bool IonVelocity(double ex,double ey,double ez,double,double,double,
                   double& vx,double& vy,double& vz) override {
    const double field=std::hypot(ex,ey,ez);
    minField=std::min(minField,field);
    maxField=std::max(maxField,field);
    const double mu=mobility(field);
    vx=mu*ex; vy=mu*ey; vz=mu*ez; return true;
  }
  void saveMobility(const fs::path& dir) const {
    std::ofstream out(dir/"mobility.csv");
    out<<std::setprecision(17)<<"E_Vcm,EN_Td,mu_cm2_V_ns,speed_cm_ns,T_K,p_Torr\n";
    auto record=[&](double field) {
      double mu=mobility(field);
      out<<field<<','<<townsend(field)<<','<<mu<<','<<field*mu<<','
         <<GetTemperature()<<','<<GetPressure()<<'\n';
    };
    for (double field:{1000.,3500.,76000.}) record(field);
    if (std::isfinite(minField)) {record(minField); record(maxField);}
    require(out.flush().good(),"mobility IO");
  }
};

void plates(OfflineGas& gas,const fs::path& dir) {
  std::ofstream out(dir/"plate.csv");
  out<<std::setprecision(17)<<"sign,n,t_ns,I_fC_ns,analytic_fC_ns,end_ns,expected_ns\n";
  constexpr double gap=.01,start=.004,t0=.37,E=1000.,dt=10.;
  const double mu=gas.mobility(E);
  double duration=(gap-start)/(E*mu);
  for (int s:{1,-1}) {
    ComponentConstant plate;
    plate.SetMedium(&gas);
    plate.SetArea(-1,-1,std::min(0.,s*gap),1,1,std::max(0.,s*gap));
    plate.SetElectricField(0,0,s*E);
    plate.SetWeightingField(0,0,s/gap,"p");
    plate.SetWeightingPotential(0,0,0,1.);
    Sensor sensor;
    sensor.AddComponent(&plate); sensor.AddElectrode(&plate,"p");
    sensor.SetArea(-1,-1,std::min(0.,s*gap),1,1,std::max(0.,s*gap));
    const int bins=int((duration+t0)/dt)+3;
    sensor.SetTimeWindow(0.,dt,bins);
    AvalancheMC drift(&sensor);
    drift.EnableDiffusion(false); drift.UseWeightingPotential();
    drift.EnableDriftLines(); drift.SetDistanceSteps(7.e-5);
    for (int n:{0,1,2}) {
      sensor.ClearSignal(); sensor.NewSignal();
      double end=NAN;
      for (int i=0;i<n;i++) {
        require(drift.DriftIon(0.,0.,s*start,t0),"plate DriftIon");
        const auto& p=drift.GetIons().at(0).path.back();
        end=p.t;
        require(std::abs(p.z-s*gap)<1.e-7 && std::abs(end-t0-duration)*mu*E<1.e-7,"plate endpoint");
      }
      double q=0,clip=0;
      for(int j=0;j<bins;j++) {
        double overlap=std::max(0.,std::min((j+1)*dt,t0+duration)-std::max(j*dt,t0));
        double expected=-n*ElementaryCharge*mu*E/gap*overlap/dt;
        double value=sensor.GetIonSignal("p",j);
        q+=value*dt;
        if(j<80) clip+=value*dt;
        require(std::abs(value-expected)*dt<1e-8,"plate bin");
        out<<s<<','<<n<<','<<(j+.5)*dt<<','<<value<<','<<expected<<','<<end<<','<<t0+duration<<'\n';
      }
      require(std::abs(q+n*ElementaryCharge*.6)<1e-8 &&
              std::abs(clip+n*ElementaryCharge*mu*E/gap*std::min(800.-t0,duration))<1e-8,"plate integral");
      sensor.NewSignal();
      require(std::abs(2*sensor.GetIonSignal("p",2)+n*ElementaryCharge*mu*E/gap)<1e-12,"Sensor average");
    }
  }
  require(out.flush().good(),"plate IO");
}

void probe(ComponentAnsys123& f,Medium* gas,const b2b::Geometry& g,const fs::path& dir) {
  std::ofstream out(dir/"fields.csv");
  out<<std::setprecision(17)<<"sign,u_mm,x_cm,y_cm,status,is_gas,sEz_Vcm,Et_Vcm,E_Vcm,phi_A,phi_B,phi_AB\n";
  for(int s:{1,-1}) for(double u:{.01,.03,.075,.15,.2,.3,.5,1.5,2.9,2.99})
    for(int i=0;i<32;i++) for(int j=0;j<32;j++) {
      double x=i*g.pitch_cm/32,y=j*g.pitch_cm/32,z=g.meshOuterZ_cm(s)+s*u*.1;
      double ex=0,ey=0,ez=0; int status=0; Medium* m=nullptr;
      f.ElectricField(x,y,z,ex,ey,ez,m,status);
      out<<s<<','<<u<<','<<x<<','<<y<<','<<status<<','<<(m==gas)<<','<<s*ez<<','
         <<std::hypot(ex,ey)<<','<<std::hypot(ex,ey,ez);
      for(auto k:labels) out<<','<<f.WeightingPotential(x,y,z,k);
      out<<'\n';
    }
  require(out.flush().good(),"field IO");
}

// Independent piecewise constant current per trajectory segment. Preserve charge
// by exact time overlap, including partial first and last bins.
struct Grid {
  double dt;
  std::vector<Vec> q;
  Grid(double step,int n):dt(step),q(n) {}
  void add(double a,double b,Vec dq) {
    require(b>a,"nonpositive ion step");
    int lo=std::max(0,int(std::floor((a-left)/dt)));
    int hi=std::min(int(q.size()),int(std::ceil((b-left)/dt)));
    for(int j=lo;j<hi;j++) {
      double w=std::max(0.,std::min(b,left+(j+1)*dt)-std::max(a,left+j*dt))/(b-a);
      for(int k=0;k<3;k++) q[j][k]+=w*dq[k];
    }
  }
  Vec save(const fs::path& file,Sensor* sensor=nullptr) const {
    std::ofstream out(file);
    out<<std::setprecision(17)<<"t_ns,A_fC_ns,B_fC_ns,AB_fC_ns";
    if(sensor) out<<",native_A,native_B,native_AB";
    out<<'\n';
    Vec sum{};
    for(size_t j=0;j<q.size();j++) {
      out<<left+(j+.5)*dt;
      require(std::abs(q[j][2]-q[j][0]-q[j][1])/dt<=1e-8,"AB sum");
      for(int k=0;k<3;k++) {sum[k]+=q[j][k]; out<<','<<q[j][k]/dt;}
      if(sensor) for(auto k:labels) out<<','<<sensor->GetIonSignal(k,j);
      out<<'\n';
    }
    require(out.flush().good(),"current IO");
    return sum;
  }
};

void replay(ComponentAnsys123& f, OfflineGas& gas,const b2b::Geometry& g,const fs::path& dir,
            double step,double stop,double dt,int bins) {
  Grid fine(.25,3401),tail(dt,bins);
  Sensor sensor; sensor.AddComponent(&f);
  for(auto k:labels) sensor.AddElectrode(&f,k);
  sensor.SetTimeWindow(left,dt,bins);
  sensor.ClearSignal(); sensor.NewSignal();
  sensor.SetArea(-1,-1,g.cathodeZ_cm(-1),1,1,g.cathodeZ_cm(1));
  AvalancheMC drift(&sensor);
  drift.UseWeightingPotential(); drift.EnableSignalCalculation();
  drift.EnableDiffusion(false); drift.EnableDriftLines();
  drift.SetDistanceSteps(step); drift.SetTimeWindow(0.,stop);
  std::ifstream in(dir/"input.txt");
  std::ofstream out(dir/"tracks.csv");
  out<<std::setprecision(17)<<"id,seed,sign,status,complete,backflow,eligible,steps,x_cm,y_cm,z_cm,t_ns,boundary,Q_A_fC,Q_B_fC,Q_AB_fC\n";
  auto phi=[&](const auto& p) {
    Vec w{};
    for(int k=0;k<3;k++) {
      w[k]=f.WeightingPotential(p.x,p.y,p.z,labels[k]);
      require(std::isfinite(w[k]) && w[k]>-.5 && w[k]<1.5,"invalid weighting potential");
    }
    return w;
  };
  std::string line;
  Vec total{};
  require(in.good(),"missing births");
  while(std::getline(in,line)) {
    std::istringstream row(line);
    int id,s; unsigned seed; double x,y,z,t;
    require(bool(row>>id>>seed>>s>>x>>y>>z>>t) && std::abs(s)==1 && t>=0,"invalid birth");
    RandomEngineSTL rng; rng.SetSeed(seed); Random::SetEngine(rng);
    double ex,ey,ez; int st; Medium* m=nullptr;
    f.ElectricField(x,y,z,ex,ey,ez,m,st);
    bool ok=st==0 && m==&gas && drift.DriftIon(x,y,z,t);
    out<<id<<','<<seed<<','<<s<<',';
    if(st!=0 || m!=&gas || drift.GetIons().size()!=1 || drift.GetIons()[0].path.size()<2) {
      out<<"-999,0,0,0,0,nan,nan,nan,nan,failed,nan,nan,nan\n"; continue;
    }
    const auto& track=drift.GetIons()[0];
    const auto& path=track.path;
    require(track.weight==1,"ion multiplicity");
    auto start=phi(path.front()), prev=start;
    bool back=false;
    double plane=g.meshOuterZ_cm(s)+s*.020;
    for(size_t j=1;j<path.size();j++) {
      const auto& a=path[j-1]; const auto& b=path[j];
      back|=s*(a.z-plane)<0 && s*(b.z-plane)>=0;
      Vec w=phi(b),dq{};
      for(int k=0;k<3;k++) dq[k]=ElementaryCharge*(w[k]-prev[k]);
      if (a.t==b.t && a.x==b.x && a.y==b.y && a.z==b.z) continue;
      fine.add(a.t,b.t,dq); tail.add(a.t,b.t,dq); prev=w;
    }
    const auto& p=path.back();
    std::string boundary="unresolved";
    if(p.t>=stop) boundary="timeout";
    else if(ok && (track.status==StatusLeftDriftArea || track.status==StatusLeftDriftMedium)) {
      Garfield::Point end{};
      end.x=p.x; end.y=p.y; end.z=p.z;
      if(std::abs(p.z-g.cathodeZ_cm(s))<2e-4) boundary="cathode_inferred";
      else if(b2b::nearMeshSurface(g,s,end)) boundary="mesh_inferred";
      else boundary="other_boundary";
    }
    const bool complete=boundary=="mesh_inferred" || boundary=="cathode_inferred";
    out<<track.status<<','<<complete<<','<<back<<','<<(s*(z-plane)<0)<<','<<path.size()
       <<','<<p.x<<','<<p.y<<','<<p.z<<','<<p.t<<','<<boundary;
    for(int k=0;k<3;k++) {
      double q=ElementaryCharge*(prev[k]-start[k]);
      out<<','<<q; total[k]+=q;
    }
    out<<'\n';
  }
  require(out.flush().good(),"endpoint IO");
  fine.save(dir/"short.csv");
  auto q=tail.save(dir/"long.csv",&sensor);
  for(int k=0;k<3;k++)
    require(std::abs(q[k]-total[k])<=1e-8+2e-9*std::abs(total[k]),"long axis incomplete or Ramo error");
}

int main(int argc,char** argv) try {
  require(argc>=6,"offline BASIS PRNSOL WEIGHTS NEW_DIR probe|TEST_ONLY|AR_ION_PROXY ...");
  const fs::path dir=argv[4];
  const std::string mode=argv[5];
  const bool argon=mode=="AR_ION_PROXY";
  require(((mode=="TEST_ONLY" || argon) && argc==11)||(mode=="probe" && argc==6),"invalid mode or arguments");
  require(!fs::exists(dir/"fields.csv")&&!fs::exists(dir/"plate.csv"),"refusing overwrite");
  const b2b::Geometry g(argv[1]);
  OfflineGas gas;
  if(argon) gas.loadArgon(argv[6]);
  if(mode=="TEST_ONLY") gas.constantMu=std::stod(argv[6]);
  ComponentAnsys123 f;
  b2b::setupField(f,gas,argv[1],argv[2]);
  for(auto k:labels)
    require(f.SetWeightingPotential((fs::path(argv[3])/("PHI_WEIGHTING_"+std::string(k)+".lis")).string(),k),"weights");
  if(mode=="probe") probe(f,&gas,g,dir);
  else {
    double step=std::stod(argv[7]),stop=std::stod(argv[8]),dt=std::stod(argv[9]);
    int bins=std::stoi(argv[10]);
    require(gas.mobility(1000.)>0 && step>0 && stop>0 && dt>0 && bins>0,"invalid model");
    plates(gas,dir);
    gas.minField=INFINITY; gas.maxField=0.;
    replay(f,gas,g,dir,step,stop,dt,bins);
    if(argon) gas.saveMobility(dir);
  }
  return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
