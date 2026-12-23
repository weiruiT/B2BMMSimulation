#include "InducedSignal.hh"
#include <Garfield/ComponentConstant.hh>
#include <iostream>

namespace {
void require(bool ok, const std::string& reason) {
  if (!ok) throw std::runtime_error(reason);
}

void parallelPlate(const b2b::fs::path& output, const std::string& argonMobility) {
  constexpr double gap = .01, birth = .004;
  constexpr const char* label = "plate";
  const double e = Garfield::ElementaryCharge;
  Garfield::MediumMagboltz gas;
  require(gas.SetComposition("ar",100.) && gas.LoadIonMobility(argonMobility),
          "Pure argon mobility benchmark could not be loaded");
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  Garfield::ComponentConstant plate;
  plate.SetMedium(&gas);
  plate.SetArea(-1.,-1.,0.,1.,1.,gap);
  plate.SetElectricField(0.,0.,1000.);
  plate.SetWeightingField(0.,0.,1./gap,label);
  plate.SetWeightingPotential(0.,0.,0.,1.);
  Garfield::Sensor sensor;
  sensor.AddComponent(&plate);
  sensor.AddElectrode(&plate,label);
  sensor.SetArea(-1.,-1.,0.,1.,1.,gap);
  b2b::fs::create_directories(output);
  std::ofstream data(output/"parallel_plate.csv"), audit(output/"parallel_plate_checks.csv");
  data << std::setprecision(17) << "dt_ns,t_ns,I_e_fC_per_ns,I_ion_fC_per_ns,I_total_fC_per_ns,Q_e_fC,Q_ion_fC,Q_total_fC\n";
  audit << std::setprecision(17) << "dt_ns,Q_e_fC,Q_ion_fC,Q_pair_fC,Q_four_carriers_fC,max_bin_error_fC_per_ns\n";
  const std::vector<double> te{.37,2.17}, ti{.37,13.23};
  const std::vector<std::array<double,3>> xe{{{0.,0.,birth}},{{0.,0.,0.}}},
                                         xi{{{0.,0.,birth}},{{0.,0.,gap}}};
  const double qe = -e*birth/gap, qi = -e*(1.-birth/gap);
  for (double dt : {.1,.25,.5,1.}) {
    sensor.SetTimeWindow(-1.,dt,static_cast<std::size_t>(20./dt));
    const auto add = [&](double q, const auto& t, const auto& x) {
      sensor.AddSignalWeightingPotential(q,t,x);
    };
    const auto reset = [&]() { sensor.ClearSignal(); sensor.NewSignal(); };
    const auto integrate = [&]() {
      double sum = 0.;
      for (std::size_t k=0; k<static_cast<std::size_t>(20./dt); ++k)
        sum += sensor.GetSignal(label,k)*dt;
      return sum;
    };
    reset(); add(-1.,te,xe);
    require(std::abs(integrate()-qe)<1e-14,"Single electron sign/integral");
    reset(); add(1.,ti,xi);
    require(std::abs(integrate()-qi)<1e-14,"Single ion sign/integral");
    reset(); add(-1.,te,xe); add(1.,ti,xi);
    const double pair = integrate();
    require(std::abs(pair+e)<1e-14,"Pair must induce one negative elementary charge");
    double accE=0.,accI=0.,maxError=0.;
    for (std::size_t k=0; k<static_cast<std::size_t>(20./dt); ++k) {
      const double left=-1.+k*dt, right=left+dt;
      const auto expected = [&](double q,const auto& t) {
        const double overlap=std::max(0.,std::min(right,t.back())-std::max(left,t.front()));
        return q*overlap/(dt*(t.back()-t.front()));
      };
      const double a=sensor.GetElectronSignal(label,k), b=sensor.GetIonSignal(label,k), c=sensor.GetSignal(label,k);
      maxError=std::max({maxError,std::abs(a-expected(qe,te)),std::abs(b-expected(qi,ti)),std::abs(c-a-b)});
      accE+=a*dt;accI+=b*dt;
      if (dt == .25) data << dt << ',' << left+dt/2 << ',' << a << ',' << b << ',' << c
                           << ',' << accE << ',' << accI << ',' << accE+accI << '\n';
    }
    require(maxError<1e-14,"Parallel-plate per-time-bin analytic closure");
    add(-1.,te,xe); add(1.,ti,xi);
    const double four=integrate();
    require(std::abs(four+2*e)<1e-14,"Signals from carriers in one event must add");
    sensor.NewSignal();
    require(std::abs(integrate()+e)<1e-14,"Sensor averages when NewSignal is called again");
    audit << dt << ',' << accE << ',' << accI << ',' << pair << ',' << four << ',' << maxError << '\n';
  }
  // Test the actual macroscopic ion transport API separately. The Ar mobility
  // here applies to the parallel-plate test only.
  sensor.SetTimeWindow(-1.,10.,10000);
  sensor.ClearSignal();
  sensor.NewSignal();
  Garfield::AvalancheMC ions(&sensor);
  ions.SetDistanceSteps(1.e-4);
  ions.EnableDiffusion(false);
  ions.EnableSignalCalculation();
  require(ions.DriftIon(0.,0.,birth,.37) && ions.GetIons().size()==1,
          "Macroscopic pure-Ar ion drift failed");
  const auto& track=ions.GetIons().front().path;
  require(track.size()>1 && std::abs(track.back().z-gap)<1e-5,"Pure-Ar ion missed cathode");
  double q=0.;
  for (std::size_t k=0;k<10000;++k) q+=10.*sensor.GetIonSignal(label,k);
  const double ramo=e*(plate.WeightingPotential(0.,0.,track.back().z,label)-1.+birth/gap);
  require(std::abs(q-ramo)<1e-12, "Macroscopic DriftIon endpoint charge mismatch");
  std::ofstream native(output/"parallel_plate_native_ion.csv");
  native << std::setprecision(17) << "gas,endpoint_z_cm,end_t_ns,Q_ion_fC,Q_ramo_fC\n"
         << "Ar," << track.back().z << ',' << track.back().t << ',' << q << ',' << ramo << '\n';
  require(data.good()&&audit.good()&&native.good(),"Cannot write parallel plate validation");
  std::cout << "PASS four time grids, current and Ramo closure, Sensor event accumulation and pure-Ar DriftIon\n";
}

struct Weight {
  double p, x, y, z;
};

Weight query(Garfield::ComponentAnsys123& f, const char* label,
             double x, double y, double z) {
  Weight w{f.WeightingPotential(x,y,z,label),0.,0.,0.};
  f.WeightingField(x,y,z,w.x,w.y,w.z,label);
  const bool amp = std::string(label).rfind("AMP_",0) == 0;
  require(std::isfinite(w.p) && w.p > (amp ? -1.5 : -.5) && std::isfinite(std::hypot(w.x,w.y,w.z)),
          "Missing weighting interpolation");
  return w;
}

void referenceWeighting(const b2b::fs::path& basis, const b2b::fs::path& solution,
                        const b2b::fs::path& weighting, const b2b::fs::path& output) {
  const b2b::Geometry geometry(basis);
  Garfield::MediumMagboltz gas;
  Garfield::ComponentAnsys123 field;
  b2b::setup(gas,field,basis,solution,false);
  b2b::attachIdealAnodes(field,weighting);
  for (const std::string s : {"A","B"})
    require(field.SetWeightingPotential((basis/("PHI_AMP_"+s+".lis")).string(),"AMP_"+s),
            "Cannot load AMP basis for runtime comparison");
  const double pitch=geometry.pitch_cm, za=geometry.anodeZ_cm(1);
  double maxPotential=0.,maxField=0.,maxPeriodP=0.,maxPeriodE=0.,maxSumP=0.,maxSumE=0.;
  std::size_t points=0;
  for (double fx : {.13,.29,.59,.85}) for (double fy : {.17,.37,.61,.89}) for (int sign : {1,-1})
    for (double u : {.0005,.002,.006,.0098,.0115,.015,.035,.10,.28}) {
      const double x=fx*pitch,y=fy*pitch,z=sign*(za+u);
      const auto a=query(field,"A",x,y,z), b=query(field,"B",x,y,z), ab=query(field,"AB",x,y,z);
      const auto own=sign>0?a:b, other=sign>0?b:a;
      const auto amp=query(field,sign>0?"AMP_A":"AMP_B",x,y,z);
      maxPotential=std::max({maxPotential,std::abs(own.p-1.-amp.p),std::abs(other.p)});
      maxField=std::max({maxField,std::hypot(own.x-amp.x,own.y-amp.y,own.z-amp.z),
                        std::hypot(other.x,other.y,other.z)});
      maxSumP=std::max(maxSumP,std::abs(ab.p-a.p-b.p));
      maxSumE=std::max(maxSumE,std::hypot(ab.x-a.x-b.x,ab.y-a.y-b.y,ab.z-a.z-b.z));
      for (const char* label : b2b::weightingLabels) {
        const auto w=query(field,label,x,y,z);
        const auto mx=query(field,label,-x,y,z), my=query(field,label,x,-y,z);
        const auto tx=query(field,label,x+2*pitch,y,z), ty=query(field,label,x,y+2*pitch,z);
        maxPeriodP=std::max({maxPeriodP,std::abs(w.p-mx.p),std::abs(w.p-my.p),std::abs(w.p-tx.p),std::abs(w.p-ty.p)});
        maxPeriodE=std::max({maxPeriodE,std::hypot(w.x+mx.x,w.y-mx.y,w.z-mx.z),
            std::hypot(w.x-my.x,w.y+my.y,w.z-my.z),std::hypot(w.x-tx.x,w.y-tx.y,w.z-tx.z),
            std::hypot(w.x-ty.x,w.y-ty.y,w.z-ty.z)});
      }
      ++points;
    }
  for (double f : {.2,.4,.6,.8}) {
    const auto a=query(field,"A",pitch*.31,pitch*.43,za*(2*f-1));
    const auto b=query(field,"B",pitch*.31,pitch*.43,za*(2*f-1));
    require(std::abs(a.p-f)<1e-8 && std::abs(b.p-(1-f))<1e-8
            && std::abs(a.z+1./(2*za))<1e-6 && std::abs(b.z-1./(2*za))<1e-6,
            "Homogeneous PCB linear weighting check failed");
  }
  require(maxPotential<1e-7 && maxField<1e-4 && maxSumP<1e-7 && maxSumE<1e-4
          && maxPeriodP<1e-7 && maxPeriodE<1e-4,"Reference weighting reconstruction check failed");
  b2b::fs::create_directories(output);
  std::ofstream data(output/"weighting_samples.csv"), audit(output/"weighting_runtime.json");
  data << std::setprecision(17) << "z_cm,phi_A,phi_B,phi_AB,Ew_A_z_per_cm,Ew_B_z_per_cm,Ew_AB_z_per_cm\n";
  for (int i=0;i<1400;++i) {
    const double z=geometry.cathodeZ_cm(-1)+(i+.5)*(geometry.cathodeZ_cm(1)-geometry.cathodeZ_cm(-1))/1400;
    const auto a=query(field,"A",pitch*.2,pitch*.27,z), b=query(field,"B",pitch*.2,pitch*.27,z);
    const auto ab=query(field,"AB",pitch*.2,pitch*.27,z);
    data << z << ',' << a.p << ',' << b.p << ',' << ab.p << ',' << a.z << ',' << b.z << ',' << ab.z << '\n';
  }
  audit << std::setprecision(17) << "{\"status\":\"passed\",\"points\":" << points
        << ",\"max_amp_relation_delta_phi\":" << maxPotential << ",\"max_amp_relation_delta_E_per_cm\":" << maxField
        << ",\"max_periodic_delta_phi\":" << maxPeriodP << ",\"max_periodic_delta_E_per_cm\":" << maxPeriodE
        << ",\"max_sum_delta_phi\":" << maxSumP << ",\"max_sum_delta_E_per_cm\":" << maxSumE << "}\n";
  require(data.good() && audit.good(),"Cannot save weighting validation");
  std::cout << "PASS native interpolant, mirror periodicity, AMP relation and A+B closure: " << points << " points\n";
}
}

int main(int argc,char** argv) {
  try {
    if (argc==4 && std::string(argv[1])=="plate") parallelPlate(argv[2],argv[3]);
    else if (argc==6 && std::string(argv[1])=="reference")
      referenceWeighting(argv[2],argv[3],argv[4],argv[5]);
    else throw std::runtime_error("Use signal_validation plate OUTPUT AR_MOBILITY or reference BASIS POTENTIAL WEIGHTING OUTPUT");
    return 0;
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
