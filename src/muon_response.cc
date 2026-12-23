#include "ElectronTransport.hh"
#include <Garfield/Random.hh>
#include <Garfield/RandomEngineSTL.hh>
#include <Garfield/Sensor.hh>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>

namespace {
std::vector<std::string> split(const std::string& line) {
  std::vector<std::string> output; std::istringstream stream(line); std::string v;
  while (std::getline(stream,v,',')) output.push_back(v);
  return output;
}
unsigned int seedFor(unsigned int base,int event,int sign,int cluster,int electron) {
  std::seed_seq sequence{base,static_cast<unsigned int>(event),static_cast<unsigned int>(sign>0?1:2),
                        static_cast<unsigned int>(cluster),static_cast<unsigned int>(electron),0xB2B2026U};
  unsigned int value=0; sequence.generate(&value,&value+1); return value?value:1;
}
}

int main(int argc,char** argv) {
  try {
    if (argc!=9) {
      std::cerr << "Usage: muon_response BASIS PRNSOL PRIMARY_RUN RUN START_EVENT EVENTS A|B|AB SEED\n";return 2;
    }
    const b2b::fs::path basis=argv[1],solution=argv[2],primary=argv[3],run=argv[4];
    const int start=std::stoi(argv[5]),count=std::stoi(argv[6]);
    const std::string sides=argv[7]; const auto seed=static_cast<unsigned int>(std::stoul(argv[8]));
    if (start<0||count<=0||start>2147483647-count||seed==0||(sides!="A"&&sides!="B"&&sides!="AB"))
      throw std::runtime_error("Invalid event range, active sides or seed");
    // Geometry and transport remain exactly the Phase 1 field/gas model.
    const b2b::Geometry g(basis); Garfield::MediumMagboltz gas; Garfield::ComponentAnsys123 field;
    b2b::setup(gas,field,basis,solution,true);
    Garfield::Sensor sensor; sensor.AddComponent(&field);
    const double halfWidth=b2b::defaults::sensorHalfWidth_pitch*g.pitch_cm;
    sensor.SetArea(-halfWidth,-halfWidth,g.cathodeZ_cm(-1),halfWidth,halfWidth,g.cathodeZ_cm(1));
    Garfield::AvalancheMicroscopic avalanche(&sensor); b2b::ElectronTransport transport(avalanche);
    Garfield::RandomEngineSTL engine;
    std::ifstream input(primary/"csv/primary_electrons.csv"); std::string line;
    if (!std::getline(input,line) || split(line).size()!=14 || line.find("event,side,cluster,electron,x_cm,y_cm,z_cm,t_ns,mesh_distance_cm,in_drift,")!=0)
      throw std::runtime_error("Unexpected HEED conduction-electron source schema");
    b2b::fs::create_directories(run/"csv");
    std::ofstream output(run/"csv/electron_transport.csv"),arrivalOutput,terminalOutput;
    const char* flag=std::getenv("B2B_MUON_ARRIVALS"); const bool saveArrivals=!flag||std::string(flag)!="0";
    const char* terminalFlag=std::getenv("B2B_PARTICLE_ENDPOINTS");
    const bool saveTerminals=terminalFlag && std::string(terminalFlag)=="1";
    if (saveArrivals) arrivalOutput.open(run/"csv/collected_arrivals.csv");
    if (saveTerminals) terminalOutput.open(run/"csv/electron_endpoints.csv");
    if (!output||(saveArrivals&&!arrivalOutput)||(saveTerminals&&!terminalOutput)) throw std::runtime_error("Cannot write response tables");
    output << std::setprecision(17) << "event,side,cluster,electron,seed,x_cm,y_cm,z_cm,creation_t_ns,transported,primary_status,primary_loss_type,ne,ni,n_endpoints,n_collected,pre_eligible,post_eligible,primary_pre,primary_post,descendants_post,any_post,post_yield,first_pre_ns,first_post_ns,first_ionisation_ns,first_amp_ns,first_anode_ns,mean_anode_ns,last_anode_ns,arrival_rms_ns,charge_magnitude_fC,n_ion_drift,n_ion_mesh,n_ion_amp,n_ion_outside,primary_end_x_cm,primary_end_y_cm,primary_end_z_cm,primary_end_t_ns,seed_elapsed_s\n";
    if (saveArrivals) arrivalOutput << std::setprecision(17) << "event,side,cluster,electron,endpoint,t_ns\n";
    if (saveTerminals) terminalOutput << std::setprecision(17) << "event,side,cluster,electron,endpoint,x_cm,y_cm,z_cm,t_ns,status,collected\n";
    const auto timeStart=std::chrono::steady_clock::now(); int previousEvent=-1; std::size_t transported=0,sourceRows=0;
    // Primary event, cluster and electron identity come from the frozen HEED
    // tables. Each independent avalanche uses a deterministic identity seed.
    // Changing electrode activation cannot change ionisation or seed assignment.
    while (std::getline(input,line)) {
      auto v=split(line); if (v.size()!=14) throw std::runtime_error("Malformed primary electron record");
      const int event=std::stoi(v[0]); if (event<start) continue; if (event>=start+count) break;
      const std::string side=v[1]; const int cluster=std::stoi(v[2]),electron=std::stoi(v[3]);
      if (side!="A"&&side!="B") throw std::runtime_error("Invalid primary side");
      const int sign=side=="A"?1:-1; const double x=std::stod(v[4]),y=std::stod(v[5]),z=std::stod(v[6]),t=std::stod(v[7]);
      if (!(std::isfinite(x)&&std::isfinite(y)&&std::isfinite(z)&&std::isfinite(t))) throw std::runtime_error("Nonfinite HEED seed");
      const unsigned int stream=seedFor(seed,event,sign,cluster,electron);
      const bool active=sides.find(side)!=std::string::npos, inDrift=std::stoi(v[9])==1;
      const bool accepted=active&&inDrift&&sensor.IsInArea(x,y,z)&&sensor.GetMedium(x,y,z)==&gas;
      b2b::TransportObservation obs; b2b::CollectedArrival arrival;
      b2b::PlaneObservation plane{}; int nativeStatus=-999; std::string loss=active?(inDrift?"outside_active_gas":"outside_drift"):"inactive_side";
      double firstIon=b2b::noTime_ns, firstAmp=b2b::noTime_ns; std::size_t nd=0,nm=0,na=0,no=0,endpoints=0;
      double endX=b2b::noTime_ns,endY=b2b::noTime_ns,endZ=b2b::noTime_ns,endT=b2b::noTime_ns, seedWall=0.;
      if (accepted) {
        const auto seedStart=std::chrono::steady_clock::now();
        engine.SetSeed(stream); Garfield::Random::SetEngine(engine);
        obs=transport.simulate(x,y,z,t);
        plane=b2b::measurePlanes(g,sign,obs,b2b::defaults::meshPlaneOffset_cm*10000.);
        arrival=b2b::collectArrival(avalanche,g.anodeZ_cm(sign));
        const auto& es=avalanche.GetElectrons(); endpoints=es.size(); nativeStatus=es.front().status;
        const auto& primaryEnd=es.front().path.back();
        endX=primaryEnd.x;endY=primaryEnd.y;endZ=primaryEnd.z;endT=primaryEnd.t;
        loss=b2b::primaryLossType(g,sign,nativeStatus,es.front().path.back());
        for (const auto& ion:obs.ionisations) {
          b2b::retainEarliest(firstIon,ion.t_ns);
          const std::string region=b2b::ionisationRegion(g,sign,ion.z_cm);
          if (region=="drift") ++nd; else if (region=="mesh") ++nm;
          else if (region=="amplification") {++na;b2b::retainEarliest(firstAmp,ion.t_ns);} else ++no;
        }
        if (saveArrivals||saveTerminals) for (std::size_t i=0;i<es.size();++i) {
          const auto& end=es[i].path.back();
          const bool hit=b2b::isAnodeHit(es[i].status,end.z,g.anodeZ_cm(sign));
          if (saveArrivals&&hit)
            arrivalOutput << event << ',' << side << ',' << cluster << ',' << electron << ',' << i << ',' << end.t << '\n';
          if (saveTerminals)
            terminalOutput << event << ',' << side << ',' << cluster << ',' << electron << ',' << i << ',' << end.x << ',' << end.y << ',' << end.z << ',' << end.t << ',' << es[i].status << ',' << hit << '\n';
        }
        if(saveArrivals) arrivalOutput.flush();
        if(saveTerminals) terminalOutput.flush();
        seedWall=std::chrono::duration<double>(std::chrono::steady_clock::now()-seedStart).count();
        ++transported;
      }
      output << event << ',' << side << ',' << cluster << ',' << electron << ',' << stream << ',' << x << ',' << y << ',' << z << ',' << t
             << ',' << accepted << ',' << nativeStatus << ',' << loss << ',' << obs.ne << ',' << obs.ni << ',' << endpoints << ',' << arrival.moments.count
             << ',' << plane.preEligible << ',' << plane.postEligible << ',' << plane.primaryPre.reached() << ',' << plane.primaryPost.reached() << ',' << plane.descendantsPost
             << ',' << (plane.yield()>0) << ',' << plane.yield() << ',' << plane.anyPre_ns << ',' << plane.anyPost_ns << ',' << firstIon << ',' << firstAmp
             << ',' << arrival.first_ns << ',' << arrival.mean_ns() << ',' << arrival.last_ns << ',' << arrival.moments.spread_ns()
             << ',' << arrival.moments.count*Garfield::ElementaryCharge << ',' << nd << ',' << nm << ',' << na << ',' << no
             << ',' << endX << ',' << endY << ',' << endZ << ',' << endT << ',' << seedWall << '\n';
      // Commit each complete seed record and its raw collected endpoints.
      // Long high-gain batches can then be stopped between seeds without
      // leaving completed events hidden in an ostream buffer. The observer
      // and native avalanche call are untouched (no new RNG consumption).
      if (saveArrivals) arrivalOutput.flush();
      output.flush();
      if (!output || (saveArrivals && !arrivalOutput) || (saveTerminals && !terminalOutput)) throw std::runtime_error("Response checkpoint write failed");
      ++sourceRows;
      if (event!=previousEvent) {std::cout << "Muon event " << event << ", processed initial electrons " << transported << std::endl;previousEvent=event;}
    }
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-timeStart).count();
    std::ofstream settings(run/"response_settings.json");
    settings << std::setprecision(17) << "{\"start_event\":" << start << ",\"events\":" << count << ",\"active_sides\":\"" << sides
             << "\",\"seed\":" << seed << ",\"source_electrons\":" << sourceRows << ",\"transported_electrons\":" << transported
             << ",\"elapsed_s\":" << elapsed << ",\"raw_arrivals\":" << (saveArrivals?"true":"false")
             << ",\"raw_endpoints\":" << (saveTerminals?"true":"false") << "}\n";
    if (!output||!settings||(saveArrivals&&!arrivalOutput)||(saveTerminals&&!terminalOutput)) throw std::runtime_error("Response write failed");
    return 0;
  } catch (const std::exception& error) {std::cerr << "ERROR: " << error.what() << '\n';return 1;}
}
