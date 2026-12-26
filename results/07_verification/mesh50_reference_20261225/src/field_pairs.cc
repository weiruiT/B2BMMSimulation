#include "Simulation.hh"
#include <iomanip>
#include <iostream>
#include <limits>

namespace {
struct Probe {
  double ex=0,ey=0,ez=0,v=0;
  bool gas=false;
};
Probe probe(Garfield::ComponentAnsys123& f,Garfield::MediumMagboltz& gas,double x,double y,double z) {
  Probe p; Garfield::Medium* m=nullptr; int status=0;
  f.ElectricField(x,y,z,p.ex,p.ey,p.ez,p.v,m,status);
  p.gas=status==0&&m==&gas;
  // Native ComponentFieldMap returns -5 in an interpolated non-drift
  // material. Outside/invalid elements must not become zero field bins.
  if(status!=0&&status!=-5)
    p.ex=p.ey=p.ez=p.v=std::numeric_limits<double>::quiet_NaN();
  return p;
}
}

int main(int argc,char** argv) {
  try {
    if(argc!=4) {std::cerr<<"Usage: field_pairs BASIS PRNSOL CSVOUT\n";return 2;}
    b2b::Geometry g(argv[1]);Garfield::MediumMagboltz gas;Garfield::ComponentAnsys123 field;
    b2b::setup(gas,field,argv[1],argv[2],false);
    std::ofstream csv(argv[3]);
    if(!csv)throw std::runtime_error("Cannot write CSV output");
    csv<<std::setprecision(17)
       <<"z_cm,x_cm,y_cm,gasA,gasB,vA,vB,exA,exB,eyA,eyB,ezA,ezB\n";
    constexpr int n=64;
    const double depths[]={0.1173,0.113,0.1128,0.1115,0.1095,0.106};
    for(double d:depths)for(int iy=0;iy<n;++iy)for(int ix=0;ix<n;++ix) {
      const double x=(ix+.5)*g.pitch_cm/n,y=(iy+.5)*g.pitch_cm/n;
      const Probe a=probe(field,gas,x,y,d);
      const Probe b=probe(field,gas,x,y,-d);
      csv<<d<<','<<x<<','<<y<<','<<a.gas<<','<<b.gas<<','<<a.v<<','<<b.v<<','
         <<a.ex<<','<<b.ex<<','<<a.ey<<','<<b.ey<<','<<a.ez<<','<<b.ez<<'\n';
    }
    if(!csv)throw std::runtime_error("Cannot write CSV output");
    return 0;
  }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
