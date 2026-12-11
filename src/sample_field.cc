#include "Simulation.hh"
#include <iomanip>
#include <iostream>
#include <limits>

namespace {
struct Probe {
  double ex=0,ey=0,ez=0,v=0;
  int status=0;
  bool gas=false;
};
Probe probe(Garfield::ComponentAnsys123& f,Garfield::MediumMagboltz& gas,double x,double y,double z) {
  Probe p; Garfield::Medium* m=nullptr;
  f.ElectricField(x,y,z,p.ex,p.ey,p.ez,p.v,m,p.status);
  p.gas=p.status==0&&m==&gas;
  // Native ComponentFieldMap returns -5 in an interpolated non-drift
  // material. Outside/invalid elements must not become zero field bins.
  if(p.status!=0&&p.status!=-5)
    p.ex=p.ey=p.ez=p.v=std::numeric_limits<double>::quiet_NaN();
  return p;
}
void row(std::ostream& out,const std::string& view,int ix,int iz,double x,double y,double z,double u,const Probe& p) {
  out<<view<<','<<ix<<','<<iz<<','<<x<<','<<y<<','<<z<<','<<u<<','<<p.v<<','<<p.ex<<','<<p.ey<<','<<p.ez<<','<<std::hypot(p.ex,p.ey,p.ez)<<','<<p.status<<','<<p.gas<<'\n';
}
}

int main(int argc,char** argv) {
  try {
    if(argc!=4) {std::cerr<<"Usage: sample_field BASIS PRNSOL OUTPUT_DIR\n";return 2;}
    b2b::Geometry g(argv[1]);Garfield::MediumMagboltz gas;Garfield::ComponentAnsys123 field;
    b2b::setup(gas,field,argv[1],argv[2],false);
    b2b::fs::path outDir=argv[3];b2b::fs::create_directories(outDir);
    std::ofstream grid(outDir/"field_grid.csv"), checks(outDir/"periodic_checks.csv");
    grid<<std::setprecision(17)<<"view,ix,iz,x_cm,y_cm,z_cm,u_cm,potential_V,Ex_Vcm,Ey_Vcm,Ez_Vcm,E_Vcm,status,is_gas\n";
    checks<<std::setprecision(17)<<"test,x_cm,y_cm,z_cm,status,partner_status,is_gas,partner_is_gas,delta_V,delta_Ex,delta_Ey,delta_Ez\n";
    const double y=.25*g.pitch_cm;
    const auto gridView=[&](const std::string& name,int nx,int nz,double low,double high,int sign) {
      for(int iz=0;iz<nz;++iz)for(int ix=0;ix<nx;++ix) {
        const double x=(ix+.5)*g.pitch_cm/nx,u=low+(iz+.5)*(high-low)/nz;
        const double z=sign?g.anodeZ_cm(sign)+sign*u:u;
        row(grid,name,ix,iz,x,y,z,u,probe(field,gas,x,y,z));
      }
    };
    gridView("full",100,500,g.cathodeZ_cm(-1),g.cathodeZ_cm(1),0);
    for(int sign:{1,-1}) {
      gridView(sign>0?"meshA":"meshB",100,180,0.,g.amplificationGap_cm(sign)+g.meshWireDiameter_cm+.005,sign);
    }
    for(int i=0;i<1600;++i) {
      const double z=g.cathodeZ_cm(-1)+(i+.5)*(g.cathodeZ_cm(1)-g.cathodeZ_cm(-1))/1600;
      for(double f:{.1,.25}) {
        const double x=f*g.pitch_cm;
        row(grid,f==.1?"line_hole":"line_quarter",0,i,x,x,z,z,probe(field,gas,x,x,z));
      }
    }
    // Identical gas coordinates for the two-period translation and z mirror.
    // Use interior points including the sampled near-mesh region.
    for(double fx:{.1,.25,.42,.63,.87}) for(double fy:{.1,.25,.43,.73,.9})
      for(double u:{.002,.008,.0105,.0115,.0128,.014,.025,.10,.20,.30}) {
        const double x=fx*g.pitch_cm,yy=fy*g.pitch_cm,z=g.anodeZ_cm(1)+u;
        const auto p=probe(field,gas,x,yy,z);
        for(const auto& mode:{std::string("x_2pitch"),std::string("y_2pitch"),std::string("z_reflection")}) {
          const auto q=probe(field,gas,x+(mode=="x_2pitch"?2*g.pitch_cm:0),yy+(mode=="y_2pitch"?2*g.pitch_cm:0),mode=="z_reflection"?-z:z);
          checks<<mode<<','<<x<<','<<yy<<','<<z<<','<<p.status<<','<<q.status<<','<<p.gas<<','<<q.gas<<','<<p.v-q.v<<','<<p.ex-q.ex<<','<<p.ey-q.ey<<','<<p.ez-(mode=="z_reflection"?-q.ez:q.ez)<<'\n';
        }
      }
    if(!grid||!checks)throw std::runtime_error("Cannot write field samples");
    std::cout<<"Actual ANSYS interpolation samples saved. Not FEM convergence.\n";
    return 0;
  }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
