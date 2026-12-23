#include "Plane.hh"
#include <iostream>
void check(bool ok) {if(!ok) throw std::runtime_error("Plane/RNG check failed");}
int main() {
  for (int s:{1,-1}) {
    p5::Path p(4);
    for(int i=0;i<4;++i) {
      p[i].t=i; p[i].x=i; p[i].y=-i;
      p[i].z=s*(i%2?.01:.03);
    }
    auto h=p5::inspect(p,s,s*.02);
    check(h.count==2 && h.right==1 && std::abs(h.point.x-.5)<1.e-12);
    check(h.clock.bracket_ns==1 && h.point.y==-h.point.x);
    check(p5::inspect(p,s,s*.03).direct && !p5::inspect(p,s,s*.03).eligible);
    check(!p5::inspect(p,s,s*.005).clock.reached());
    check(!p5::inspect(p,s,s*.04).eligible);
  }
  // Mirror the reference CollisionStream binding, interleave unrelated draws.
  struct Stream { Garfield::RandomEngineSTL* p; double Draw(){return p->Draw();} };
  Garfield::RandomEngineSTL a,b,ion;
  a.SetSeed(42); b.SetSeed(42); ion.SetSeed(7);
  for(int i=0;i<3;i++) {
    Garfield::Random::SetEngine(Stream{&a});
    for(int j=0;j<80;j++) check(Garfield::Random::Draw()==b.Draw());
    Garfield::Random::SetEngine(ion);
    Garfield::Random::Draw();
  }
  std::cout<<"PASS\n";
}
