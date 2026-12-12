// Flat-space checks of the exact helpers called by the device kernels.
#include <cassert>
#include <cmath>
#include <cstdio>
#include <initializer_list>

#include "pgen/bhl_transport.hpp"

int main() {
  constexpr int m = 128, count = 2*m*m;
  const double pi = std::acos(-1.), r = 2, area = 4*pi*r*r;
  const double origin[3] = {}, wind[] = {0.12,0,0}, w = std::sqrt(1+0.12*0.12);
  const double center[] = {12.5,0.,0.}, v[] = {0.,0.1,0.}, om = .008;
  double total = 0, inward = 0, radial = 0, moving = 0, volume = 0, err = 0;
  for (int q=0; q<count; ++q) {
    const double mu = (q/(2*m)+.5)*2/m-1, phi = pi*(q%(2*m)+.5)/m;
    const double st = std::sqrt(1-mu*mu);
    const double n[] = {st*std::cos(phi),st*std::sin(phi),mu};
    double dx[3], ds[3], flow[3];
    const auto nt = bhl::Sphere(origin,origin,0.,r,n,area,count,dx,ds);
    assert(nt == 0);
    const double f = -bhl::Contract(nt,ds,w,1.,origin,wind);
    total += f;
    inward += std::fmax(0.,f);
    for (int i=0; i<3; ++i) flow[i] = -0.12*n[i];
    radial -= bhl::Contract(nt,ds,w,1.,origin,flow);
    const auto time = bhl::Sphere(center,v,om,r,n,area,count,dx,ds);
    moving -= bhl::Contract(time,ds,w,1.,origin,wind);
    // Independent centered difference of the rotating ellipsoid world tube.
    double dot = time;
    for (int sign : {-1,1}) {
      const double dt = 0.001, a = sign*om*dt, c = std::cos(a), s = std::sin(a);
      const double proj = -n[0]*s+n[1]*c;
      const double fac = r*proj*(std::sqrt(.99)-1);
      dot += sign*((12.5*c+r*n[0]-fac*s)*ds[0]+(12.5*s+r*n[1]+fac*c)*ds[1])/(2*dt);
    }
    err = std::fmax(err,std::abs(dot)*count/area);
    for (int k=0; k<3; ++k) volume += dx[k]*ds[k]/3;
  }
  assert(std::abs(total) < 1.e-12 && std::abs(moving) < 1.e-12);
  assert(std::abs(radial/(area*.12)-1) < 1.e-11);
  assert(std::abs(inward/(pi*r*r*.12)-1) < 5.e-4);
  assert(err < 1.e-9);
  const double expected = area*r*std::sqrt(.99)/3;
  assert(std::abs(volume/expected-1) < 1.e-11);
  // An offset moving sphere cut by an AMR interface, dx=1/4 and 1/8.
  double mass = 0;
  for (int side : {-1,1}) {
    const int n = (side < 0) ? 12 : 24;
    const double dx = 3./n;
    for (int i=0; i<n; ++i) for (int j=-n; j<n; ++j) for (int k=-n; k<n; ++k) {
      const double x = side*dx*(i+.5)-.2, y = dx*(j+.5)+.13, z = dx*(k+.5);
      mass += dx*dx*dx*bhl::Fraction(x,y,z,dx,dx,dx,v[0],v[1],r);
    }
  }
  assert(std::abs(mass/expected-1) < 2.e-4);
  // A stationary coordinate flow with shift has zero net normal current.
  const double shift[] = {.6*.12/w,0.,0.}, normal[] = {1.,0.,0.};
  assert(std::abs(bhl::Contract(0.,normal,w,.6,shift,wind)) < 1.e-14);
  std::printf("closed %.4g moving %.4g radial_rel %.4g nt_err %.4g amr_volume_rel %.4g\n",
              total,moving,radial/(area*.12)-1,err,mass/expected-1);
}
