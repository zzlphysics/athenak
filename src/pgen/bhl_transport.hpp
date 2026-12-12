//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file bhl_transport.hpp
//! \brief Geometry and currents for the circular, nonspinning wind problem.
//! These scalar functions also run in the standalone flat-space regression test.

#ifndef PGEN_BHL_TRANSPORT_HPP_
#define PGEN_BHL_TRANSPORT_HPP_

#include <cmath>

#ifdef KOKKOS_INLINE_FUNCTION
#define BHL_INLINE KOKKOS_INLINE_FUNCTION
#else
#define BHL_INLINE inline
#endif

namespace bhl {

// Surface at constant coordinate time. The azimuthal speed is constant, but
// the contraction axis rotates. ds is directed outwards and includes dOmega.
template<typename T>
BHL_INLINE T Sphere(const T *center, const T *v, T omega, T radius, const T *n,
                    T area, int nq, T *dx, T *ds) {
  const T boost = 1.0/sqrt(1.0-v[0]*v[0]-v[1]*v[1]);
  const T nv = n[0]*v[0]+n[1]*v[1];
  const T acc[3] = {-omega*omega*center[0], -omega*omega*center[1], 0};
  const T na = n[0]*acc[0]+n[1]*acc[1];
  T nt = 0;
  for (int a=0; a<3; ++a) {
    dx[a] = radius*(n[a]-boost/(boost+1)*nv*v[a]);
    ds[a] = area/(nq*boost)*(n[a]+boost*boost/(boost+1)*nv*v[a]);
    nt -= ds[a]*(v[a]-radius*boost/(boost+1)*(na*v[a]+nv*acc[a]));
  }
  return nt;
}

// u is W v^i in the Eulerian frame. For planes use nt=0 and ds along +x.
template<typename T>
BHL_INLINE T Contract(T nt, const T *ds, T lor, T alpha, const T *shift, const T *u) {
  T un = nt*lor/alpha;
  for (int a=0; a<3; ++a) un += ds[a]*(u[a]-shift[a]*lor/alpha);
  return un;
}

// Fraction of a Cartesian cell inside a boosted sphere. Only cut cells need
// quadrature. For circular orbits in xy the z intersection is analytic.
template<typename T>
BHL_INLINE T Fraction(T x, T y, T z, T dx, T dy, T dz, T vx, T vy, T r) {
  const T g2 = 1/(1-vx*vx-vy*vy);
  const T dv = x*vx+y*vy;
  const T d2 = x*x+y*y+z*z+g2*dv*dv;
  const T pad = 0.5*sqrt(g2*(dx*dx+dy*dy+dz*dz));
  if (d2 >= (r+pad)*(r+pad)) return 0;
  if (r >= pad && d2 <= (r-pad)*(r-pad)) return 1;
  constexpr int ns = 8;
  T sum = 0;
  for (int j=0; j<ns; ++j) {
    const T b = y+dy*((j+0.5)/ns-0.5);
    for (int i=0; i<ns; ++i) {
      const T a = x+dx*((i+0.5)/ns-0.5);
      const T q = a*vx+b*vy;
      const T h = sqrt(fmax(T(0), r*r-a*a-b*b-g2*q*q));
      sum += fmax(T(0), fmin(z+0.5*dz,h)-fmax(z-0.5*dz,-h));
    }
  }
  return sum/(ns*ns*dz);
}

template<typename T>
BHL_INLINE T Overlap(T x, T dx, T lo, T hi) {
  return fmax(T(0), fmin(x+0.5*dx,hi)-fmax(x-0.5*dx,lo));
}

}  // namespace bhl
#undef BHL_INLINE
#endif  // PGEN_BHL_TRANSPORT_HPP_
