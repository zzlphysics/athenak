//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file ct_corner.cpp
//! \brief Test the production CT corner kernel with manufactured face and cell data.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>

#include "athena.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "coordinates/coordinates.hpp"
#include "mhd/mhd.hpp"
#include "pgen/pgen.hpp"

namespace {
// Binary fractions make the expected results exact in both supported precisions.
Real MagneticField(int component, int m, const std::array<int, 3> &cell) {
  return 0.125*(component+1) + 0.015625*(m + (component+1)*cell[0] +
      (2*component+1)*cell[1] + (3*component+1)*cell[2]);
}

Real CellElectric(int component, int m, const std::array<int, 3> &cell) {
  const Real velocity[3] = {0.125, -0.25, 0.5};
  const int a = (component+1)%3, b = (component+2)%3;
  return velocity[b]*MagneticField(a, m, cell) -
         velocity[a]*MagneticField(b, m, cell);
}

Real FaceElectric(int component, int normal, int m, const std::array<int, 3> &face) {
  return 4.0*(component+1) + 2.0*(normal+1) + 0.0625*m +
         0.125*face[0] + 0.25*face[1] + 0.5*face[2];
}

Real MassFlux(int mode, int normal, int m, const std::array<int, 3> &face) {
  const Real fluxes[6] = {0.0, -0.0, 1.0, -1.0, 1.0e-30, -1.0e-30};
  const int index = (mode == 6) ? (normal+m+face[0]+2*face[1]+3*face[2])%6 : mode;
  return fluxes[index];
}

// Independent, direction-generic host reference for GS05 (51),
// https://arxiv.org/abs/astro-ph/0501557. Unlike the production kernel, loop over
// the two normals and the two incident faces.
Real ExpectedCorner(int component, int mode, int m, const std::array<int, 3> &edge) {
  Real sum = 0.0;
  for (int normal=0; normal<3; ++normal) {
    if (normal == component) continue;
    const int transverse = 3-component-normal;
    for (int side=0; side<2; ++side) {
      auto face = edge;
      face[transverse] -= side;
      sum += FaceElectric(component, normal, m, face);

      // Upwind the transverse derivative using the mass flux through this face.
      Real candidate[2];
      for (int donor=0; donor<2; ++donor) {
        auto cell = face;
        cell[normal] -= 1-donor;
        auto cross_face = cell;
        cross_face[transverse] = edge[transverse];
        candidate[donor] = FaceElectric(component, transverse, m, cross_face) -
                           CellElectric(component, m, cell);
      }
      const Real flux = MassFlux(mode, normal, m, face);
      const Real left_weight = flux > 0.0 ? 1.0 : (flux < 0.0 ? 0.0 : 0.5);
      sum += left_weight*candidate[0] + (1.0-left_weight)*candidate[1];
    }
  }
  return 0.25*sum;
}
} // namespace

void ProblemGenerator::CTCorner(ParameterInput *pin, const bool restart) {
  auto *pack = pmy_mesh_->pmb_pack;
  auto *pmhd = pack->pmhd;
  const int mode = pin->GetOrAddInteger("problem", "flux_mode", 0);
  if (restart || pmhd == nullptr || pmhd->nmhd != 5 || mode < 0 || mode > 6 ||
      pack->pcoord->is_special_relativistic || pack->pcoord->is_general_relativistic ||
      pack->padm != nullptr || pin->GetInteger("time", "nlim") != 0) {
    std::cerr << "CT corner unit test requires fresh Newtonian ideal MHD, nlim=0, "
              << "and flux_mode in [0,6]." << std::endl;
    std::exit(EXIT_FAILURE);
  }

  auto w = Kokkos::create_mirror_view(pmhd->w0);
  auto b = Kokkos::create_mirror_view(pmhd->bcc0);
  Kokkos::deep_copy(w, 0.0);
  for (int m=0; m<pack->nmb_thispack; ++m) {
    for (int k=0; k<static_cast<int>(w.extent(2)); ++k) {
      for (int j=0; j<static_cast<int>(w.extent(3)); ++j) {
        for (int i=0; i<static_cast<int>(w.extent(4)); ++i) {
          w(m,IDN,k,j,i) = 1.0;
          w(m,IEN,k,j,i) = 1.0;
          w(m,IVX,k,j,i) = 0.125;
          w(m,IVY,k,j,i) = -0.25;
          w(m,IVZ,k,j,i) = 0.5;
          for (int d=0; d<3; ++d) b(m,d,k,j,i) = MagneticField(d, m, {i,j,k});
        }
      }
    }
  }
  Kokkos::deep_copy(pmhd->w0, w);
  Kokkos::deep_copy(pmhd->bcc0, b);

  const DvceArray5D<Real> fluxes[3] = {pmhd->uflx.x1f, pmhd->uflx.x2f, pmhd->uflx.x3f};
  for (int d=0; d<3; ++d) {
    auto flux = Kokkos::create_mirror_view(fluxes[d]);
    Kokkos::deep_copy(flux, 0.0);
    for (int m=0; m<pack->nmb_thispack; ++m) {
      for (int k=0; k<static_cast<int>(flux.extent(2)); ++k) {
        for (int j=0; j<static_cast<int>(flux.extent(3)); ++j) {
          for (int i=0; i<static_cast<int>(flux.extent(4)); ++i) {
            flux(m,IDN,k,j,i) = MassFlux(mode, d, m, {i,j,k});
          }
        }
      }
    }
    Kokkos::deep_copy(fluxes[d], flux);
  }

  const DvceArray4D<Real> face_fields[6] = {pmhd->e2x1, pmhd->e3x1, pmhd->e1x2,
                                         pmhd->e3x2, pmhd->e1x3, pmhd->e2x3};
  const int components[6] = {1,2,0,2,0,1};
  for (int f=0; f<6; ++f) {
    auto field = Kokkos::create_mirror_view(face_fields[f]);
    for (int m=0; m<pack->nmb_thispack; ++m) {
      for (int k=0; k<static_cast<int>(field.extent(1)); ++k) {
        for (int j=0; j<static_cast<int>(field.extent(2)); ++j) {
          for (int i=0; i<static_cast<int>(field.extent(3)); ++i) {
            field(m,k,j,i) = FaceElectric(components[f], f/2, m, {i,j,k});
          }
        }
      }
    }
    Kokkos::deep_copy(face_fields[f], field);
  }

  // Synthetic face data deliberately isolate CornerE from the Riemann solver,
  // time integration, boundary exchange and problem-specific physics.
  Kokkos::deep_copy(pmhd->efld.x1e, std::numeric_limits<Real>::quiet_NaN());
  Kokkos::deep_copy(pmhd->efld.x2e, std::numeric_limits<Real>::quiet_NaN());
  Kokkos::deep_copy(pmhd->efld.x3e, std::numeric_limits<Real>::quiet_NaN());
  pmhd->CornerE(nullptr, 1);

  const auto &indcs = pmy_mesh_->mb_indcs;
  const DvceArray4D<Real> edges[3] = {pmhd->efld.x1e, pmhd->efld.x2e, pmhd->efld.x3e};
  const Real tolerance = 32.0*std::numeric_limits<Real>::epsilon();
  Real max_error = 0.0;
  int checked = 0;
  for (int d=0; d<3; ++d) {
    if (pmy_mesh_->one_d && d == 0) continue;
    auto field = Kokkos::create_mirror_view_and_copy(HostMemSpace(), edges[d]);
    for (int m=0; m<pack->nmb_thispack; ++m) {
      for (int k=indcs.ks; k<=indcs.ke+(d != 2); ++k) {
        for (int j=indcs.js; j<=indcs.je+(d != 1); ++j) {
          for (int i=indcs.is; i<=indcs.ie+(d != 0); ++i) {
            Real expected;
            if (pmy_mesh_->one_d) {
              expected = FaceElectric(d, 0, m, {i,indcs.js,indcs.ks});
            } else if (pmy_mesh_->two_d && d != 2) {
              expected = FaceElectric(d, 1-d, m, {i,j,indcs.ks});
            } else {
              expected = ExpectedCorner(d, mode, m, {i,j,k});
            }
            const Real actual = field(m,k,j,i);
            const Real error = std::abs(actual-expected)/std::max(Real(1.0),
                                                                std::abs(expected));
            if (!std::isfinite(actual) || error > tolerance) {
              std::cerr << "CT corner mismatch: mode=" << mode << " component=" << d
                        << " block=" << m << " (i,j,k)=" << i << ',' << j << ',' << k
                        << " expected=" << expected << " actual=" << actual << std::endl;
              std::exit(EXIT_FAILURE);
            }
            max_error = std::max(max_error, error);
            ++checked;
          }
        }
      }
    }
  }
  std::cout << "CT corner test passed: " << checked << " edges, max relative error="
            << max_error << std::endl;

  // Leave valid, uniform initial data for the normal nlim=0 initialization/finalization.
  auto u = pmhd->u0;
  Kokkos::deep_copy(u, 0.0);
  Kokkos::deep_copy(pmhd->b0.x1f, 0.0);
  Kokkos::deep_copy(pmhd->b0.x2f, 0.0);
  Kokkos::deep_copy(pmhd->b0.x3f, 0.0);
  par_for("ct_test_initial_data", DevExeSpace(), 0, pack->nmb_thispack-1,
          indcs.ks, indcs.ke, indcs.js, indcs.je, indcs.is, indcs.ie,
  KOKKOS_LAMBDA(int m, int k, int j, int i) {
    u(m,IDN,k,j,i) = 1.0;
    u(m,IEN,k,j,i) = 1.0;
  });
}
