//========================================================================================
// AthenaK astrophysical plasma code
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file uniform_region.cpp
//! \brief Restrict a synchronized AMR region directly into ordinary binary records.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "mesh/mesh.hpp"
#include "mhd/mhd.hpp"
#include "outputs.hpp"

namespace {
struct Tile {
  int lid, block, x, y, z, ratio;
};

[[noreturn]] void RegionError(const std::string &why) {
  std::cerr << "### FATAL ERROR: uniform region " << why << std::endl;
  std::exit(EXIT_FAILURE);
}
}  // namespace

void MeshBinaryOutput::LoadOutputData(Mesh *pm) {
  const auto &op = out_params;
  if (op.uniform_level < 0) {
    BaseTypeOutput::LoadOutputData(pm);
    return;
  }

  const auto &s = pm->mesh_size;
  const auto &ind = pm->mb_indcs;
  const int nx = ind.nx1, ny = ind.nx2, nz = ind.nx3;
  const int level = pm->root_level + op.uniform_level;
  Real center[3];
  if (!pm->pgen->user_output_region_func(op.region_center, pm->time, center)) {
    RegionError("has no center");
  }

  // Require an exact union of target blocks. Every source block then belongs
  // to one target block, and every target cell has exactly one source rank.
  const Real half[] = {op.region_half_width1, op.region_half_width2,
                       op.region_half_width3};
  const Real origin[] = {s.x1min, s.x2min, s.x3min};
  const Real end[] = {s.x1max, s.x2max, s.x3max};
  const Real width[] = {std::ldexp(nx*s.dx1, -op.uniform_level),
                        std::ldexp(ny*s.dx2, -op.uniform_level),
                        std::ldexp(nz*s.dx3, -op.uniform_level)};
  int lo[3], hi[3];
  std::int64_t blocks = 1;
  const std::int64_t cells = static_cast<std::int64_t>(nx)*ny*nz;
  const auto limit = std::numeric_limits<int>::max();
  for (int a=0; a<3; ++a) {
    auto index = [&](Real x) {
      const Real n = (x-origin[a])/width[a];
      if (!std::isfinite(n) || x < origin[a] || x > end[a] || n >= limit ||
          std::abs(n-std::round(n)) > 32*std::numeric_limits<Real>::epsilon()*
                                      std::max(Real(1), std::abs(n))) {
        RegionError("must align with target MeshBlock faces inside the domain");
      }
      return static_cast<int>(std::round(n));
    };
    lo[a] = index(center[a]-half[a]);
    hi[a] = index(center[a]+half[a]);
    blocks *= hi[a]-lo[a];
    if (blocks <= 0 || blocks > limit/8/cells) RegionError("invalid MPI count");
  }

  // Check the replicated tree, including ranks with no selected leaves.
  const int first = pm->pmb_pack->gids;
  std::vector<Tile> tiles;
  std::int64_t covered = 0;
  for (int gid=0; gid<pm->nmb_total; ++gid) {
    const auto &l = pm->lloc_eachmb[gid];
    const int d = l.level-level;
    if (std::abs(d) > 30) RegionError("level difference too large");
    const int r = 1 << std::abs(d);
    const int coord[] = {l.lx1, l.lx2, l.lx3};
    bool outside = false;
    for (int a=0; a<3; ++a) {
      if (d < 0) {
        outside |= coord[a] < lo[a]/r || coord[a] > (hi[a]-1)/r;
      } else {
        outside |= coord[a]/r < lo[a] || coord[a]/r >= hi[a];
      }
    }
    if (outside) continue;
    if (d < 0 || l.level < op.sync_level) RegionError("contains a coarse or stale leaf");
    if (nx%r || ny%r || nz%r) RegionError("cannot restrict across source block faces");
    covered += (nx/r)*(ny/r)*(nz/r);
    if (gid < first || gid >= first+pm->pmb_pack->nmb_thispack) continue;
    const int block = ((l.lx3/r-lo[2])*(hi[1]-lo[1])+l.lx2/r-lo[1])*
                      (hi[0]-lo[0])+l.lx1/r-lo[0];
    tiles.push_back({gid-first, block, (l.lx1%r)*(nx/r), (l.lx2%r)*(ny/r),
                     (l.lx3%r)*(nz/r), r});
  }
  if (covered != blocks*cells) RegionError("has incomplete cell coverage");

  // Fixed-order coordinate-volume means of w0 and densitized bcc0. No ghosts,
  // atomics or modifications to the evolution arrays. This is a visualization
  // product, not a constrained-transport face field or a restart state.
  DvceArray1D<Tile> map("region_tiles", tiles.size());
  auto host = Kokkos::create_mirror_view(map);
  for (std::size_t i=0; i<tiles.size(); ++i) host(i) = tiles[i];
  Kokkos::deep_copy(map, host);
  DvceArray5D<Real> data("uniform_region", 8, blocks, nz, ny, nx);
  auto w = pm->pmb_pack->pmhd->w0;
  auto b = pm->pmb_pack->pmhd->bcc0;
  const int ng = ind.ng;
  Kokkos::parallel_for("restrict_region",
      Kokkos::RangePolicy<DevExeSpace, Kokkos::IndexType<std::int64_t>>(
          0, tiles.size()*cells),
      KOKKOS_LAMBDA(const std::int64_t n) {
    const Tile t = map(n/cells);
    const int r = t.ratio, q = n%cells;
    const int i = q%(nx/r), j = q/(nx/r)%(ny/r), k = q/(nx/r)/(ny/r);
    if (k >= nz/r) return;
    Real sum[8] = {};
    for (int z=ng+r*k; z<ng+r*(k+1); ++z) {
      for (int y=ng+r*j; y<ng+r*(j+1); ++y) {
        for (int x=ng+r*i; x<ng+r*(i+1); ++x) {
          for (int v=0; v<5; ++v) sum[v] += w(t.lid,v,z,y,x);
          for (int v=0; v<3; ++v) sum[5+v] += b(t.lid,v,z,y,x);
        }
      }
    }
    for (int v=0; v<8; ++v) {
      data(v,t.block,t.z+k,t.y+j,t.x+i) = sum[v]/(r*r*r);
    }
  });
  Kokkos::realloc(outarray, 8, blocks, nz, ny, nx);
  Kokkos::deep_copy(outarray, data);
  const bool root = global_variable::my_rank == 0;
#if MPI_PARALLEL_ENABLED
  // A disjoint union (one value plus zeros), so MPI ordering cannot bias the means.
  MPI_Reduce(root ? MPI_IN_PLACE : outarray.data(), outarray.data(),
             static_cast<int>(outarray.size()), MPI_ATHENA_REAL, MPI_SUM, 0,
             MPI_COMM_WORLD);
#endif
  outmbs.clear();
  uniform_locations.clear();
  noutmbs.assign(global_variable::nranks, 0);
  noutmbs[0] = blocks;
  noutmbs_min = global_variable::nranks == 1 ? blocks : 0;
  noutmbs_max = blocks;
  if (!root) return;
  for (int k=lo[2]; k<hi[2]; ++k) {
    for (int j=lo[1]; j<hi[1]; ++j) {
      for (int i=lo[0]; i<hi[0]; ++i) {
        uniform_locations.push_back({i,j,k,level});
        outmbs.emplace_back(-1, ind.is, ind.ie, ind.js, ind.je, ind.ks, ind.ke,
            origin[0]+i*width[0], origin[0]+(i+1)*width[0],
            origin[1]+j*width[1], origin[1]+(j+1)*width[1],
            origin[2]+k*width[2], origin[2]+(k+1)*width[2]);
      }
    }
  }
}
