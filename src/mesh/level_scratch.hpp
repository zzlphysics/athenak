#ifndef MESH_LEVEL_SCRATCH_HPP_
#define MESH_LEVEL_SCRATCH_HPP_
//========================================================================================
//! \file level_scratch.hpp
//! \brief Index disposable stage data by the block's ordinal within its level.

#include "athena.hpp"

// Kernels receive the original pack-local ID even when launched on an active list.
// Only stage-local arrays use this adapter. Neighbor IDs, MPI buffers, RK states and
// time-integrated registers always use the original ID. The pack owns the row map
// and replaces it only at a synchronized regrid. A null map gives the original layout.
template<class View>
struct StageView {
  View data;
  const int *rows;

  template<class... Indices>
  KOKKOS_INLINE_FUNCTION
  typename View::reference_type operator()(int m, Indices... indices) const {
    return data(rows ? rows[m] : m, indices...);
  }
};

struct StageFaces {
  StageView<DvceArray5D<Real>> x1f, x2f, x3f;
};

struct StageEdges {
  StageView<DvceArray4D<Real>> x1e, x2e, x3e;
};

#endif // MESH_LEVEL_SCRATCH_HPP_
