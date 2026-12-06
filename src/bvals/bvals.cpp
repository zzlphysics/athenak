//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file bvals.cpp
//! \brief constructors and initializers for both particle and Mesh variable boundary
//! classes.

#include <cstdlib>
#include <iostream>
#include <utility>
#include <algorithm> // max

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh/nghbr_index.hpp"
#include "mesh/mesh.hpp"
#include "particles/particles.hpp"
#include "bvals.hpp"

//----------------------------------------------------------------------------------------
// MeshBoundaryValues constructor:

MeshBoundaryValues::MeshBoundaryValues(MeshBlockPack *pp, ParameterInput *pin, bool z4c) :
  pmy_pack(pp),
  is_z4c_(z4c),
  u_in("uin",1,1),
  b_in("bin",1,1),
  i_in("iin",1,1) {
  // allocate vector of status flags and MPI requests (if needed)
  int nnghbr = pmy_pack->pmb->nnghbr;

#if MPI_PARALLEL_ENABLED
  // Initialize all 56 MPI request pointers to nullptr first
  for (int n=0; n<56; ++n) {
    sendbuf[n].vars_req = nullptr;
    sendbuf[n].flux_req = nullptr;
    recvbuf[n].vars_req = nullptr;
    recvbuf[n].flux_req = nullptr;
  }
#endif

  // sendbuf and recvbuf are fixed-length [56-element] arrays
  // Initialize some of the data in appropriate elements based on dimensionality of
  // problem (indicated by value of nnghbr)
  for (int n=0; n<nnghbr; ++n) {
#if MPI_PARALLEL_ENABLED
    // allocate vector of MPI requests (if needed)
    int nmb = std::max((pmy_pack->nmb_thispack), (pmy_pack->pmesh->nmb_maxperrank));
    sendbuf[n].vars_req = new MPI_Request[nmb];
    sendbuf[n].flux_req = new MPI_Request[nmb];
    recvbuf[n].vars_req = new MPI_Request[nmb];
    recvbuf[n].flux_req = new MPI_Request[nmb];
    for (int m=0; m<nmb; ++m) {
      sendbuf[n].vars_req[m] = MPI_REQUEST_NULL;
      sendbuf[n].flux_req[m] = MPI_REQUEST_NULL;
      recvbuf[n].vars_req[m] = MPI_REQUEST_NULL;
      recvbuf[n].flux_req[m] = MPI_REQUEST_NULL;
    }
#endif
    // initialize data sizes in each send/recv buffer to zero
    sendbuf[n].isame_ndat = 0;
    sendbuf[n].isame_z4c_ndat = 0;
    sendbuf[n].icoar_ndat = 0;
    sendbuf[n].ifine_ndat = 0;
    sendbuf[n].iflxs_ndat = 0;
    sendbuf[n].iflxc_ndat = 0;
    recvbuf[n].isame_ndat = 0;
    recvbuf[n].isame_z4c_ndat = 0;
    recvbuf[n].icoar_ndat = 0;
    recvbuf[n].ifine_ndat = 0;
    recvbuf[n].iflxs_ndat = 0;
    recvbuf[n].iflxc_ndat = 0;
  }

#if MPI_PARALLEL_ENABLED
  // create unique communicators for variables and fluxes in this BoundaryValues object
  MPI_Comm_dup(MPI_COMM_WORLD, &comm_vars);
  MPI_Comm_dup(MPI_COMM_WORLD, &comm_flux);
#endif
}

//----------------------------------------------------------------------------------------
// MeshBoundaryValues destructor

MeshBoundaryValues::~MeshBoundaryValues() {
#if MPI_PARALLEL_ENABLED
  int nnghbr = pmy_pack->pmb->nnghbr;
  for (int n=0; n<nnghbr; ++n) {
    delete [] sendbuf[n].vars_req;
    delete [] sendbuf[n].flux_req;
    delete [] recvbuf[n].vars_req;
    delete [] recvbuf[n].flux_req;
  }
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBoundaryValues::InitializeBuffers
//! \brief initialize each element of send/recv MeshBoundaryBuffers fixed-length arrays
//!
//! NOTE: order of vector elements is crucial and cannot be changed.  It must match
//! order of boundaries in nghbr vector
//! NOTE2: work here cannot be done in MeshBoundaryValues constructor since it calls pure
//! virtual functions that only get instantiated when the derived classes are constructed

void MeshBoundaryValues::InitializeBuffers(int nvar, BoundaryStorage storage) {
  storage_ = storage;
  nvars_ = nvar;
  // allocate memory for inflow BCs (but only if domain not strictly periodic)
  if (!(pmy_pack->pmesh->strictly_periodic)) {
    Kokkos::realloc(u_in, nvar, 6);
    Kokkos::realloc(b_in, 3, 6);   // always 3 components of face-fields
    Kokkos::realloc(i_in, nvar, 6);
  }

  // set number of subblocks in x2- and x3-dirs
  int nfx = 1, nfy = 1, nfz = 1;
  if (pmy_pack->pmesh->multilevel) {
    nfx = 2;
    if (pmy_pack->pmesh->multi_d) nfy = 2;
    if (pmy_pack->pmesh->three_d) nfz = 2;
  }

  // initialize buffers used for uniform grid and SMR/AMR calculations

  // x1 faces; NeighborIndex = [0,...,7]
  int nmb = std::max((pmy_pack->nmb_thispack), (pmy_pack->pmesh->nmb_maxperrank));
  for (int n=-1; n<=1; n+=2) {
    for (int fz=0; fz<nfz; fz++) {
      for (int fy = 0; fy<nfy; fy++) {
        int indx = NeighborIndex(n,0,0,fy,fz);
        InitSendIndices(sendbuf[indx],n, 0, 0, fy, fz);
        InitRecvIndices(recvbuf[indx],n, 0, 0, fy, fz);
        indx++;
      }
    }
  }

  // add more buffers in 2D
  if (pmy_pack->pmesh->multi_d) {
    // x2 faces; NeighborIndex = [8,...,15]
    for (int m=-1; m<=1; m+=2) {
      for (int fz=0; fz<nfz; fz++) {
        for (int fx=0; fx<nfx; fx++) {
          int indx = NeighborIndex(0,m,0,fx,fz);
          InitSendIndices(sendbuf[indx],0, m, 0, fx, fz);
          InitRecvIndices(recvbuf[indx],0, m, 0, fx, fz);
          indx++;
        }
      }
    }

    // x1x2 edges; NeighborIndex = [16,...,23]
    for (int m=-1; m<=1; m+=2) {
      for (int n=-1; n<=1; n+=2) {
        for (int fz=0; fz<nfz; fz++) {
          int indx = NeighborIndex(n,m,0,fz,0);
          InitSendIndices(sendbuf[indx],n, m, 0, fz, 0);
          InitRecvIndices(recvbuf[indx],n, m, 0, fz, 0);
          indx++;
        }
      }
    }
  }

  // add more buffers in 3D
  if (pmy_pack->pmesh->three_d) {
    // x3 faces; NeighborIndex = [24,...,31]
    for (int l=-1; l<=1; l+=2) {
      for (int fy=0; fy<nfy; fy++) {
        for (int fx=0; fx<nfx; fx++) {
          int indx = NeighborIndex(0,0,l,fx,fy);
          InitSendIndices(sendbuf[indx],0, 0, l, fx, fy);
          InitRecvIndices(recvbuf[indx],0, 0, l, fx, fy);
          indx++;
        }
      }
    }

    // x3x1 edges; NeighborIndex = [32,...,39]
    for (int l=-1; l<=1; l+=2) {
      for (int n=-1; n<=1; n+=2) {
        for (int fy=0; fy<nfy; fy++) {
          int indx = NeighborIndex(n,0,l,fy,0);
          InitSendIndices(sendbuf[indx],n, 0, l, fy, 0);
          InitRecvIndices(recvbuf[indx],n, 0, l, fy, 0);
          indx++;
        }
      }
    }

    // x2x3 edges; NeighborIndex = [40,...,47]
    for (int l=-1; l<=1; l+=2) {
      for (int m=-1; m<=1; m+=2) {
        for (int fx=0; fx<nfx; fx++) {
          int indx = NeighborIndex(0,m,l,fx,0);
          InitSendIndices(sendbuf[indx],0, m, l, fx, 0);
          InitRecvIndices(recvbuf[indx],0, m, l, fx, 0);
          indx++;
        }
      }
    }

    // corners; NeighborIndex = [48,...,55]
    for (int l=-1; l<=1; l+=2) {
      for (int m=-1; m<=1; m+=2) {
        for (int n=-1; n<=1; n+=2) {
          int indx = NeighborIndex(n,m,l,0,0);
          InitSendIndices(sendbuf[indx],n, m, l, 0, 0);
          InitRecvIndices(recvbuf[indx],n, m, l, 0, 0);
        }
      }
    }
  }

  if (storage_ == BoundaryStorage::dense) {
    for (int n=0; n<pmy_pack->pmb->nnghbr; ++n) {
      sendbuf[n].AllocateBuffers(nmb, nvar, is_z4c_);
      recvbuf[n].AllocateBuffers(nmb, nvar, is_z4c_);
    }
  } else {
    RebuildSparseBuffers();
  }
}

//----------------------------------------------------------------------------------------
//! Build message offsets only after SetNeighbors, initially or at a synchronized regrid.
//! The original neighbor slot and local ID continue to select the same logical message.
//! No communication or integrated flux may be live across a topology change.
void MeshBoundaryValues::RebuildSparseBuffers() {
  if (storage_ == BoundaryStorage::dense) return;
  Kokkos::fence();
  const auto &blocks = *pmy_pack->pmb;
  const int nmb = pmy_pack->nmb_thispack;
  const int capacity = std::max(nmb, pmy_pack->pmesh->nmb_maxperrank);
  const int nneigh = blocks.nnghbr;
  const bool fc = storage_ == BoundaryStorage::sparse_fc;
  if (offsets_.extent_int(2) <= nmb) {
    Kokkos::realloc(offsets_, static_cast<int>(npools), nneigh, capacity+1);
  }
  auto &off = offsets_.h_view;
  size_t used[npools] = {};
  size_t dense[npools] = {};
  for (int n=0; n<nneigh; ++n) {
    const bool interface = fc ? n < 48 : (n < 16 || (n >= 24 && n < 32));
    const auto &s = sendbuf[n];
    const auto &r = recvbuf[n];
    const size_t width = static_cast<size_t>(capacity)*nvars_;
    dense[send_vars] += width*std::max({s.isame_ndat, s.icoar_ndat, s.ifine_ndat});
    dense[recv_vars] += width*std::max({r.isame_ndat, r.icoar_ndat, r.ifine_ndat});
    dense[send_flux] += width*std::max(s.iflxs_ndat, s.iflxc_ndat);
    dense[recv_flux] += width*std::max(r.iflxs_ndat, r.iflxc_ndat);
    if (interface) {
      dense[send_reg] += width*s.iflxc_ndat;
      dense[recv_reg] += width*r.iflxc_ndat;
    }
    for (int m=0; m<nmb; ++m) {
      for (int p=0; p<npools; ++p) off(p,n,m) = used[p];
      const auto &neighbor = blocks.nghbr.h_view(m,n);
      if (neighbor.gid < 0) continue;
      const int delta = neighbor.lev - blocks.mb_lev.h_view(m);
      const bool remote = neighbor.rank != global_variable::my_rank;
      // Same-rank donors write directly into the recipient's receive buffer.
      auto vars = [delta](const MeshBoundaryBuffer &b) {
        return delta < 0 ? b.icoar_ndat : (delta > 0 ? b.ifine_ndat : b.isame_ndat);
      };
      used[recv_vars] += nvars_*vars(r);
      if (remote) used[send_vars] += nvars_*vars(s);
      if (!interface) continue;
      if (delta > 0) {
        // The coarse owner accumulates both local and remote corrections.
        // FC also materializes local mismatches here for the reflux curl.
        used[recv_reg] += nvars_*r.iflxc_ndat;
        if (fc || remote) used[recv_flux] += nvars_*r.iflxc_ndat;
      } else if (delta < 0) {
        if (remote) used[send_reg] += nvars_*s.iflxc_ndat;
      } else if (fc) {
        used[recv_flux] += nvars_*r.iflxs_ndat;
        if (remote) used[send_flux] += nvars_*s.iflxs_ndat;
      }
    }
    for (int p=0; p<npools; ++p) off(p,n,nmb) = used[p];
  }
  offsets_.template modify<HostMemSpace>();
  offsets_.template sync<DevExeSpace>();

  // Keep high-water capacities across AMR. Release old aliases before growing a
  // pool so a large regrid does not require two copies of the same workspace.
  auto field = [&](int p, int n) -> MeshBufferData & {
    auto &b = (p % 2 == 0) ? sendbuf[n] : recvbuf[n];
    if (p == send_vars || p == recv_vars) return b.vars;
    if (p == send_flux || p == recv_flux) return b.flux;
    return b.flux_reg;
  };
  bool grew = false;
  for (int p=0; p<npools; ++p) {
    const size_t needed = std::max<size_t>(1, used[p]);
    if (needed > pools_[p].extent(1)) {
      for (int n=0; n<nneigh; ++n) field(p,n).values = DvceArray2D<Real>();
      Kokkos::realloc(pools_[p], 1, needed);
      grew = true;
    }
    for (int n=0; n<nneigh; ++n) {
      field(p,n) = {pools_[p], offsets_.d_view.data() + p*offsets_.d_view.stride_0() +
                     n*offsets_.d_view.stride_1(), &off(p,n,0)};
    }
  }
  if (grew && global_variable::my_rank == 0) {
    std::cout << "Sparse boundary bytes on rank 0 " << (fc ? "FC" : "CC");
    for (int p=0; p<npools; p+=2) {
      std::cout << (p == send_vars ? " vars " : (p == send_flux ? " flux " : " reg "))
                << (pools_[p].size() + pools_[p+1].size())*sizeof(Real)
                << "/" << (dense[p]+dense[p+1])*sizeof(Real);
    }
    std::cout << " offsets " << offsets_.d_view.size()*sizeof(size_t) << std::endl;
  }
}

//----------------------------------------------------------------------------------------
// ParticlesBoundaryValues constructor:

particles::ParticlesBoundaryValues::ParticlesBoundaryValues(
  particles::Particles *pp, ParameterInput *pin) :
    sendlist("sendlist",1),
#if MPI_PARALLEL_ENABLED
    prtcl_rsendbuf("rsend",1),
    prtcl_rrecvbuf("rrecv",1),
    prtcl_isendbuf("isend",1),
    prtcl_irecvbuf("irecv",1),
#endif
    pmy_part(pp) {
#if MPI_PARALLEL_ENABLED
  // Guess that no more than 10% of particles will be communicated to set size of buffer
  int npart = pmy_part->nprtcl_thispack;

  //resize vectors over number of ranks
  nsends_eachrank.resize(global_variable::nranks);

  // create unique communicator for particles
  MPI_Comm_dup(MPI_COMM_WORLD, &mpi_comm_part);
#endif
}

//----------------------------------------------------------------------------------------
// destructor

particles::ParticlesBoundaryValues::~ParticlesBoundaryValues() {
}
