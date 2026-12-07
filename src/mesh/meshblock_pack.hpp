#ifndef MESH_MESHBLOCK_PACK_HPP_
#define MESH_MESHBLOCK_PACK_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file meshblock_pack.hpp
//  \brief defines MeshBlockPack class, a container for MeshBlocks

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "parameter_input.hpp"
#include "mesh/level_scratch.hpp"
#include "coordinates/coordinates.hpp"
#include "driver/driver.hpp"
#include "tasklist/task_list.hpp"

// Forward declarations
class MeshBlock;
class ADM;
class Tmunu;
namespace hydro {class Hydro;}
namespace mhd {class MHD;}
namespace ion_neutral {class IonNeutral;}
namespace radiation {class Radiation;}
namespace dyngr {class DynGRMHD;}
namespace numrel {class NumericalRelativity;}
class TurbulenceDriver;
namespace radiation {class Radiation;}
namespace z4c {class Z4c;}
namespace z4c {class CCE;}
namespace adm {class ADM;}
namespace particles {class Particles;}
namespace units {class Units;}

//----------------------------------------------------------------------------------------
//! \class MeshBlockPack
//! \brief data/functions associated with a single block

class MeshBlockPack {
  // mesh classes (Mesh, MeshBlock, MeshBlockPack, MeshBlockTree) like to play together
  friend class Mesh;
  friend class MeshBlock;
  friend class MeshBlockTree;

 public:
  MeshBlockPack(Mesh *pm, int igids, int igide);
  ~MeshBlockPack();

  // data
  Mesh *pmesh;            // ptr to Mesh containing this MeshBlockPack
  int gids, gide;         // start/end of global IDs in this MeshBlockPack
  int nmb_thispack;       // number of MBs in this pack
  // Resident field rows. The AMR partition limit remains Mesh::nmb_maxperrank.
  int field_capacity = 0;
  // Optional problem-specific defaults for newly allocated rows [first, end).
  void (*InitializeFieldRows)(MeshBlockPack *, int first, int end) = nullptr;
  bool EnsureFieldCapacity(int required);

  // Compact maps from an active-block index to the original rank-local MeshBlock index.
  // The first nmb_thispack entries are the identity map used by SetAllBlocksActive().
  // Remaining entries are grouped by logical level; level_offsets/counts index those
  // groups without changing the Z-order/GID layout of any MeshBlock data.
  DualArray1D<int> active_lids;
  std::vector<int> level_offsets;  // host metadata, indexed by absolute logical level
  std::vector<int> level_counts;   // host metadata, indexed by absolute logical level
  int active_level;                // selected logical level, or -1 for all MeshBlocks
  int active_offset;               // first selected entry in active_lids
  int nmb_active;                  // number of selected MeshBlocks on this rank
  bool all_blocks_active;

  // A scratch row may be reused as soon as a stage has deposited its fluxes.
  // The largest locally occupied level sets the working set, including after AMR.
  bool level_scratch = false;
  DualArray1D<int> scratch_rows;
  int max_level_blocks = 0;

  template<class View>
  StageView<View> Stage(const View &v) const {
    return {v, scratch_rows.d_view.data()};
  }
  StageFaces Stage(const DvceFaceFld5D<Real> &f) const {
    return {Stage(f.x1f), Stage(f.x2f), Stage(f.x3f)};
  }
  StageEdges Stage(const DvceEdgeFld4D<Real> &e) const {
    return {Stage(e.x1e), Stage(e.x2e), Stage(e.x3e)};
  }

  // following Grid/Physics objects are all pointers so they can be allocated after
  // MeshBlockPack is constructed with pointer to my_pack.

  MeshBlock* pmb=nullptr;  // MeshBlocks in this MeshBlockPack
  Coordinates* pcoord=nullptr;

  // physics (controlled by AddPhysics() function in meshblock_pack.cpp)
  hydro::Hydro *phydro=nullptr;
  mhd::MHD *pmhd=nullptr;
  adm::ADM *padm=nullptr;
  Tmunu *ptmunu=nullptr;
  z4c::Z4c *pz4c=nullptr;
  dyngr::DynGRMHD *pdyngr=nullptr;
  numrel::NumericalRelativity *pnr=nullptr;
  ion_neutral::IonNeutral *pionn=nullptr;
  TurbulenceDriver *pturb=nullptr;
  radiation::Radiation *prad=nullptr;
  std::vector<z4c::CCE *> pz4c_cce;
  particles::Particles *ppart=nullptr;

  // units (needed to convert code units to cgs for, e.g., cooling or radiation)
  units::Units *punit=nullptr;

  // map for task lists which operate over all MeshBlocks in this MeshBlockPack
  std::map<std::string, std::shared_ptr<TaskList>> tl_map;

  // functions
  void AddPhysics(ParameterInput *pin);
  void AddMeshBlocks(ParameterInput *pin);
  void AddCoordinates(ParameterInput *pin);
  void RebuildActiveBlockLists();
  void SetActiveLevel(int level);
  void SetAllBlocksActive();

 private:
  // data

  // functions
  void SetNeighbors(std::unique_ptr<MeshBlockTree> &ptree, int *ranklist);
};

#endif // MESH_MESHBLOCK_PACK_HPP_
