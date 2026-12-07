//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file meshblock_pack.cpp
//  \brief implementation of constructor and functions in MeshBlockPack class

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <memory>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh.hpp"
#include "driver/driver.hpp"
#include "hydro/hydro.hpp"
#include "mhd/mhd.hpp"
#include "ion-neutral/ion-neutral.hpp"
#include "coordinates/adm.hpp"
#include "z4c/tmunu.hpp"
#include "tasklist/numerical_relativity.hpp"
#include "z4c/z4c.hpp"
#include "dyn_grmhd/dyn_grmhd.hpp"
#include "z4c/cce/cce.hpp"
#include "diffusion/viscosity.hpp"
#include "diffusion/resistivity.hpp"
#include "radiation/radiation.hpp"
#include "srcterms/turb_driver.hpp"
#include "particles/particles.hpp"
#include "units/units.hpp"
#include "meshblock_pack.hpp"

namespace {
// With a prescribed metric the evolution computes its sources directly. Only
// explicit output requests consume the stored stress-energy tensor (including PDF Y).
bool RequestsTmunu(ParameterInput *pin) {
  for (const auto &block : pin->block) {
    const auto &name = block.block_name;
    if (name.compare(0, 6, "output") != 0) continue;
    for (const char *key : {"variable", "variable_2"}) {
      if (pin->DoesParameterExist(name, key) &&
          pin->GetString(name, key).compare(0, 5, "tmunu") == 0) return true;
    }
  }
  return false;
}
}  // namespace

//----------------------------------------------------------------------------------------
// MeshBlockPack constructor:

MeshBlockPack::MeshBlockPack(Mesh *pm, int igids, int igide) :
  pmesh(pm),
  gids(igids),
  gide(igide),
  nmb_thispack(igide - igids + 1),
  active_lids("active_lids", 1),
  active_level(-1),
  active_offset(0),
  nmb_active(0),
  all_blocks_active(true) {
  // create map for task lists
  tl_map.insert(std::make_pair("before_timeintegrator",std::make_shared<TaskList>()));
  tl_map.insert(std::make_pair("after_timeintegrator",std::make_shared<TaskList>()));
  tl_map.insert(std::make_pair("before_stagen",std::make_shared<TaskList>()));
  tl_map.insert(std::make_pair("stagen",std::make_shared<TaskList>()));
  tl_map.insert(std::make_pair("after_stagen",std::make_shared<TaskList>()));
}

//----------------------------------------------------------------------------------------
// MeshBlock destructor

MeshBlockPack::~MeshBlockPack() {
  if (ppart  != nullptr) {delete ppart;}
  if (pnr    != nullptr) {delete pnr;}
  if (pdyngr != nullptr) {delete pdyngr;}
  if (ptmunu != nullptr) {delete ptmunu;}
  if (padm   != nullptr) {delete padm;}
  if (pz4c   != nullptr) {
    delete pz4c;
    // cce dump
    for (auto cce : pz4c_cce) {
      delete cce;
    }
    pz4c_cce.resize(0);
  }
  if (pturb  != nullptr) {delete pturb;}
  if (prad   != nullptr) {delete prad;}
  if (pmhd   != nullptr) {delete pmhd;}
  if (phydro != nullptr) {delete phydro;}
  if (punit  != nullptr) {delete punit;}
  delete pcoord;
  delete pmb;
}

//----------------------------------------------------------------------------------------
//! \fn MeshBlockPack::AddMeshBlocks(ParameterInput *pin)
//! \brief Wrapper function for calling MeshBlock constructor inside MeshBlockPack.
//! Allows for passing of pointer to 'this' pack.

void MeshBlockPack::AddMeshBlocks(ParameterInput *pin) {
  pmb = new MeshBlock(this, gids, nmb_thispack);
  level_scratch = pin->DoesParameterExist("time", "subcycling") &&
                  pin->GetString("time", "subcycling") == "level" &&
                  (!pin->DoesParameterExist("time", "level_scratch") ||
                   pin->GetBoolean("time", "level_scratch"));
  RebuildActiveBlockLists();
}

//----------------------------------------------------------------------------------------
//! \fn MeshBlockPack::RebuildActiveBlockLists()
//! \brief Build compact maps from level-local active indices to the existing local IDs.
//!
//! The maps never reorder MeshBlock storage or alter GIDs.  AddMeshBlocks() calls this
//! routine after both initial construction and AMR reconstruction, so the metadata tracks
//! the current set of local MeshBlocks.

void MeshBlockPack::RebuildActiveBlockLists() {
  int highest_level = 0;
  for (int m=0; m<nmb_thispack; ++m) {
    int level = pmb->mb_lev.h_view(m);
    if (level > highest_level) {highest_level = level;}
  }

  level_offsets.assign(highest_level + 1, 0);
  level_counts.assign(highest_level + 1, 0);
  for (int m=0; m<nmb_thispack; ++m) {
    ++level_counts[pmb->mb_lev.h_view(m)];
  }

  // Reserve one identity-map segment followed by one segment grouped by level.
  max_level_blocks = 0;
  int next_offset = nmb_thispack;
  for (int level=0; level<=highest_level; ++level) {
    level_offsets[level] = next_offset;
    next_offset += level_counts[level];
    max_level_blocks = std::max(max_level_blocks, level_counts[level]);
  }
  int list_size = (next_offset > 0) ? next_offset : 1;
  Kokkos::realloc(active_lids, list_size);

  for (int m=0; m<nmb_thispack; ++m) {
    active_lids.h_view(m) = m;
  }
  if (level_scratch) Kokkos::realloc(scratch_rows, nmb_thispack);
  std::vector<int> next_lid = level_offsets;
  for (int m=0; m<nmb_thispack; ++m) {
    int level = pmb->mb_lev.h_view(m);
    const int entry = next_lid[level]++;
    active_lids.h_view(entry) = m;
    if (level_scratch) scratch_rows.h_view(m) = entry - level_offsets[level];
  }
  if (level_scratch) {
    scratch_rows.template modify<HostMemSpace>();
    scratch_rows.template sync<DevExeSpace>();
  }
  active_lids.template modify<HostMemSpace>();
  active_lids.template sync<DevExeSpace>();

  SetAllBlocksActive();
}

//----------------------------------------------------------------------------------------
//! \fn MeshBlockPack::SetActiveLevel()
//! \brief Select all local MeshBlocks at one logical level.
//!
//! A level may have no MeshBlocks on this rank.  In that case nmb_active is zero, which
//! lets every MPI rank participate in the same global level schedule without special
//! casing its local mesh layout.

void MeshBlockPack::SetActiveLevel(int level) {
  active_level = level;
  all_blocks_active = false;
  if (level >= 0 && level < static_cast<int>(level_counts.size())) {
    active_offset = level_offsets[level];
    nmb_active = level_counts[level];
  } else {
    active_offset = 0;
    nmb_active = 0;
  }
}

//----------------------------------------------------------------------------------------
//! \fn MeshBlockPack::SetAllBlocksActive()
//! \brief Restore the default identity selection over every local MeshBlock.

void MeshBlockPack::SetAllBlocksActive() {
  active_level = -1;
  active_offset = 0;
  nmb_active = nmb_thispack;
  all_blocks_active = true;
}

//----------------------------------------------------------------------------------------
//! \fn MeshBlockPack::AddCoordinates(ParameterInput *pin)
//! \brief Wrapper function for calling Coordinates constructor inside MeshBlockPack.
//! Allows for passing of pointer to 'this' pack. Must be called BEFORE AddPhysics()
//! function, since latter uses data inside Coordinates class.

void MeshBlockPack::AddCoordinates(ParameterInput *pin) {
  pcoord = new Coordinates(pin, this);
}

//----------------------------------------------------------------------------------------
// \fn MeshBlockPack::AddPhysics()
// \brief construct physics modules and tasks lists in this MeshBlockPack, based on which
// <blocks> are present in the input file.  Called from main().

void MeshBlockPack::AddPhysics(ParameterInput *pin) {
  int nphysics = 0;
  TaskID none(0);

  const bool dynamic = pin->DoesParameterExist("mesh_refinement", "dynamic_field_capacity")
                    && pin->GetBoolean("mesh_refinement", "dynamic_field_capacity");
  if (dynamic && (!pmesh->adaptive || !pin->DoesParameterExist("time", "subcycling") ||
                  pin->GetString("time", "subcycling") != "level" ||
                  !pin->DoesBlockExist("mhd") || !pin->DoesBlockExist("adm") ||
                  pin->DoesBlockExist("z4c") ||
                  !pin->GetOrAddBoolean("adm", "dynamic", false))) {
    Kokkos::abort("dynamic_field_capacity requires adaptive level subcycling with "
                  "prescribed dynamic ADM and MHD");
  }
  field_capacity = dynamic ? nmb_thispack : std::max(nmb_thispack, pmesh->nmb_maxperrank);

  // (1) Units.  Create first so that they can be used in other physics constructors
  // Default units are simply code units
  if (pin->DoesBlockExist("units")) {
    punit = new units::Units(pin);
  } else {
    punit = nullptr;
  }

  // (2) HYDRODYNAMICS
  // Create Hydro physics module.  Create TaskLists only for single-fluid hydro
  // (Note TaskLists stored in MeshBlockPack)
  if (pin->DoesBlockExist("hydro")) {
    phydro = new hydro::Hydro(this, pin);
    nphysics++;
    if (!(pin->DoesBlockExist("mhd")) && !(pin->DoesBlockExist("radiation")) &&
        !(pin->DoesBlockExist("adm")) && !(pin->DoesBlockExist("z4c")) ) {
      phydro->AssembleHydroTasks(tl_map);
    }
  } else {
    phydro = nullptr;
  }

  // (3) MHD
  // Create MHD physics module.  Create TaskLists only for single-fluid MHD
  if (pin->DoesBlockExist("mhd")) {
    pmhd = new mhd::MHD(this, pin);
    nphysics++;
    if (!(pin->DoesBlockExist("hydro")) && !(pin->DoesBlockExist("radiation")) &&
        !(pin->DoesBlockExist("adm")) && !(pin->DoesBlockExist("z4c")) ) {
      pmhd->AssembleMHDTasks(tl_map);
    }
  } else {
    pmhd = nullptr;
  }

  // (4) ION_NEUTRAL (two-fluid) MHD
  // Create Ion-Neutral physics module and TaskLists. Error if <hydro> and <mhd> are not
  // both defined as well.
  if (pin->DoesBlockExist("ion-neutral")) {
    pionn = new ion_neutral::IonNeutral(this, pin);   // construct new MHD object
    if (pin->DoesBlockExist("hydro") && pin->DoesBlockExist("mhd") &&
        !(pin->DoesBlockExist("adm")) && !(pin->DoesBlockExist("z4c")) ) {
      pionn->AssembleIonNeutralTasks(tl_map);
      nphysics++;
    } else {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "<ion-neutral> block detected in input file, but either"
                << " <hydro> or <mhd> block missing" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  } else {
    // Error if both <hydro> and <mhd> defined, but not <ion-neutral>
    if (pin->DoesBlockExist("hydro") && pin->DoesBlockExist("mhd")) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "Both <hydro> and <mhd> blocks detected in input file, "
                << "but <ion-neutral> block missing" << std::endl;
      std::exit(EXIT_FAILURE);
    }
    pionn = nullptr;
  }

  // (5) RADIATION
  // Create radiation physics module.  Create tasklist.
  if (pin->DoesBlockExist("radiation")) {
    prad = new radiation::Radiation(this, pin);
    nphysics++;
    prad->AssembleRadTasks(tl_map);
  } else {
    prad = nullptr;
  }

  // (6) TURBULENCE DRIVER
  // This is a special module to drive turbulence in hydro, MHD, or both. Cannot be
  // included as a source term since it requires evolving force array via O-U process.
  // Instead, TurbulenceDriver object is stored in MeshBlockPack and tasks for evolving
  // force and adding force to fluid are included in operator_split and stage_run
  // task lists respectively.
  if (pin->DoesBlockExist("turb_driving")) {
    pturb = new TurbulenceDriver(this, pin);
    pturb->IncludeInitializeModesTask(tl_map["before_timeintegrator"], none);
    pturb->IncludeAddForcingTask(tl_map["stagen"], none);
  } else {
    pturb = nullptr;
  }

  // (7) Z4c and ADM
  // Create Z4c and ADM physics module.
  if (pin->DoesBlockExist("z4c")) {
    pz4c = new z4c::Z4c(this, pin);
    padm = new adm::ADM(this, pin);
    ptmunu = nullptr;
    // init cce dump
    pz4c_cce.reserve(0);
    int ncce = pin->GetOrAddInteger("cce", "num_radii", 0);
    pz4c_cce.reserve(ncce);// 10 different components for each radius
    for(int n = 0; n < ncce; ++n) {
      // NOTE: these names are used for pittnull code, so DON'T change the convention
      pz4c_cce.push_back(new z4c::CCE(pmesh, pin,n));
    }
    nphysics++;
  } else {
    pz4c = nullptr;
    if (pin->DoesBlockExist("adm")) {
      padm = new adm::ADM(this, pin);
    } else {
      padm = nullptr;
    }
  }

  // (8) Dynamical Spacetime and Matter (MHD TODO)
  if ((pin->DoesBlockExist("z4c") || pin->DoesBlockExist("adm")) &&
      (pin->DoesBlockExist("hydro")) ) {
    std::cout << "Dynamical metric and hydro not compatible; use MHD instead  "
              << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if ((pin->DoesBlockExist("z4c") || pin->DoesBlockExist("adm")) &&
      (pin->DoesBlockExist("mhd")) ) {
    pdyngr = dyngr::BuildDynGRMHD(this, pin);
    if (!dynamic || RequestsTmunu(pin)) {
      ptmunu = new Tmunu(this, pin);
    }
    if (dynamic && global_variable::my_rank == 0) {
      std::cout << "Resident field rows on rank 0 = " << field_capacity
                << " (limit " << pmesh->nmb_maxperrank << ", Tmunu "
                << (ptmunu ? "allocated" : "omitted") << ")" << std::endl;
    }
  }

  if (pz4c != nullptr || padm != nullptr) {
    pnr = new numrel::NumericalRelativity(this, pin);
    pnr->AssembleNumericalRelativityTasks(tl_map);
  }

  // (9) PARTICLES
  // Create particles module.  Create tasklist.
  if (pin->DoesBlockExist("particles")) {
    ppart = new particles::Particles(this, pin);
    ppart->AssembleTasks(tl_map);
    nphysics++;
  } else {
    ppart = nullptr;
  }

  // Check that at least ONE is requested and initialized.
  // Error if there are no physics blocks in the input file.
  if (nphysics == 0) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
        << "At least one physics module must be specified in input file." << std::endl;
    std::exit(EXIT_FAILURE);
  }

  return;
}

//----------------------------------------------------------------------------------------
// Called only at a synchronized AMR boundary, after validation of the new partition
// and before posting any migration traffic. Keep the high-water mark on coarsening.
bool MeshBlockPack::EnsureFieldCapacity(int required) {
  if (required <= field_capacity) return false;
  const int limit = pmesh->nmb_maxperrank;
  if (required > limit || !all_blocks_active || !pmhd || !pdyngr || !padm ||
      !padm->is_dynamic || pz4c) {
    Kokkos::abort("Invalid resident field growth at AMR synchronization");
  }
  // Round growth to small batches, without padding the initial mesh or crossing the cap.
  constexpr int batch = 32;
  const int extra = (batch - required % batch) % batch;
  const int rows = required + std::min(extra, limit - required);
  Kokkos::fence();
  Kokkos::Timer timer;

  // Prescribed ADM is regenerated on the entire new pack after migration. Drop its
  // tensor slices first so resizing one field at a time fits in the released space.
  padm->adm = adm::ADM::ADM_vars{};
  padm->u_adm = DvceArray5D<Real>();
  auto grow = [rows](auto &view) {
    auto layout = view.layout();
    layout.dimension[0] = rows;
    Kokkos::resize(view, layout);
  };
  auto grow_faces = [&](DvceFaceFld4D<Real> &b) {
    grow(b.x1f);
    grow(b.x2f);
    grow(b.x3f);
  };
  // Old fine and restricted rows are still donors for both local and remote blocks.
  grow(pmhd->u0);
  grow_faces(pmhd->b0);
  grow(pmhd->coarse_u0);
  grow_faces(pmhd->coarse_b0);
  grow(pmhd->w0);
  grow(pmhd->bcc0);
  grow(pmhd->coarse_w0);
  grow(pdyngr->temperature);
  grow(pmhd->u1);
  grow_faces(pmhd->b1);
  if (pmhd->use_fofc) {
    grow(pmhd->fofc);
    if (pmhd->nscalars > 0) grow(pmhd->fofc_scal);
    if (pmhd->fofc_spatial_telemetry) grow(pmhd->fofc_reason);
  }
  if (pmhd->wbcc_saved) {
    grow(pmhd->wsaved);
    grow(pmhd->bccsaved);
  }
  if (!level_scratch) pmhd->EnsureStageScratch(rows);
  padm->AllocateFields(rows);
  if (InitializeFieldRows) InitializeFieldRows(this, field_capacity, rows);
  Kokkos::fence();
  if (global_variable::my_rank == 0) {
    std::cout << "Resident field growth on rank 0 = " << field_capacity << " -> " << rows
              << " (required " << required << ", seconds " << timer.seconds() << ")"
              << std::endl;
  }
  field_capacity = rows;
  return true;
}
