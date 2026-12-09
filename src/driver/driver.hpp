#ifndef DRIVER_DRIVER_HPP_
#define DRIVER_DRIVER_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file driver.hpp
//  \brief definitions for Driver class
//
// Note ProblemGenerator object is stored in Driver and is called in Initialize(). If the
// pgen class contains analysis routines that are run at end of execution, they can be
// called in Finalize().

#include <ctime>
#include <memory>
#include <string>

#include "parameter_input.hpp"
#include "outputs/outputs.hpp"
#include "pgen/pgen.hpp"

//----------------------------------------------------------------------------------------
//! \class Driver

class Driver {
 public:
  enum class SubcyclingMode { none, level };

  // Runtime coordinates of a level-local advance.  This is deliberately independent
  // of Mesh::time/dt so metric, boundary, and synchronization code can distinguish a
  // fine-level stage from a globally synchronized state.  The legacy driver leaves the
  // default context untouched.
  struct LevelSubcyclingContext {
    int active_level = -1;
    int substep = 0;
    Real time = 0.0;
    Real dt = 0.0;
    bool at_sync_point = false;
    // Canonical coordinates of the enclosing root step.  Fine-level start/end times
    // must be derived from this pair and the integer substep ordinal, rather than from
    // recursively accumulated half-steps: the latter can differ by a few ULPs from the
    // synchronized root endpoint and makes prescribed spacetime caches restart-path
    // dependent.
    int root_level = -1;
    Real root_time = 0.0;
    Real root_dt = 0.0;
  };

  Driver(ParameterInput *pin, Mesh *pmesh, Real wtlim, Kokkos::Timer* ptimer);
  ~Driver() = default;

  // data
  TimeEvolution time_evolution;
  SubcyclingMode subcycling_mode = SubcyclingMode::none;
  LevelSubcyclingContext level_subcycling;
  DvceArray6D<Real> impl_src;  // stiff source terms used in ImEx integrators

  // folowing data only relevant for runs involving time evolution
  Real tlim;      // stopping time
  int nlim;       // cycle-limit
  int ndiag;      // cycles between output of diagnostic information
  // variables for various SSP and ImEx RK integrators
  std::string integrator;          // integrator name (rk1, rk2, rk3)
  int nimp_stages;                 // number of implicit stages (ImEx only)
  int nexp_stages;                 // number of explicit stages (both SSP-RK and ImEx)
  Real gam0[4], gam1[4], beta[4];  // weights and fractional timestep per explicit stage
  Real delta[4];                   // weights for updating the intermediate stage (u1)
  Real a_twid[4][4], a_impl;       // matrix elements for implicit stages in ImEx
  Real cfl_limit;                  // maximum CFL number for integrator
  Real gamma;                      // gamma value for the IMEX_new integrator
  Kokkos::Timer* pwall_clock_;     // timer for tracking the wall clock
  Real wall_time;

  // functions
  void ExecuteTaskList(Mesh *pm, std::string tl, int stage);
  void Initialize(Mesh *pmesh, ParameterInput *pin, Outputs *pout, bool rflag);
  void Execute(Mesh *pmesh, ParameterInput *pin, Outputs *pout);
  void Finalize(Mesh *pmesh, ParameterInput *pin, Outputs *pout);
  void InitBoundaryValuesAndPrimitives(Mesh *pm);
  bool LevelSubcyclingRequested() const {
    return subcycling_mode == SubcyclingMode::level;
  }
  void SetLevelSubcyclingContext(int level, int substep, Real time, Real dt,
                                 bool at_sync_point = false);
  void ResetLevelSubcyclingContext();

 private:
  Kokkos::Timer run_time_;      // generalized timer for cpu/gpu/etc
  std::uint64_t nmb_updated_;   // running total of MB updated during run
  std::uint64_t npart_updated_; // running total of particles updated during run
  float lb_efficiency_;         // measure of how efficient was load balancing
  std::uint64_t lb_efficiency_samples_; // completed cycles sampled in this run segment
  int finest_occupied_level_ = -1; // cached global leaf-tree depth for current root step
  Real root_dt_max_ = 0.0;      // optional synchronized root-step cap; zero disables it
  void OutputCycleDiagnostics(Mesh *pm);
  bool OutputDueAtCurrentState(const BaseTypeOutput *out, const Mesh *pm,
                               bool enforce_time_limit) const;
  Real UpdateWallClock();
  void ValidateLevelSubcyclingConfiguration(ParameterInput *pin, Mesh *pmesh) const;
  Real ComputeLevelSubcyclingTimeStep(Mesh *pmesh);
  int FinestOccupiedLevel(const Mesh *pmesh) const;
  void SetLevelSubcyclingTimeStep(Mesh *pmesh);
  void AdvanceLevel(Mesh *pmesh, ParameterInput *pin, Outputs *pout,
                    int level, int substep, Real time, Real dt);
  void ExecuteLevelStage(Mesh *pmesh, int level, int substep, Real time, Real dt,
                         int stage);
  void PrepareFineLevelBoundaries(Mesh *pmesh, int coarse_level, int fine_level,
                                  int fine_substep, Real time, Real coarse_dt,
                                  Real theta);
  void RefreshSynchronizedDescendants(Mesh *pmesh, int parent_level,
                                      int parent_end_ordinal, Real sync_time,
                                      Real parent_dt);
  void SynchronizeLevelPair(Mesh *pmesh, int coarse_level, int fine_level,
                            Real sync_time, Real coarse_dt);
  void RebuildLevelSubcyclingRestartCaches(Mesh *pmesh, ParameterInput *pin);
};
#endif // DRIVER_DRIVER_HPP_
