#ifndef EOS_PRIMITIVE_SOLVER_HYD_HPP_
#define EOS_PRIMITIVE_SOLVER_HYD_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file primitive_solver_hyd.hpp
//  \brief Contains the template class for PrimitiveSolverHydro, which is independent
//  of the EquationOfState class used elsewhere in AthenaK.

// C headers
#include <float.h>
#include <math.h>

// C++ headers
#include <cstdint>
#include <cmath>
#include <string>
#include <type_traits>
#include <iostream>
#include <limits>
#include <sstream>
#include <algorithm>

// PrimitiveSolver headers
#include "eos/primitive-solver/eos.hpp"
#include "eos/primitive-solver/primitive_solver.hpp"
#include "eos/primitive-solver/idealgas.hpp"
#include "eos/primitive-solver/piecewise_polytrope.hpp"
#include "eos/primitive-solver/eos_compose.hpp"
#include "eos/primitive-solver/eos_hybrid.hpp"
#include "eos/primitive-solver/reset_floor.hpp"
#include "eos/primitive-solver/logs.hpp"

// AthenaK headers
#include "athena.hpp"
#include "globals.hpp"
#include "dyn_grmhd/c2p_projection_stats.hpp"
#include "mesh/mesh.hpp"
#include "parameter_input.hpp"
#include "coordinates/adm.hpp"
#include "mhd/c2p_telemetry.hpp"
#include "mhd/fofc_telemetry.hpp"
#include "mhd/mhd.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/cell_locations.hpp"

template<class EOSPolicy, class ErrorPolicy>
class PrimitiveSolverHydro {
 protected:
  void SetPolicyParams(std::string block, ParameterInput *pin) {
    // Parameters for an ideal gas
    if constexpr(std::is_same_v<Primitive::IdealGas, EOSPolicy>) {
      ps.GetEOSMutable().SetGamma(pin->GetOrAddReal(block, "gamma", 5.0/3.0));
      ps.GetEOSMutable().SetNSpecies(pin->GetOrAddInteger(block, "nscalars", 0));
    }
    // Parameters for a piecewise polytrope
    if constexpr(std::is_same_v<Primitive::PiecewisePolytrope, EOSPolicy>) {
      bool result = ps.GetEOSMutable().ReadParametersFromInput(block, pin);
      if (!result) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "There was an error while constructing the EOS."
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }
    }
    // Parameters for CompOSE EoS
    if constexpr (
         std::is_same_v<Primitive::EOSCompOSE<Primitive::NormalLogs>, EOSPolicy> ||
         std::is_same_v<Primitive::EOSCompOSE<Primitive::NQTLogs>, EOSPolicy>) {
      // Get and set number of scalars in table. This will currently fail if not 1.
      ps.GetEOSMutable().SetNSpecies(pin->GetOrAddInteger(block, "nscalars", 1));
      std::string units = pin->GetOrAddString(block, "units", "geometric_solar");
      if (!units.compare("geometric_solar")) {
        ps.GetEOSMutable().SetCodeUnitSystem(Primitive::MakeGeometricSolar());
      } else if (!units.compare("geometric_kilometer")) {
        ps.GetEOSMutable().SetCodeUnitSystem(Primitive::MakeGeometricKilometer());
      } else if (!units.compare("nuclear")) {
        ps.GetEOSMutable().SetCodeUnitSystem(Primitive::MakeNuclear());
      } else if (!units.compare("cgs")) {
        ps.GetEOSMutable().SetCodeUnitSystem(Primitive::MakeCGS());
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Unknown unit system " << units << " requested."
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }

      // Get table filename, then read the table,
      std::string fname = pin->GetString(block, "table");
      ps.GetEOSMutable().ReadTableFromFile(fname);

      // Ensure table was read properly
      assert(ps.GetEOSMutable().IsInitialized());
    }
        // Parameters for Hybrid EoS
    if constexpr (
         std::is_same_v<Primitive::EOSHybrid<Primitive::NormalLogs>, EOSPolicy> ||
         std::is_same_v<Primitive::EOSHybrid<Primitive::NQTLogs>, EOSPolicy>) {
      // Get and set number of scalars in table. This will currently fail if not 0.
      ps.GetEOSMutable().SetThermalGamma(pin->GetOrAddReal(block, "gamma_thermal",
                                         5.0/3.0));
      ps.GetEOSMutable().SetNSpecies(pin->GetOrAddInteger(block, "nscalars", 0));
      std::string units = pin->GetOrAddString(block, "units", "geometric_solar");
      if (!units.compare("geometric_solar")) {
        ps.GetEOSMutable().SetCodeUnitSystem(Primitive::MakeGeometricSolar());
      } else if (!units.compare("geometric_kilometer")) {
        ps.GetEOSMutable().SetCodeUnitSystem(Primitive::MakeGeometricKilometer());
      } else if (!units.compare("nuclear")) {
        ps.GetEOSMutable().SetCodeUnitSystem(Primitive::MakeNuclear());
      } else if (!units.compare("cgs")) {
        ps.GetEOSMutable().SetCodeUnitSystem(Primitive::MakeCGS());
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                  << std::endl << "Unknown unit system " << units << " requested."
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }

      // Get table filename, then read the table,
      std::string fname = pin->GetString(block, "table");
      ps.GetEOSMutable().ReadTableFromFile(fname);

      // Ensure table was read properly
      assert(ps.GetEOSMutable().IsInitialized());
    }
  }

 public:
  Primitive::PrimitiveSolver<EOSPolicy, ErrorPolicy> ps;
  MeshBlockPack* pmy_pack;
  unsigned int nerrs;
  unsigned int errcap;
  DvceArray1D<std::uint64_t> error_print_ticket;

  PrimitiveSolverHydro(std::string block, MeshBlockPack *pp, ParameterInput *pin) :
//        pmy_pack(pp), ps{&eos} {
        pmy_pack(pp), nerrs(0), error_print_ticket("c2p_error_print_ticket", 1) {
    SetPolicyParams(block, pin);
    Real mb = ps.GetEOS().GetBaryonMass();
    ps.GetEOSMutable().SetDensityFloor(pin->GetOrAddReal(block, "dfloor", (FLT_MIN))/mb);
    ps.GetEOSMutable().SetTemperatureFloor(pin->GetOrAddReal(block, "tfloor", (FLT_MIN)));
    ps.GetEOSMutable().SetThreshold(pin->GetOrAddReal(block, "dthreshold", 1.0));
    ps.tol = pin->GetOrAddReal(block, "c2p_tol", 1e-15);
    const int c2p_iterations = pin->GetOrAddInteger(block, "c2p_iter", 50);
    if (c2p_iterations < 1) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << block << "/c2p_iter must be at least 1, got "
                << c2p_iterations << std::endl;
      std::exit(EXIT_FAILURE);
    }
    ps.GetRootSolverMutable().iterations = c2p_iterations;
    const int errcap_input = pin->GetOrAddInteger(block, "c2perrs", 1000);
    if (errcap_input < 0) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << block << "/c2perrs must be nonnegative, got "
                << errcap_input << std::endl;
      std::exit(EXIT_FAILURE);
    }
    errcap = static_cast<unsigned int>(errcap_input);
    Kokkos::deep_copy(error_print_ticket, std::uint64_t{0});

    // Calculate maximum allowed velocity
    Real Wmax = pin->GetOrAddReal(block, "gamma_max", 50.0);
    Real vmax = sqrt(1.0 - 1.0/(Wmax*Wmax));
    ps.GetEOSMutable().SetMaxVelocity(vmax);

    // Set maximum B^2/D.  A zero limit would make the ResetFloor response set B^2/D
    // to zero and the subsequent density reconstruction divide by zero.  Reject all
    // non-finite and non-positive limits at the input boundary instead of silently
    // converting a configuration error into NaNs during evolution.
    const Real max_bsq = pin->GetOrAddReal(block, "max_bsq", 1e6);
    if (!(max_bsq > 0.0) || !std::isfinite(max_bsq)) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << block << "/max_bsq must be finite and > 0, got "
                << max_bsq << std::endl;
      std::exit(EXIT_FAILURE);
    }
    ps.GetEOSMutable().SetMaximumMagnetization(max_bsq);

    for (int n = 0; n < ps.GetEOS().GetNSpecies(); n++) {
      std::stringstream spec_name;
      spec_name << "s" << n << "_atmosphere";
      ps.GetEOSMutable().SetSpeciesAtmosphere(
          pin->GetOrAddReal(block, spec_name.str(), 0.0), n);
    }
  }

  // The prim to con function used on the reconstructed states inside the Riemann solver.
  // It also extracts the primitives into a form usable by PrimitiveSolver.
  KOKKOS_INLINE_FUNCTION
  void PrimToConsPt(const ScrArray2D<Real> &w, const ScrArray2D<Real> &brc,
                    const DvceArray4D<Real> &bx,
                    Real prim_pt[NPRIM], Real cons_pt[NCONS], Real b[NMAG],
                    Real g3d[NSPMETRIC], Real sdetg,
                    const int m, const int k, const int j, const int i,
                    const int &nhyd, const int &nscal,
                    const int ibx, const int iby, const int ibz) const {
    auto &eos = ps.GetEOS();
    Real mb = eos.GetBaryonMass();
    // The magnetic field is densitized, but the PrimToCon call
    // needs undensitized variables.
    Real isdetg = 1.0/sdetg;
    Real bin[NMAG];
    bin[ibx] = bx(m, k, j, i)*isdetg;
    bin[iby] = brc(iby, i)*isdetg;
    bin[ibz] = brc(ibz, i)*isdetg;
    Real prim_pt_old[NPRIM];
    prim_pt[PRH] = prim_pt_old[PRH] = w(IDN, i)/mb;
    prim_pt[PVX] = prim_pt_old[PVX] = w(IVX, i);
    prim_pt[PVY] = prim_pt_old[PVY] = w(IVY, i);
    prim_pt[PVZ] = prim_pt_old[PVZ] = w(IVZ, i);
    for (int n = 0; n < nscal; n++) {
      prim_pt[PYF + n] = prim_pt_old[PYF + n] = w(nhyd + n, i);
    }
    prim_pt[PPR] = prim_pt_old[PPR] = w(IPR, i);

    // Apply the floor to make sure these values are physical.
    // FIXME(JF): Is this needed if the first-order flux correction is enabled?
    prim_pt[PTM] = prim_pt_old[PTM] = eos.GetTemperatureFromP(prim_pt[PRH],
                                        prim_pt[PPR], &prim_pt[PYF]);
    bool floored = ps.GetEOS().ApplyPrimitiveFloor(prim_pt[PRH], &prim_pt[PVX],
                                         prim_pt[PPR], prim_pt[PTM], &prim_pt[PYF]);

    ps.PrimToCon(prim_pt, cons_pt, bin, g3d);

    // Check for NaNs
    /*if (CheckForConservedNaNs(cons_pt)) {
      printf("Location: PrimToConsPt\n");
      DumpPrimitiveVars(prim_pt);
    }*/

    // Densitize the variables
    for (int n = 0; n < nhyd + nscal; n++) {
      cons_pt[n] *= sdetg;
    }
    b[ibx] = bx(m, k, j, i);
    b[iby] = brc(iby, i);
    b[ibz] = brc(ibz, i);

    // Previously we checked if the floor was applied and copied these variables back
    // into the original array. However, this is pointless because only the extracted
    // variables in the C-style array are used from this point forward.
  }

  void PrimToCons(DvceArray5D<Real> &prim, DvceArray5D<Real> &bcc,
                  DvceArray5D<Real> &cons,
                  const int il, const int iu, const int jl, const int ju,
                  const int kl, const int ku) {
    //int &is = indcs.is, &js = indcs.js, &ks = indcs.ks;
    //auto &size = pmy_pack->pmb->mb_size;
    //auto &flat = pmy_pack->pcoord->coord_data.is_minkowski;
    auto &eos_ = ps.GetEOS();
    auto &ps_  = ps;

    auto &adm = pmy_pack->padm->adm;

    int &nhyd = pmy_pack->pmhd->nmhd;
    int &nscal = pmy_pack->pmhd->nscalars;
    auto active_lids = pmy_pack->active_lids.d_view;
    int active_offset = pmy_pack->active_offset;
    int nmb_active = pmy_pack->nmb_active;

    Real mb = eos_.GetBaryonMass();


    par_for_active("pshyd_prim2cons", DevExeSpace(), active_lids, active_offset,
    nmb_active, kl, ku, jl, ju, il, iu,
    KOKKOS_LAMBDA(int m, int k, int j, int i) {
      // Extract metric at a single point
      Real g3d[NSPMETRIC];
      g3d[S11] = adm.g_dd(m, 0, 0, k, j, i);
      g3d[S12] = adm.g_dd(m, 0, 1, k, j, i);
      g3d[S13] = adm.g_dd(m, 0, 2, k, j, i);
      g3d[S22] = adm.g_dd(m, 1, 1, k, j, i);
      g3d[S23] = adm.g_dd(m, 1, 2, k, j, i);
      g3d[S33] = adm.g_dd(m, 2, 2, k, j, i);
      Real sdetg = sqrt(Primitive::GetDeterminant(g3d));

      // The magnetic field is densitized, but the PrimToCon calculation is
      // done with undensitized variables.
      Real b[NMAG] = {bcc(m, IBX, k, j, i)/sdetg,
                      bcc(m, IBY, k, j, i)/sdetg,
                      bcc(m, IBZ, k, j, i)/sdetg};

      // Extract primitive variables at a single point
      Real prim_pt[NPRIM], cons_pt[NCONS];
      prim_pt[PRH] = prim(m, IDN, k, j, i)/mb;
      prim_pt[PVX] = prim(m, IVX, k, j, i);
      prim_pt[PVY] = prim(m, IVY, k, j, i);
      prim_pt[PVZ] = prim(m, IVZ, k, j, i);
      for (int n = 0; n < nscal; n++) {
        prim_pt[PYF + n] = prim(m, nhyd + n, k, j, i);
      }
      // FIXME: Debug only! Use specific energy to validate other
      // hydro functions before breaking things.
      //Real e = prim(m, IDN, k, j, i) + prim(m, IEN, k, j, i);
      //prim_pt[PTM] = eos_.GetTemperatureFromE(prim_pt[PRH], e, &prim_pt[PYF]);
      //prim_pt[PPR] = eos_.GetPressure(prim_pt[PRH], prim_pt[PTM], &prim_pt[PYF]);
      prim_pt[PPR] = prim(m, IPR, k, j, i);

      // Apply the floor to make sure these values are physical.
      prim_pt[PTM] = eos_.GetTemperatureFromP(prim_pt[PRH], prim_pt[PPR], &prim_pt[PYF]);
      bool floor = eos_.ApplyPrimitiveFloor(prim_pt[PRH], &prim_pt[PVX],
                                           prim_pt[PPR], prim_pt[PTM], &prim_pt[PYF]);

      ps_.PrimToCon(prim_pt, cons_pt, b, g3d);

      // Check for NaNs
      if (CheckForConservedNaNs(cons_pt)) {
        Kokkos::printf("Error occurred in PrimToCons at (%d, %d, %d, %d)\n", m, k, j, i);
        DumpPrimitiveVars(prim_pt);
      }

      // Save the densitized conserved variables.
      cons(m, IDN, k, j, i) = cons_pt[CDN]*sdetg;
      cons(m, IM1, k, j, i) = cons_pt[CSX]*sdetg;
      cons(m, IM2, k, j, i) = cons_pt[CSY]*sdetg;
      cons(m, IM3, k, j, i) = cons_pt[CSZ]*sdetg;
      cons(m, IEN, k, j, i) = cons_pt[CTA]*sdetg;
      for (int n = 0; n < nscal; n++) {
        cons(m, nhyd + n, k, j, i) = cons_pt[CYD + n]*sdetg;
      }

      // If we floored the primitive variables, we need to adjust those, too.
      if (floor) {
        prim(m, IDN, k, j, i) = prim_pt[PRH]*mb;
        prim(m, IVX, k, j, i) = prim_pt[PVX];
        prim(m, IVY, k, j, i) = prim_pt[PVY];
        prim(m, IVZ, k, j, i) = prim_pt[PVZ];
        prim(m, IPR, k, j, i) = prim_pt[PPR];
        for (int n = 0; n < nscal; n++) {
          prim(m, nhyd + n, k, j, i) = prim_pt[PYF + n];
        }
      }
    });

    return;
  }

  // FOFC tests use level-local trial states. Physical projections use full Views.
  template<bool RECORD_FOFC_REASON = false, bool RECORD_C2P_TELEMETRY = false,
           class StateView>
  dyngr::C2PProjectionStats ConsToPrim(
      StateView &cons, const DvceFaceFld4D<Real> &bfc,
      StateView &bcc0, DvceArray5D<Real> &prim,
      DvceArray5D<Real> &temperature,
      const int il, const int iu, const int jl, const int ju,
      const int kl, const int ku, bool floors_only=false,
      bool preserve_cons=false, bool count_events=true, int telemetry_stage=0) {
    int &nhyd = pmy_pack->pmhd->nmhd;
    int &nscal = pmy_pack->pmhd->nscalars;
    auto active_lids = pmy_pack->active_lids.d_view;
    const int active_offset = pmy_pack->active_offset;
    const int nmb_active = pmy_pack->nmb_active;
    if (nmb_active <= 0) return {};
    auto &fofc_ = pmy_pack->pmhd->fofc;
    auto fofc_reason_recorder = [&]() {
      if constexpr (RECORD_FOFC_REASON) {
        return mhd::fofc_telemetry::ReasonRecorder<true>{
            pmy_pack->pmhd->fofc_reason};
      } else {
        return mhd::fofc_telemetry::ReasonRecorder<false>{};
      }
    }();
    auto c2p_telemetry_recorder = [&]() {
      if constexpr (RECORD_C2P_TELEMETRY) {
        auto &indcs = pmy_pack->pmesh->mb_indcs;
        const Real density_floor =
            ps.GetEOS().GetDensityFloor()*ps.GetEOS().GetBaryonMass();
        const Real max_magnetization = ps.GetEOS().GetMaximumMagnetization();
        return mhd::c2p_telemetry::Recorder<true>{
            pmy_pack->pmhd->c2p_telemetry_pending,
            pmy_pack->pmb->mb_lev.d_view,
            pmy_pack->pmb->mb_size.d_view,
            pmy_pack->padm->adm.alpha,
            indcs.is, indcs.js, indcs.ks,
            indcs.nx1, indcs.nx2, indcs.nx3,
            telemetry_stage,
            pmy_pack->pmhd->c2p_telemetry_center[0],
            pmy_pack->pmhd->c2p_telemetry_center[1],
            pmy_pack->pmhd->c2p_telemetry_center[2],
            density_floor, max_magnetization};
      } else {
        return mhd::c2p_telemetry::Recorder<false>{};
      }
    }();

    // Some problem-specific parameters
    auto &excise = pmy_pack->pcoord->coord_data.bh_excise;
    auto &excision_floor_ = pmy_pack->pcoord->excision_floor;
    auto &excision_flux_ = pmy_pack->pcoord->excision_flux;
    auto &dexcise_ = pmy_pack->pcoord->coord_data.dexcise;
    auto &pexcise_ = pmy_pack->pcoord->coord_data.pexcise;

    auto &adm  = pmy_pack->padm->adm;
    auto adm_u = pmy_pack->padm->u_adm;
    auto &eos_ = ps.GetEOS();
    auto &ps_  = ps;

    auto &indcs = pmy_pack->pmesh->mb_indcs;
    int &is = indcs.is;
    int &ie = indcs.ie;
    int &js = indcs.js;
    int &je = indcs.je;
    int &ks = indcs.ks;
    int &ke = indcs.ke;
    auto &size = pmy_pack->pmb->mb_size;

    const int ni = (iu - il + 1);
    const int nji = (ju - jl + 1)*ni;
    const int nkji = (ku - kl + 1)*nji;
    const int nmkji = nmb_active*nkji;

    const int rank = global_variable::my_rank;
    const int errcap_ = errcap;
    const std::uint64_t print_cap = static_cast<std::uint64_t>(errcap_);
    auto error_print_ticket_ = error_print_ticket;

    Real mb = eos_.GetBaryonMass();

    // FIXME: This only works for a flooring policy that has these functions!
    bool prim_failure, cons_failure;
    if (floors_only) {
      prim_failure = ps.GetEOSMutable().IsPrimitiveFlooringFailure();
      cons_failure = ps.GetEOSMutable().IsConservedFlooringFailure();
      ps.GetEOSMutable().SetPrimitiveFloorFailure(true);
      ps.GetEOSMutable().SetConservedFloorFailure(true);
    }

    // FIXME(JMF): We can short-circuit the primitive solve if FOFC is already enabled
    // due to a maximum principle violation.
    std::uint64_t count_dfloor=0, count_efloor=0, count_tfloor=0, count_fail=0;
    std::uint64_t count_cons_adjust=0, count_mag_adjust=0, count_c2p_calls=0;
    std::uint64_t count_fofc_tests=0, count_printed=0;
    std::uint64_t count_preserved_cons_mismatches=0;
    std::uint64_t count_preserved_cons_nonfinite=0;
    int max_iterations=0;
    Real max_preserved_cons_relative_change=0.0;
    Real max_preserved_cons_absolute_change=0.0;
    Real max_preserved_cons_mixed_scaled_change=0.0;
    // A projection traverses metric inversion, magnetic densitization, and a nonlinear
    // C2P solve before reconstructing each conserved component.  Bound the accumulated
    // roundoff from those operations, rather than applying a single-operation epsilon
    // test.  In double precision this remains below 1e-12: enough to reject material
    // floor/repair changes while accepting sub-ULP-to-few-ULP accumulated projections.
    // All undensitized conserved components have density units in c=1 code units.
    // Use the configured rest-mass atmosphere floor as the lower comparison scale near
    // zero.  The per-cell loop also includes the local conserved mass so cancellation in
    // momentum or energy is judged against that cell, not against an arbitrary O(1)
    // absolute tolerance.
    const Real preserve_reference_scale = fmax(
        eos_.GetDensityFloor()*mb, std::numeric_limits<Real>::min());
    Kokkos::parallel_reduce("pshyd_c2p",Kokkos::RangePolicy<>(DevExeSpace(), 0, nmkji),
    KOKKOS_LAMBDA(const int &idx, std::uint64_t &sumd, std::uint64_t &sume,
                  std::uint64_t &sumt, std::uint64_t &sumfail,
                  std::uint64_t &sumconsadjust, std::uint64_t &summagadjust,
                  std::uint64_t &sumcalls, std::uint64_t &sumfofctests,
                  std::uint64_t &sumprinted, int &max_iterations_used,
                  std::uint64_t &sumpreservedmismatches,
                  std::uint64_t &sumpreservednonfinite,
                  Real &max_preserved_relative, Real &max_preserved_absolute,
                  Real &max_preserved_mixed_scaled) {
      const int a = idx/nkji;
      const int m = active_lids(active_offset + a);
      int k = (idx - a*nkji)/nji;
      int j = (idx - a*nkji - k*nji)/ni;
      int i = (idx - a*nkji - k*nji - j*ni) + il;
      j += jl;
      k += kl;
      // Event telemetry describes physical evolution, so it must be independent of
      // ghost width, MeshBlock decomposition, and restart-only cache reconstruction.
      // C2P still operates on the requested ghost cells; only their diagnostic events
      // are excluded.  When event counting is disabled (the restart audit), retain
      // full-range failure accounting for the returned projection statistics.
      const bool physical_cell =
          i >= is && i <= ie && j >= js && j <= je && k >= ks && k <= ke;
      const bool diagnostic_cell = physical_cell || !count_events;

      // Add in a short circuit where FOFC is guaranteed.
      if (floors_only && fofc_(m, k, j, i)) {
        return;
      }
      if (floors_only && excise) {
        if (excision_flux_(m,k,j,i)) {
          return;
        }
      }

      // Extract the metric
      Real g3d[NSPMETRIC], g3u[NSPMETRIC], detg, sdetg;
      g3d[S11] = adm.g_dd(m, 0, 0, k, j, i);
      g3d[S12] = adm.g_dd(m, 0, 1, k, j, i);
      g3d[S13] = adm.g_dd(m, 0, 2, k, j, i);
      g3d[S22] = adm.g_dd(m, 1, 1, k, j, i);
      g3d[S23] = adm.g_dd(m, 1, 2, k, j, i);
      g3d[S33] = adm.g_dd(m, 2, 2, k, j, i);
      detg = Primitive::GetDeterminant(g3d);
      sdetg = sqrt(detg);
      Real isdetg = 1.0/sdetg;
      adm::SpatialInv(1.0/detg,
                  g3d[S11], g3d[S12], g3d[S13], g3d[S22], g3d[S23], g3d[S33],
                 &g3u[S11], &g3u[S12], &g3u[S13], &g3u[S22], &g3u[S23], &g3u[S33]);

      bool projection_nonfinite = false;
      if (preserve_cons) {
        projection_nonfinite = !isfinite(detg) || !isfinite(sdetg) ||
                               !isfinite(isdetg) || !(detg > 0.0) ||
                               !isfinite(preserve_reference_scale);
        for (int n = 0; n < adm::ADM::nadm; ++n) {
          projection_nonfinite = projection_nonfinite ||
                                 !isfinite(adm_u(m,n,k,j,i));
        }
        for (int n = 0; n < NSPMETRIC; ++n) {
          projection_nonfinite = projection_nonfinite || !isfinite(g3u[n]);
        }
      }

      // Extract the conserved variables
      Real cons_pt[NCONS], cons_pt_old[NCONS], prim_pt[NPRIM];
      cons_pt[CDN] = cons_pt_old[CDN] = cons(m, IDN, k, j, i)*isdetg;
      cons_pt[CSX] = cons_pt_old[CSX] = cons(m, IM1, k, j, i)*isdetg;
      cons_pt[CSY] = cons_pt_old[CSY] = cons(m, IM2, k, j, i)*isdetg;
      cons_pt[CSZ] = cons_pt_old[CSZ] = cons(m, IM3, k, j, i)*isdetg;
      cons_pt[CTA] = cons_pt_old[CTA] = cons(m, IEN, k, j, i)*isdetg;
      for (int n = 0; n < nscal; n++) {
        cons_pt[CYD + n] = cons_pt_old[CYD + n] = cons(m, nhyd + n, k, j, i)*isdetg;
      }
      // If we're only testing the floors, we can use the CC fields.
      Real b3u[NMAG];
      if (floors_only) {
        b3u[IBX] = bcc0(m, IBX, k, j, i)*isdetg;
        b3u[IBY] = bcc0(m, IBY, k, j, i)*isdetg;
        b3u[IBZ] = bcc0(m, IBZ, k, j, i)*isdetg;
      } else {
        // Otherwise we don't have the correct CC fields yet, so use
        // the FC fields.
        const Real b1l = bfc.x1f(m,k,j,i);
        const Real b1r = bfc.x1f(m,k,j,i+1);
        const Real b2l = bfc.x2f(m,k,j,i);
        const Real b2r = bfc.x2f(m,k,j+1,i);
        const Real b3l = bfc.x3f(m,k,j,i);
        const Real b3r = bfc.x3f(m,k+1,j,i);
        bcc0(m, IBX, k, j, i) = 0.5*(b1l + b1r);
        bcc0(m, IBY, k, j, i) = 0.5*(b2l + b2r);
        bcc0(m, IBZ, k, j, i) = 0.5*(b3l + b3r);
        if (preserve_cons) {
          projection_nonfinite = projection_nonfinite ||
                                 !isfinite(b1l) || !isfinite(b1r) ||
                                 !isfinite(b2l) || !isfinite(b2r) ||
                                 !isfinite(b3l) || !isfinite(b3r);
        }
        b3u[IBX] = bcc0(m, IBX, k, j, i)*isdetg;
        b3u[IBY] = bcc0(m, IBY, k, j, i)*isdetg;
        b3u[IBZ] = bcc0(m, IBZ, k, j, i)*isdetg;
      }

      // If we're in an excised region, set the primitives to some default value.
      Primitive::SolverResult result;
      bool solver_called = false;
      if (excise) {
        if (excision_floor_(m,k,j,i)) {
          prim_pt[PRH] = dexcise_/mb;
          prim_pt[PVX] = 0.0;
          prim_pt[PVY] = 0.0;
          prim_pt[PVZ] = 0.0;
          prim_pt[PPR] = pexcise_;
          for (int n = 0; n < nscal; n++) {
            // FIXME: Particle abundances should probably be set to a
            // default inside an excised region.
            prim_pt[PYF + n] = cons_pt[CYD]/cons_pt[CDN];
          }
          prim_pt[PTM] =
            eos_.GetTemperatureFromP(prim_pt[PRH], prim_pt[PPR], &prim_pt[PYF]);
          result.error = Primitive::Error::SUCCESS;
          result.iterations = 0;
          result.cons_floor = false;
          result.prim_floor = false;
          result.cons_adjusted = true;
          result.events = 0;
          ps_.PrimToCon(prim_pt, cons_pt, b3u, g3d);
        } else {
          solver_called = true;
          result = ps_.ConToPrim(prim_pt, cons_pt, b3u, g3d, g3u);
        }
      } else {
        solver_called = true;
        result = ps_.ConToPrim(prim_pt, cons_pt, b3u, g3d, g3u);
      }

      if (floors_only) {
        if (solver_called) {
          if (diagnostic_cell) sumfofctests++;
          if (result.error != Primitive::Error::SUCCESS) {
            fofc_(m,k,j,i) = true;
            fofc_reason_recorder.Record(
                m, k, j, i, result.error, result.events);
          }
        }
      } else {
        if (solver_called && diagnostic_cell) {
          sumcalls++;
          const std::uint32_t events = result.events;
          if ((events & (Primitive::CONS_DENSITY_FLOOR |
                         Primitive::PRIM_DENSITY_FLOOR)) != 0U) {
            sumd++;
          }
          if ((events & Primitive::CONS_ENERGY_FLOOR) != 0U) {
            sume++;
          }
          if ((events & Primitive::PRIM_TEMPERATURE_FLOOR) != 0U) {
            sumt++;
          }
          if (result.error != Primitive::Error::SUCCESS) {
            sumfail++;
          }
          if (result.cons_adjusted) {
            sumconsadjust++;
          }
          if ((events & Primitive::MAGNETIZATION_ADJUSTED) != 0U) {
            summagadjust++;
          }
          Real telemetry_input_bsq = 0.0;
          Real telemetry_magnetization_density = 0.0;
          if constexpr (RECORD_C2P_TELEMETRY) {
            telemetry_input_bsq = Primitive::SquareVector(b3u, g3d);
            telemetry_magnetization_density =
                (events & Primitive::CONS_DENSITY_FLOOR) != 0U
                ? preserve_reference_scale : cons_pt_old[CDN];
          }
          // Keep the recorder's first device-lambda capture outside if constexpr.
          // NVCC rejects a View-owning specialization first captured in that context;
          // the disabled specialization remains an inline empty operation.
          c2p_telemetry_recorder.Record(
              result.cons_adjusted,
              (events & Primitive::MAGNETIZATION_ADJUSTED) != 0U,
              m, k, j, i, cons_pt_old[CDN],
              telemetry_magnetization_density, telemetry_input_bsq);
          max_iterations_used = (result.iterations > max_iterations_used) ?
                                result.iterations : max_iterations_used;
        }

        // Solver failures in ghosts can still contaminate an active reconstruction
        // stencil.  Keep the bounded detailed report over the full requested range even
        // though scientific event totals above deliberately include active zones only.
        if (count_events && solver_called &&
            result.error != Primitive::Error::SUCCESS &&
            print_cap > 0) {
          // Once the sample budget is exhausted, avoid serializing every subsequent
          // failure on an unnecessary read-modify-write.
          if (Kokkos::atomic_load(&error_print_ticket_(0)) < print_cap) {
            const std::uint64_t ticket =
                Kokkos::atomic_fetch_add(&error_print_ticket_(0), std::uint64_t{1});
            if (ticket < print_cap) {
              sumprinted++;
              // Find out where the point went bad and report a bunch of information.
              Real &x1min = size.d_view(m).x1min;
              Real &x1max = size.d_view(m).x1max;
              Real x1v = CellCenterX(i-is, indcs.nx1, x1min, x1max);

              Real &x2min = size.d_view(m).x2min;
              Real &x2max = size.d_view(m).x2max;
              Real x2v = CellCenterX(j-js, indcs.nx2, x2min, x2max);

              Real &x3min = size.d_view(m).x3min;
              Real &x3max = size.d_view(m).x3max;
              Real x3v = CellCenterX(k-ks, indcs.nx3, x3min, x3max);

              Kokkos::printf("An error occurred during the primitive solve: %s\n"
                 "  Location: (%d, %d, %d, %d)\n"
                 "            (%.17g, %.17g, %.17g)\n"
                 "  Physical active zone: %s\n"
                 "  Conserved vars: \n"
                 "    D   = %.17g\n"
                 "    Sx  = %.17g\n"
                 "    Sy  = %.17g\n"
                 "    Sz  = %.17g\n"
                 "    tau = %.17g\n"
                 "    Dye = %.17g\n"
                 "    Bx  = %.17g\n"
                 "    By  = %.17g\n"
                 "    Bz  = %.17g\n"
                 "  Metric vars: \n"
                 "    detg = %.17g\n"
                 "    g_dd = {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g}\n"
                 "    alp  = %.17g\n"
                 "    beta = {%.17g, %.17g, %.17g}\n"
                 "    psi4 = %.17g\n"
                 "    K_dd = {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g}\n",
                 ErrorToString(result.error),
                 m, k, j, i,
                 x1v, x2v, x3v,
                 physical_cell ? "true" : "false",
                 cons_pt_old[CDN], cons_pt_old[CSX], cons_pt_old[CSY], cons_pt_old[CSZ],
                 cons_pt_old[CTA], (nscal > 0) ? cons_pt_old[CYD] : 0.0,
                 b3u[IBX], b3u[IBY], b3u[IBZ], detg,
                 g3d[S11], g3d[S12], g3d[S13], g3d[S22], g3d[S23], g3d[S33],
                 adm.alpha(m, k, j, i),
                 adm.beta_u(m, 0, k, j, i),
                 adm.beta_u(m, 1, k, j, i), adm.beta_u(m, 2, k, j, i),
                 adm.psi4(m, k, j, i),
                 adm.vK_dd(m, 0, 0, k, j, i), adm.vK_dd(m, 0, 1, k, j, i),
                 adm.vK_dd(m, 0, 2, k, j, i),
                 adm.vK_dd(m, 1, 1, k, j, i), adm.vK_dd(m, 1, 2, k, j, i),
                 adm.vK_dd(m, 2, 2, k, j, i));
              if (ticket + 1 == print_cap) {
                Kokkos::printf("%u C2P errors have been reported on rank %d. "
                       "All future C2P errors\n"
                       "on this rank will be suppressed. Fix your code!\n",
                       static_cast<unsigned int>(ticket) + 1U, rank);
              }
            }
          }
        }
        // A synchronized endpoint/restart cache closure must derive w0/bcc0 without
        // changing authoritative u0.  Audit every projection, rather than trusting
        // solver adjustment flags, and reject non-finite source or derived cache state.
        if (preserve_cons) {
          bool mismatch = false;
          bool nonfinite = projection_nonfinite;
          // Momentum and energy can be close to zero even in a finite-density cell.
          // Their meaningful absolute roundoff scale is therefore the local conserved
          // mass, not only their own cancellation-prone component magnitude.
          const Real local_mass_scale = fmax(
              fmax(fabs(cons_pt[CDN]), fabs(cons_pt_old[CDN])),
              preserve_reference_scale);
          for (int n = CDN; n <= CTA; ++n) {
            const Real difference = fabs(cons_pt[n] - cons_pt_old[n]);
            const Real scale = fmax(fabs(cons_pt[n]), fabs(cons_pt_old[n]));
            const bool finite_pair = isfinite(cons_pt[n]) && isfinite(cons_pt_old[n])
                                  && isfinite(difference) && isfinite(scale);
            const Real relative = finite_pair && scale > 0.0 ? difference/scale : 0.0;
            if (finite_pair) {
              max_preserved_absolute = fmax(max_preserved_absolute, difference);
              max_preserved_relative = fmax(max_preserved_relative, relative);
            }
            nonfinite = nonfinite || !finite_pair;
            const Real comparison_scale = fmax(scale, local_mass_scale);
            const Real mixed_scaled = finite_pair
                ? difference/comparison_scale : 0.0;
            max_preserved_mixed_scaled =
                fmax(max_preserved_mixed_scaled, mixed_scaled);
            mismatch = mismatch || (finite_pair &&
                mixed_scaled > dyngr::kPreservedConsMixedTolerance);
          }
          for (int n = 0; n < nscal; ++n) {
            const int v = CYD + n;
            const Real difference = fabs(cons_pt[v] - cons_pt_old[v]);
            const Real scale = fmax(fabs(cons_pt[v]), fabs(cons_pt_old[v]));
            const bool finite_pair = isfinite(cons_pt[v]) && isfinite(cons_pt_old[v])
                                  && isfinite(difference) && isfinite(scale);
            const Real relative = finite_pair && scale > 0.0 ? difference/scale : 0.0;
            if (finite_pair) {
              max_preserved_absolute = fmax(max_preserved_absolute, difference);
              max_preserved_relative = fmax(max_preserved_relative, relative);
            }
            nonfinite = nonfinite || !finite_pair;
            const Real comparison_scale = fmax(scale, local_mass_scale);
            const Real mixed_scaled = finite_pair
                ? difference/comparison_scale : 0.0;
            max_preserved_mixed_scaled =
                fmax(max_preserved_mixed_scaled, mixed_scaled);
            mismatch = mismatch || (finite_pair &&
                mixed_scaled > dyngr::kPreservedConsMixedTolerance);
          }
          for (int n = IBX; n <= IBZ; ++n) {
            nonfinite = nonfinite || !isfinite(bcc0(m,n,k,j,i)) || !isfinite(b3u[n]);
          }
          for (int n = PRH; n <= PTM; ++n) {
            nonfinite = nonfinite || !isfinite(prim_pt[n]);
          }
          for (int n = 0; n < nscal; ++n) {
            nonfinite = nonfinite || !isfinite(prim_pt[PYF + n]);
          }
          if (nonfinite) sumpreservednonfinite++;
          if (mismatch || nonfinite) sumpreservedmismatches++;
        }

        // Regardless of failure, we need to copy the primitives.
        prim(m, IDN, k, j, i) = prim_pt[PRH]*mb;
        prim(m, IVX, k, j, i) = prim_pt[PVX];
        prim(m, IVY, k, j, i) = prim_pt[PVY];
        prim(m, IVZ, k, j, i) = prim_pt[PVZ];
        prim(m, IPR, k, j, i) = prim_pt[PPR];
        for (int n = 0; n < nscal; n++) {
          prim(m, nhyd + n, k, j, i) = prim_pt[PYF + n];
        }

        temperature(m,0,k,j,i) = prim_pt[PTM];

        // If the conservative variables were floored or adjusted for consistency,
        // we need to copy the conserved variables, too.
        if (!preserve_cons && (result.cons_floor || result.cons_adjusted)) {
          /*if (fabs((cons_pt[CDN] - cons_pt_old[CDN])/cons_pt_old[CDN]) > 1e-12) {
            Real &x1min = size.d_view(m).x1min;
            Real &x1max = size.d_view(m).x1max;
            Real x1v = CellCenterX(i-is, indcs.nx1, x1min, x1max);

            Real &x2min = size.d_view(m).x2min;
            Real &x2max = size.d_view(m).x2max;
            Real x2v = CellCenterX(j-js, indcs.nx2, x2min, x2max);

            Real &x3min = size.d_view(m).x3min;
            Real &x3max = size.d_view(m).x3max;
            Real x3v = CellCenterX(k-ks, indcs.nx3, x3min, x3max);
            bool is_ghost = (i < is) || (i > ie) ||
                            (j < js) || (j > je) ||
                            (k < ks) || (k > ke);

            printf("Density was nontrivially adjusted on MeshBlock %d!\n"
                   "  Grid index: (i=%d, j=%d, k=%d)\n"
                   "  Physical position: (%g, %g, %g)\n"
                   "  D (old): %.17g\n"
                   "  D (new): %.17g\n"
                   "  Ghost zone? %s\n",
                   m, i, j, k,
                   x1v, x2v, x3v, cons_pt_old[CDN], cons_pt[CDN],
                   is_ghost ? "true" : "false");
          }*/
          cons(m, IDN, k, j, i) = cons_pt[CDN]*sdetg;
          cons(m, IM1, k, j, i) = cons_pt[CSX]*sdetg;
          cons(m, IM2, k, j, i) = cons_pt[CSY]*sdetg;
          cons(m, IM3, k, j, i) = cons_pt[CSZ]*sdetg;
          cons(m, IEN, k, j, i) = cons_pt[CTA]*sdetg;
          for (int n = 0; n < nscal; n++) {
            cons(m, nhyd + n, k, j, i) = cons_pt[CYD + n]*sdetg;
          }
        }
      }
    }, Kokkos::Sum<std::uint64_t>(count_dfloor),
       Kokkos::Sum<std::uint64_t>(count_efloor),
       Kokkos::Sum<std::uint64_t>(count_tfloor),
       Kokkos::Sum<std::uint64_t>(count_fail),
       Kokkos::Sum<std::uint64_t>(count_cons_adjust),
       Kokkos::Sum<std::uint64_t>(count_mag_adjust),
       Kokkos::Sum<std::uint64_t>(count_c2p_calls),
       Kokkos::Sum<std::uint64_t>(count_fofc_tests),
       Kokkos::Sum<std::uint64_t>(count_printed),
       Kokkos::Max<int>(max_iterations),
       Kokkos::Sum<std::uint64_t>(count_preserved_cons_mismatches),
       Kokkos::Sum<std::uint64_t>(count_preserved_cons_nonfinite),
       Kokkos::Max<Real>(max_preserved_cons_relative_change),
       Kokkos::Max<Real>(max_preserved_cons_absolute_change),
       Kokkos::Max<Real>(max_preserved_cons_mixed_scaled_change));

    if (floors_only) {
      ps.GetEOSMutable().SetPrimitiveFloorFailure(prim_failure);
      ps.GetEOSMutable().SetConservedFloorFailure(cons_failure);
      if (count_events) {
        pmy_pack->pmesh->ecounter.nfofc_tests += count_fofc_tests;
      }
    } else if (count_events) {
      auto &ecounter = pmy_pack->pmesh->ecounter;
      ecounter.neos_dfloor += count_dfloor;
      ecounter.neos_efloor += count_efloor;
      ecounter.neos_tfloor += count_tfloor;
      ecounter.neos_fail += count_fail;
      ecounter.ncons_adjust += count_cons_adjust;
      ecounter.nmag_adjust += count_mag_adjust;
      ecounter.nc2p_calls += count_c2p_calls;
      ecounter.maxit_c2p = std::max(ecounter.maxit_c2p, max_iterations);

      // nerrs tracks detailed reports, not failures.  The latter remains exact in
      // neos_fail even after stdout sampling reaches its configured cap.
      nerrs += static_cast<unsigned int>(count_printed);
    }
    return {count_fail, count_preserved_cons_mismatches,
            count_preserved_cons_nonfinite,
            max_preserved_cons_relative_change,
            max_preserved_cons_absolute_change,
            max_preserved_cons_mixed_scaled_change};
  }

  // Get the transformed magnetosonic speeds at a point in a given direction.
  KOKKOS_INLINE_FUNCTION
  void GetGRFastMagnetosonicSpeeds(Real& lambda_p, Real& lambda_m,
                                   Real prim[NPRIM], Real bsq, Real g3d[NSPMETRIC],
                                   Real beta_u[3], Real alpha, Real gii,
                                   int pvx) const {
    Real uu[3] = {prim[PVX], prim[PVY], prim[PVZ]};
    Real usq = Primitive::SquareVector(uu, g3d);
    int index = pvx - PVX;

    // Get spacetime quantities
    Real Wsq = 1.0 + usq;
    Real ialpha = 1.0/alpha;
    Real W = sqrt(Wsq);
    Real u0 = W*ialpha;
    Real u1 = uu[index] - u0*beta_u[index];
    Real g00 = -ialpha*ialpha;
    Real g01 = -g00*beta_u[index];
    Real g11 = gii - g01*beta_u[index];

    // Calculate the sound speed and the Alfven speed
    Real cs = ps.GetEOS().GetSoundSpeed(prim[PRH], prim[PTM], &prim[PYF]);
    Real csq = cs*cs;
    Real H = ps.GetEOS().GetBaryonMass()*prim[PRH]*
             ps.GetEOS().GetEnthalpy(prim[PRH], prim[PTM], &prim[PYF]);
    Real vasq = bsq/(bsq + H);
    Real cmsq = csq + vasq - csq*vasq;

    // Set fast magnetosonic speed in appropriate coordinates
    Real a = u0*u0 - (g00 + u0*u0)*cmsq;
    Real b = -2.0 * (u0 * u1 - (g01 + u0 * u1) *cmsq);
    Real c = u1*u1 - (g11 + u1*u1)*cmsq;
    Real a1 = b / a;
    Real a0 = c / a;
    Real s = fmax(a1*a1 - 4.0 * a0, 0.0);
    s = sqrt(s);
    lambda_p = (a1 >= 0.0) ? -2.0 * a0 / (a1 + s) : (-a1 + s) / 2.0;
    lambda_m = (a1 >= 0.0) ? (-a1 - s) / 2.0 : -2.0 * a0 / (a1 - s);
  }

  // A function for converting PrimitiveSolver errors to strings
  KOKKOS_INLINE_FUNCTION
  static const char * ErrorToString(Primitive::Error e) {
    switch(e) {
      case Primitive::Error::SUCCESS:
        return "SUCCESS";
        break;
      case Primitive::Error::RHO_TOO_BIG:
        return "RHO_TOO_BIG";
        break;
      case Primitive::Error::RHO_TOO_SMALL:
        return "RHO_TOO_SMALL";
        break;
      case Primitive::Error::NANS_IN_CONS:
        return "NANS_IN_CONS";
        break;
      case Primitive::Error::MAG_TOO_BIG:
        return "MAG_TOO_BIG";
        break;
      case Primitive::Error::BRACKETING_FAILED:
        return "BRACKETING_FAILED";
        break;
      case Primitive::Error::NO_SOLUTION:
        return "NO_SOLUTION";
        break;
      default:
        return "OTHER";
        break;
    }
  }

  // A function for checking for NaNs in the conserved variables.
  KOKKOS_INLINE_FUNCTION
  static int CheckForConservedNaNs(const Real cons_pt[NCONS]) {
    int nans = 0;
    if (!isfinite(cons_pt[CDN])) {
      Kokkos::printf("D is NaN!\n"); // NOLINT
      nans = 1;
    }
    if (!isfinite(cons_pt[CSX])) {
      Kokkos::printf("Sx is NaN!\n"); // NOLINT
      nans = 1;
    }
    if (!isfinite(cons_pt[CSY])) {
      Kokkos::printf("Sy is NaN!\n"); // NOLINT
      nans = 1;
    }
    if (!isfinite(cons_pt[CSZ])) {
      Kokkos::printf("Sz is NaN!\n"); // NOLINT
      nans = 1;
    }
    if (!isfinite(cons_pt[CTA])) {
      Kokkos::printf("Tau is NaN!\n"); // NOLINT
      nans = 1;
    }

    return nans;
  }

  KOKKOS_INLINE_FUNCTION
  static void DumpPrimitiveVars(const Real prim_pt[NPRIM]) {
    Kokkos::printf("Primitive vars: \n" // NOLINT
           "  rho = %.17g\n"
           "  ux  = %.17g\n"
           "  uy  = %.17g\n"
           "  uz  = %.17g\n"
           "  P   = %.17g\n"
           "  T   = %.17g\n",
           prim_pt[PRH], prim_pt[PVX], prim_pt[PVY],
           prim_pt[PVZ], prim_pt[PPR], prim_pt[PTM]);
  }
};
#endif  // EOS_PRIMITIVE_SOLVER_HYD_HPP_
