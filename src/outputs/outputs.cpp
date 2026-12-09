//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file outputs.cpp
//! \brief implements Outputs class constructor
//!
//! The number and types of outputs are all controlled by the number and values of
//! parameters specified in <output[n]> blocks in the input file.  Each output block must
//! be labelled by a unique integer "n".  Following the convention of the parser
//! implemented in the ParameterInput class, a second output block with the same integer
//! "n" of an earlier block will silently overwrite the values read by the first block.
//! Numbering of output blocks does not need to be consecutive, and blocks may appear
//! in any order in the input file. A new output type will be created for each and every
//! <output[n]> block in the input file.
//!
//! Required parameters that must be specified in an <output[n]> block are:
//!   - variable  = [list of currently implemented strings for specifing output variables
//!                  is defined at start of outputs.hpp file]
//!   - file_type = tab,vtk,hst,bin,rst
//!   - dt        = problem time between outputs
//!
//! EXAMPLE of an <output[n]> block for a TAB dump:
//!   <output3>
//!   file_type   = tab       # Tabular data dump
//!   variable    = prim      # variables to be output
//!   data_format = %12.5e    # Optional data format string
//!   dt          = 0.01      # time increment between outputs
//!   slice_x2    = 0.0       # slice at x2
//!   slice_x3    = 0.0       # slice at x3
//!
//! Each <output[n]> block will result in a new node being created in a linked list of
//! BaseTypeOutput stored in the Outputs class.  During a simulation, outputs are made
//! when the simulation time satisfies the criteria implemented in the Driver class.
//!
//! To implement a new output type, write a new BaseTypeOutput derived class and construct
//! an object of this class in the Outputs constructor at the location indicated by the
//! comment text: 'NEW_OUTPUT_TYPES'.
//========================================================================================

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>    // strcmp
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>   // std::string, to_string()

#include "athena.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "mhd/mhd.hpp"
#include "outputs.hpp"

//----------------------------------------------------------------------------------------
// Outputs constructor

Outputs::Outputs(ParameterInput *pin, Mesh *pm) {
  // loop over input block names.  Find those that start with "output", read parameters,
  // and add to linked list of BaseTypeOutputs.

  int num_local_hst = 0;
  int num_hst=0, num_rst=0, num_log=0; // count # of hst,rst,log outputs
  for (auto it = pin->block.begin(); it != pin->block.end(); ++it) {
    if (it->block_name.compare(0, 6, "output") == 0) {
      OutputParameters opar{};  // define temporary OutputParameters struct

      // extract integer number of output block.  Save name and number
      std::string outn = it->block_name.substr(6); // 6 because counting starts at 0!
      opar.block_number = atoi(outn.c_str());
      opar.block_name.assign(it->block_name);

      // set time of last output, time or cycles between outputs
      // when last_time < 0, then outputs will always be made
      opar.last_time = pin->GetOrAddReal(opar.block_name,"last_time", -1.0);
      if (pin->DoesParameterExist(opar.block_name,"dcycle")) {
        opar.dcycle = pin->GetInteger(opar.block_name,"dcycle");
        opar.dt = 0.0;
      } else {
        opar.dt = pin->GetReal(opar.block_name,"dt");
        opar.dcycle = 0;
      }

      if (opar.dcycle == 0 && opar.dt <= 0.0) continue;  // only add output if dt>0

      // set file number, basename, and format
      opar.file_number = pin->GetOrAddInteger(opar.block_name,"file_number",0);
      opar.last_write_cycle =
          pin->GetOrAddInteger(opar.block_name, "last_write_cycle", -1);
      opar.file_basename = pin->GetString("job","basename");
      opar.file_type = pin->GetString(opar.block_name,"file_type");

      // set output variable and optional file id (default is output variable name)
      // but only for those output types that use them
      if (opar.file_type.compare("hst") != 0 &&
          opar.file_type.compare("rst") != 0 &&
          opar.file_type.compare("log") != 0 &&
          opar.file_type.compare("trk") != 0) {
        opar.variable = pin->GetString(opar.block_name, "variable");
        opar.file_id = pin->GetOrAddString(opar.block_name,"id",opar.variable);
      }

      // read ghost cell option
      opar.include_gzs = pin->GetOrAddBoolean(opar.block_name, "ghost_zones", false);

      // read MeshBlock ID (if specified)
      opar.gid = pin->GetOrAddInteger(opar.block_name, "gid", -1);
      if (opar.gid >= 0 && pm->nmb_total == 1) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
            << std::endl << "Cannot specify MeshBlock ID in output block '"
            << opar.block_name << "' when there is only one" << std::endl;
        exit(EXIT_FAILURE);
      }
      if (opar.gid > (pm->nmb_total-1)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
            << std::endl << "MeshBlock gid=" << opar.gid << " in output block '"
            << opar.block_name << "' exceeds total number of MeshBlocks" << std::endl;
        exit(EXIT_FAILURE);
      }

      // read slicing options.  Check that slice is within mesh
      if (pin->DoesParameterExist(opar.block_name,"slice_x1")) {
        Real x1 = pin->GetReal(opar.block_name,"slice_x1");
        if (x1 >= pm->mesh_size.x1min && x1 < pm->mesh_size.x1max) {
          opar.slice_x1 = x1;
          opar.slice1 = true;
        } else {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "Slice at x1=" << x1 << " in output block '"
              << opar.block_name << "' is out of range of Mesh" << std::endl;
          exit(EXIT_FAILURE);
        }
      } else {
        opar.slice1 = false;
      }

      if (pin->DoesParameterExist(opar.block_name,"slice_x2")) {
        Real x2 = pin->GetReal(opar.block_name,"slice_x2");
        if (x2 >= pm->mesh_size.x2min && x2 < pm->mesh_size.x2max) {
          opar.slice_x2 = x2;
          opar.slice2 = true;
        } else {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "Slice at x2=" << x2 << " in output block '"
              << opar.block_name << "' is out of range of Mesh" << std::endl;
          exit(EXIT_FAILURE);
        }
      } else {
        opar.slice2 = false;
      }

      if (pin->DoesParameterExist(opar.block_name,"slice_x3")) {
        Real x3 = pin->GetReal(opar.block_name,"slice_x3");
        if (x3 >= pm->mesh_size.x3min && x3 < pm->mesh_size.x3max) {
          opar.slice_x3 = x3;
          opar.slice3 = true;
        } else {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "Slice at x3=" << x3 << " in output block '"
              << opar.block_name << "' is out of range of Mesh" << std::endl;
          exit(EXIT_FAILURE);
        }
      } else {
        opar.slice3 = false;
      }

      // Optional moving, problem-defined output region.  Region filtering is currently
      // restricted to binary mesh output because that format records the logical and
      // physical extent of every selected AMR MeshBlock.  The scalar half width is a
      // convenient default; per-axis values may override it.
      if (pin->DoesParameterExist(opar.block_name, "region_center")) {
        if (opar.file_type != "bin") {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "Moving region requested in output block '"
                    << opar.block_name << "', but file_type is not bin" << std::endl;
          exit(EXIT_FAILURE);
        }
        if (pm->pgen->user_output_region_func == nullptr) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "Moving region requested in output block '"
                    << opar.block_name << "', but the problem generator did not enroll "
                    << "a region resolver" << std::endl;
          exit(EXIT_FAILURE);
        }
        opar.region_enabled = true;
        opar.region_center = pin->GetString(opar.block_name, "region_center");
        const Real default_half_width =
            pin->GetOrAddReal(opar.block_name, "region_half_width", 0.0);
        opar.region_half_width1 = pin->GetOrAddReal(
            opar.block_name, "region_half_width1", default_half_width);
        opar.region_half_width2 = pin->GetOrAddReal(
            opar.block_name, "region_half_width2", default_half_width);
        opar.region_half_width3 = pin->GetOrAddReal(
            opar.block_name, "region_half_width3", default_half_width);
        if (!(opar.region_half_width1 > 0.0) ||
            !(opar.region_half_width2 > 0.0) ||
            !(opar.region_half_width3 > 0.0) ||
            !std::isfinite(opar.region_half_width1) ||
            !std::isfinite(opar.region_half_width2) ||
            !std::isfinite(opar.region_half_width3)) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "Moving region half widths in output block '"
                    << opar.block_name << "' must all be positive" << std::endl;
          exit(EXIT_FAILURE);
        }
        opar.region_slice_axis =
            pin->GetOrAddInteger(opar.block_name, "region_slice_axis", 0);
        opar.region_slice_offset =
            pin->GetOrAddReal(opar.block_name, "region_slice_offset", 0.0);
        if (opar.region_slice_axis < 0 || opar.region_slice_axis > 3) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "region_slice_axis in output block '"
                    << opar.block_name << "' must be 0, 1, 2, or 3" << std::endl;
          exit(EXIT_FAILURE);
        }
        if (!std::isfinite(opar.region_slice_offset)) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "region_slice_offset in output block '"
                    << opar.block_name << "' must be finite" << std::endl;
          exit(EXIT_FAILURE);
        }
        if (opar.region_slice_axis != 0 &&
            (opar.slice1 || opar.slice2 || opar.slice3)) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                    << std::endl << "Output block '" << opar.block_name
                    << "' cannot combine region_slice_axis with fixed slice_x* options"
                    << std::endl;
          exit(EXIT_FAILURE);
        }
      }

      // read ghost cell option
      opar.include_gzs = pin->GetOrAddBoolean(opar.block_name, "ghost_zones", false);

      // read MeshBlock ID (if specified)
      opar.gid = pin->GetOrAddInteger(opar.block_name, "gid", -1);
      if (opar.gid >= 0 && pm->nmb_total == 1) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
            << std::endl << "Cannot specify MeshBlock ID in output block '"
            << opar.block_name << "' when there is only one" << std::endl;
        exit(EXIT_FAILURE);
      }
      if (opar.gid > (pm->nmb_total-1)) {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
            << std::endl << "MeshBlock gid=" << opar.gid << " in output block '"
            << opar.block_name << "' exceeds total number of MeshBlocks" << std::endl;
        exit(EXIT_FAILURE);
      }

      // set output variable and optional file id (default is output variable name)
      if (opar.file_type.compare("hst") != 0 &&
          opar.file_type.compare("rst") != 0 &&
          opar.file_type.compare("log") != 0) {
        opar.variable = pin->GetString(opar.block_name, "variable");
        opar.file_id = pin->GetOrAddString(opar.block_name,"id",opar.variable);
      }

      // check that pdf variables are single variables
      // raise error if variable = mhd_w, mhd_u, hydro_w, hydro_u
      if (opar.file_type.compare("pdf") == 0) {
        if (opar.variable.compare("mhd_w") == 0 ||
            opar.variable.compare("mhd_u") == 0 ||
            opar.variable.compare("hydro_w") == 0 ||
            opar.variable.compare("hydro_u") == 0) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "PDF output block '" << opar.block_name
              << "' cannot output variable '" << opar.variable << "'."
              << " The variable must be a single variable not a variable group"
              << std::endl;
          exit(EXIT_FAILURE);
        }
      }

      // set optional boolean to output only user-defined history variables
      if (opar.file_type.compare("hst") == 0) {
        opar.user_hist_only =pin->GetOrAddBoolean(opar.block_name,"user_hist_only",false);
        if (opar.user_hist_only && !(pm->pgen->user_hist)) {
          std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "User-history file requested in output block '"
              << opar.block_name << "', but <problem>/user_hist is not true" << std::endl;
          exit(EXIT_FAILURE);
        }
      }

      // set optional data format string used in formatted writes
      opar.data_format = pin->GetOrAddString(opar.block_name, "data_format", "%12.5e");
      opar.data_format.insert(0, " "); // prepend with blank to separate columns

      if (pin->DoesParameterExist(opar.block_name, "subcycle_level")) {
        opar.subcycle_level = pin->GetInteger(opar.block_name, "subcycle_level");
      }
      if (pin->DoesParameterExist(opar.block_name, "uniform_level")) {
        opar.uniform_level = pin->GetInteger(opar.block_name, "uniform_level");
      }
      const bool local_bin = opar.file_type == "bin" && opar.region_enabled &&
          !opar.include_gzs && opar.gid < 0 && !opar.slice1 && !opar.slice2 &&
          !opar.slice3 && !opar.region_slice_axis &&
          (opar.variable == "mhd_w_bcc" || opar.variable == "mhd_bcc");
      if (opar.subcycle_level < 0 || opar.subcycle_level > 30 ||
          (opar.subcycle_level > 0 &&
           (opar.dcycle != 1 || pin->GetString("time", "subcycling") != "level" ||
            (!local_bin && (opar.file_type != "hst" ||
                            pm->pgen->subcycle_hist_func == nullptr))))) {
        std::cerr << "### FATAL ERROR: " << opar.block_name << " subcycle_level requires "
                  << "level subcycling, dcycle=1 and a local history or primitive "
                  << "3D binary region" << std::endl;
        std::exit(EXIT_FAILURE);
      }
      if (opar.uniform_level < -1 || opar.uniform_level > 30 ||
          (opar.uniform_level >= 0 && (!local_bin ||
           opar.variable != "mhd_w_bcc" || opar.region_center != "bbh_com" ||
           opar.uniform_level < opar.subcycle_level))) {
        std::cerr << "### FATAL ERROR: invalid uniform_level or 3D bbh_com region"
                  << std::endl;
        std::exit(EXIT_FAILURE);
      }

      if (opar.file_type == "bin") {
        for (const auto *other : pout_list) {
          const auto &prev = other->out_params;
          if (prev.file_type == "bin" && prev.file_id == opar.file_id &&
              (prev.subcycle_level > 0 || opar.subcycle_level > 0)) {
            std::cerr << "### FATAL ERROR: duplicate subcycle binary id "
                      << opar.file_id << std::endl;
            std::exit(EXIT_FAILURE);
          }
        }
      }

      // Construct new BaseTypeOutput according to file format
      // NEW_OUTPUT_TYPES: Add block to construct new types here
      BaseTypeOutput *pnode;
      if (opar.file_type.compare("tab") == 0) {
        pnode = new FormattedTableOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("hst") == 0) {
        pnode = new HistoryOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
        if (opar.subcycle_level > 0) {
          ++num_local_hst;
        } else {
          ++num_hst;
        }
      } else if (opar.file_type.compare("log") == 0) {
        pnode = new EventLogOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
        num_log++;
      } else if (opar.file_type.compare("vtk") == 0) {
        pnode = new MeshVTKOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("pvtk") == 0) {
        pnode = new ParticleVTKOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("trk") == 0) {
        pnode = new TrackedParticleOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("cbin") == 0) {
        opar.single_file_per_rank = pin->GetOrAddBoolean(opar.block_name,
          "single_file_per_rank", false);
        opar.coarsen_factor = pin->GetInteger(opar.block_name,"coarsen_factor");
        opar.compute_moments = pin->GetOrAddBoolean(opar.block_name,
          "compute_moments", false);
        pnode = new CoarsenedBinaryOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("pdf") == 0) {
        opar.bin_min = pin->GetReal(opar.block_name,"bin_min");
        opar.bin_max = pin->GetReal(opar.block_name,"bin_max");
        opar.nbin = pin->GetInteger(opar.block_name,"nbin");
        opar.logscale = pin->GetOrAddBoolean(opar.block_name,"logscale",true);
        opar.mass_weighted = pin->GetOrAddBoolean(opar.block_name,"mass_weighted",false);
        // check and set second variable option.
        if (pin->DoesParameterExist(opar.block_name,"variable_2")) {
          opar.variable_2 = pin->GetString(opar.block_name, "variable_2");
          opar.bin2_min = pin->GetOrAddReal(opar.block_name,"bin2_min",0);
          opar.bin2_max = pin->GetOrAddReal(opar.block_name,"bin2_max",1);
          opar.nbin2 = pin->GetOrAddInteger(opar.block_name,"nbin2",0);
          opar.logscale2 = pin->GetOrAddBoolean(opar.block_name,"logscale2",true);
        } else {
          opar.variable_2 = "";
          opar.bin2_min = 0;
          opar.bin2_max = 1;
          opar.nbin2 = 0;
          opar.logscale2 = true;
        }
        pnode = new PDFOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("bin") == 0) {
        opar.single_file_per_rank = pin->GetOrAddBoolean(opar.block_name,
          "single_file_per_rank", false);
        pnode = new MeshBinaryOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("cart") == 0) {
        pnode = new CartesianGridOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("sph") == 0) {
        pnode = new SphericalSurfaceOutput(pin,pm,opar);
        pout_list.insert(pout_list.begin(),pnode);
      } else if (opar.file_type.compare("rst") == 0) {
      // Add restarts to the tail end of BaseTypeOutput list, so file counters for other
      // output types are up-to-date in restart file
        opar.single_file_per_rank = pin->GetOrAddBoolean(opar.block_name,
          "single_file_per_rank", false);
        pnode = new RestartOutput(pin,pm,opar);
        pout_list.push_back(pnode);
        num_rst++;
      } else {
        std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
            << std::endl << "Unrecognized file format = '" << opar.file_type
            << "' in output block '" << opar.block_name << "'" << std::endl;
        exit(EXIT_FAILURE);
      }
      if (opar.subcycle_level > 0) {
        subcycle_list.push_back(pnode);
        max_subcycle_level = std::max(max_subcycle_level, opar.subcycle_level);
      }
    }
  }

  // check there were no more than one history, event log, or restart files requested
  if (num_hst > 1 || num_local_hst > 1 || num_rst > 1 || num_log > 1) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__ << std::endl
              << "More than one history, event log, or restart output block found in "
              << "input file" << std::endl;
    exit(EXIT_FAILURE);
  }
  if (pm->pmb_pack->pmhd != nullptr &&
      (pm->pmb_pack->pmhd->fofc_spatial_telemetry ||
       pm->pmb_pack->pmhd->c2p_spatial_telemetry) && num_log != 1) {
    std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
              << std::endl << "Spatial event telemetry requires exactly one active "
              << "event-log output" << std::endl;
    exit(EXIT_FAILURE);
  }
}

//----------------------------------------------------------------------------------------
// destructor

Outputs::~Outputs() {
  // Must manually delete memory assigned to each OutputType object stored in pout_list
  for (BaseTypeOutput* pnode : pout_list) {
    delete pnode;
  }
  pout_list.clear();
}
