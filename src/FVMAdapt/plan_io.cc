// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.
// Collective I/O for source geometry and accepted refinement histories.
#include <FVMAdapt/parametric_plan.h>
#include <FVMAdapt/cell.h>
#include <iomanip>
#include <sstream>
#include <cstdio>
#include <unistd.h>

namespace Loci {
namespace FVMAdapt {
  namespace {
    constexpr int planFormatVersion = 3 ;
    constexpr int maxPlanSettingsBytes = 4096 ;

    /// Share a root-rank diagnostic with every participating rank.
    void broadcast(std::string &value) {
      int size = int(value.size()) ;
      MPI_Bcast(&size, 1, MPI_INT, 0, MPI_COMM_WORLD) ;
      value.resize(size) ;
      MPI_Bcast(value.data(), size, MPI_CHAR, 0, MPI_COMM_WORLD) ;
    }

    /// Write the refinement settings retained with a saved plan.
    std::string encodePlanSettings(const RefinementOptions &options, int roots, int geometryFields) {
      std::ostringstream out ;
      out << std::setprecision(17) ;
      out << "FVMAdaptPlan " << planFormatVersion << ' ' << (MPI_processes > 1) << ' ' << roots << '\n'
          << options.splitFamily << ' ' << options.centerMethod << ' ' << options.extrusionAxis << '\n'
          << options.grading << ' ' << options.faceBalance << ' ' << options.directionalBalance << '\n'
          << options.automaticSplit << ' ' << options.splitAspectRatio << ' ' << options.minEdgeLength << '\n'
          << options.maxDepth << ' ' << options.maxNodes << ' ' << options.levelDifference << ' '
          << options.maxRounds << ' ' << options.refinementLevels << '\n'
          << options.quality.mode << ' ' << options.quality.centroid << ' '
          << options.quality.maxNonOrthogonality << ' ' << options.quality.maxFaceWarpage << ' '
          << options.quality.maxChildVolumeRatio << '\n'
          << geometryFields << '\n' ;
      return out.str() ;
    }

    /// Read and validate the settings retained with a saved plan.
    bool decodePlanSettings(const std::string &text, RefinementOptions &options, int &roots,
        int &geometryFields, std::string &error) {
      std::istringstream in(text) ;
      std::string magic ;
      int version = 0 ;
      bool parallel = false ;
      if(!(in >> magic >> version >> parallel >> roots) || magic != "FVMAdaptPlan" ||
         (version < 1 || version > planFormatVersion)) {
        error = "not a supported parametric plan; regenerate old plans with marker" ;
        return false ;
      }

      if(parallel != (MPI_processes > 1)) {
        error = "plans cannot cross between serial and parallel execution" ;
        return false ;
      }
      if(!(in >> options.splitFamily >> options.centerMethod >> options.extrusionAxis
              >> options.grading >> options.faceBalance >> options.directionalBalance
              >> options.automaticSplit >> options.splitAspectRatio >> options.minEdgeLength
              >> options.maxDepth >> options.maxNodes >> options.levelDifference
              >> options.maxRounds >> options.refinementLevels) || roots < 1) {
        error = "invalid parametric plan settings" ;
        return false ;
      }

      if(version >= 2 &&
         !(in >> options.quality.mode >> options.quality.centroid >> options.quality.maxNonOrthogonality
              >> options.quality.maxFaceWarpage >> options.quality.maxChildVolumeRatio)) {
        error = "invalid parametric quality settings" ;
        return false ;
      }
      geometryFields = -1 ;
      if(version >= 3 && (!(in >> geometryFields) || geometryFields < 0 || geometryFields > 3)) {
        error = "invalid parametric geometry fields" ;
        return false ;
      }

      if(!(in >> std::ws).eof()) {
        error = "unexpected parametric plan settings" ;
        return false ;
      }
      try {
        options.quality.validate() ;
      } catch(const std::exception &e) {
        error = e.what() ;
        return false ;
      }
      return true ;
    }

    /// Store the plan settings as an HDF5 byte dataset.
    bool writeSettings(hid_t file, const std::string &text) {
      const hsize_t size = text.size() ;
      const auto space = H5Screate_simple(1, &size, nullptr) ;
      const auto data = H5Dcreate(file, "settings", H5T_NATIVE_CHAR, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) ;
      const bool ok = data >= 0 && H5Dwrite(data, H5T_NATIVE_CHAR, H5S_ALL, H5S_ALL, H5P_DEFAULT, text.data()) >= 0 ;
      if(data >= 0) H5Dclose(data) ;
      H5Sclose(space) ;
      return ok ;
    }

    /// Read a plan's HDF5 settings on rank zero.
    std::string readSettings(const std::string &name) {
      std::string text ;
      hid_t file = -1 ;
      H5E_BEGIN_TRY {
        file = H5Fopen(name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT) ;
      } H5E_END_TRY ;
      if(file < 0) return text ;
      if(H5Lexists(file, "settings", H5P_DEFAULT) > 0 && H5Lexists(file, "parametricHistory", H5P_DEFAULT) > 0) {
        const auto data = H5Dopen(file, "settings", H5P_DEFAULT) ;
        const auto space = H5Dget_space(data) ;
        const auto size = H5Sget_simple_extent_npoints(space) ;
        if(size > 0 && size <= maxPlanSettingsBytes && H5Sget_simple_extent_ndims(space) == 1) {
          text.resize(size) ;
          if(H5Dread(data, H5T_NATIVE_CHAR, H5S_ALL, H5S_ALL, H5P_DEFAULT, text.data()) < 0)
            text.clear() ;
        }

        H5Sclose(space) ;
        H5Dclose(data) ;
      }
      H5Fclose(file) ;
      return text ;
    }

    /// Write one accepted file-order geometry store when present on all ranks.
    bool writeGeometryStore(hid_t file, const char *name, storeRepP values) {
      if(values == 0) return true ;
      const bool fileOwner = MPI_rank == 0 || use_parallel_io ;
      hid_t group = 0 ;
      int failed = 0, anyFailed = 0 ;
      if(fileOwner) {
        group = H5Gcreate(file, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) ;
        failed = group < 0 ;
      }
      MPI_Allreduce(&failed, &anyFailed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD) ;
      if(!anyFailed) write_store(group, values, values->domain(), 0, MPI_COMM_WORLD) ;
      if(fileOwner && group >= 0) H5Gclose(group) ;
      return !anyFailed ;
    }

    /// Restore an optional geometry store in the reader's file-order partition.
    template<class T>
    storeRepP readGeometryStore(hid_t file, const char *name) {
      int present = 0 ;
      if(MPI_rank == 0) present = H5Lexists(file, name, H5P_DEFAULT) > 0 ;
      MPI_Bcast(&present, 1, MPI_INT, 0, MPI_COMM_WORLD) ;
      if(!present) return 0 ;

      const bool fileOwner = MPI_rank == 0 || use_parallel_io ;
      hid_t group = 0 ;
      if(fileOwner) group = H5Gopen(file, name, H5P_DEFAULT) ;
      store<T> values ;
      storeRepP result = values.Rep() ;
      int offset = 0 ;
      read_store(group, result, offset, MPI_COMM_WORLD) ;
      result->shift(offset) ;
      if(fileOwner) H5Gclose(group) ;
      return result ;
    }
  }

  /// Collectively write accepted histories and settings to a saved plan.
  bool writeParametricPlan(const std::string &name, const RefinementState &state,
      const RefinementOptions &options, std::string &error) {
    error.clear() ;
    if(state.histories == 0) {
      error = "cannot write an uninitialized parametric plan" ;
      return false ;
    }
    int localRoots = state.histories->domain().size(), roots = 0 ;
    MPI_Allreduce(&localRoots, &roots, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD) ;

    std::string temporary ;
    if(MPI_rank == 0) {
      temporary = name+".XXXXXX" ;
      const int fd = mkstemp(temporary.data()) ;
      if(fd < 0) {
        error = "cannot create plan output: "+name ;
        temporary.clear() ;
      } else close(fd) ;
    }
    broadcast(temporary) ;
    broadcast(error) ;
    if(!error.empty()) return false ;

    const auto file = hdf5CreateFile(temporary.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT) ;
    const bool fileOwner = MPI_rank == 0 || use_parallel_io ;
    hid_t group = 0 ;
    int metadataError = 0, anyMetadataError = 0 ;
    if(fileOwner) {
      const int geometryFields = (state.nodeDisplacements != 0 ? 1 : 0)|(state.edgeDisplacements != 0 ? 2 : 0) ;
      metadataError = file < 0 || !writeSettings(file, encodePlanSettings(options, roots, geometryFields)) ;
      if(!metadataError) {
        group = H5Gcreate(file, "parametricHistory", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) ;
        metadataError = group < 0 ;
      }
    }

    MPI_Allreduce(&metadataError, &anyMetadataError, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD) ;
    if(!anyMetadataError)
      write_store(group, state.histories, state.histories->domain(), 0, MPI_COMM_WORLD) ;
    if(fileOwner && group > 0) H5Gclose(group) ;
    if(!anyMetadataError) {
      const bool nodesWritten = writeGeometryStore(file, "nodeDisplacements", state.nodeDisplacements) ;
      const bool edgesWritten = writeGeometryStore(file, "edgeDisplacements", state.edgeDisplacements) ;
      anyMetadataError = !nodesWritten || !edgesWritten ;
    }
    hdf5CloseFile(file) ;

    if(MPI_rank == 0) {
      if(anyMetadataError || std::rename(temporary.c_str(), name.c_str()) != 0) {
        error = "cannot write plan: "+name ;
        std::remove(temporary.c_str()) ;
      }
    }
    broadcast(error) ;
    return error.empty() ;
  }

  /// Collectively restore histories and controls from a saved plan.
  bool readParametricPlan(const std::string &name, const std::string &mesh, RefinementState &state,
      RefinementOptions &options, std::string &error) {
    error.clear() ;
    std::string text ;
    if(MPI_rank == 0) text = readSettings(name) ;
    broadcast(text) ;
    RefinementOptions controls ;
    int roots = 0, geometryFields = -1 ;
    if(!decodePlanSettings(text, controls, roots, geometryFields, error)) return false ;

    const auto file = hdf5OpenFile(name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT) ;
    if(geometryFields >= 0) {
      int present = 0 ;
      if(MPI_rank == 0)
        present = (H5Lexists(file, "nodeDisplacements", H5P_DEFAULT) > 0 ? 1 : 0)|
                  (H5Lexists(file, "edgeDisplacements", H5P_DEFAULT) > 0 ? 2 : 0) ;
      MPI_Bcast(&present, 1, MPI_INT, 0, MPI_COMM_WORLD) ;
      if(present != geometryFields) {
        hdf5CloseFile(file) ;
        error = "missing or unexpected parametric geometry displacements" ;
        return false ;
      }
    }

    hid_t group = 0 ;
    const bool fileOwner = MPI_rank == 0 || use_parallel_io ;
    if(fileOwner) group = H5Gopen(file, "parametricHistory", H5P_DEFAULT) ;
    store<ParametricRecord> history ;
    storeRepP saved = history.Rep() ;
    int offset = 0 ;
    read_store(group, saved, offset, MPI_COMM_WORLD) ;
    saved->shift(offset) ;
    if(fileOwner) H5Gclose(group) ;
    const auto nodeDisplacements = readGeometryStore<vector3d<double>>(file, "nodeDisplacements") ;
    const auto edgeDisplacements = readGeometryStore<std::vector<EdgeDisplacementInput>>(file, "edgeDisplacements") ;
    hdf5CloseFile(file) ;

    int localRoots = saved->domain().size(), total = 0 ;
    MPI_Allreduce(&localRoots, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD) ;
    if(total != roots) {
      error = "parametric plan root count differs from its history" ;
      return false ;
    }
    RefinementState next ;
    next.histories = saved ;
    next.nodeDisplacements = nodeDisplacements ;
    next.edgeDisplacements = edgeDisplacements ;
    next.source = mesh ;
    state = std::move(next) ;
    options = controls ;
    return true ;
  }
}
}
