// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.
// Adaptation queries and publication of accepted mesh state.
#include <FVMAdapt/parametric_plan.h>
#include "cell_data.h"
#include "cell_state_internal.h"
#include <FVMAdapt/defines.h>
#include <dataxferDB.h>
#include "face_history_helpers.h"

#include <algorithm>
#include <iostream>

namespace Loci {
namespace FVMAdapt {
  namespace {
    /// Supply a named parameter as an input fact.
    template<class T>
    void setInputParameter(fact_db &facts, const std::string &name, const T &value) {
      param<T> p ;
      *p = value ;
      facts.create_fact(name, p) ;
    }

    /// Supply refinement controls as input facts.
    void installRefinementOptions(fact_db &facts, const RefinementOptions &options) {
      setInputParameter(facts, "parametricSplitFamily", options.splitFamily) ;
      setInputParameter(facts, "parametricRegionFile", options.regionFile) ;
      setInputParameter(facts, "parametricSourceFile", options.sourceFile) ;
      setInputParameter(facts, "parametricCenterMethod", options.centerMethod) ;
      setInputParameter(facts, "parametricExtrusionAxis", options.extrusionAxis) ;

      setInputParameter(facts, "parametricMaxDepth", options.maxDepth) ;
      setInputParameter(facts, "parametricMaxNodes", options.maxNodes) ;
      setInputParameter(facts, "parametricLevelDifference", options.levelDifference) ;
      setInputParameter(facts, "parametricMaxRounds", options.maxRounds) ;
      setInputParameter(facts, "parametricGrading", options.grading) ;
      setInputParameter(facts, "parametricFaceBalance", options.faceBalance) ;
      setInputParameter(facts, "parametricDirectionalBalance", options.directionalBalance) ;

      setInputParameter(facts, "parametricAutomaticSplit", options.automaticSplit) ;
      setInputParameter(facts, "parametricRefinementLevels", options.refinementLevels) ;
      setInputParameter(facts, "parametricSplitAspectRatio", options.splitAspectRatio) ;
      setInputParameter(facts, "parametricMinEdgeLength", options.minEdgeLength) ;

      setInputParameter(facts, "parametricQualityMode", options.quality.mode) ;
      setInputParameter(facts, "parametricQualityCentroid", options.quality.centroid) ;
      setInputParameter(facts, "parametricMaxNonOrthogonality", options.quality.maxNonOrthogonality) ;
      setInputParameter(facts, "parametricMaxFaceWarpage", options.quality.maxFaceWarpage) ;
      setInputParameter(facts, "parametricMaxChildVolumeRatio", options.quality.maxChildVolumeRatio) ;
      setInputParameter(facts, "recordFaceHistory", options.faceHistory) ;
    }

    /// Select mesh, history and donor outputs for an adaptation query.
    struct AdaptationOutput {
      enum Target { online, plan, mesh, meshAndPlan } ;
      Target target = online ;
      std::string tagFile ;
      std::string cellParents ;
      const RefinementState *parent = nullptr ; ///< Override donors on replay; otherwise use the input history.
    } ;

    /// Report local per-entity errors and return whether any were found.
    int reportErrors(const const_store<std::string> &errors, const entitySet &entities) {
      int failed = 0 ;
      for(int entity : entities) {
        if(!errors[entity].empty()) {
          std::cerr << errors[entity] << std::endl ;
          failed = 1 ;
        }
      }
      return failed ;
    }

    /// Check file-order tags before any rank indexes them.
    bool validateTags(rule_db &rules, fact_db &facts, const entitySet &cells, const std::string &inputName,
                      const std::string &location, std::string &error) {
      int expected = 0 ;
      if(location == "nodes") {
        if(!makeQuery(rules, facts, "initialEdgeNodeKeys,initialCellNodeKeys,initialFaceNodeKeys,num_original_nodes")) {
          error = "parametric node count query failed" ;
          return false ;
        }

        const_param<int> originals = facts.get_variable("num_original_nodes") ;
        if(MPI_rank == 0) expected = *originals ;
        // Each entity kind has its own numbering when passing facts between queries.
        for(const char *name : {"initialEdgeNodeKeys", "initialCellNodeKeys", "initialFaceNodeKeys"}) {
          facts.make_extensional_fact(name) ;
          const_store<NodeRecords> keys = facts.get_variable(name) ;
          for(int entity : keys.domain()) expected += keys[entity].size() ;
        }
      } else {
        const_store<ParametricCellData> initial = facts.get_variable("preparedParametricCell") ;
        for(int cell : cells) expected += initial[cell].leafCount() ;
      }

      const_blackbox<std::vector<char>> input = facts.get_variable(inputName) ;
      const bool invalid = std::any_of(input->begin(), input->end(), [](char tag) {
        return tag < 0 || tag > 2 ;
      }) ;
      int local[3] = {expected, int(input->size()), invalid}, total[3] ;
      MPI_Allreduce(local, total, 3, MPI_INT, MPI_SUM, MPI_COMM_WORLD) ;
      if(total[0] == total[1] && total[2] == 0) return true ;

      error = "invalid parametric tags: old "+location+"="+std::to_string(total[0])+
        ", tags="+std::to_string(total[1])+", invalid value="+std::to_string(total[2] != 0) ;
      return false ;
    }

    /// Retain an accepted input independently of the caller's mutable store.
    template<class T>
    storeRepP copyGeometryInput(storeRepP input) {
      const_store<T> values = input ;
      store<T> copy ;
      copy.allocate(values.domain()) ;
      for(int entity : values.domain()) copy[entity] = values[entity] ;
      return copy.Rep() ;
    }

    /// Assemble accepted rule outputs into a grid with the requested cell fields and face patches.
    CPTR<refinedGridData> buildRefinedGrid(fact_db &facts, const std::string &mesh, const RefinementOptions &options) {
      CPTR<refinedGridData> grid = new refinedGridData ;
      readBCfromVOG(mesh, grid->boundary_ids) ;
      store<FineNodes> cellNodes = facts.get_variable("inner_nodes_cell"),
        faceNodes = facts.get_variable("inner_nodes_face"), edgeNodes = facts.get_variable("inner_nodes_edge") ;
      store<vector3d<double>> positions = facts.get_variable("preparedParametricGeometryPos") ;
      int nodeCount = 0, faceCount = 0, cellCount = 0 ;
      createVOGNode(grid->new_pos, cellNodes, faceNodes, edgeNodes, nodeCount, facts, grid->local_nodes, positions) ;

      store<FineFaces> cellFaces = facts.get_variable("fine_faces_cell"), faces = facts.get_variable("fine_faces") ;
      createVOGFace(nodeCount, cellFaces, faces, facts, faceCount, cellCount, grid->new_cl, grid->new_cr,
                    grid->new_face2node, grid->local_faces, grid->local_cells,
                    options.faceHistory ? &recordedFacePatches(*grid) : nullptr) ;

      blackbox<std::vector<std::pair<std::string, entitySet>>> outputTags = facts.get_variable("volTag_blackbox") ;
      grid->volTags = *outputTags ;
      collectCellFields(*grid, facts, options.cellState, options.edgeLengths) ;
      grid->hasFaceHistory = options.faceHistory ;
      return grid ;
    }

    /// Reported rejection preserves grid, state and transfer data; unexpected output failures may abort.
    bool adapt(CPTR<refinedGridData> &grid, rule_db &rules, RefinementState &state,
        storeRepP tags, const std::string &mesh, const RefinementOptions &options,
        const AdaptationOutput &output, std::string &error, MeshQualityReport *qualityReport = nullptr) {
      const std::string casename = mesh.size() > 4 && mesh.substr(mesh.size()-4) == ".vog"
        ? mesh.substr(0, mesh.size()-4) : mesh ;
      error.clear() ;
      if(qualityReport) *qualityReport = MeshQualityReport() ;

      try {
        options.quality.validate() ;
      } catch(const std::exception &e) {
        error = e.what() ;
        return false ;
      }

      if(state.histories != 0 && state.source != mesh) {
        error = "parametric state belongs to another source mesh" ;
        return false ;
      }
      if(options.tagLocation != "cells" && options.tagLocation != "nodes") {
        error = "parametric tag location must be cells or nodes" ;
        return false ;
      }

      // The grid reader consumes its weight store. Keep accepted state available on rejection.
      store<int> weights ;
      storeRepP inputWeights = 0 ;
      if(state.weights != 0) {
        const_store<int> saved = state.weights ;
        weights.allocate(saved.domain()) ;
        for(int cell : saved.domain()) weights[cell] = saved[cell] ;
        inputWeights = weights.Rep() ;
      }

      // Read the original mesh and restore accepted histories.
      fact_db facts ;
      if(!setupFVMGridWithWeightInStore(facts, mesh, inputWeights)) {
        error = "unable to read parametric source grid" ;
        return false ;
      }
      createLowerUpper(facts) ;
      createEdgesPar(facts) ;
      constraint geometry = facts.get_variable("geom_cells") ;
      const entitySet cells = *geometry ;

      const auto matchesRootCount = [&](storeRepP history) {
        if(history == 0) return true ;
        int local[2] = {int(cells.size()), int(history->domain().size())}, global[2] = {0,0} ;
        MPI_Allreduce(local, global, 2, MPI_INT, MPI_SUM, MPI_COMM_WORLD) ;
        return global[0] == global[1] ;
      } ;
      if(!matchesRootCount(state.histories) || (output.parent && !matchesRootCount(output.parent->histories))) {
        error = "parametric history root count differs from source grid" ;
        return false ;
      }

      blackbox<storeRepP> savedHistory ;
      savedHistory.set_entitySet(~EMPTY) ;
      *savedHistory = state.histories ;
      facts.create_fact("parametricHistoryInput", savedHistory) ;

      const storeRepP nodeDisplacements = options.nodeDisplacements != 0
        ? options.nodeDisplacements : state.nodeDisplacements ;
      const storeRepP edgeDisplacements = options.edgeDisplacements != 0
        ? options.edgeDisplacements : state.edgeDisplacements ;
      blackbox<storeRepP> nodeInput, edgeInput ;
      nodeInput.set_entitySet(~EMPTY) ;
      edgeInput.set_entitySet(~EMPTY) ;
      *nodeInput = nodeDisplacements ;
      *edgeInput = edgeDisplacements ;
      facts.create_fact("parametricNodeDisplacementsInput", nodeInput) ;
      facts.create_fact("parametricEdgeDisplacementsInput", edgeInput) ;

      installRefinementOptions(facts, options) ;
      setInputParameter(facts, "parametricHistoryReplay", tags == 0 && output.tagFile.empty() &&
        options.regionFile.empty() && options.sourceFile.empty() && state.histories != 0) ;
      const bool parentOverride = !output.cellParents.empty() && output.parent;
      if(!output.cellParents.empty())
        setInputParameter(facts, "cell2parent_file_par", output.cellParents) ;
      if(parentOverride) {
        blackbox<storeRepP> parent ;
        parent.set_entitySet(~EMPTY) ;
        *parent = output.parent->histories ;
        facts.create_fact("parametricParentHistoryInput", parent) ;
      }

      std::string initialQuery = "initialParametricCell,parametricTopology,parametricInitialError,parametricGeometryPos" ;
      const std::string inputName = options.tagLocation == "nodes" ? "inputTagsData" : "inputCellTagsData" ;
      if(!output.tagFile.empty()) {
        setInputParameter(facts, options.tagLocation == "nodes" ? "tagfile_par" : "cell_tagfile_par", output.tagFile) ;
        initialQuery += ","+inputName ;
      }
      if(!makeQuery(rules, facts, initialQuery)) {
        error = "parametric initialization query failed" ;
        return false ;
      }

      const_store<std::string> initialErrors = facts.get_variable("parametricInitialError") ;
      int localFailure = reportErrors(initialErrors, cells), globalFailure = 0 ;
      MPI_Allreduce(&localFailure, &globalFailure, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD) ;
      if(globalFailure) {
        error = "invalid parametric source geometry or history" ;
        return false ;
      }

      // Explicit inputs let subsequent queries redistribute the validated source state.
      facts.create_fact("preparedParametricCell", facts.get_variable("initialParametricCell")) ;
      facts.create_fact("preparedParametricTopology", facts.get_variable("parametricTopology")) ;
      facts.create_fact("preparedParametricGeometryPos", facts.get_variable("parametricGeometryPos")) ;
      param<bool> sourcePrepared = facts.get_variable("parametricSourcePrepared") ;
      *sourcePrepared = true ;

      // Prepare replay donors from the validated source cells.
      if(parentOverride) {
        if(!makeQuery(rules, facts, "parametricDonorCell,parametricParentError")) {
          error = "parametric parent history query failed" ;
          return false ;
        }

        const_store<std::string> parentErrors = facts.get_variable("parametricParentError") ;
        localFailure = reportErrors(parentErrors, cells) ;
        MPI_Allreduce(&localFailure, &globalFailure, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD) ;
        if(globalFailure) {
          error = "invalid parametric parent history" ;
          return false ;
        }
        facts.create_fact("preparedParametricDonorCell", facts.get_variable("parametricDonorCell")) ;
      }

      if(tags != 0 || !output.tagFile.empty()) {
        blackbox<std::vector<char>> input ;
        input.set_entitySet(~EMPTY) ;
        if(!output.tagFile.empty()) {
          // Give the file reader's singleton values to every entity in the next query.
          blackbox<std::vector<char>> fileTags = facts.get_variable(inputName) ;
          input->swap(*fileTags) ;
        } else {
          const_store<char> marking = tags ;
          input->reserve(marking.domain().size()) ;
          for(int entity : marking.domain()) input->push_back(marking[entity]) ;
        }

        facts.create_fact(inputName, input) ;
        if(!validateTags(rules, facts, cells, inputName, options.tagLocation, error))
          return false ;
      } else {
        store<ParametricRecord> requests ;
        requests.allocate(cells) ;
        facts.create_fact("parametricRequests", requests) ;
      }

      // Balance requests and select the accepted history and requested mesh outputs.
      const bool transferData = output.target == AdaptationOutput::online ;
      std::string query = "parametricAccepted,parametricMeshReport,parametricError" ;
      if(output.target != AdaptationOutput::mesh) query += ",parametricOutputState" ;
      if(output.target != AdaptationOutput::plan) {
        blackbox<std::vector<std::pair<std::string, entitySet>>> volumeTags ;
        volumeTags.set_entitySet(~EMPTY) ;
        if(MPI_rank == 0 || use_parallel_io) {
          const auto file = hdf5OpenFile(mesh.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT) ;
          readVolTags(file, *volumeTags) ;
          hdf5CloseFile(file) ;
        }

        facts.create_fact("volTagInput", volumeTags) ;
        query += ",inner_nodes_cell,inner_nodes_face,inner_nodes_edge,fine_faces_cell,fine_faces,volTag_blackbox" ;
        if(transferData || options.faceHistory) query += ",cell2parentData" ;
        if(!output.cellParents.empty()) query += ",cell2parent_output" ;
        if(options.faceHistory)
          query += ",parametricCellPatchError,parametricFacePatchError,fine_face_patches_cell,fine_face_patches" ;
        if(options.cellState) query += ",fineCellDepth,fineCellChange,planRootFileNumber" ;
        if(options.edgeLengths)
          query += ",fineMaxEdgeLength,fineMaxEdgeLengthXY,balanced_num_fine_cells" ;
        if(options.cellState || options.edgeLengths) query += ",balanced_cell_offset" ;
      }

      // Only accepted proposals publish numbered faces and transfer data.
      if(!makeQuery(rules, facts, query)) {
        error = "parametric adaptation query failed" ;
        return false ;
      }

      const_param<bool> accepted = facts.get_variable("parametricAccepted") ;
      const_param<MeshQualityReport> measured = facts.get_variable("parametricMeshReport") ;
      if(qualityReport) *qualityReport = *measured ;
      if(options.quality.mode != "off" && MPI_rank == 0)
        std::cout << "FVMAdapt quality: " << measured->description(options.quality) << std::endl ;

      if(!*accepted) {
        const_store<std::string> reasons = facts.get_variable("parametricError") ;
        for(int cell : cells)
          if(!reasons[cell].empty())
            std::cerr << "Parametric cell " << cell << ": " << reasons[cell] << std::endl ;
        error = "parametric adaptation rejected; accepted mesh retained" ;
        return false ;
      }

      if(output.target == AdaptationOutput::mesh) {
        grid = buildRefinedGrid(facts, mesh, options) ;
        return true ;
      }

      blackbox<RefinementState> next = facts.get_variable("parametricOutputState") ;
      const auto retainGeometry = [&]() {
        next->nodeDisplacements = options.nodeDisplacements != 0
          ? copyGeometryInput<vector3d<double>>(nodeDisplacements) : state.nodeDisplacements ;
        next->edgeDisplacements = options.edgeDisplacements != 0
          ? copyGeometryInput<std::vector<EdgeDisplacementInput>>(edgeDisplacements) : state.edgeDisplacements ;
      } ;
      if(output.target == AdaptationOutput::plan) {
        retainGeometry() ;
        state = *next ;
        state.source = mesh ;
        return true ;
      }

      if(options.faceHistory) {
        localFailure = 0 ;
        for(const char *name : {"parametricCellPatchError", "parametricFacePatchError"}) {
          const_store<std::string> errors = facts.get_variable(name) ;
          localFailure |= reportErrors(errors, errors.domain()) ;
        }
        MPI_Allreduce(&localFailure, &globalFailure, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD) ;
        if(globalFailure) {
          error = "parametric face patches rejected; accepted mesh retained" ;
          return false ;
        }
      }

      storeRepP cellParents = 0 ;
      if(transferData || options.faceHistory) {
        blackbox<storeRepP> pairs = facts.get_variable("cell2parentData") ;
        cellParents = *pairs ;
      }

      // Construct the accepted mesh before publishing state.
      auto candidate = buildRefinedGrid(facts, mesh, options) ;
      if(options.faceHistory)
        prepareParametricFaceState(*candidate, casename, state.faces, state.histories, next->histories, cellParents) ;

      // Publish the completed mesh and its transfer data.
      retainGeometry() ;
      if(transferData) {
        DataXFER_DB.insertItem("c2p", cellParents) ;
        DataXFER_DB.insertItem("parametricHistory", next->histories) ;
        DataXFER_DB.insertItem("cellweights", next->weights) ;
        for(const auto &entry : {std::make_pair("parametricNodeDisplacements", next->nodeDisplacements),
                                 std::make_pair("parametricEdgeDisplacements", next->edgeDisplacements)}) {
          if(entry.second != 0) DataXFER_DB.insertItem(entry.first, entry.second) ;
          else DataXFER_DB.deleteItem(entry.first) ;
        }
      }

      state = *next ;
      state.source = mesh ;
      grid = candidate ;
      return true ;
    }
  }

  /// Balance refinement requests and retain history without constructing the output mesh.
  bool markParametricPlan(rule_db &rules, RefinementState &state, const std::string &mesh,
      const RefinementOptions &options, const std::string &tagFile, std::string &error) {
    AdaptationOutput output ;
    output.target = AdaptationOutput::plan ;
    output.tagFile = tagFile ;
    auto controls = options ;
    controls.faceHistory = false ;

    CPTR<refinedGridData> unused ;
    return adapt(unused, rules, state, 0, mesh, controls, output, error) ;
  }

  /// Reconstruct a saved refinement plan and write its mesh and optional donor pairs.
  bool writeParametricMesh(rule_db &rules, const RefinementState &state, const RefinementState *parent,
      const RefinementOptions &options, const std::string &output, const std::string &cellParents, std::string &error) {
    if(state.histories == 0) {
      error = "mesh reconstruction requires a saved plan" ;
      return false ;
    }
    if(parent && parent->source != state.source) {
      error = "parent plan belongs to another source mesh" ;
      return false ;
    }

    const RefinementState original ;
    AdaptationOutput files ;
    files.target = AdaptationOutput::mesh ;
    files.parent = parent ? parent : &original ;
    files.cellParents = cellParents ;
    auto controls = options ;
    controls.regionFile.clear() ;
    controls.sourceFile.clear() ;
    controls.faceHistory = false ;

    auto replay = state ;
    CPTR<refinedGridData> grid ;
    if(!adapt(grid, rules, replay, 0, state.source, controls, files, error)) return false ;

    writeVOG(output, grid->new_pos, grid->new_cl, grid->new_cr, grid->new_face2node, grid->boundary_ids, grid->volTags) ;
    return true ;
  }

  /// Apply file-based requests, write the adapted mesh and retain its history.
  bool refineParametricFile(rule_db &rules, RefinementState &state, const std::string &mesh, const RefinementOptions &options,
      const std::string &tagFile, const std::string &output, const std::string &cellParents, std::string &error) {
    AdaptationOutput files ;
    files.target = AdaptationOutput::meshAndPlan ;
    files.tagFile = tagFile ;
    files.cellParents = cellParents ;
    auto controls = options ;
    controls.faceHistory = false ;

    CPTR<refinedGridData> grid ;
    if(!adapt(grid, rules, state, 0, mesh, controls, files, error)) return false ;

    writeVOG(output, grid->new_pos, grid->new_cl, grid->new_cr, grid->new_face2node, grid->boundary_ids, grid->volTags) ;
    return true ;
  }
}

  /// Adapt the solver mesh and publish transfer data after acceptance.
  bool onlineRefineMesh(CPTR<refinedGridData> &grid, rule_db &rules, RefinementState &state,
      storeRepP tags, const std::string &casename, const RefinementOptions &options,
      std::string &error, FVMAdapt::MeshQualityReport *qualityReport) {
    return FVMAdapt::adapt(grid, rules, state, tags, casename+".vog", options, {}, error, qualityReport) ;
  }

  /// Reconstruct an accepted mesh from saved history without applying new requests.
  bool initializeGridFromPlan(CPTR<refinedGridData> &grid, rule_db &rules, RefinementState &state,
      const std::string &casename, const RefinementOptions &options, std::string &error) {
    if(state.histories == 0) {
      error = "mesh reconstruction requires a saved plan" ;
      return false ;
    }

    auto candidate = state ;
    candidate.faces.reset() ;
    auto controls = options ;
    controls.regionFile.clear() ;
    controls.sourceFile.clear() ;

    // Restoring an accepted mesh does not apply proposal limits.
    if(controls.quality.mode == "reject") controls.quality.mode = "report" ;
    if(!onlineRefineMesh(grid, rules, candidate, 0, casename, controls, error)) return false ;
    state = std::move(candidate) ;
    return true ;
  }

  /// Record original face identities before the first adaptation.
  bool recordRefinementBaseFaces(fact_db &facts, rule_db &rules, RefinementState &state,
      const std::string &casename, const RefinementOptions &options, std::string &error) {
    if(!options.faceHistory || state.histories != 0) {
      error = "base face recording requires a fresh face-enabled parametric state" ;
      return false ;
    }

    RefinementState candidate ;
    CPTR<refinedGridData> grid ;
    FVMAdapt::AdaptationOutput output ;
    output.target = FVMAdapt::AdaptationOutput::meshAndPlan ;
    auto baseOptions = options ;
    baseOptions.regionFile.clear() ;
    baseOptions.sourceFile.clear() ;
    if(baseOptions.quality.mode == "reject") baseOptions.quality.mode = "report" ;
    if(!FVMAdapt::adapt(grid, rules, candidate, 0, casename+".vog", baseOptions, output, error))
      return false ;
    candidate.faces = recordBaseParametricFaces(facts, *grid, casename, candidate.histories) ;
    state = std::move(candidate) ;
    return true ;
  }

  /// Reattach recorded faces to the restored cell history.
  void restoreRefinementFaceState(refinedGridData &grid, const std::string &casename, const RefinementState &state) {
    if(grid.hasFaceHistory)
      prepareParametricFaceState(grid, casename, {}, 0, state.histories) ;
  }
}
