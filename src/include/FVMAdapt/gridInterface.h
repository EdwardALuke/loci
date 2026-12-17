//#############################################################################
//#
//# Copyright 2008-2025, Mississippi State University
//#
//# This file is part of the Loci Framework.
//#
//# The Loci Framework is free software: you can redistribute it and/or modify
//# it under the terms of the Lesser GNU General Public License as published by
//# the Free Software Foundation, either version 3 of the License, or
//# (at your option) any later version.
//#
//# The Loci Framework is distributed in the hope that it will be useful,
//# but WITHOUT ANY WARRANTY; without even the implied warranty of
//# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//# Lesser GNU General Public License for more details.
//#
//# You should have received a copy of the Lesser GNU General Public License
//# along with the Loci Framework.  If not, see <http://www.gnu.org/licenses>
//#
//#############################################################################
#ifndef GRID_INTERFACE_H
#define GRID_INTERFACE_H

#include <Loci.h>
#include <FVMAdapt/defines.h>
#include <FVMAdapt/face_history.h>
#include <FVMAdapt/quality.h>
#include <memory>

namespace Loci {
  class FaceRecording ;
  struct FacePatch ;

  /// Net change from the preceding mesh; unknown when loading only a saved plan.
  enum CellChange {
    CELL_UNCHANGED = 0,
    CELL_REFINED = 1,
    CELL_COARSENED = 2,
    CELL_CHANGE_UNKNOWN = 3
  } ;

  /// XYZ offsets from the chord thirds between displaced endpoints, in grid units.
  /// The edge runs from this row's original vertex file ID to otherVertex.
  struct EdgeDisplacementInput {
    int otherVertex = -1 ; ///< Higher original vertex file ID.
    vector3d<double> first{0,0,0}, second{0,0,0} ;
  } ;

  /// Write the other endpoint and its two control offsets.
  inline std::ostream &operator<<(std::ostream &out, const EdgeDisplacementInput &edge) {
    return out << edge.otherVertex << ' ' << edge.first << ' ' << edge.second ;
  }

  /// Read the other endpoint and its two control offsets.
  inline std::istream &operator>>(std::istream &in, EdgeDisplacementInput &edge) {
    return in >> edge.otherVertex >> edge.first >> edge.second ;
  }

  /// Describe edge offsets for Loci containers.
  template<> struct data_schema_traits<EdgeDisplacementInput> {
    typedef IDENTITY_CONVERTER Schema_Converter ;

    static DatatypeP get_type() {
      CompoundDatatypeP type = CompoundFactory(EdgeDisplacementInput()) ;
      LOCI_INSERT_TYPE(type, EdgeDisplacementInput, otherVertex) ;
      LOCI_INSERT_TYPE(type, EdgeDisplacementInput, first) ;
      LOCI_INSERT_TYPE(type, EdgeDisplacementInput, second) ;
      return DatatypeP(type) ;
    }
  } ;

  /// Split modes shared by online adaptation, marker and refine.
  enum class RefinementMode { automatic = 0, planar = 1, isotropic = 2 } ;

  /// Input, geometry and balancing controls for online adaptation.
  struct RefinementOptions {
    // Original geometry and quality.

    /// Optional store<vector3d<double>> of offsets from original node positions.
    /// File rows cover all original nodes; zero entries leave nodes unchanged.
    /// Null retains saved offsets, or means zero on first initialization.
    storeRepP nodeDisplacements = 0 ;

    /// Optional store<vector<EdgeDisplacementInput>>, partitioned in original-node file order.
    /// Rank-ordered contiguous ranges cover all original nodes; empty rows are allowed.
    /// Null retains saved offsets, or means straight edges on first initialization.
    /// Supplied geometry must match saved geometry on replay.
    storeRepP edgeDisplacements = 0 ;
    FVMAdapt::MeshQualityOptions quality ; ///< Optional physical-mesh quality acceptance.

    // Marking inputs.
    std::string sourceFile ; ///< Optional spacing source file; choose this or regionFile.
    std::string regionFile ; ///< Optional XML region, recursively refined using minEdgeLength.
    std::string tagLocation = "cells" ; ///< "cells" or "nodes" of the current mesh, in file order.

    // Split construction and balancing.
    std::string splitFamily = "native" ; ///< "native", "corner", "mixed" (native hex/prism, corner otherwise), or "extruded".

    /// Corner/extruded splits also accept "weighted" and "integrated"; curved pyramid corner splits require "reference".
    std::string centerMethod = "reference" ;
    std::string grading = "vertices" ; ///< Grade shared faces, edges or vertices.
    std::string faceBalance = "none" ; ///< "none", "majority", or "opposite" (also includes majority).
    bool directionalBalance = false ; ///< Native hex/prism balance splits follow active divided-face directions.

    // Split size and direction.
    bool automaticSplit = false ; ///< Choose native hex/prism directions from leaf edge lengths.
    double splitAspectRatio = 2 ; ///< Split only long directions when this ratio is exceeded.

    /// Half-edge cutoff in grid units for tagged and geometric requests; zero disables it.
    /// Uses endpoint lengths, excluding the protected axis; equality permits a split.
    /// Explicit cuts and balancing may refine further.
    double minEdgeLength = 0 ;
    int extrusionAxis = -1 ; ///< -1 for 3D; 0/1/2 protects an X/Y/Z extrusion.

    // Refinement limits.
    int maxDepth = 10 ; ///< Maximum split depth, at most thirty.
    int maxNodes = 1000000 ; ///< Retained tree nodes per original cell.
    int levelDifference = 1 ; ///< Allowed depth difference across the selected contacts.
    int maxRounds = 32 ; ///< Maximum neighbor-grading rounds.
    int refinementLevels = 1 ; ///< Subdivision levels requested by each refine tag; coarsen tags merge one level.

    // Optional outputs.
    bool faceHistory = false ; ///< Record old/new face donors and physical area fractions.
    bool cellState = false ; ///< Return refinementDepth, rootCellFileNumber and cellChange.
    bool edgeLengths = false ; ///< Return maxEdgeLength and maxEdgeLengthXY from leaf edge endpoints.

    /// Set the split family, center method, extrusion axis and automatic direction selection together.
    void setSplitMode(RefinementMode mode) {
      automaticSplit = mode == RefinementMode::automatic ;
      extrusionAxis = mode == RefinementMode::planar ? 2 : -1 ;
      splitFamily = automaticSplit ? "mixed" : mode == RefinementMode::planar ? "extruded" : "corner" ;
      centerMethod = automaticSplit ? "reference" : "weighted" ;
    }
  } ;

  /// Accepted histories and root weights in distributed file order. Keep with the original VOG.
  struct RefinementState {
    storeRepP histories ; ///< store<vector<unsigned char>>: accepted records for original cells.
    storeRepP weights ; ///< store<int>: partition weights for the original cells.
    std::string source ; ///< Original VOG path.
    storeRepP nodeDisplacements = 0 ; ///< Accepted original-node offsets in file order.
    storeRepP edgeDisplacements = 0 ; ///< Accepted original-edge offsets in node file rows.

    /// Installed face state of the accepted mesh, when requested.
    /// Refresh from getFaceState(newFacts) after installing each accepted mesh.
    FaceStateP faces ;
  } ;

  void createVOGNode(store<vector3d<double> > &new_pos,
                     const store<Loci::FineNodes> &inner_nodes_cell,
                     const store<Loci::FineNodes> &inner_nodes_face,
                     const store<Loci::FineNodes> &inner_nodes_edge,
                     int& num_nodes,
                     fact_db & facts,//in global numbering
                     vector<entitySet> & nodes_ptn,
                     const store<vector3d<double> > &pos) ;

  void createVOGFace(int numNodes,
                     const store<Loci::FineFaces> &fine_faces_cell,
                     const store<Loci::FineFaces> &fine_faces,
                     fact_db & facts,
                     int& numFaces,
                     int& ncells,
                     Map& cl,
                     Map& cr,
                     multiMap& face2node,
                     vector<entitySet>& local_faces,
                     vector<entitySet> & local_cells, store<FacePatch> * patches = nullptr) ;


  // Map a store from the parent cells to the child cells of the adapted mesh
  storeRepP mapCellPartitionWeights(storeRepP wptr,
				    storeRepP c2p_ptr,
				    entitySet localcelldom) ;

  class refinedGridData : public Loci::CPTR_type {
  public:
    // global variables that pass data from refinemesh to a solver
    Map new_cl;
    Map new_cr;
    multiMap new_face2node;
    store<vector3d<double> > new_pos;
    vector<entitySet> local_nodes;
    vector<entitySet> local_faces;
    vector<entitySet> local_cells;
    vector<pair<int,string> > boundary_ids;
    vector<pair<string,entitySet> > volTags;

    /// True when cell state was requested, including on ranks with no cells.
    bool hasCellState;

    /// Optional cell-state stores defined on local_cells[MPI_rank].
    store<int> refinementDepth;
    store<int> rootCellFileNumber;
    store<int> cellChange;

    /// True when edge lengths were requested, including on ranks with no cells.
    bool hasEdgeLengths;

    /// Own-edge lengths in new_pos units, defined on local_cells[MPI_rank].
    store<double> maxEdgeLength;
    store<double> maxEdgeLengthXY;

    /// True when face state was requested, including on empty ranks.
    bool hasFaceHistory;
    std::shared_ptr<const FaceState> faceState;

    refinedGridData() : hasCellState(false), hasEdgeLengths(false), hasFaceHistory(false) {}
  private:
    std::shared_ptr<FaceRecording> faceRecording;
    friend struct FaceHistoryAccess;
  } ;

  /// Adapt `store<char>` tags (0 keep, 1 refine, 2 coarsen), retaining geometry across calls.
  /// Rank-ordered contiguous chunks cover the current mesh in file order; store entity IDs are ignored.
  /// Null tags replay history unless a geometric input file is set; geometric requests may accompany tags.
  /// Load the fvmadapt module into rules first. Use the same options on every rank.
  /// A reported rejection returns false without changing grid, state or transfer data. All ranks participate.
  /// The optional report identifies invalid output geometry even when quality limits are off.
  /// Unexpected output failures may abort.
  bool onlineRefineMesh(CPTR<refinedGridData> &grid, rule_db &rules, RefinementState &state,
      storeRepP tags, const std::string &casename, const RefinementOptions &options, std::string &error,
      FVMAdapt::MeshQualityReport *qualityReport = nullptr) ;

  /// Record an installed original mesh before its first adaptation. Collective outside queries.
  /// Initialize state and the faceState fact; leave DataXFER_DB unchanged.
  bool recordRefinementBaseFaces(fact_db &facts, rule_db &rules, RefinementState &state,
      const std::string &casename, const RefinementOptions &options, std::string &error) ;

  /// Rebind restored face patches and connectivity to the accepted parametric history.
  void restoreRefinementFaceState(refinedGridData &grid, const std::string &casename, const RefinementState &state) ;

  /// Replay state.histories without marking. Request files and preceding face donors are ignored.
  /// Quality mode "reject" is treated as "report" when replaying accepted history.
  /// Load a saved plan into state first; all ranks participate. Rejection leaves state and grid unchanged.
  bool initializeGridFromPlan(CPTR<refinedGridData> &grid, rule_db &rules, RefinementState &state,
      const std::string &casename, const RefinementOptions &options, std::string &error) ;

  storeRepP getC2PGlobal(fact_db &facts) ;

  /// Install the mesh and requested cell and face information in the new fact database.
  bool setupFVMGridFromContainer(fact_db &facts, refinedGridData &grid,
                                storeRepP cellwts = 0) ;

  // Holds Data Structures for processning AMR interpolation
  class AMRrefinementMapping {
  public:
    entitySet geom_cells_local ;
    entitySet geom_cells_global ;
    Map l2g ;
    // parent cell numbers
    store<int> parent ;
    // local numbering of parent to child mapping in local numbering
    // for scattering communication
    multiStore<int> parent2child_l ;
    // List of refined parent cells
    entitySet refinedCells ;
    // Allocation set for gradient input gather
    entitySet gradAccessSet ;
    // Communication schedule needed to compute gradients of parent nodes
    gatherCommSchedule gradientComm ;
    // stencils for computing gradient of parent cell data
    multiStore<int> gradCellStencil ;
    // weights for computing graidents from stencil
    multiStore<vector3d<double> > stencilWeights ;
    // deltas used to compute stencil
    multiStore<vector3d<double> > grad_dvs ;
    // Vectors from parent centroid to cell centroids
    multiStore<vector3d<double> > child_dvs ;
    // Communication schedule gathering refined cells to parent processor
    gatherCommSchedule  refineCellComm ;
    // child -> local numbering of parent data
    vector<pair<int,int> > c2lp ;
    // Set of child cells that have direct mapping to parents
    entitySet directMapCells ;
    // Communicationschedule gathering parent cell data to children
    gatherCommSchedule directMapComm ;
    // Weights for volume weighted average for coarsened cells
    vector<double>  directWeights ;
    void setupRefinementMapping(const store<pair<int,int> > &c2pg,
                                const store<double> &volw,
                                multiStore<int> &gradCells,
                                multiStore<vector3d<double> > &deltas,
                                const_store<vector3d<double> > &cell_center,
                                const_store<double> &vol,
                                fact_db &facts) ;
    template<class T>
    void interpolateData(storeVec<T> &parent_data,
                         storeVec<T> &child_data,
                         double limstop = 1.0) const {
      //########################################################################
      //
      // First interpolate to cells that resulted from splitting parent cells
      //
      // Step 1, compute gradients using parent data for parents that form
      // split cells
      // Step 2, compute limiter for these gradients
      // Step 3, compute limited second order interpolation to child cells
      // Step 4, distribute second order reconstruction from parent to child
      //         cells
      // Step 5, collect direct mapped cells and use volume averaging to
      //         interpolate from many parents to child for coarsened cells
      // Note, if the variables given are conservative, the extrapolation is
      // conservative
      //
      const int vs = parent_data.vecSize() ;
      // gather parent data needed to compute parent gradients
      storeVec<T> grad_data ;
      gradientComm.gatherData(grad_data,parent_data) ;

      storeVec<T> refineCell_data ;
      refineCell_data.setVecSize(vs) ;
      int refcells = refinedCells.size() ;
#ifdef DEBUG
      Loci::debugout  << "#refcells interpolations = " << refcells << endl ;
#endif
      entitySet refineCellDomain ;
      if(refcells>0)
        refineCellDomain = interval(0,refcells-1) ;
      refineCell_data.allocate(refineCellDomain) ;
      int vsz = parent_data.vecSize() ;
      FORALL(parent.domain(),ii) {
        // get stencil size
        const int ssz = gradCellStencil.vec_size(ii) ;
        int parent_id = parent[ii] ;
        for(int k=0;k<vsz;++k) { // loop over vector
          // Compute gradient
          vector3d<double> gradk(0,0,0) ;
          T Xcc = parent_data[parent_id][k] ;
          T max_val = Xcc ;
          T min_val = max_val ;
          for(int j=0;j<ssz;++j) {
            const int cc = gradCellStencil[ii][j] ;
            T val = grad_data[cc][k] ;
            max_val = max(max_val,val) ;
            min_val = min(min_val,val) ;
            gradk += stencilWeights[ii][j]*(val-Xcc) ;
          }
          T limi = limstop ;
          // Apply limiter to source points
          for(int j=0;j<ssz;++j) {
            T qdif = dot(gradk,grad_dvs[ii][j]) ;
            if(qdif > 0)
              limi = min(limi,(max_val-Xcc)/(qdif+1e-100)) ;
            if(qdif < 0)
              limi = min(limi,(min_val-Xcc)/(qdif-1e-100)) ;
          }
          // Apply limiter to target points
          for(int j=0;j<child_dvs.vec_size(ii);++j) {
            T qdif =  dot(vector3d<double>(gradk),
                          child_dvs[ii][j]) ;
            if(qdif > 0)
              limi = min(limi,(max_val-Xcc)/(qdif+1e-100)) ;
            if(qdif < 0)
              limi = min(limi,(min_val-Xcc)/(qdif-1e-100)) ;
          }

          // reduce gradient by limiter factor
          gradk *= limi ;
          // compute child cell values
          for(int j=0;j<child_dvs.vec_size(ii);++j) {
            T val = Xcc + dot(vector3d<double>(gradk),
                              child_dvs[ii][j]) ;
            refineCell_data[parent2child_l[ii][j]][k] = val ;
          }
        }
      } ENDFORALL ;

      storeVec<T> child_tmp ;
      child_tmp.setVecSize(child_data.vecSize()) ;
      child_tmp.allocate(geom_cells_global) ;

      refineCellComm.scatterData(refineCell_data,child_tmp) ;


      // direct map cells with averaging for coarse cells
      storeVec<T> mapCell_data ;
      directMapComm.gatherData(mapCell_data,parent_data) ;
      for(size_t i=0;i<c2lp.size();++i) {
        int child = c2lp[i].first ;
        double w = directWeights[i] ;
        for(int k=0;k<vs;++k)
          child_tmp[child][k] = w*mapCell_data[c2lp[i].second][k] ;
        size_t j = i+1 ;
        for(;j<c2lp.size()&&child == c2lp[j].first;++j) {
          double w = directWeights[j] ;
          for(int k=0;k<vs;++k)
            child_tmp[child][k] +=  w*mapCell_data[c2lp[j].second][k] ;
        }
        int cnt = j-i ;
        i+= cnt-1 ;
      }
      FORALL(geom_cells_local,ii) {
        child_data[ii] = child_tmp[l2g[ii]] ;
      } ENDFORALL ;
    }

    template<class T>
    void interpolateData(store<T> &parent_data,
                         store<T> &child_data,
                         double limstop = 1.0) const {
      //########################################################################
      //
      // First interpolate to cells that resulted from splitting parent cells
      //
      // Step 1, compute gradients using parent data for parents that form
      // split cells
      // Step 2, compute limiter for these gradients
      // Step 3, compute limited second order interpolation to child cells
      // Step 4, distribute second order reconstruction from parent to child
      //         cells
      // Step 5, collect direct mapped cells and use volume averaging to
      //         interpolate from many parents to child for coarsened cells
      // Note, if the variables given are conservative, the extrapolation is
      // conservative
      //
      // gather parent data needed to compute parent gradients
      store<T> grad_data ;
      gradientComm.gatherData(grad_data,parent_data) ;

      store<T> refineCell_data ;
      int refcells = refinedCells.size() ;
#ifdef DEBUG
      Loci::debugout  << "#refcells interpolations = " << refcells << endl ;
#endif
      entitySet refineCellDomain ;
      if(refcells>0)
        refineCellDomain = interval(0,refcells-1) ;
      refineCell_data.allocate(refineCellDomain) ;
      FORALL(parent.domain(),ii) {
        // get stencil size
        const int ssz = gradCellStencil.vec_size(ii) ;
        // Compute gradient
        vector3d<double> gradk(0,0,0) ;
        T Xcc = parent_data[parent[ii]] ;
        T max_val = Xcc ;
        T min_val = max_val ;
        for(int j=0;j<ssz;++j) {
          const int cc = gradCellStencil[ii][j] ;
          T val = grad_data[cc] ;
          max_val = max(max_val,val) ;
          min_val = min(min_val,val) ;
          gradk += stencilWeights[ii][j]*(val-Xcc) ;
        }

        T limi = limstop ;
        // Apply limiter to source points
        for(int j=0;j<ssz;++j) {
          T qdif = dot(gradk,grad_dvs[ii][j]) ;
          if(qdif > 0)
            limi = min(limi,(max_val-Xcc)/(qdif+1e-100)) ;
          if(qdif < 0)
            limi = min(limi,(min_val-Xcc)/(qdif-1e-100)) ;
        }
        // Apply limiter to target points
        for(int j=0;j<child_dvs.vec_size(ii);++j) {
          T qdif =  dot(vector3d<double>(gradk),
                        child_dvs[ii][j]) ;
          if(qdif > 0)
            limi = min(limi,(max_val-Xcc)/(qdif+1e-100)) ;
          if(qdif < 0)
            limi = min(limi,(min_val-Xcc)/(qdif-1e-100)) ;
        }

        // reduce gradient by limiter factor
        gradk *= limi ;
        // compute child cell values
        for(int j=0;j<child_dvs.vec_size(ii);++j) {
          T val = Xcc + dot(vector3d<double>(gradk),
                            child_dvs[ii][j]) ;
          refineCell_data[parent2child_l[ii][j]] = val ;
        }
      } ENDFORALL ;

      store<T> child_tmp ;
      child_tmp.allocate(geom_cells_global) ;
      refineCellComm.scatterData(refineCell_data,child_tmp) ;


      // direct map cells with averaging for coarse cells
      store<T> mapCell_data ;
      directMapComm.gatherData(mapCell_data,parent_data) ;
      for(size_t i=0;i<c2lp.size();++i) {
        int child = c2lp[i].first ;
        double w = directWeights[i] ;
        child_tmp[child] = w*mapCell_data[c2lp[i].second] ;
        size_t j = i+1 ;
        for(;j<c2lp.size()&&child == c2lp[j].first;++j) {
          double w = directWeights[j] ;
          child_tmp[child] +=  w*mapCell_data[c2lp[j].second] ;
        }
        int cnt = j-i ;
        i+= cnt-1 ;
      }
      FORALL(geom_cells_local,ii) {
        child_data[ii] = child_tmp[l2g[ii]] ;
      } ENDFORALL ;
    }

    template<class T>
    void interpolateData(store<vector3d<T> > &parent_data,
                         store<vector3d<T> > &child_data,
                         double limstop = 1.0) const {
      //########################################################################
      //
      // First interpolate to cells that resulted from splitting parent cells
      //
      // Step 1, compute gradients using parent data for parents that form
      // split cells
      // Step 2, compute limiter for these gradients
      // Step 3, compute limited second order interpolation to child cells
      // Step 4, distribute second order reconstruction from parent to child
      //         cells
      // Step 5, collect direct mapped cells and use volume averaging to
      //         interpolate from many parents to child for coarsened cells
      // Note, if the variables given are conservative, the extrapolation is
      // conservative
      //
      // gather parent data needed to compute parent gradients
      store<vector3d<T> > grad_data ;
      gradientComm.gatherData(grad_data,parent_data) ;

      store<vector3d<T> > refineCell_data ;
      int refcells = refinedCells.size() ;
#ifdef DEBUG
      Loci::debugout  << "#refcells interpolations = " << refcells << endl ;
#endif
      entitySet refineCellDomain ;
      if(refcells>0)
        refineCellDomain = interval(0,refcells-1) ;
      refineCell_data.allocate(refineCellDomain) ;
      FORALL(parent.domain(),ii) {
        // get stencil size
        const int ssz = gradCellStencil.vec_size(ii) ;
        // Compute gradient
        vector3d<double> gradkx(0,0,0) ;
        vector3d<double> gradky(0,0,0) ;
        vector3d<double> gradkz(0,0,0) ;
        vector3d<T> Xcc = parent_data[parent[ii]] ;
        vector3d<T> max_val = Xcc ;
        vector3d<T> min_val = max_val ;
        for(int j=0;j<ssz;++j) {
          const int cc = gradCellStencil[ii][j] ;
          vector3d<T> val = grad_data[cc] ;
          max_val.x = max(max_val.x,val.x) ;
          max_val.y = max(max_val.y,val.y) ;
          max_val.z = max(max_val.z,val.z) ;
          min_val.x = min(min_val.x,val.x) ;
          min_val.y = min(min_val.y,val.y) ;
          min_val.z = min(min_val.z,val.z) ;
          gradkx += stencilWeights[ii][j]*(val.x-Xcc.x) ;
          gradky += stencilWeights[ii][j]*(val.y-Xcc.y) ;
          gradkz += stencilWeights[ii][j]*(val.z-Xcc.z) ;
        }

        T limi = limstop ;
        // Apply limiter to source points
        for(int j=0;j<ssz;++j) {
          T qdifx = dot(gradkx,grad_dvs[ii][j]) ;
          if(qdifx > 0)
            limi = min(limi,(max_val.x-Xcc.x)/(qdifx+1e-100)) ;
          if(qdifx < 0)
            limi = min(limi,(min_val.x-Xcc.x)/(qdifx-1e-100)) ;
          T qdify = dot(gradky,grad_dvs[ii][j]) ;
          if(qdify > 0)
            limi = min(limi,(max_val.y-Xcc.y)/(qdify+1e-100)) ;
          if(qdify < 0)
            limi = min(limi,(min_val.y-Xcc.y)/(qdify-1e-100)) ;
          T qdifz = dot(gradkz,grad_dvs[ii][j]) ;
          if(qdifz > 0)
            limi = min(limi,(max_val.z-Xcc.z)/(qdifz+1e-100)) ;
          if(qdifz < 0)
            limi = min(limi,(min_val.z-Xcc.z)/(qdifz-1e-100)) ;
        }
        // Apply limiter to target points
        for(int j=0;j<child_dvs.vec_size(ii);++j) {
          T qdifx =  dot(vector3d<double>(gradkx),
                        child_dvs[ii][j]) ;
          if(qdifx > 0)
            limi = min(limi,(max_val.x-Xcc.x)/(qdifx+1e-100)) ;
          if(qdifx < 0)
            limi = min(limi,(min_val.x-Xcc.x)/(qdifx-1e-100)) ;
          T qdify =  dot(vector3d<double>(gradky),
                        child_dvs[ii][j]) ;
          if(qdify > 0)
            limi = min(limi,(max_val.y-Xcc.y)/(qdify+1e-100)) ;
          if(qdify < 0)
            limi = min(limi,(min_val.y-Xcc.y)/(qdify-1e-100)) ;
          T qdifz =  dot(vector3d<double>(gradkz),
                        child_dvs[ii][j]) ;
          if(qdifz > 0)
            limi = min(limi,(max_val.z-Xcc.z)/(qdifz+1e-100)) ;
          if(qdifz < 0)
            limi = min(limi,(min_val.z-Xcc.z)/(qdifz-1e-100)) ;
        }

        // reduce gradient by limiter factor
        gradkx *= limi ;
        gradky *= limi ;
        gradkz *= limi ;
        // compute child cell values
        for(int j=0;j<child_dvs.vec_size(ii);++j) {
          T valx = Xcc.x + dot(vector3d<double>(gradkx),
                               child_dvs[ii][j]) ;
          T valy = Xcc.y + dot(vector3d<double>(gradky),
                               child_dvs[ii][j]) ;
          T valz = Xcc.z + dot(vector3d<double>(gradkz),
                               child_dvs[ii][j]) ;
          refineCell_data[parent2child_l[ii][j]] = vector3d<T>(valx,valy,valz) ;
        }
      } ENDFORALL ;

      store<vector3d<T> > child_tmp ;
      child_tmp.allocate(geom_cells_global) ;
      refineCellComm.scatterData(refineCell_data,child_tmp) ;


      // direct map cells with averaging for coarse cells
      store<vector3d<T> > mapCell_data ;
      directMapComm.gatherData(mapCell_data,parent_data) ;
      for(size_t i=0;i<c2lp.size();++i) {
        int child = c2lp[i].first ;
        double w = directWeights[i] ;
        child_tmp[child] = w*mapCell_data[c2lp[i].second] ;
        size_t j = i+1 ;
        for(;j<c2lp.size()&&child == c2lp[j].first;++j) {
          double w = directWeights[j] ;
          child_tmp[child] +=  w*mapCell_data[c2lp[j].second] ;
        }
        int cnt = j-i ;
        i+= cnt-1 ;
      }
      FORALL(geom_cells_local,ii) {
        child_data[ii] = child_tmp[l2g[ii]] ;
      } ENDFORALL ;
    }
  } ;

  class AMRinterpolation {
  private:
    std::shared_ptr<AMRrefinementMapping> interpolator ;
  public:
    void setupRefinementMapping(const store<pair<int,int> > &c2pg,
                                const store<double> &volw,
                                multiStore<int> &gradCells,
                                multiStore<vector3d<double> > &deltas,
                                const_store<vector3d<double> > &cell_center,
                                const_store<double> &vol,
                                fact_db &facts) {
      interpolator = std::make_shared<AMRrefinementMapping>() ;
      interpolator->setupRefinementMapping(c2pg,volw,gradCells,deltas,
                                           cell_center,vol,facts) ;
    }
    entitySet getOutputAllocate() const { return interpolator->geom_cells_global; }
    template<class T>
    void interpolateData(storeVec<T> &parent_data,
                         storeVec<T> &child_data,
                         double limstop=1.0) const {
      interpolator->interpolateData(parent_data,child_data,limstop) ;
    }
    template<class T>
    void interpolateData(store<T> &parent_data,
                         store<T> &child_data,
                         double limstop=1.0) const {
      interpolator->interpolateData(parent_data,child_data,limstop) ;
    }
    template<class T>
    void interpolateData(store<vector3d<T> > &parent_data,
                         store<vector3d<T> > &child_data,
                         double limstop=1.0) const {
      interpolator->interpolateData(parent_data,child_data,limstop) ;
    }
  } ;

}
#endif
