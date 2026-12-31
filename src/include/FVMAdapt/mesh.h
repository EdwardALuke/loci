//#############################################################################
//#
//# Copyright 2008-2026, Mississippi State University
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

#ifndef LOCI_FVMADAPT_MESH_H
#define LOCI_FVMADAPT_MESH_H

#include "cell_boundary.h"
#include "parametric/refinement_record.h"

#include <map>
#include <string>

namespace Loci {
namespace FVMAdapt {

  // Source geometry and connectivity.

  /// Source-cell admission, preserving nonzero edges and faces when boundary derivatives are singular.
  bool validParametricSource(const CornerMap &geometry, JacobianCheckLimits limits = {}) ;

  /// Two cubic controls per edge, ordered by increasing vertex ID. Empty rows mean straight edges.
  /// An empty table leaves saved source curves unchanged.
  using ParametricEdgeControls = std::vector<std::vector<Point>> ;

  /// Borrowed cubic source edges in reference-element order; the map owns their lifetime.
  struct CubicEdgeView {
    const CubicEdgeUse *data = nullptr ;
    std::size_t size = 0 ;

    const CubicEdgeUse &operator[](std::size_t i) const { return data[i] ; }
  } ;

  /// Empty for maps other than cubic tet, prism, pyramid and hex source geometry.
  CubicEdgeView parametricCubicEdges(const GeometryMap &geometry) ;

  /// Original vertex positions from the stored corners or cubic edge endpoints.
  std::vector<Point> parametricSourceCorners(const CellTopology &topology, const GeometryMap &geometry) ;

  /// Construct a cubic standard volume; return null when every edge is straight.
  std::shared_ptr<const GeometryMap> parametricCubicGeometry(const CellTopology &topology, const std::vector<Point> &corners,
      const ParametricEdgeControls &controls) ;

  /// Accepted canonical controls; exactly linear edges have empty rows.
  ParametricEdgeControls parametricSourceEdgeControls(const CellTopology &topology, const GeometryMap &geometry) ;

  /// Check original corners, a complete control table when supplied, and source validity.
  void checkParametricSource(const CellTopology &topology, const std::vector<Point> &corners, const GeometryMap &geometry,
      const ParametricEdgeControls &controls = {}, JacobianCheckLimits limits = {}) ;

  /// Compare complete accepted corner or cubic source geometry in reference order.
  bool sameParametricSource(const GeometryMap &first, const GeometryMap &second) ;

  /// Recover a standard element or a closed polygon shell from outward face loops.
  CellTopology parametricCellTopology(EntityId cell, const std::vector<EntityId> &faces,
      const std::vector<std::vector<EntityId>> &outwardFaces,
      const std::vector<EntityId> &edges, const std::vector<std::array<EntityId, 2>> &edgeEnds) ;

  /// Original IDs and either a standard shape or explicit face/edge connectivity. IDs fit nonnegative int.
  std::vector<int> encodeParametricTopology(const CellTopology &topology) ;

  CellTopology decodeParametricTopology(const std::vector<int> &record) ;

  // Saved history.

  /// Serialized accepted history or persistent refinement requests.
  typedef std::vector<unsigned char> ParametricRecord ;

  /// Module bounds: depth in [0,30], positive retained-node count, 64 MiB per root.
  HistoryLimits parametricHistoryLimits(int maxDepth, int maxNodes) ;

  /// Serialize accepted geometry and retained native split constructions.
  std::vector<unsigned char> encodeParametricHistory(const AffineSubdivision &history) ;

  /// Restore accepted native placements and geometry records; physical validity is assessed separately.
  AffineSubdivision decodeParametricHistory(const std::vector<unsigned char> &record, HistoryLimits limits = {}) ;

  /// Build or load a native cell, verifying its original geometry and identity.
  AffineSubdivision makeParametricHistory(const CellTopology &topology, const std::vector<Point> &corners,
      const ParametricRecord &record, HistoryLimits limits = {}, const ParametricEdgeControls &controls = {}) ;

  /// Initialize an empty record, or verify a saved history against the original native geometry.
  std::vector<unsigned char> initialParametricHistory(const CellTopology &topology, const std::vector<Point> &corners,
      const std::vector<unsigned char> &record, HistoryLimits limits = {}, const ParametricEdgeControls &controls = {}) ;

  // Change requests.

  /// Explicit native cut, family-specific isotropic refinement, or complete-family merge.
  enum class ParametricAction { split, isotropic, coarsen } ;

  /// An edit identified independently of storage indices; split is used only for action == split.
  struct ParametricRequest {
    CellKey cell ;
    SplitOperation split ;
    ParametricAction action = ParametricAction::split ;
  } ;

  /// A request resolved against one accepted history snapshot.
  struct ParametricLeafRequest {
    TreeNodeId cell ;
    SplitOperation split ;
    ParametricAction action = ParametricAction::split ;
  } ;

  /// Empty bytes mean no requests. Duplicate or inactive cell keys reject; split validity is checked when applied.
  std::vector<unsigned char> encodeParametricRequests(
    const RefinementHistory &history, const std::vector<ParametricRequest> &requests) ;

  /// Convenience overload for the native isotropic pattern of each named cell.
  std::vector<unsigned char> encodeParametricRequests(const RefinementHistory &history, const std::vector<CellKey> &cells) ;

  std::vector<ParametricLeafRequest> decodeParametricRequests(
    const std::vector<unsigned char> &record, const RefinementHistory &history) ;

  // Balancing.

  NeighborGrading parametricGrading(const std::string &name) ;

  /// Native midpoint grading split. axis == -1 refines in 3D; 0/1/2 preserves a straight X/Y/Z extrusion.
  /// Extrusion mode requires hexes or prisms with matching end faces and no transverse shear.
  SplitOperation parametricGradingSplit(const GeometryMap &root, int axis) ;

  /// Also require every active child to span the original extrusion thickness.
  SplitOperation parametricGradingSplit(const AffineSubdivision &history, int axis) ;

  /// Compact edge-interval records exchanged on original edges.
  typedef std::vector<std::vector<int>> ParametricTrace ;

  /// Borrow an eight-field edge interval; the original row must outlive this view.
  class EdgeTraceRow {
    const std::vector<int> &row_ ;

  public:
    explicit EdgeTraceRow(const std::vector<int> &row) : row_(row) {}

    int edge() const { return row_[0] ; }

    int rootCell() const { return row_.at(1) ; }

    int leafIndex() const { return row_[2] ; }

    int depth() const { return row_[3] ; }

    Fraction lower() const { return Fraction(row_[4], row_[5]) ; }

    Fraction upper() const { return Fraction(row_[6], row_[7]) ; }
  } ;

  /// A leaf refinement request (face == -1), or one actively divided cell-local face.
  /// Leaf indices follow leafIds(); root is the original cell file number.
  struct FaceBalanceRequest {
    int root, leaf, face ;
    unsigned directions = 0 ; ///< Optional leaf-local X/Y/Z bits; prism X/Y select the whole base.

    bool operator==(const FaceBalanceRequest &other) const {
      return root == other.root && leaf == other.leaf && face == other.face && directions == other.directions ;
    }
  } ;

  /// Active leaf faces covered by multiple neighboring pieces, locally or across an original face.
  /// When requested, also identify the directions divided on each face.
  std::vector<FaceBalanceRequest> parametricDividedFaces(
    const CellTopology &topology, const AffineSubdivision &history, bool directions = false) ;

  std::vector<FaceBalanceRequest> parametricDividedFaces(EntityId face, const CellTopology &leftTopology,
    const AffineSubdivision &leftHistory,
      const CellTopology &rightTopology, const AffineSubdivision &rightHistory, bool directions = false) ;

  /// A leaf touching an original face only along an edge or at a point.
  struct NativeFaceContact {
    int leaf ;
    std::vector<ReferencePoint> points ;
  } ;

  /// Native coverage and leaf metadata for one shared-face query. No geometry is retained.
  struct NativeFaceData {
    std::vector<BoundaryUse> cover ;
    std::vector<int> depths ;
    std::vector<Shape> shapes ;
    std::vector<NativeFaceContact> contacts ;
  } ;

  /// Leaf faces and contacts in the original face's shared coordinates.
  NativeFaceData nativeFaceCoverage(EntityId face, const CellTopology &, const AffineSubdivision &) ;

  /// Include leaf depths and shapes for neighbor grading.
  NativeFaceData nativeFaceData(EntityId face, const CellTopology &, const AffineSubdivision &) ;

  /// Match leaf faces and keep split points from incident leaf edges.
  std::vector<BoundaryMatch> matchNativeFaces(EntityId face, const CellTopology &left,
      const NativeFaceData &first, const NativeFaceData &second) ;

  /// Results shared by the local grading and original-edge/vertex rules.
  struct LocalCellQueries {
    std::vector<int> requests ;
    std::vector<std::vector<int>> edges ;
    std::vector<std::array<int, 3>> vertices ; ///< [original vertex ID, leaf index, depth].
  } ;

  LocalCellQueries parametricLocalQueries(const CellTopology &, const AffineSubdivision &,
                                        unsigned difference, NeighborGrading) ;

  /// Indices in history().leafIds() requiring a split within one original cell.
  std::vector<int> parametricLocalRequests(const CellTopology &topology, const AffineSubdivision &history,
      unsigned difference, NeighborGrading grading) ;

  /// Leaf refinement requests (face == -1) for unequal levels across a shared face.
  /// divisions or directions also appends divided leaf faces from the same matched cover.
  /// matchedFaces optionally retains the common divisions for output after grading converges.
  std::vector<FaceBalanceRequest> parametricFaceRequests(EntityId face, const CellTopology &left,
    const AffineSubdivision &leftHistory,
      const CellTopology &right, const AffineSubdivision &rightHistory, unsigned difference, NeighborGrading grading,
      bool divisions = false, bool directions = false, std::vector<BoundaryMatch> *matchedFaces = nullptr) ;

  /// Match native face descriptions from either compact or general cell histories.
  std::vector<FaceBalanceRequest> parametricFaceRequests(EntityId face, const CellTopology &left,
    const NativeFaceData &leftFace,
      const CellTopology &right, const NativeFaceData &rightFace, unsigned difference, NeighborGrading grading,
      bool divisions = false, bool directions = false, std::vector<BoundaryMatch> *matchedFaces = nullptr) ;

  /// Rows [edge ID, cell ID, leaf index, depth, lower numerator/denominator, upper numerator/denominator].
  ParametricTrace parametricEdgeTrace(const CellTopology &topology, const AffineSubdivision &history) ;

  std::vector<int> parametricEdgeRequests(EntityId root, const ParametricTrace &trace,
      unsigned difference, NeighborGrading grading) ;

  /// Maximum touching leaf depth at each original vertex, in native vertex order.
  std::vector<int> parametricVertexDepths(const CellTopology &topology, const AffineSubdivision &history) ;

  std::vector<int> parametricVertexRequests(const CellTopology &topology, const AffineSubdivision &history,
      const std::map<EntityId, int> &depths, unsigned difference) ;

  // Mesh output.

  /// An emitted polygon, oriented from left to right; cell indices use history().leafIds().
  /// right == -1 denotes an original boundary; the caller supplies its boundary tag.
  struct ParametricFace {
    std::vector<VertexKey> vertices ;
    int left, right ;
  } ;

  /// Sorted distinct node keys and face rows [left leaf, right leaf, node indices...].
  /// Only points used by the emitted faces are retained.
  struct IndexedMeshFaces {
    std::vector<VertexKey> nodes ;
    std::vector<std::vector<int>> faces ;

    /// One per node: root-cell coordinates for interior faces, canonical face coordinates for shared faces.
    std::vector<ReferencePoint> coordinates ;
  } ;

  /// Sorted unique nodes owned by the original cell or face, including matching-cut intersections.
  std::vector<VertexKey> parametricCellNodes(const CellTopology &topology, const AffineSubdivision &history) ;

  std::vector<VertexKey> parametricFaceNodes(EntityId face, const CellTopology &left,
      const AffineSubdivision &leftHistory, const CellTopology *right = nullptr,
      const AffineSubdivision *rightHistory = nullptr) ;

  /// Indexed interior polygons in the same order as parametricCellFaces().
  IndexedMeshFaces indexedCellFaces(const CellTopology &, const AffineSubdivision &,
                                   const std::vector<VertexKey> &boundaryNodes) ;

  /// Indexed common original-face polygons, including agreed original-edge points.
  IndexedMeshFaces indexedFacePieces(EntityId face, const CellTopology &left,
      const AffineSubdivision &leftHistory, const std::vector<VertexKey> &edgeNodes,
      const CellTopology *right = nullptr, const AffineSubdivision *rightHistory = nullptr) ;

  /// Complete retained interior-face divisions with agreed original-edge points.
  IndexedMeshFaces indexedFacePieces(EntityId face, const CellTopology &left, const CellTopology &right,
      const std::vector<BoundaryMatch> &divisions, const std::vector<VertexKey> &edgeNodes) ;

  /// Complete accepted divisions on a boundary or shared original face.
  IndexedMeshFaces indexedFacePieces(EntityId face, const CellTopology &left,
      const std::vector<BoundaryMatch> &divisions, const std::vector<VertexKey> &edgeNodes,
      const CellTopology *right = nullptr) ;

  /// Complete compact shared rectangles; arbitrary supplied points use exact polygon completion.
  IndexedMeshFaces indexedFacePieces(EntityId face, const CellTopology &left,
      std::vector<GridRectangle> divisions, const std::vector<VertexKey> &edgeNodes,
      const CellTopology *right = nullptr) ;

  /// Interior polygons; supply agreed original face and edge nodes.
  std::vector<ParametricFace> parametricCellFaces(const CellTopology &topology,
      const AffineSubdivision &history, const std::vector<VertexKey> &boundaryNodes) ;

  /// Common original-face polygons; supply agreed original edge nodes.
  std::vector<ParametricFace> parametricFacePieces(EntityId face, const CellTopology &left,
      const AffineSubdivision &leftHistory, const std::vector<VertexKey> &edgeNodes,
      const CellTopology *right = nullptr, const AffineSubdivision *rightHistory = nullptr) ;

}
}

#endif
