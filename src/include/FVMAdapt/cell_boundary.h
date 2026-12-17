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

#ifndef LOCI_FVMADAPT_CELL_BOUNDARY_H
#define LOCI_FVMADAPT_CELL_BOUNDARY_H

#include "parametric/boundary_partition.h"
#include "parametric/entity_identity.h"
#include "parametric/affine_subdivision.h"

#include <cstdint>
#include <optional>

namespace Loci {
namespace FVMAdapt {

  /// Neighbor contacts that require a bounded difference in refinement depth.
  enum class NeighborGrading { faces, edges, vertices } ;

  /// Original topology and a subdivision built through validated local split operations.
  struct CellPartition {
    CellTopology topology ;
    AffineSubdivision subdivision ;
  } ;

  /// A native boundary of one leaf; root indexes the inputs and leaf is its subdivision node ID.
  struct LeafUse {
    unsigned root ;
    TreeNodeId leaf ;
    unsigned boundary ;
  } ;

  /// Face vertices in an incident root's coordinates, in the shared face's vertex order.
  /// reversed requests the opposite loop direction for this leaf's outward boundary.
  struct FaceSide {
    LeafUse cell ;
    std::vector<ReferencePoint> points ;
    bool reversed ;
  } ;

  /// One emitted face piece; one or two incident leaves use the same vertex keys.
  /// A single side means the boundary of the supplied collection, not a physical boundary label.
  struct CellFace {
    std::vector<VertexKey> vertices ;
    std::vector<FaceSide> sides ;
  } ;

  /// A face index and its direction in a leaf's outward boundary.
  struct FaceReference {
    std::size_t face ;
    bool reversed ;
  } ;

  /// Assembled faces for one leaf; indices refer to CellBoundaries::faces.
  struct LeafBoundary {
    unsigned root ;
    TreeNodeId leaf ;
    std::vector<FaceReference> faces ;
  } ;

  /// Limits on output faces and the sum of their vertex counts.
  struct BoundaryLimits {
    std::size_t faces, vertices ;
  } ;

  /// Local connectivity only; geometry maps and original subdivisions remain caller-owned.
  struct CellBoundaries {
    std::vector<CellFace> faces ;
    std::vector<LeafBoundary> leaves ;
  } ;

  /// A leaf's interval on one original edge, including point-only contacts.
  struct CellEdgeContact {
    unsigned edge, leaf ;
    Fraction lower, upper ;
  } ;

  /// Local neighbor groups and original-boundary contacts in history().leafIds() order.
  struct CellConnections {
    std::vector<std::vector<unsigned>> neighbors ;
    std::vector<CellEdgeContact> edges ;
    std::vector<std::array<unsigned, 2>> vertices ; ///< [original vertex, leaf].
  } ;

  /// Derive local grading and boundary contacts together from accepted split incidence.
  CellConnections cellConnections(const CellTopology &, const AffineSubdivision &,
                                  NeighborGrading, BoundaryLimits) ;

  /// Original-edge intervals and optional original-vertex contacts; neighbors remains empty.
  CellConnections cellBoundaryContacts(const CellTopology &, const AffineSubdivision &,
                                       bool includeVertices, BoundaryLimits) ;

  /// Incident leaf groups for local grading, indexed in history().leafIds() order.
  /// Includes hanging contacts and checks the module's signed-int node coordinates.
  std::vector<std::vector<unsigned>> cellContacts(const CellTopology &, const AffineSubdivision &,
                                                NeighborGrading, BoundaryLimits) ;

  /// Active leaf faces on an original boundary, in its shared orientation.
  /// FaceUse::child indexes history().leafIds(), not retained tree-node IDs.
  std::vector<BoundaryUse> boundaryCover(const CellTopology &, const AffineSubdivision &, unsigned boundary) ;

  /// Match disjoint covers from accepted subdivisions, using their common face coordinates.
  /// Identical pieces match directly; different divisions use exact reconciliation.
  /// The caller supplies validated covers of the same region.
  std::vector<BoundaryMatch> matchBoundaryCovers(Shape, const std::vector<BoundaryUse> &,
      const std::vector<BoundaryUse> &, std::size_t maxPieces) ;

  /// Interior face loop, outward from its first side; vertices index IndexedCellFaces::nodes.
  struct IndexedCellFace {
    std::array<LeafUse, 2> sides ;
    std::vector<unsigned> vertices ;
  } ;

  /// Sorted used nodes and coordinates in the input cell or original-face frame.
  struct IndexedCellFaces {
    std::vector<VertexKey> nodes ;
    std::vector<ReferencePoint> coordinates ;
    std::vector<IndexedCellFace> faces ;
  } ;

  /// An axis-aligned rectangle in the integer reference grid [0,HexPlan::extent].
  /// Corners follow positive projection; reversed selects the opposite loop direction.
  struct GridRectangle {
    std::array<std::uint32_t, 3> lower, upper ;
    std::array<LeafUse, 2> sides ; ///< Leaf fields are current output ordinals.
    bool reversed = false ;
  } ;

  /// Index rectangles and complete their edges with supplied nodes.
  /// originalFace selects shared-face coordinates and ordering; otherwise use cell coordinates.
  /// Returns nullopt when a relevant supplied point does not lie on the integer grid.
  std::optional<IndexedCellFaces> indexedRectangles(const CellTopology &, const std::vector<GridRectangle> &,
      const std::vector<VertexKey> &required, bool conforming, BoundaryLimits,
      std::optional<unsigned> originalFace = std::nullopt) ;

  /// Construct ordered interior faces directly from accepted connections and agreed boundary nodes.
  /// Limits count faces, emitted loop vertices, and distinct observed or supplied points.
  IndexedCellFaces indexedInteriorFaces(const CellTopology &, const AffineSubdivision &,
      const std::vector<VertexKey> &boundaryNodes, BoundaryLimits limits) ;

  /// Complete supplied interior polygons with the same node and face ordering as native traversal.
  /// Reads the first side's coordinates and direction, and preserves both side leaf IDs.
  /// Conforming polygons cover a full face of both neighboring leaves.
  IndexedCellFaces indexedInteriorFaces(const CellTopology &, const std::vector<CellFace> &,
      const std::vector<VertexKey> &boundaryNodes, bool conforming, BoundaryLimits limits) ;

  /// Interior faces, ordered by the accepted subdivision and outward from their first side.
  /// Agreed boundary keys add hanging nodes without changing face numbers or loop starts.
  /// Limits count interior faces, their emitted vertices, and distinct indexed points.
  std::vector<CellFace> assembleInteriorFaces(const CellTopology &, const AffineSubdivision &,
      const std::vector<VertexKey> &boundaryNodes, BoundaryLimits limits) ;

  /// Reconcile triangle, quad, tet, pyramid, prism and hex subdivisions, including all incident edge points.
  /// Shared entity IDs/connectivity and opposite face orientations must agree. Geometry compatibility
  /// is the caller's responsibility. Unpaired original faces delimit this local collection.
  /// Invalid partitions throw invalid_argument, output limits length_error, exact overflow overflow_error.
  /// Input order changes incidence indices, but not canonical face connectivity. Inputs are unchanged.
  CellBoundaries assembleBoundaries(const std::vector<CellPartition> &cells, BoundaryLimits limits) ;

  /// Assemble one original cell without copying its topology or accepted subdivision.
  /// The inputs are borrowed only for this call; the result owns its connectivity.
  CellBoundaries assembleBoundaries(const CellTopology &topology, const AffineSubdivision &subdivision,
                                   BoundaryLimits limits) ;

}
}

#endif
