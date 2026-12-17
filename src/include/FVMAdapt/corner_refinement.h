// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#ifndef LOCI_FVMADAPT_CORNER_REFINEMENT_H
#define LOCI_FVMADAPT_CORNER_REFINEMENT_H

#include "mesh.h"
#include "face_patch.h"
#include "parametric/corner_boundary.h"
#include "parametric/corner_subdivision.h"

namespace Loci {
namespace FVMAdapt {
  /// Shared source-face geometry, selected from its canonical vertex order.
  std::shared_ptr<const GeometryMap> sourceFaceGeometry(Shape, const std::vector<Point> &) ;

  /// Original standard-cell face in canonical vertex order, retaining cubic source edges when supplied.
  std::shared_ptr<const GeometryMap> sourceFaceGeometry(
    const CellTopology &, unsigned, const std::vector<Point> &, const GeometryMap * = nullptr) ;

  /// Extra nearly straight face corners require a piecewise surface representation.
  bool needsFacePatches(const CellTopology &, const std::vector<Point> &) ;

  namespace detail {
    /// Fill logical bounds and mapped area. Child ordinals run from leaf to root.
    /// The caller supplies the surface identity, root sector and output orientation.
    FacePatch cornerFacePatch(FacePatch, const std::vector<unsigned> &leafToRoot,
        const GeometryMap &, MeasureOptions = {}) ;
  }

  /// Vertex-based splits of a standard mapped cell and its accepted boundary constructions.
  /// Shared source faces are reconciled by the module before acceptance.
  struct ParametricCorner : CornerBoundary {
    CellTopology topology ;
    MappedVolumeSubdivision subdivision ;
    std::vector<CornerCell> cells ;

    ParametricCorner(const CellTopology &, const std::vector<Point> &, HistoryLimits,
                     std::shared_ptr<const GeometryMap> root = {}) ;

    ParametricCorner(CellTopology t, MappedVolumeSubdivision s) : topology(std::move(t)), subdivision(std::move(s)) {}

    /// Split a leaf or reactivate its retained children.
    void refine(TreeNodeId leaf, CenterMethod method) ;

    /// Combine the neighbor's face divisions with the local ones.
    bool mergeFace(EntityId face, const ParametricRecord &record) ;

    /// True if the face or any of its edges has been divided.
    bool faceChanged(EntityId face) const ;

    /// Encode the retained divisions of an original face.
    ParametricRecord faceRecord(EntityId face) const ;

    ParametricRecord record() const ;

    static ParametricCorner restore(const ParametricRecord &, HistoryLimits) ;

    /// Find a boundary face by its original file ID.
    BoundaryId faceId(EntityId face) const ;
  } ;

  /// Cell topology and vertex-based splits defined by shared face maps.
  struct ParametricBoundary : CornerSubdivision {
    CellTopology topology ;

    ParametricBoundary(const CellTopology &, const std::vector<Point> &, HistoryLimits,
                       std::shared_ptr<const GeometryMap> source = {}) ;

    ParametricBoundary(CellTopology t, CornerSubdivision s) : CornerSubdivision(std::move(s)), topology(std::move(t)) {}

    /// Original vertex positions in cell order.
    std::vector<Point> sourceCorners() const ;

    /// Accepted centers in parent face order, independent of local boundary IDs.
    ParametricRecord splitRecord(TreeNodeId parent) const ;

    ParametricRecord record() const ;

    static ParametricBoundary restore(const ParametricRecord &, HistoryLimits) ;
  } ;

  class ParametricCell ;
  struct ParametricNodeKey ;
  struct ParametricOutputFace ;

  /// Faces inside an original cell, with agreed edge points.
  std::vector<ParametricOutputFace> cornerCellFaces(
    const ParametricCell &, const std::vector<ParametricNodeKey> &, bool patches = false) ;

  /// Polygons on an original face, including shared edge points.
  std::vector<ParametricOutputFace> cornerFacePieces(EntityId, const ParametricCell &, const std::vector<ParametricNodeKey> &,
                                                  const ParametricCell *right = nullptr, bool patches = false) ;

  /// Own vertex keys in leaf order.
  std::vector<std::vector<ParametricNodeKey>> cornerLeafVertices(const ParametricCell &) ;

  /// Active nodes owned by the requested original cell, face or edge.
  std::vector<ParametricNodeKey> cornerNodes(const ParametricCell &, EntityKind, EntityId,
                                            const ParametricCell *right = nullptr) ;

  /// Physical positions in the order of the supplied keys.
  std::vector<Point> cornerPositions(const ParametricCell &, const std::vector<ParametricNodeKey> &) ;

  /// Leaf intervals and depths along each original edge.
  ParametricTrace cornerEdgeTrace(const ParametricCell &) ;

  /// Maximum leaf depth at each original vertex.
  std::vector<int> cornerVertexDepths(const ParametricCell &) ;

  /// Leaves to refine to meet the depth limit at shared vertices.
  std::vector<int> cornerVertexRequests(const ParametricCell &, const std::map<EntityId, int> &, unsigned) ;
}
}

#endif
