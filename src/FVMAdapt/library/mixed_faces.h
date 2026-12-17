// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#ifndef LOCI_FVMADAPT_MIXED_FACES_H
#define LOCI_FVMADAPT_MIXED_FACES_H

#include <FVMAdapt/cell.h>

namespace Loci {
namespace FVMAdapt {
  /// Original-face coordinates of corner points; requires midpoint face constructions.
  std::map<ParametricNodeKey, ReferencePoint> cornerFaceCoordinates(EntityId face, const ParametricCell &cell) ;

  void validateMixedFacePlan(const ParametricRecord &record) ;

  bool mixedFace(const ParametricCell &leftCell, const ParametricCell *rightCell) ;

  /// Shared-face queries require matching source-edge geometry, checked by the module before balancing.
  std::vector<ParametricOutputFace> mixedFacePieces(EntityId face, const CellTopology &leftTopology,
    const ParametricCell &leftCell,
      const CellTopology &rightTopology, const ParametricCell &rightCell,
      const std::vector<ParametricNodeKey> &requiredNodes, bool patches = false) ;

  std::vector<ParametricNodeKey> mixedFaceNodes(EntityId face, const CellTopology &leftTopology, const ParametricCell &leftCell,
      const CellTopology &rightTopology, const ParametricCell &rightCell, std::vector<Point> *positions = nullptr) ;

  std::vector<FaceBalanceRequest> mixedFaceRequests(EntityId face, const CellTopology &leftTopology,
    const ParametricCell &leftCell,
      const CellTopology &rightTopology, const ParametricCell &rightCell, unsigned difference, NeighborGrading grading) ;

  std::vector<FaceBalanceRequest> mixedDividedFaces(EntityId face, const CellTopology &leftTopology,
    const ParametricCell &leftCell,
      const CellTopology &rightTopology, const ParametricCell &rightCell) ;

  /// Include agreed mixed-face points in adjoining corner-cell faces and node tags.
  void mixedCornerFaces(const ParametricCell &cell, const std::vector<ParametricNodeKey> &requiredNodes,
    std::vector<ParametricOutputFace> &faces) ;

  void mixedCornerVertices(const ParametricCell &cell, const std::vector<ParametricNodeKey> &requiredNodes,
    std::vector<std::vector<ParametricNodeKey>> &vertices) ;
}
}
#endif
