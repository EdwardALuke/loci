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

#ifndef LOCI_FVMADAPT_SUBDIVISION_INTERNAL_H
#define LOCI_FVMADAPT_SUBDIVISION_INTERNAL_H

#include <FVMAdapt/parametric/subdivision.h>

namespace Loci {
namespace FVMAdapt {
  struct VertexVolumeSplit ;

namespace detail {
  /// Certified child maps and connectivity for a hex split at all midpoints.
  const VertexVolumeSplit &midpointHexSplit() ;

  /// Place a face-local point in the parent reference cube.
  Point hexFacePoint(unsigned face, const std::array<double, 2> &point) ;

  /// Reference corners of the quad child starting at the given vertex.
  std::array<Point, 4> quadChildCorners(unsigned corner, const Point &center) ;

  /// Construct validated native children without face or edge correspondence.
  std::vector<Child> splitChildren(Shape shape, const TensorSplit &request) ;
  std::vector<Child> splitChildren(const TriangleSplit &request) ;
  std::vector<Child> splitChildren(const PrismSplit &request) ;
  std::vector<Child> splitChildren(const TetSplit &request) ;
  std::vector<Child> splitChildren(const PyramidSplit &request) ;

  /// Place a positively oriented tet, exchanging the last two vertices when necessary.
  Child tetChild(std::array<ReferencePoint, 4> vertices) ;

  /// Connections of validated tensor children with positive, unpermuted local axes.
  SplitConnectivity tensorConnectivity(Shape shape, const TensorSplit &request, bool includeIncidence = false) ;

  /// Add point and edge incidence from validated tensor grid indices, without geometric searches.
  void completeTensorIncidence(Shape shape, const TensorSplit &request, SplitConnectivity &result) ;

  /// Derive connections from accepted placements, including their local orientations.
  void completeSubdivision(Shape shape, const std::vector<Child> &children,
                           SplitConnectivity &result, bool includeIncidence = false) ;

  /// Place one accepted child face in the oriented parent boundary coordinates.
  Placement boundaryPlacement(Shape parent, const Child &child,
                              unsigned childBoundary, unsigned parentBoundary, unsigned orientation = 0) ;

  /// Complete a newly constructed conforming split template.
  void completeSubdivision(SplitResult &result) ;

  /// Add boundary coordinates and edge intervals to known local connections.
  void completeSubdivision(SplitResult &result, SplitConnectivity connections) ;

  /// Validate accepted child regions against the requested native partition in linear work.
  /// Positive chart orientations may differ; accepted placements are never regenerated.
  void validateSubdivision(Shape parent, const std::vector<Child> &children,
                           const SplitOperation &operation, ExactBudget &budget) ;

}
}
}

#endif
