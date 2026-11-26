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

#include "subdivision_internal.h"
#include "exact_geometry.h"

#include <algorithm>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace Loci {
namespace FVMAdapt {
namespace detail {
  namespace {

    struct UnpairedFace {
      FaceUse face ;
      Shape shape ;
      std::vector<unsigned> vertices ;
    } ;

    /// Find the orientation relating two copies of a shared child face.
    unsigned matchingOrientation(Shape shape, const std::vector<unsigned> &first,
                                 const std::vector<unsigned> &second) {
      for(unsigned orientation = 0; orientation < orientationCount(shape); ++orientation) {
        bool matches = true ;
        for(unsigned v = 0; v < first.size(); ++v)
          if(first[v] != second[orientedVertex(shape,orientation,v)]) matches = false ;
        if(matches) return orientation ;
      }
      throw std::logic_error("subdivision faces have incompatible orientations") ;
    }

    /// Test exact membership in a reference segment.
    bool onEdge(const ReferencePoint &point, const ReferencePoint &first,
                const ReferencePoint &second) {
      unsigned axis = 0 ;
      while(axis < 3 && first[axis] == second[axis]) ++axis ;
      if(axis == 3) throw std::logic_error("reference edge has coincident endpoints") ;
      const Exact t = (exact(point[axis])-exact(first[axis]))/
                      (exact(second[axis])-exact(first[axis])) ;
      if(t < 0 || t > 1) return false ;
      for(unsigned d = 0; d < 3; ++d)
        if(exact(point[d]) != exact(first[d])+t*(exact(second[d])-exact(first[d]))) return false ;
      return true ;
    }

    /// First member of a nonempty parent-entity mask.
    unsigned firstMember(unsigned mask) {
      unsigned index = 0 ;
      while(!(mask & (1u << index))) ++index ;
      return index ;
    }

    /// Smallest parent owner of a nonvertex entity from its complete memberships.
    ParentEntity parentOwner(const ReferenceElement &parent, unsigned edges, unsigned boundaries) {
      if(edges) return {1,firstMember(edges)} ;
      if(boundaries) return {parent.dimension-1,firstMember(boundaries)} ;
      return {parent.dimension,0} ;
    }

    /// Classify one distinct accepted point; retain point-only boundary memberships.
    SplitPoint splitPoint(Shape shape, const ReferencePoint &point) {
      const auto &parent = referenceElement(shape) ;
      SplitPoint result{point,{parent.dimension,0},0,0} ;
      for(unsigned edge = 0; edge < parent.edgeCount; ++edge)
        if(onEdge(point,referenceVertex(shape,parent.edges[edge][0]),referenceVertex(shape,parent.edges[edge][1])))
          result.parentEdges |= 1u << edge ;
      for(unsigned boundary = 0; boundary < parent.boundaryCount; ++boundary)
        if(onBoundary(shape,boundary,point)) result.parentBoundaries |= 1u << boundary ;
      result.parent = parentOwner(parent,result.parentEdges,result.parentBoundaries) ;
      for(unsigned vertex = 0; vertex < parent.vertexCount; ++vertex)
        if(point == referenceVertex(shape,vertex)) {
          result.parent = {0,vertex} ;
          break ;
        }
      return result ;
    }

    /// A straight child edge belongs to every parent entity containing both endpoints.
    SplitEdge splitEdge(const ReferenceElement &parent, unsigned first, unsigned second,
                        const std::vector<SplitPoint> &points) {
      if(first == second) throw std::logic_error("subdivision has a collapsed edge") ;
      const unsigned edges = points[first].parentEdges & points[second].parentEdges ;
      const unsigned boundaries = points[first].parentBoundaries & points[second].parentBoundaries ;
      return {{{std::min(first,second),std::max(first,second)}},parentOwner(parent,edges,boundaries),edges,boundaries} ;
    }

    /// Bound indexable point and edge tables before allocating them.
    std::size_t indexProduct(std::size_t first, std::size_t second) {
      if(second && first > std::numeric_limits<unsigned>::max()/second)
        throw std::length_error("subdivision incidence has too many entities") ;
      return first*second ;
    }

  }

  /// Construct tensor point and edge incidence using only integer lattice relationships.
  void completeTensorIncidence(Shape shape, const TensorSplit &request, SplitConnectivity &result) {
    if(shape != Shape::segment && shape != Shape::quad && shape != Shape::hex)
      throw std::invalid_argument("tensor incidence requires a segment, quad, or hex") ;
    const auto &parent = referenceElement(shape) ;
    const unsigned dimension = parent.dimension ;
    std::array<std::size_t,3> size{{1,1,1}}, count{{1,1,1}} ;
    std::array<std::vector<Fraction>,3> coordinates ;
    std::size_t pointCount = 1, childCount = 1 ;
    for(unsigned d = 0; d < 3; ++d) {
      coordinates[d].push_back(0) ;
      if(d < dimension) {
        if(request.cuts[d].size() > std::numeric_limits<unsigned>::max()-2u)
          throw std::length_error("subdivision incidence has too many coordinates") ;
        size[d] = request.cuts[d].size()+2 ; count[d] = size[d]-1 ;
        coordinates[d].insert(coordinates[d].end(),request.cuts[d].begin(),request.cuts[d].end()) ;
        coordinates[d].push_back(1) ;
      }
      pointCount = indexProduct(pointCount,size[d]) ;
      childCount = indexProduct(childCount,count[d]) ;
    }
    const auto pointIndex = [&](const std::array<std::size_t,3> &p) {
      return unsigned(p[0]+size[0]*(p[1]+size[1]*p[2])) ;
    } ;

    std::array<unsigned,12> edgeAxis{} ;
    std::array<unsigned,6> boundaryAxis{}, boundarySide{} ;
    for(unsigned edge = 0; edge < parent.edgeCount; ++edge) {
      const auto &a = parent.vertices[parent.edges[edge][0]], &b = parent.vertices[parent.edges[edge][1]] ;
      while(a[edgeAxis[edge]] == b[edgeAxis[edge]]) ++edgeAxis[edge] ;
    }
    for(unsigned boundary = 0; boundary < parent.boundaryCount; ++boundary) {
      const auto &face = parent.boundaries[boundary] ;
      for(unsigned d = 0; d < dimension; ++d) {
        const auto side = parent.vertices[face.vertices[0]][d] ;
        bool fixed = true ;
        for(unsigned v = 1; v < face.vertexCount; ++v)
          fixed = fixed && parent.vertices[face.vertices[v]][d] == side ;
        if(fixed) { boundaryAxis[boundary] = d ; boundarySide[boundary] = unsigned(side) ; break ; }
      }
    }

    result.points.clear() ; result.points.reserve(pointCount) ;
    result.edges.clear() ; result.childVertices.clear() ; result.childEdges.clear() ;
    result.childVertices.reserve(indexProduct(childCount,parent.vertexCount)) ;
    result.childEdges.reserve(indexProduct(childCount,parent.edgeCount)) ;
    for(std::size_t k = 0; k < size[2]; ++k)
      for(std::size_t j = 0; j < size[1]; ++j)
        for(std::size_t i = 0; i < size[0]; ++i) {
          const std::array<std::size_t,3> p{{i,j,k}} ;
          SplitPoint point{{{coordinates[0][i],coordinates[1][j],coordinates[2][k]}},{dimension,0},0,0} ;
          for(unsigned edge = 0; edge < parent.edgeCount; ++edge) {
            const auto &end = parent.vertices[parent.edges[edge][0]] ;
            bool belongs = true ;
            for(unsigned d = 0; d < dimension; ++d)
              if(d != edgeAxis[edge]) belongs = belongs && p[d] == (end[d] ? size[d]-1 : 0) ;
            if(belongs) point.parentEdges |= 1u << edge ;
          }
          for(unsigned boundary = 0; boundary < parent.boundaryCount; ++boundary) {
            const unsigned axis = boundaryAxis[boundary] ;
            if(p[axis] == (boundarySide[boundary] ? size[axis]-1 : 0))
              point.parentBoundaries |= 1u << boundary ;
          }
          point.parent = parentOwner(parent,point.parentEdges,point.parentBoundaries) ;
          for(unsigned vertex = 0; vertex < parent.vertexCount; ++vertex) {
            bool corner = true ;
            for(unsigned d = 0; d < dimension; ++d)
              corner = corner && p[d] == (parent.vertices[vertex][d] ? size[d]-1 : 0) ;
            if(corner) { point.parent = {0,vertex} ; break ; }
          }
          result.points.push_back(std::move(point)) ;
        }

    std::array<std::size_t,3> edgeOffset{} ;
    std::array<std::array<std::size_t,3>,3> edgeSize ;
    std::size_t edgeCount = 0 ;
    for(unsigned axis = 0; axis < dimension; ++axis) {
      edgeOffset[axis] = edgeCount ; edgeSize[axis] = size ; --edgeSize[axis][axis] ;
      const auto number = indexProduct(indexProduct(edgeSize[axis][0],edgeSize[axis][1]),edgeSize[axis][2]) ;
      if(number > std::numeric_limits<unsigned>::max()-edgeCount)
        throw std::length_error("subdivision incidence has too many edges") ;
      edgeCount += number ;
    }
    result.edges.reserve(edgeCount) ;
    for(unsigned axis = 0; axis < dimension; ++axis)
      for(std::size_t k = 0; k < edgeSize[axis][2]; ++k)
        for(std::size_t j = 0; j < edgeSize[axis][1]; ++j)
          for(std::size_t i = 0; i < edgeSize[axis][0]; ++i) {
            std::array<std::size_t,3> p{{i,j,k}} ;
            const auto first = pointIndex(p) ; ++p[axis] ;
            result.edges.push_back(splitEdge(parent,first,pointIndex(p),result.points)) ;
          }

    for(std::size_t k = 0; k < count[2]; ++k)
      for(std::size_t j = 0; j < count[1]; ++j)
        for(std::size_t i = 0; i < count[0]; ++i) {
          const unsigned child = unsigned(i+count[0]*(j+count[1]*k)) ;
          std::array<std::array<std::size_t,3>,8> vertices ;
          for(unsigned v = 0; v < parent.vertexCount; ++v) {
            vertices[v] = {{i,j,k}} ;
            for(unsigned d = 0; d < dimension; ++d) vertices[v][d] += unsigned(parent.vertices[v][d]) ;
            result.childVertices.push_back({child,v,pointIndex(vertices[v])}) ;
          }
          for(unsigned edge = 0; edge < parent.edgeCount; ++edge) {
            const unsigned axis = edgeAxis[edge] ;
            auto p = vertices[parent.edges[edge][0]] ;
            const auto &other = vertices[parent.edges[edge][1]] ;
            const bool reversed = p[axis] > other[axis] ;
            if(reversed) p = other ;
            const auto &width = edgeSize[axis] ;
            const unsigned segment = unsigned(edgeOffset[axis]+p[0]+width[0]*(p[1]+width[1]*p[2])) ;
            result.childEdges.push_back({child,edge,segment,reversed}) ;
          }
        }
  }

  /// Pair interior child faces and identify pieces of original faces and edges.
  void completeSubdivision(Shape shape, const std::vector<Child> &children,
                           SplitConnectivity &result, bool includeIncidence) {
    const ReferenceElement &parent = referenceElement(shape) ;
    result.internalFaces.clear() ; result.boundaryFaces.clear() ; result.boundaryEdges.clear() ;
    result.points.clear() ; result.edges.clear() ; result.childVertices.clear() ; result.childEdges.clear() ;
    std::map<std::vector<unsigned>,UnpairedFace> pending ;
    std::map<ReferencePoint,unsigned> points ;
    std::vector<SplitPoint> pointData ;
    std::map<std::array<unsigned,2>,unsigned> edges ;
    for(unsigned child = 0; child < children.size(); ++child) {
      const Child &current = children[child] ;
      const ReferenceElement &element = referenceElement(current.shape) ;
      std::vector<unsigned> indices ; indices.reserve(element.vertexCount) ;
      for(unsigned v = 0; v < element.vertexCount; ++v) {
        const auto point = current.placement.apply(referenceVertex(current.shape,v)) ;
        auto added = points.emplace(point,unsigned(pointData.size())) ;
        if(added.second) pointData.push_back(splitPoint(shape,point)) ;
        indices.push_back(added.first->second) ;
        if(includeIncidence) result.childVertices.push_back({child,v,indices.back()}) ;
      }
      for(unsigned b = 0; b < element.boundaryCount; ++b) {
        const Boundary &face = element.boundaries[b] ;
        std::vector<unsigned> vertices ; vertices.reserve(face.vertexCount) ;
        unsigned boundaries = (1u << parent.boundaryCount)-1 ;
        for(unsigned v = 0; v < face.vertexCount; ++v) {
          const auto vertex = face.vertices[v] ;
          vertices.push_back(indices[vertex]) ;
          boundaries &= pointData[indices[vertex]].parentBoundaries ;
        }
        if(boundaries) {
          result.boundaryFaces.push_back({{child,b},firstMember(boundaries)}) ;
        } else {
          auto key = vertices ; std::sort(key.begin(),key.end()) ;
          auto match = pending.find(key) ;
          if(match == pending.end()) pending.emplace(std::move(key),UnpairedFace{{child,b},face.shape,std::move(vertices)}) ;
          else {
            if(match->second.shape != face.shape)
              throw std::logic_error("subdivision faces have different shapes") ;
            const unsigned orientation = matchingOrientation(face.shape,match->second.vertices,vertices) ;
            result.internalFaces.push_back({match->second.face,{child,b},orientation}) ;
            pending.erase(match) ;
          }
        }
      }
      for(unsigned e = 0; e < element.edgeCount; ++e) {
        const unsigned first = indices[element.edges[e][0]], second = indices[element.edges[e][1]] ;
        if(includeIncidence) {
          const std::array<unsigned,2> ends{{std::min(first,second),std::max(first,second)}} ;
          auto added = edges.emplace(ends,unsigned(result.edges.size())) ;
          if(added.second) result.edges.push_back(splitEdge(parent,first,second,pointData)) ;
          result.childEdges.push_back({child,e,added.first->second,first > second}) ;
        }
        const auto membership = pointData[first].parentEdges & pointData[second].parentEdges ;
        if(membership) result.boundaryEdges.push_back({child,e,firstMember(membership)}) ;
      }
    }
    if(!pending.empty()) throw std::logic_error("subdivision has an unpaired interior face") ;
    if(includeIncidence) result.points = std::move(pointData) ;
  }

  /// Place a child boundary using its origin and the active reference directions.
  Placement boundaryPlacement(Shape parent, const Child &child,
                              unsigned childBoundary, unsigned parentBoundary) {
    const auto &element = referenceElement(child.shape) ;
    if(childBoundary >= element.boundaryCount) throw std::out_of_range("child boundary index") ;
    const auto &face = element.boundaries[childBoundary] ;
    const auto point = [&](unsigned vertex) {
      return boundaryCoordinates(parent,parentBoundary,
          child.placement.apply(referenceVertex(child.shape,face.vertices[vertex]))) ;
    } ;
    Placement result ; result.origin = point(0) ;
    result.columns = {{ {{0,0,0}}, {{0,0,0}}, {{0,0,0}} }} ;
    if(face.vertexCount > 1) {
      const auto first = point(1) ;
      for(unsigned d = 0; d < 3; ++d) result.columns[0][d] = first[d]-result.origin[d] ;
    }
    if(face.vertexCount > 2) {
      const auto last = point(face.vertexCount-1) ;
      for(unsigned d = 0; d < 3; ++d) result.columns[1][d] = last[d]-result.origin[d] ;
    }
    return result ;
  }

  /// Materialize boundary coordinates only for callers requesting the full subdivision.
  void completeSubdivision(SplitResult &result, SplitConnectivity connections) {
    const auto &parent = referenceElement(result.shape) ;
    result.internalFaces = std::move(connections.internalFaces) ;
    result.boundaryPieces.clear() ; result.boundaryPieces.reserve(connections.boundaryFaces.size()) ;
    result.edgePieces.clear() ; result.edgePieces.reserve(connections.boundaryEdges.size()) ;
    for(const auto &connection : connections.boundaryFaces) {
      const auto &child = result.children[connection.face.child] ;
      const auto &face = referenceElement(child.shape).boundaries[connection.face.boundary] ;
      BoundaryPiece piece ; piece.face = connection.face ; piece.boundary = connection.boundary ;
      piece.vertices.reserve(face.vertexCount) ;
      for(unsigned v = 0; v < face.vertexCount; ++v)
        piece.vertices.push_back(boundaryCoordinates(result.shape,piece.boundary,
            child.placement.apply(referenceVertex(child.shape,face.vertices[v])))) ;
      result.boundaryPieces.push_back(std::move(piece)) ;
    }
    for(const auto &connection : connections.boundaryEdges) {
      const auto &child = result.children[connection.child] ;
      const auto &edge = referenceElement(child.shape).edges[connection.edge] ;
      const auto &parentEdge = parent.edges[connection.parentEdge] ;
      const auto a = referenceVertex(result.shape,parentEdge[0]), b = referenceVertex(result.shape,parentEdge[1]) ;
      unsigned axis = 0 ; while(a[axis] == b[axis]) ++axis ;
      const auto first = child.placement.apply(referenceVertex(child.shape,edge[0])) ;
      const auto second = child.placement.apply(referenceVertex(child.shape,edge[1])) ;
      result.edgePieces.push_back({connection.child,connection.edge,connection.parentEdge,
          {{(first[axis]-a[axis])/(b[axis]-a[axis]),(second[axis]-a[axis])/(b[axis]-a[axis])}}}) ;
    }
  }

  /// Derive and describe a complete conforming native subdivision.
  void completeSubdivision(SplitResult &result) {
    SplitConnectivity connections ;
    completeSubdivision(result.shape,result.children,connections) ;
    completeSubdivision(result,std::move(connections)) ;
  }

}
}
}
