// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.
// Native hex boundaries from compact reference-coordinate boxes.
#include "compact_hex.h"

#include <algorithm>
#include <map>
#include <set>
#include <unordered_map>

namespace Loci {
namespace FVMAdapt {
  namespace {
    using Box = HexPlan::Box ;
    using GridPoint = std::array<std::uint32_t, 3> ;
    using FacePoint = std::array<std::uint32_t, 2> ;
    constexpr auto extent = HexPlan::extent ;
    const BoundaryLimits outputLimits{1000000,8000000} ;

    GridPoint upper(const Box &box) {
      GridPoint result ;
      for(unsigned d = 0; d < 3; ++d) result[d] = box.lower[d]+box.width(d) ;
      return result ;
    }

    /// Count varying coordinates in a closed intersection. Negative means disjoint.
    template<std::size_t N>
    int contact(const std::array<std::uint32_t, N> &low, const std::array<std::uint32_t, N> &high,
        const std::array<std::uint32_t, N> &otherLow, const std::array<std::uint32_t, N> &otherHigh) {
      int dimension = 0 ;
      for(unsigned d = 0; d < N; ++d) {
        const auto a = std::max(low[d], otherLow[d]), b = std::min(high[d], otherHigh[d]) ;
        if(a > b) return -1 ;
        dimension += a < b ;
      }
      return dimension ;
    }

    /// Native face normal and sign in the reference cube.
    unsigned faceIndex(unsigned axis, bool high) {
      const auto &hex = referenceElement(Shape::hex) ;
      for(unsigned f = 0; f < 6; ++f) {
        const auto &face = hex.boundaries[f] ;
        bool match = true ;
        for(unsigned v = 0; v < 4; ++v)
          match = match && (hex.vertices[face.vertices[v]][axis] == double(high)) ;
        if(match) return f ;
      }
      throw std::logic_error("hex face direction is absent") ;
    }

    ReferencePoint reference(const GridPoint &point) {
      return {{Fraction(point[0], extent), Fraction(point[1], extent), Fraction(point[2], extent)}} ;
    }

    /// Shared face axes include the original vertex-order orientation.
    struct FaceAxes {
      unsigned face, normal, u, v ;
      bool high, reverseU, reverseV ;

      FaceAxes(const CellTopology &topology, EntityId id) {
        face = 0 ;
        while(face < 6 && topology.faceId(face) != id) ++face ;
        if(face == 6) throw std::invalid_argument("face is absent from compact hex") ;
        const auto &hex = referenceElement(Shape::hex) ;
        std::array<Point, 4> corners ;
        for(unsigned i = 0; i < 4; ++i)
          corners[orientedVertex(Shape::quad, topology.faceOrientation(face), i)] =
            hex.vertices[hex.boundaries[face].vertices[i]] ;

        for(unsigned d = 0; d < 3; ++d) {
          if(corners[0][d] != corners[1][d]) {
            u = d ;
            reverseU = corners[0][d] > corners[1][d] ;
          } else if(corners[0][d] != corners[3][d]) {
            v = d ;
            reverseV = corners[0][d] > corners[3][d] ;
          } else {
            normal = d ;
            high = corners[0][d] != 0 ;
          }
        }
      }

      bool incident(const Box &box) const {
        return high ? box.lower[normal]+box.width(normal) == extent : box.lower[normal] == 0 ;
      }

      FacePoint lower(const Box &box) const {
        return {{reverseU ? extent-box.lower[u]-box.width(u) : box.lower[u],
                 reverseV ? extent-box.lower[v]-box.width(v) : box.lower[v]}} ;
      }

      FacePoint upper(const Box &box) const {
        const auto low = lower(box) ;
        return {{low[0]+box.width(u), low[1]+box.width(v)}} ;
      }
    } ;

    /// Query accepted boxes without reconstructing placements or geometry records.
    struct NativeBoxes {
      const HexPlan &plan ;
      std::vector<Box> leaves ;
      std::unordered_map<HexPlan::Cell, unsigned> numbers ;

      explicit NativeBoxes(const CompactHexCell &cell) : plan(cell.plan), leaves(plan.leafBoxes()) {
        if(!cell.nativeCell())
          throw std::invalid_argument("native output requires tensor hex splits") ;
        if(leaves.size() > outputLimits.faces)
          throw std::length_error("too many compact hex leaves") ;
        for(unsigned i = 0; i < leaves.size(); ++i) numbers.emplace(leaves[i].cell, i) ;
      }

      template<class Touches, class Visit>
      void visit(const Touches &touches, const Visit &leaf) const {
        const auto descend = [&](const auto &self, const Box &box) -> void {
          if(!touches(box)) return ;
          if(plan.leaf(box.cell)) leaf(box, numbers.at(box.cell)) ;
          else {
            const auto children = plan.children(box.cell) ;
            for(unsigned i = 0; i < children.size(); ++i) self(self, plan.childBox(box, i)) ;
          }
        } ;
        descend(descend, plan.rootBox()) ;
      }

      /// Visit each positive-area interior overlap once, from its lower-axis cell.
      template<class Visit>
      void interiors(const Visit &emit) const {
        std::size_t count = 0 ;
        for(unsigned i = 0; i < leaves.size(); ++i)
          for(unsigned axis = 0; axis < 3; ++axis) {
            auto low = leaves[i].lower, high = upper(leaves[i]) ;
            low[axis] = high[axis] ;
            if(low[axis] == extent) continue ;
            visit([&](const Box &other) {
              return contact(low, high, other.lower, upper(other)) == 2 ;
            }, [&](const Box &other, unsigned j) {
              if(other.lower[axis] != low[axis]) return ;
              if(count++==outputLimits.faces)
                throw std::length_error("compact hex face limit exceeded") ;

              GridPoint a, b ;
              const auto end = upper(other) ;
              for(unsigned d = 0; d < 3; ++d) {
                a[d] = std::max(low[d], other.lower[d]) ;
                b[d] = std::min(high[d], end[d]) ;
              }
              emit(i, j, axis, a, b) ;
            }) ;
          }
      }
    } ;

    unsigned restricted(const GridPoint &low, const GridPoint &high, const Box &box, unsigned normal) {
      unsigned directions = 0 ;
      const auto end = upper(box) ;
      for(unsigned d = 0; d < 3; ++d)
        if(d != normal && (low[d] > box.lower[d] || high[d] < end[d])) directions |= 1u << d ;
      return directions ;
    }

    void grade(std::set<int> &requests, unsigned leaf, unsigned own, unsigned other, unsigned difference) {
      if(other > own && other-own > difference) requests.insert(leaf) ;
    }
  }

  /// Describe one native face for matching with a general neighboring cell.
  NativeFaceData CompactHexCell::nativeFaceData(EntityId face) const {
    const NativeBoxes cells(*this) ;
    const FaceAxes axes(topology, face) ;
    const auto &hex = referenceElement(Shape::hex) ;
    const auto &boundary = hex.boundaries[axes.face] ;
    NativeFaceData result ;
    for(unsigned i = 0; i < cells.leaves.size(); ++i) {
      const auto &box = cells.leaves[i] ;
      result.depths.push_back(box.depth) ;
      result.shapes.push_back(Shape::hex) ;
      if(!axes.incident(box)) continue ;

      const auto point = [&](unsigned corner) {
        GridPoint q = box.lower ;
        for(unsigned d = 0; d < 3; ++d)
          if(hex.vertices[boundary.vertices[corner]][d])
            q[d] += box.width(d) ;
        return orientReferencePoint(Shape::quad, topology.faceOrientation(axes.face),
          boundaryCoordinates(Shape::hex, axes.face, reference(q))) ;
      } ;

      Placement placement ;
      placement.origin = point(0) ;
      const auto a = point(1), b = point(3) ;
      for(unsigned d = 0; d < 3; ++d) {
        placement.columns[0][d] = a[d]-placement.origin[d] ;
        placement.columns[1][d] = b[d]-placement.origin[d] ;
        placement.columns[2][d] = 0 ;
      }

      result.cover.push_back({{i, axes.face}, Shape::quad, std::move(placement)}) ;
    }
    return result ;
  }

  /// Form interior reference rectangles, then apply the shared native output ordering.
  IndexedMeshFaces CompactHexCell::nativeCellFaces(const std::vector<VertexKey> &boundaryNodes) const {
    const NativeBoxes cells(*this) ;
    std::vector<GridRectangle> rectangles ;
    bool conforming = true ;
    cells.interiors([&](unsigned first, unsigned second, unsigned axis, const GridPoint &low, const GridPoint &high) {
      if(restricted(low, high, cells.leaves[first], axis) || restricted(low, high, cells.leaves[second], axis))
        conforming = false ;

      // Positive projection is outward in +X, -Y or +Z.
      const bool swap = axis == 1 ;
      const auto a = swap ? second : first, b = swap ? first : second ;
      rectangles.push_back({low, high, {{{0, a, faceIndex(axis, !swap)}, {0, b, faceIndex(axis, swap)}}}, false}) ;
    }) ;
    auto output = indexedRectangles(topology, rectangles, boundaryNodes, conforming, outputLimits) ;
    if(!output) {
      // Neighbors may supply points such as 1/3 that require general exact coordinates.
      std::vector<CellFace> faces ;
      faces.reserve(rectangles.size()) ;

      for(const auto &rectangle : rectangles) {
        std::array<unsigned, 2> axes ;
        unsigned n = 0 ;
        for(unsigned d = 0; d < 3; ++d)
          if(rectangle.lower[d] != rectangle.upper[d])
            axes[n++] = d ;
        std::array<GridPoint, 4> points{{rectangle.lower, rectangle.lower, rectangle.upper, rectangle.lower}} ;
        points[1][axes[0]] = rectangle.upper[axes[0]] ;
        points[3][axes[1]] = rectangle.upper[axes[1]] ;

        std::vector<ReferencePoint> coordinates ;
        for(const auto &point : points) coordinates.push_back(reference(point)) ;
        CellFace face ;
        face.sides.push_back({rectangle.sides[0], std::move(coordinates), false}) ;
        face.sides.push_back({rectangle.sides[1], {}, true}) ;
        faces.push_back(std::move(face)) ;
      }
      output = indexedInteriorFaces(topology, faces, boundaryNodes, conforming, outputLimits) ;
    }

    IndexedMeshFaces result ;
    result.nodes = std::move(output->nodes) ;
    result.coordinates = std::move(output->coordinates) ;
    for(auto &face : output->faces) {
      std::vector<int> row{int(face.sides[0].leaf), int(face.sides[1].leaf)} ;
      row.insert(row.end(), face.vertices.begin(), face.vertices.end()) ;
      result.faces.push_back(std::move(row)) ;
    }
    return result ;
  }

  /// Detect divided interior faces from overlap extents, including directional cuts.
  std::vector<FaceBalanceRequest> CompactHexCell::nativeDividedFaces(bool directions) const {
    const NativeBoxes cells(*this) ;
    std::map<std::pair<unsigned, unsigned>, unsigned> divided ;
    cells.interiors([&](unsigned first, unsigned second, unsigned axis, const GridPoint &low, const GridPoint &high) {
      const auto a = restricted(low, high, cells.leaves[first], axis), b = restricted(low, high, cells.leaves[second], axis) ;
      if(a) divided[{first, faceIndex(axis, true)}] |= a ;
      if(b) divided[{second, faceIndex(axis, false)}] |= b ;
    }) ;
    std::vector<FaceBalanceRequest> result ;
    for(const auto &entry : divided)
      result.push_back({int(topology.id()), int(entry.first.first), int(entry.first.second), directions ? entry.second : 0}) ;
    return result ;
  }

  /// Grade compact native neighbors and retain their common rectangles in one traversal.
  std::vector<FaceBalanceRequest> CompactHexCell::nativeFaceRequests(EntityId face, const CompactHexCell &right,
      unsigned difference, NeighborGrading grading, bool divisions, bool directions,
      std::vector<GridRectangle> *matchedFaces) const {
    const NativeBoxes leftBoxes(*this), rightBoxes(right) ;
    const FaceAxes a(topology, face), b(right.topology, face) ;
    const FaceTopology leftFace(topology, a.face), rightFace(right.topology, b.face) ;
    for(unsigned v = 0; v < 4; ++v)
      if(leftFace.vertexId(v) != rightFace.vertexId(v))
        throw std::invalid_argument("shared hex face vertices disagree") ;

    const bool leftReverse = topology.faceOrientation(a.face) >= 4, rightReverse = right.topology.faceOrientation(b.face) >= 4 ;
    if(leftReverse == rightReverse)
      throw std::invalid_argument("shared hex faces require opposite directions") ;
    const int dimension = grading == NeighborGrading::faces ? 2 : grading == NeighborGrading::edges ? 1 : 0 ;
    std::set<int> leftRequests, rightRequests ;
    std::map<unsigned, unsigned> leftDivided, rightDivided ;
    std::vector<GridRectangle> matches ;
    for(unsigned i = 0; i < leftBoxes.leaves.size(); ++i) {
      const auto &own = leftBoxes.leaves[i] ;
      if(!a.incident(own)) continue ;
      const auto low = a.lower(own), high = a.upper(own) ;
      rightBoxes.visit([&](const Box &other) {
        return b.incident(other) && contact(low, high, b.lower(other), b.upper(other)) >= dimension ;
      }, [&](const Box &other, unsigned j) {
        grade(leftRequests, i, own.depth, other.depth, difference) ;
        grade(rightRequests, j, other.depth, own.depth, difference) ;
        const auto otherLow = b.lower(other), otherHigh = b.upper(other) ;
        if(contact(low, high, otherLow, otherHigh) != 2) return ;

        FacePoint begin, end ;
        for(unsigned d = 0; d < 2; ++d) {
          begin[d] = std::max(low[d], otherLow[d]) ;
          end[d] = std::min(high[d], otherHigh[d]) ;
        }

        if(divisions || directions) {
          if(begin[0]>low[0] || end[0]<high[0]) leftDivided[i]|=1u<<a.u ;
          if(begin[1]>low[1] || end[1]<high[1]) leftDivided[i]|=1u<<a.v ;
          if(begin[0]>otherLow[0] || end[0]<otherHigh[0]) rightDivided[j]|=1u<<b.u ;
          if(begin[1]>otherLow[1] || end[1]<otherHigh[1]) rightDivided[j]|=1u<<b.v ;
        }

        if(matchedFaces) {
          if(matches.size() == outputLimits.faces)
            throw std::length_error("compact shared-face limit exceeded") ;
          matches.push_back({{{begin[0], begin[1], 0}}, {{end[0], end[1], 0}},
            {{{0, i, a.face}, {1, j, b.face}}}, leftReverse}) ;
        }
      }) ;
    }

    if(grading != NeighborGrading::faces) {
      const auto sameSide = [&](const NativeBoxes &cells, const FaceAxes &axes, std::set<int> &requests) {
        for(const auto &own : cells.leaves)
          if(axes.incident(own)) {
            const auto low = axes.lower(own), high = axes.upper(own) ;
            cells.visit([&](const Box &other) {
              return axes.incident(other) && contact(low, high, axes.lower(other), axes.upper(other)) >= dimension ;
            }, [&](const Box &other, unsigned j) {
              grade(requests, j, other.depth, own.depth, difference) ;
            }) ;
          }
      } ;

      sameSide(leftBoxes, a, leftRequests) ;
      sameSide(rightBoxes, b, rightRequests) ;
    }
    std::vector<FaceBalanceRequest> result ;
    for(int leaf : leftRequests) result.push_back({int(topology.id()), leaf, -1}) ;
    for(int leaf : rightRequests) result.push_back({int(right.topology.id()), leaf, -1}) ;
    for(const auto &entry : leftDivided)
      result.push_back({int(topology.id()), int(entry.first), int(a.face), directions ? entry.second : 0}) ;
    for(const auto &entry : rightDivided)
      result.push_back({int(right.topology.id()), int(entry.first), int(b.face), directions ? entry.second : 0}) ;
    if(matchedFaces) *matchedFaces = std::move(matches) ;
    return result ;
  }

  /// Emit boundary leaves directly; there is no opposing cover to intersect.
  std::vector<GridRectangle> CompactHexCell::nativeFaceRectangles(EntityId face) const {
    const NativeBoxes cells(*this) ;
    const FaceAxes axes(topology, face) ;
    std::vector<GridRectangle> result ;
    for(unsigned i = 0; i < cells.leaves.size(); ++i) {
      const auto &box = cells.leaves[i] ;
      if(!axes.incident(box)) continue ;
      const auto low = axes.lower(box), high = axes.upper(box) ;
      result.push_back({{{low[0], low[1], 0}}, {{high[0], high[1], 0}},
        {{{0, i, axes.face}, {0, i, axes.face}}}, topology.faceOrientation(axes.face) >= 4}) ;
    }
    return result ;
  }
}
}
