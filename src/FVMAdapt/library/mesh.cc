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

#include <FVMAdapt/mesh.h>
#include <FVMAdapt/parametric/native_cell.h>
#include <FVMAdapt/parametric/hex_plan.h>
#include "parametric/exact_geometry.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace Loci {
namespace FVMAdapt {
  namespace {
    const BoundaryLimits meshLimits = {1000000,8000000} ;

    /// Find the local face index for an original face ID.
    unsigned faceIndex(const CellTopology &topology, EntityId face) {
      for(unsigned f = 0; f < referenceElement(topology.shape()).boundaryCount; ++f)
        if(topology.faceId(f) == face) return f ;
      throw std::invalid_argument("face is absent from parametric root") ;
    }

    /// Map retained tree-node IDs to the current output leaf indices.
    std::map<TreeNodeId, int> leafNumbers(const AffineSubdivision &history) {
      std::map<TreeNodeId, int> result ;
      const auto leaves = history.history().leafIds() ;
      if(leaves.size() > std::size_t(std::numeric_limits<int>::max()))
        throw std::length_error("too many parametric leaves") ;
      for(std::size_t i = 0; i < leaves.size(); ++i) result.emplace(leaves[i], int(i)) ;
      return result ;
    }

    /// Return refinement depths in output leaf order.
    std::vector<int> leafDepths(const AffineSubdivision &history) {
      std::vector<int> result ;
      for(auto id : history.history().leafIds())
        result.push_back(history.history().path(id).size()) ;
      return result ;
    }

    /// List original vertices in the shared face orientation.
    std::vector<EntityId> faceVertices(const CellTopology &topology, unsigned face) {
      const auto &boundary = referenceElement(topology.shape()).boundaries[face] ;
      std::vector<EntityId> result(boundary.vertexCount) ;
      for(unsigned v = 0; v < boundary.vertexCount; ++v)
        result[orientedVertex(boundary.shape, topology.faceOrientation(face), v)] = topology.vertexId(boundary.vertices[v]) ;
      return result ;
    }

    /// Shared original faces have the same vertices and opposite outward directions.
    void checkSharedFace(EntityId face, const CellTopology &left, const CellTopology &right) {
      const auto lf = faceIndex(left, face), rf = faceIndex(right, face) ;
      const auto count = referenceElement(left.shape()).boundaries[lf].vertexCount ;
      if(faceVertices(left, lf) != faceVertices(right, rf) ||
         (left.faceOrientation(lf) < count) == (right.faceOrientation(rf) < count))
        throw std::invalid_argument("shared parametric face connectivity or orientation differs") ;
    }

    /// Shared-face points and completed segments, indexed once for all emitted loops.
    class FacePoints {
      struct Node {
        VertexKey key ;
        unsigned index = 0 ;
      } ;

      using Entry = std::map<ReferencePoint, Node>::value_type ;
      const CellTopology &topology_ ;
      FaceTopology face_ ;
      std::map<ReferencePoint, Node> points_ ;
      std::vector<const Entry *> nodes_ ;
      std::map<std::pair<unsigned, unsigned>, std::vector<unsigned>> segments_ ;

      /// Complete one undirected segment in increasing point-index order, including both ends.
      const std::vector<unsigned> &segment(unsigned first, unsigned second) {
        const auto ends = std::minmax(first, second) ;
        auto found = segments_.find(ends) ;
        if(found != segments_.end()) return found->second ;

        const auto &a = nodes_[ends.first]->first, &b = nodes_[ends.second]->first ;
        const unsigned axis = a[0] == b[0] ? 1 : 0 ;
        if(a[axis] == b[axis]) throw std::logic_error("zero-length parametric polygon edge") ;
        const detail::Exact dx = detail::exact(b[0])-detail::exact(a[0]) ;
        const detail::Exact dy = detail::exact(b[1])-detail::exact(a[1]) ;
        std::vector<unsigned> interior ;
        for(const auto *node : nodes_) {
          const auto &p = node->first ;
          if(p == a || p == b ||
             p[0] < std::min(a[0], b[0]) || p[0] > std::max(a[0], b[0]) ||
             p[1] < std::min(a[1], b[1]) || p[1] > std::max(a[1], b[1])) continue ;
          if(dx*(detail::exact(p[1])-detail::exact(a[1])) ==
             dy*(detail::exact(p[0])-detail::exact(a[0]))) interior.push_back(node->second.index) ;
        }

        const bool increasing = a[axis] < b[axis] ;
        std::sort(interior.begin(), interior.end(), [&](unsigned x, unsigned y) {
          return increasing ? nodes_[x]->first[axis] < nodes_[y]->first[axis]
                            : nodes_[y]->first[axis] < nodes_[x]->first[axis] ;
        }) ;
        std::vector<unsigned> points{ends.first} ;
        points.insert(points.end(), interior.begin(), interior.end()) ;
        points.push_back(ends.second) ;
        return segments_.emplace(ends, std::move(points)).first->second ;
      }

    public:
      FacePoints(const CellTopology &topology, unsigned face)
        : topology_(topology), face_(topology, face) {}

      /// Classify each reconciled point once in the shared face coordinates.
      void add(const std::vector<ReferencePoint> &vertices) {
        for(const auto &point : vertices)
          if(points_.find(point) == points_.end())
            points_.emplace(point, Node{face_.vertexKey(point)}) ;
      }

      /// Validate supplied keys, including valid root points outside this face.
      void addBoundaryNodes(const std::vector<VertexKey> &keys) {
        const std::set<VertexKey> unique(keys.begin(), keys.end()) ;
        for(const auto &key : unique) {
          ReferencePoint point ;
          if(face_.locateVertex(key, point)) points_.emplace(point, Node{key}) ;
          else if(!topology_.locateVertex(key, point))
            throw std::invalid_argument("supplied boundary node is absent from parametric root") ;
        }
      }

      /// Finish point insertion before building segment and polygon indices.
      void index() {
        if(points_.size() > std::size_t(std::numeric_limits<int>::max()))
          throw std::length_error("too many indexed output nodes") ;
        nodes_.reserve(points_.size()) ;
        for(auto &node : points_) {
          node.second.index = nodes_.size() ;
          nodes_.push_back(&node) ;
        }
      }

      /// Insert agreed edge points without changing the polygon's start or direction.
      std::vector<int> completeLoop(const std::vector<ReferencePoint> &vertices, bool reversed) {
        const auto point = [&](std::size_t i) {
          return points_.at(vertices[reversed ? vertices.size()-1-i : i]).index ;
        } ;
        std::vector<int> result ;
        for(std::size_t edge = 0; edge < vertices.size(); ++edge) {
          const auto first = point(edge), second = point((edge+1)%vertices.size()) ;
          const auto &points = segment(first, second) ;
          if(first < second) result.insert(result.end(), points.begin(), points.end()-1) ;
          else result.insert(result.end(), points.rbegin(), points.rend()-1) ;
          if(result.size() > meshLimits.vertices)
            throw std::length_error("parametric polygon vertex limit exceeded") ;
        }
        return result ;
      }

      /// Include vertices from leaves that touch this face along an edge only.
      void includeContacts(std::vector<BoundaryMatch> &pieces, const NativeFaceData &first,
                           const NativeFaceData &second) {
        for(const auto &piece : pieces) add(piece.vertices) ;
        const auto count = points_.size() ;
        for(const auto &contact : first.contacts) add(contact.points) ;
        if(&first != &second)
          for(const auto &contact : second.contacts) add(contact.points) ;
        if(points_.size() == count) return ;

        index() ;
        for(auto &piece : pieces) {
          const auto loop = completeLoop(piece.vertices, false) ;
          piece.vertices.clear() ;
          for(int i : loop) piece.vertices.push_back(nodes_[i]->first) ;
        }
      }

      /// Keep used points in key order and translate loops without repeating key searches.
      IndexedMeshFaces finish(std::vector<std::vector<int>> faces) const {
        std::vector<bool> used(nodes_.size(), false) ;
        for(const auto &face : faces)
          for(std::size_t i = 2; i < face.size(); ++i) used[face[i]] = true ;
        std::vector<const Entry *> nodes ;
        for(unsigned i = 0; i < nodes_.size(); ++i)
          if(used[i])
            nodes.push_back(nodes_[i]) ;
        std::sort(nodes.begin(), nodes.end(), [](const Entry *a, const Entry *b) {
          return a->second.key < b->second.key ;
        }) ;
        IndexedMeshFaces result ;
        result.nodes.reserve(nodes.size()) ;
        result.coordinates.reserve(nodes.size()) ;

        std::vector<int> numbers(nodes_.size(), -1) ;
        for(const auto *node : nodes) {
          numbers[node->second.index] = result.nodes.size() ;
          result.nodes.push_back(node->second.key) ;
          result.coordinates.push_back(node->first) ;
        }

        for(auto &face : faces)
          for(std::size_t i = 2; i < face.size(); ++i) face[i] = numbers[face[i]] ;
        std::sort(faces.begin(), faces.end(), [](const auto &a, const auto &b) {
          return std::lexicographical_compare(a.begin()+2, a.end(), b.begin()+2, b.end()) ;
        }) ;
        result.faces = std::move(faces) ;
        return result ;
      }
    } ;

    /// Complete common-frame divisions in the original left face's outward direction.
    IndexedMeshFaces indexedFaceDivisions(EntityId face, const CellTopology &left,
        const std::vector<BoundaryMatch> &matches, const std::vector<VertexKey> &edgeNodes, bool neighbor) {
      const unsigned original = faceIndex(left, face) ;
      const auto &boundary = referenceElement(left.shape()).boundaries[original] ;
      FacePoints points(left, original) ;
      for(const auto &match : matches) points.add(match.vertices) ;
      points.addBoundaryNodes(edgeNodes) ;
      points.index() ;

      const bool reversed = left.faceOrientation(original) >= boundary.vertexCount ;
      std::vector<std::vector<int>> faces ;
      faces.reserve(matches.size()) ;
      for(const auto &match : matches) {
        const auto loop = points.completeLoop(match.vertices, reversed) ;
        std::vector<int> row{int(match.first.child), neighbor ? int(match.second.child) : -1} ;
        row.reserve(2+loop.size()) ;
        row.insert(row.end(), loop.begin(), loop.end()) ;
        faces.push_back(std::move(row)) ;
      }
      return points.finish(std::move(faces)) ;
    }

    /// Expand an indexed result only for callers needing repeated vertex keys.
    std::vector<ParametricFace> expandFaces(const IndexedMeshFaces &indexed) {
      std::vector<ParametricFace> faces ;
      faces.reserve(indexed.faces.size()) ;
      for(const auto &row : indexed.faces) {
        ParametricFace face{{}, row[0], row[1]} ;
        face.vertices.reserve(row.size()-2) ;
        for(std::size_t i = 2; i < row.size(); ++i)
          face.vertices.push_back(indexed.nodes[row[i]]) ;
        faces.push_back(std::move(face)) ;
      }
      return faces ;
    }

    /// Collect contacts not represented by positive-area faces, in shared face coordinates.
    std::vector<NativeFaceContact> faceContacts(const CellTopology &topology, const AffineSubdivision &history,
        unsigned boundary, const std::vector<BoundaryUse> &cover) {
      // Native tensor children touching an original face always have a face on it.
      if(topology.shape() == Shape::hex) return {} ;

      const auto leaves = history.history().leafIds() ;
      if(cover.size() == leaves.size()) return {} ;
      const auto numbers = leafNumbers(history) ;
      std::set<TreeNodeId> covered ;
      for(const auto &use : cover) covered.insert(leaves.at(use.face.child)) ;
      const auto shape = referenceElement(topology.shape()).boundaries[boundary].shape ;
      const auto orientation = topology.faceOrientation(boundary) ;
      std::vector<NativeFaceContact> contacts ;
      std::vector<TreeNodeId> pending{0} ;

      while(!pending.empty()) {
        const auto id = pending.back() ;
        pending.pop_back() ;
        if(covered.count(id)) continue ;
        const auto &child = history.node(id).cell ;
        const auto &element = referenceElement(child.shape) ;
        std::vector<ReferencePoint> points(element.vertexCount) ;
        std::vector<bool> onFace(element.vertexCount) ;
        bool touches = false ;

        for(unsigned v = 0; v < element.vertexCount; ++v) {
          points[v] = child.placement.apply(referenceVertex(child.shape, v)) ;
          onFace[v] = onBoundary(topology.shape(), boundary, points[v]) ;
          touches = touches || onFace[v] ;
        }

        if(!touches) continue ;
        const auto children = history.history().children(id) ;
        if(!children.empty()) {
          for(auto next : children) pending.push_back(next) ;
          continue ;
        }

        const int leaf = numbers.at(id) ;
        for(unsigned v = 0; v < element.vertexCount; ++v)
          if(onFace[v]) {
            points[v] = orientReferencePoint(shape, orientation, boundaryCoordinates(topology.shape(), boundary, points[v])) ;
            contacts.push_back({leaf, {points[v]}}) ;
          }

        for(unsigned e = 0; e < element.edgeCount; ++e) {
          const auto a = element.edges[e][0], b = element.edges[e][1] ;
          if(onFace[a] && onFace[b]) contacts.push_back({leaf, {points[a], points[b]}}) ;
        }
      }
      return contacts ;
    }

    /// Require shared coordinates to fit the module's signed-int node records.
    void checkFacePoint(const ReferencePoint &point) {
      for(const auto &coordinate : point) {
        checkedExactInteger<int>(coordinate.numerator()) ;
        checkedExactInteger<int>(coordinate.denominator()) ;
      }
    }

    /// Grade matched face, edge and vertex contacts without constructing output polygons.
    std::vector<int> gradeFaceContacts(const std::vector<BoundaryMatch> &matches,
        const std::vector<NativeFaceContact> &contacts, const std::vector<int> &depths,
        int offset, unsigned difference, NeighborGrading grading) {
      std::set<int> required ;
      const auto grade = [&](const std::set<int> &cells) {
        int maximum = 0 ;
        for(int cell : cells) maximum = std::max(maximum, depths.at(cell)) ;
        for(int cell : cells)
          if(unsigned(maximum-depths.at(cell)) > difference)
            required.insert(cell) ;
      } ;

      using Cells = std::set<int> ;
      using Segment = std::pair<ReferencePoint, ReferencePoint> ;
      std::map<ReferencePoint, Cells> points ;
      std::map<Segment, Cells> segments ;
      const auto addPoint = [&](const ReferencePoint &point, const Cells &cells) {
        auto inserted = points.emplace(point, Cells{}) ;
        if(inserted.second) checkFacePoint(point) ;
        inserted.first->second.insert(cells.begin(), cells.end()) ;
      } ;

      const auto addSegment = [&](const ReferencePoint &first, const ReferencePoint &second, const Cells &cells) {
        auto &owners = segments[std::minmax(first, second)] ;
        owners.insert(cells.begin(), cells.end()) ;
      } ;
      for(const auto &match : matches) {
        const Cells cells{int(match.first.child), offset+int(match.second.child)} ;
        grade(cells) ;
        for(unsigned v = 0; v < match.vertices.size(); ++v) {
          const auto &point = match.vertices[v] ;
          if(grading == NeighborGrading::faces) checkFacePoint(point) ;
          else {
            addPoint(point, cells) ;
            addSegment(point, match.vertices[(v+1)%match.vertices.size()], cells) ;
          }
        }
      }

      if(grading == NeighborGrading::faces) return {required.begin(), required.end()} ;
      for(const auto &contact : contacts) {
        const Cells cells{contact.leaf} ;
        for(const auto &point : contact.points) addPoint(point, cells) ;
        if(contact.points.size() == 2)
          addSegment(contact.points[0], contact.points[1], cells) ;
      }

      // Split contact segments at observed points; polygon loops and global node keys are unnecessary.
      std::map<Segment, Cells> edges ;
      for(const auto &segment : segments) {
        const auto &first = segment.first.first, &last = segment.first.second ;
        const auto dx = detail::exact(last[0])-detail::exact(first[0]) ;
        const auto dy = detail::exact(last[1])-detail::exact(first[1]) ;
        const ReferencePoint *previous = nullptr ;
        for(auto point = points.lower_bound(first); point != points.end() && point->first[0] <= last[0]; ++point) {
          const auto &p = point->first ;
          if(p[1] < std::min(first[1], last[1]) || p[1] > std::max(first[1], last[1]))
            continue ;
          if(dx != 0 && dy != 0 && dx*(detail::exact(p[1])-detail::exact(first[1])) !=
                                  dy*(detail::exact(p[0])-detail::exact(first[0]))) continue ;
          if(grading == NeighborGrading::vertices)
            point->second.insert(segment.second.begin(), segment.second.end()) ;
          else if(previous) {
            auto &owners = edges[{*previous, p}] ;
            owners.insert(segment.second.begin(), segment.second.end()) ;
          }

          previous = &p ;
        }
      }
      if(grading == NeighborGrading::vertices)
        for(const auto &point : points)
          grade(point.second) ;
      else
        for(const auto &edge : edges) grade(edge.second) ;
      return {required.begin(), required.end()} ;
    }

    /// A piece spans an axis if it reaches both ends of the leaf face along that axis.
    /// Test in the shared frame so a quad cut from a triangle needs no inverse map.
    template<class Vertex>
    unsigned faceDirections(Shape shape, unsigned face, const std::vector<ReferencePoint> &points, Vertex vertex) {
      const auto &element = referenceElement(shape) ;
      const auto &side = element.boundaries[face] ;
      std::array<ReferencePoint, 4> corners ;
      for(unsigned v = 0; v < side.vertexCount; ++v) corners[v] = vertex(v) ;

      // On a triangular end one of the extremes can be a single vertex.
      const auto touches = [&](unsigned first, unsigned last) {
        for(const auto &p : points)
          if(first == last ? p == corners[first] : detail::onEdge(p, corners[first], corners[last]))
            return true ;
        return false ;
      } ;
      unsigned directions = 0 ;
      for(unsigned d = 0; d < 3; ++d) {
        unsigned first[2] = {side.vertexCount, side.vertexCount}, last[2] = {0,0} ;

        for(unsigned v = 0; v < side.vertexCount; ++v) {
          const unsigned end = element.vertices[side.vertices[v]][d] == 1 ;
          first[end] = std::min(first[end], v) ;
          last[end] = v ;
        }

        if(first[0] == side.vertexCount || first[1] == side.vertexCount) continue ;
        if(!touches(first[0], last[0]) || !touches(first[1], last[1])) directions |= 1u << d ;
      }
      if(shape == Shape::prism && (directions&3)) directions |= 3 ;
      return directions ;
    }

    struct FacePieces {
      unsigned count = 0, directions = 0 ;
    } ;

    using DividedFaces = std::map<std::pair<int, int>, FacePieces> ;

    /// Request splits for leaf faces covered by more than one neighboring piece.
    std::vector<FaceBalanceRequest> dividedFaceRequests(EntityId root, const DividedFaces &pieces, bool directions) {
      std::vector<FaceBalanceRequest> out ;
      for(const auto &p : pieces)
        if(p.second.count > 1) {
          // A division without a restricted coordinate range needs the full split.
          const auto axes = directions && !p.second.directions ? 7 : p.second.directions ;
          out.push_back({int(root), p.first.first, p.first.second, axes}) ;
        }
      return out ;
    }

    /// Reuse matched shared-face pieces to identify divided leaf faces and axes.
    std::vector<FaceBalanceRequest> dividedFaceRequests(const CellTopology &left, const NativeFaceData &lf,
        const CellTopology &right, const NativeFaceData &rf, const std::vector<BoundaryMatch> &matches, bool directions) {
      DividedFaces a, b ;
      for(const auto &m : matches) {
        ++a[{m.first.child, m.first.boundary}].count ;
        ++b[{m.second.child, m.second.boundary}].count ;
      }

      if(directions) {
        // Locate each leaf face in the shared frame.
        const auto index = [](const std::vector<BoundaryUse> &cover) {
          std::map<std::pair<unsigned, unsigned>, const BoundaryUse *> uses ;
          for(const auto &use : cover)
            uses.emplace(std::make_pair(use.face.child, use.face.boundary), &use) ;
          return uses ;
        } ;

        const auto firstUses = index(lf.cover), secondUses = index(rf.cover) ;
        const auto collect = [&](DividedFaces &parts, const BoundaryUse &side, Shape shape,
                                 const std::vector<ReferencePoint> &points) {
          auto &part = parts.at({side.face.child, side.face.boundary}) ;
          if(part.count <= 1 || (shape != Shape::hex && shape != Shape::prism)) return ;
          part.directions |= faceDirections(shape, side.face.boundary, points, [&](unsigned v) {
            return side.placement.apply(referenceVertex(side.shape, v)) ;
          }) ;
        } ;

        for(const auto &m : matches) {
          collect(a, *firstUses.at({m.first.child, m.first.boundary}),
                  lf.shapes.at(m.first.child), m.vertices) ;
          collect(b, *secondUses.at({m.second.child, m.second.boundary}),
                  rf.shapes.at(m.second.child), m.vertices) ;
        }
      }
      auto out = dividedFaceRequests(left.id(), a, directions) ;
      const auto other = dividedFaceRequests(right.id(), b, directions) ;
      out.insert(out.end(), other.begin(), other.end()) ;
      return out ;
    }
  }

  /// Choose a full balancing split or an in-plane split preserving the extrusion thickness.
  SplitOperation parametricGradingSplit(const GeometryMap &root, int axis) {
    if(axis == -1) return isotropicSplit(root.shape()) ;
    if(axis < 0 || axis > 2)
      throw std::invalid_argument("parametricExtrusionAxis must be -1, 0, 1 or 2") ;
    if(root.shape() != Shape::hex && root.shape() != Shape::prism)
      throw std::invalid_argument("parametric extrusion requires hexes or prisms") ;
    if(!dynamic_cast<const CornerMap *>(&root))
      throw std::invalid_argument("parametric extrusion requires a native corner map") ;

    const auto &element = referenceElement(root.shape()) ;
    std::vector<Point> corners ;
    double scale = 0 ;
    for(unsigned v = 0; v < element.vertexCount; ++v) {
      corners.push_back(root.evaluate(element.vertices[v]).position) ;
      for(unsigned d = 0; d < 3; ++d)
        scale = std::max(scale, std::abs(corners.back()[d]-corners.front()[d])) ;
    }

    const double tolerance = 64*std::numeric_limits<double>::epsilon()*scale ;
    for(unsigned direction = root.shape() == Shape::prism ? 2 : 0; direction < 3; ++direction) {
      bool matches = true ;
      double thickness = 0, plane = 0 ;
      bool first = true ;
      for(unsigned v = 0; v < element.vertexCount; ++v)
        if(element.vertices[v][direction] == 0) {
          unsigned other = 0 ;
          Point opposite = element.vertices[v] ;
          opposite[direction] = 1 ;
          while(other < element.vertexCount && element.vertices[other] != opposite) ++other ;
          if(other == element.vertexCount) {
            matches = false ;
            break ;
          }

          const double length = corners[other][axis]-corners[v][axis] ;
          if(first) {
            thickness = length ;
            plane = corners[v][axis] ;
            first = false ;
          }

          if(thickness == 0 || !std::isfinite(thickness) || std::abs(length-thickness) > tolerance ||
             std::abs(corners[v][axis]-plane) > tolerance) matches = false ;
          for(unsigned d = 0; d < 3; ++d)
            if(int(d) != axis && std::abs(corners[v][d]-corners[other][d]) > tolerance)
              matches = false ;
        }

      if(!matches) continue ;
      if(root.shape() == Shape::prism) {
        PrismSplit split ;
        split.base = TriangleSplit::uniform4() ;
        return split ;
      }
      TensorSplit split ;
      for(unsigned d = 0; d < 3; ++d)
        if(d != direction)
          split.cuts[d] = {Fraction(1, 2)} ;
      return split ;
    }
    throw std::invalid_argument("cell is not a straight extrusion along parametricExtrusionAxis") ;
  }

  /// Choose a balancing split and verify that existing leaves preserve the extrusion thickness.
  SplitOperation parametricGradingSplit(const AffineSubdivision &history, int axis) {
    const auto &saved = history.history() ;
    const auto root = saved.geometry().map(saved.node(0).map) ;
    auto request = parametricGradingSplit(*root, axis) ;
    if(axis == -1) return request ;
    unsigned direction = 2 ;
    if(const auto *tensor = std::get_if<TensorSplit>(&request))
      for(unsigned d = 0; d < 3; ++d)
        if(tensor->cuts[d].empty())
          direction = d ;

    for(auto id : saved.leafIds()) {
      const auto &cell = history.node(id).cell ;
      bool lower = false, upper = false ;
      for(unsigned v = 0; v < referenceElement(cell.shape).vertexCount; ++v) {
        const auto q = cell.placement.apply(referenceVertex(cell.shape, v))[direction] ;
        if(q == Fraction(0)) lower = true ;
        else if(q == Fraction(1)) upper = true ;
        else throw std::invalid_argument("parametric split divides the protected extrusion direction") ;
      }

      if(!lower || !upper)
        throw std::invalid_argument("parametric child does not span the extrusion thickness") ;
    }
    return request ;
  }

  /// Select whether balancing checks neighbors across faces, edges or vertices.
  NeighborGrading parametricGrading(const std::string &name) {
    if(name == "faces") return NeighborGrading::faces ;
    if(name == "edges") return NeighborGrading::edges ;
    if(name == "vertices") return NeighborGrading::vertices ;
    throw std::invalid_argument("parametricGrading must be faces, edges or vertices") ;
  }

  /// Recover a standard element or a closed polygon shell from outward face loops.
  CellTopology parametricCellTopology(EntityId cell, const std::vector<EntityId> &faces,
      const std::vector<std::vector<EntityId>> &outwardFaces,
      const std::vector<EntityId> &edges, const std::vector<std::array<EntityId, 2>> &edgeEnds) {
    if(faces.size() != outwardFaces.size() || edges.size() != edgeEnds.size())
      throw std::invalid_argument("parametric topology ID and connectivity counts differ") ;

    std::optional<NativeCell> recognized ;
    try {
      recognized = recognizeNativeCell(outwardFaces) ;
    } catch(const std::invalid_argument &) { /* A general shell is checked below. */ }
    std::map<std::array<EntityId, 2>, EntityId> byEnds ;
    std::map<EntityId, std::array<EntityId, 2>> byId ;
    for(std::size_t i = 0; i < edges.size(); ++i) {
      auto ends = edgeEnds[i] ;
      std::sort(ends.begin(), ends.end()) ;
      const auto a = byEnds.emplace(ends, edges[i]) ;
      const auto b = byId.emplace(edges[i], ends) ;
      if(ends[0] == ends[1] || (!a.second && a.first->second != edges[i]) || (!b.second && b.first->second != ends))
        throw std::invalid_argument("parametric edge IDs and endpoints disagree") ;
    }

    if(!recognized) {
      std::set<EntityId> used ;
      for(const auto &face : outwardFaces) used.insert(face.begin(), face.end()) ;
      std::vector<EntityId> vertices(used.begin(), used.end()), sortedEdges, sortedFaces ;
      std::map<EntityId, unsigned> index ;
      for(unsigned v = 0; v < vertices.size(); ++v) index.emplace(vertices[v], v) ;
      std::vector<std::array<unsigned, 2>> localEdges ;
      std::vector<std::vector<unsigned>> localFaces ;
      for(const auto &edge : byId) {
        sortedEdges.push_back(edge.first) ;
        localEdges.push_back({{index.at(edge.second[0]), index.at(edge.second[1])}}) ;
      }

      std::map<EntityId, std::vector<EntityId>> ordered ;
      for(unsigned f = 0; f < faces.size(); ++f)
        if(!ordered.emplace(faces[f], outwardFaces[f]).second)
          throw std::invalid_argument("original cell repeats a face ID") ;
      for(const auto &entry : ordered) {
        sortedFaces.push_back(entry.first) ;
        std::vector<unsigned> loop ;
        for(auto v : entry.second) loop.push_back(index.at(v)) ;
        if(!loop.empty())
          std::rotate(loop.begin(), std::min_element(loop.begin(), loop.end()), loop.end()) ;
        localFaces.push_back(std::move(loop)) ;
      }

      return CellTopology(cell, std::move(vertices), std::move(sortedEdges), std::move(sortedFaces),
        std::move(localEdges), std::move(localFaces)) ;
    }
    const auto &native = *recognized ;
    const auto &element = referenceElement(native.shape) ;
    std::vector<EntityId> nativeEdges, nativeFaces ;
    for(unsigned e = 0; e < element.edgeCount; ++e) {
      std::array<EntityId, 2> ends{{native.vertices[element.edges[e][0]], native.vertices[element.edges[e][1]]}} ;
      std::sort(ends.begin(), ends.end()) ;
      const auto found = byEnds.find(ends) ;
      if(found == byEnds.end())
        throw std::invalid_argument("parametric root edge is missing") ;
      nativeEdges.push_back(found->second) ;
    }

    for(unsigned f : native.faces) nativeFaces.push_back(faces[f]) ;
    return CellTopology(native.shape, cell, native.vertices, nativeEdges, nativeFaces) ;
  }

  /// Original IDs and either a standard shape or explicit face/edge connectivity. IDs fit nonnegative int.
  std::vector<int> encodeParametricTopology(const CellTopology &topology) {
    std::vector<int> result = topology.isStandard() ? std::vector<int>{1, int(topology.shape())} : std::vector<int>{2} ;
    const auto append = [&](EntityId id) {
      if(id > EntityId(std::numeric_limits<int>::max()))
        throw std::overflow_error("parametric topology ID exceeds int range") ;
      result.push_back(int(id)) ;
    } ;

    append(topology.id()) ;
    if(!topology.isStandard()) {
      append(topology.vertexCount()) ;
      append(topology.edgeCount()) ;
      append(topology.faceCount()) ;
    }

    for(unsigned v = 0; v < topology.vertexCount(); ++v) append(topology.vertexId(v)) ;
    for(unsigned e = 0; e < topology.edgeCount(); ++e) {
      append(topology.edgeId(e)) ;
      if(!topology.isStandard())
        for(auto v : topology.edgeVertices(e))
          append(v) ;
    }

    for(unsigned f = 0; f < topology.faceCount(); ++f) {
      append(topology.faceId(f)) ;
      if(!topology.isStandard()) {
        const auto loop = topology.faceVertices(f) ;
        append(loop.size()) ;
        for(auto v : loop)
          append(v) ;
      }
    }
    return result ;
  }

  /// Restore cell connectivity from its encoded face and edge lists.
  CellTopology decodeParametricTopology(const std::vector<int> &record) {
    if(record.size() < 3 || (record[0] != 1 && record[0] != 2) || std::any_of(record.begin(), record.end(), [](int id) {
         return id < 0 ;
    }))
      throw std::invalid_argument("invalid parametric topology record") ;
    if(record[0] == 2) {
      std::size_t cursor = 1 ;
      const auto take = [&]() {
        if(cursor == record.size()) throw std::invalid_argument("truncated cell topology") ;
        return unsigned(record[cursor++]) ;
      } ;

      const auto id = take(), nv = take(), ne = take(), nf = take() ;
      if(std::size_t(nv)+3*std::size_t(ne)+5*std::size_t(nf) > record.size()-cursor)
        throw std::invalid_argument("cell topology counts exceed record length") ;
      std::vector<EntityId> vertices(nv), edges(ne), faces(nf) ;
      std::vector<std::array<unsigned, 2>> ends(ne) ;
      std::vector<std::vector<unsigned>> loops(nf) ;
      for(auto &v : vertices) v = take() ;
      for(unsigned e = 0; e < ne; ++e) {
        edges[e] = take() ;

        for(auto &v : ends[e])
          v = take() ;
      }
      for(unsigned f = 0; f < nf; ++f) {
        faces[f] = take() ;
        const auto count = take() ;
        if(count < 3 || count > record.size()-cursor)
          throw std::invalid_argument("invalid cell topology face size") ;
        loops[f].resize(count) ;

        for(auto &v : loops[f]) v = take() ;
      }
      if(cursor != record.size()) throw std::invalid_argument("trailing cell topology data") ;
      return CellTopology(id, std::move(vertices), std::move(edges), std::move(faces), std::move(ends), std::move(loops)) ;
    }

    const auto shape = Shape(record[1]) ;
    if(shape != Shape::tet && shape != Shape::pyramid && shape != Shape::prism && shape != Shape::hex)
      throw std::invalid_argument("parametric topology requires a native volume cell") ;
    const auto &element = referenceElement(shape) ;
    if(record.size() != 3+element.vertexCount+element.edgeCount+element.boundaryCount)
      throw std::invalid_argument("invalid parametric topology record length") ;

    auto v = record.begin()+3, e = v+element.vertexCount, f = e+element.edgeCount ;
    return CellTopology(shape, EntityId(record[2]), {v, e}, {e, f}, {f, record.end()}) ;
  }

  /// One accepted-connectivity traversal supplies all local grading inputs.
  LocalCellQueries parametricLocalQueries(const CellTopology &topology, const AffineSubdivision &history,
                                          unsigned difference, NeighborGrading grading) {
    const auto contacts = cellConnections(topology, history, grading, meshLimits) ;
    const auto depths = leafDepths(history) ;
    LocalCellQueries result ;
    std::set<int> required ;
    for(const auto &leaves : contacts.neighbors) {
      int maximum = 0 ;

      for(auto leaf : leaves) maximum = std::max(maximum, depths.at(leaf)) ;
      for(auto leaf : leaves)
        if(unsigned(maximum-depths.at(leaf)) > difference) required.insert(int(leaf)) ;
    }
    result.requests.assign(required.begin(), required.end()) ;
    for(const auto &edge : contacts.edges)
      result.edges.push_back({int(topology.edgeId(edge.edge)), int(topology.id()), int(edge.leaf), depths.at(edge.leaf),
        checkedExactInteger<int>(edge.lower.numerator()), checkedExactInteger<int>(edge.lower.denominator()),
        checkedExactInteger<int>(edge.upper.numerator()), checkedExactInteger<int>(edge.upper.denominator())}) ;

    for(const auto &vertex : contacts.vertices)
      result.vertices.push_back({{int(topology.vertexId(vertex[0])), int(vertex[1]), depths.at(vertex[1])}}) ;
    return result ;
  }

  /// Indices in history().leafIds() requiring a split within one original cell.
  std::vector<int> parametricLocalRequests(const CellTopology &topology, const AffineSubdivision &history,
      unsigned difference, NeighborGrading grading) {
    const auto contacts = cellContacts(topology, history, grading, meshLimits) ;
    const auto depths = leafDepths(history) ;
    std::set<int> required ;
    for(const auto &leaves : contacts) {
      int maximum = 0 ;
      for(unsigned leaf : leaves) maximum = std::max(maximum, depths.at(leaf)) ;
      for(unsigned leaf : leaves)
        if(unsigned(maximum-depths.at(leaf)) > difference) required.insert(int(leaf)) ;
    }
    return {required.begin(), required.end()} ;
  }

  /// Active leaf faces covered by multiple neighboring pieces, locally or across an original face.
  std::vector<FaceBalanceRequest> parametricDividedFaces(
    const CellTopology &topology, const AffineSubdivision &history, bool directions) {
    const auto boundary = assembleBoundaries(topology, history, meshLimits) ;
    const auto numbers = leafNumbers(history) ;
    DividedFaces pieces ;
    for(const auto &face : boundary.faces)
      for(const auto &side : face.sides)
        ++pieces[{numbers.at(side.cell.leaf), int(side.cell.boundary)}].count ;
    if(directions)
      for(const auto &face : boundary.faces)
        for(const auto &side : face.sides) {
          auto &part = pieces.at({numbers.at(side.cell.leaf), int(side.cell.boundary)}) ;
          const auto &cell = history.node(side.cell.leaf).cell ;
          if(part.count > 1 && (cell.shape == Shape::hex || cell.shape == Shape::prism)) {
            const auto &face = referenceElement(cell.shape).boundaries[side.cell.boundary] ;
            part.directions |= faceDirections(cell.shape, side.cell.boundary, side.points, [&](unsigned v) {
              return cell.placement.apply(referenceVertex(cell.shape, face.vertices[v])) ;
            }) ;
          }
        }
    return dividedFaceRequests(topology.id(), pieces, directions) ;
  }

  /// Active leaf faces covered by multiple neighboring pieces, locally or across an original face.
  std::vector<FaceBalanceRequest> parametricDividedFaces(EntityId face, const CellTopology &left, const AffineSubdivision &lh,
      const CellTopology &right, const AffineSubdivision &rh, bool directions) {
    const auto first = nativeFaceData(face, left, lh), second = nativeFaceData(face, right, rh) ;
    checkSharedFace(face, left, right) ;
    const auto shape = left.faceShape(faceIndex(left, face)) ;
    const auto matches = matchBoundaryCovers(shape, first.cover, second.cover, meshLimits.faces) ;
    return dividedFaceRequests(left, first, right, second, matches, directions) ;
  }

  /// Collect leaf faces and the edges and points of other leaves on this face.
  NativeFaceData nativeFaceCoverage(EntityId face, const CellTopology &topology, const AffineSubdivision &history) {
    NativeFaceData result ;
    const auto boundary = faceIndex(topology, face) ;
    result.cover = boundaryCover(topology, history, boundary) ;
    result.contacts = faceContacts(topology, history, boundary, result.cover) ;
    return result ;
  }

  /// Include the leaf data used to balance neighbors.
  NativeFaceData nativeFaceData(EntityId face, const CellTopology &topology, const AffineSubdivision &history) {
    auto result = nativeFaceCoverage(face, topology, history) ;
    result.depths = leafDepths(history) ;
    for(auto leaf : history.history().leafIds())
      result.shapes.push_back(history.node(leaf).cell.shape) ;
    return result ;
  }

  /// Keep edge contacts in the shared polygons even when grading uses faces alone.
  std::vector<BoundaryMatch> matchNativeFaces(EntityId face, const CellTopology &left,
      const NativeFaceData &first, const NativeFaceData &second) {
    const auto boundary = faceIndex(left, face) ;
    auto pieces = matchBoundaryCovers(left.faceShape(boundary), first.cover, second.cover, meshLimits.faces) ;
    if(!first.contacts.empty() || !second.contacts.empty())
      FacePoints(left, boundary).includeContacts(pieces, first, second) ;
    return pieces ;
  }

  /// Grade accepted shared-face contacts and optionally retain their common divisions.
  std::vector<FaceBalanceRequest> parametricFaceRequests(EntityId face, const CellTopology &left, const NativeFaceData &first,
      const CellTopology &right, const NativeFaceData &second, unsigned difference, NeighborGrading grading,
      bool divisions, bool directions, std::vector<BoundaryMatch> *matchedFaces) {
    checkSharedFace(face, left, right) ;
    auto matches = matchNativeFaces(face, left, first, second) ;
    auto depths = first.depths ;
    const auto maximum = std::size_t(std::numeric_limits<int>::max()) ;
    if(depths.size() > maximum || second.depths.size() > maximum-depths.size())
      throw std::length_error("too many shared-face leaves") ;

    const int offset = depths.size() ;
    depths.insert(depths.end(), second.depths.begin(), second.depths.end()) ;
    std::vector<NativeFaceContact> contacts ;
    if(grading != NeighborGrading::faces) {
      contacts = first.contacts ;
      for(auto contact : second.contacts) {
        contact.leaf += offset ;
        contacts.push_back(std::move(contact)) ;
      }
    }

    std::vector<FaceBalanceRequest> result ;
    for(int leaf : gradeFaceContacts(matches, contacts, depths, offset, difference, grading))
      result.push_back({int(leaf < offset ? left.id() : right.id()), leaf < offset ? leaf : leaf-offset, -1}) ;
    if(divisions || directions) {
      const auto divided = dividedFaceRequests(left, first, right, second, matches, directions) ;
      result.insert(result.end(), divided.begin(), divided.end()) ;
    }

    if(matchedFaces) *matchedFaces = std::move(matches) ;
    return result ;
  }

  /// Describe general native cells, then use the shared face-query implementation.
  std::vector<FaceBalanceRequest> parametricFaceRequests(EntityId face, const CellTopology &left, const AffineSubdivision &lh,
      const CellTopology &right, const AffineSubdivision &rh, unsigned difference, NeighborGrading grading,
      bool divisions, bool directions, std::vector<BoundaryMatch> *matchedFaces) {
    return parametricFaceRequests(face, left, nativeFaceData(face, left, lh), right, nativeFaceData(face, right, rh),
      difference, grading, divisions, directions, matchedFaces) ;
  }

  /// Original-edge rows in leaf order, with canonical directed coordinates.
  ParametricTrace parametricEdgeTrace(const CellTopology &topology, const AffineSubdivision &history) {
    const auto contacts = cellBoundaryContacts(topology, history, false, meshLimits) ;
    const auto depths = leafDepths(history) ;
    ParametricTrace result ;
    for(const auto &edge : contacts.edges)
      result.push_back({int(topology.edgeId(edge.edge)), int(topology.id()), int(edge.leaf), depths.at(edge.leaf),
        checkedExactInteger<int>(edge.lower.numerator()), checkedExactInteger<int>(edge.lower.denominator()),
        checkedExactInteger<int>(edge.upper.numerator()), checkedExactInteger<int>(edge.upper.denominator())}) ;
    return result ;
  }

  /// Find leaves too coarse for neighboring intervals on original edges.
  std::vector<int> parametricEdgeRequests(
    EntityId root, const ParametricTrace &trace, unsigned difference, NeighborGrading grading) {
    if(grading == NeighborGrading::faces) return {} ;
    for(const auto &row : trace)
      if(row.size() != 8) throw std::invalid_argument("invalid parametric edge interval") ;

    std::set<int> required ;
    for(const auto &row : trace) {
      const EdgeTraceRow own(row) ;
      if(own.rootCell() != int(root)) continue ;
      for(const auto &neighbor : trace) {
        const EdgeTraceRow other(neighbor) ;
        if(own.edge() != other.edge() || other.depth() <= own.depth() ||
           unsigned(other.depth()-own.depth()) <= difference)
          continue ;
        const auto lower = std::max(own.lower(), other.lower()) ;
        const auto upper = std::min(own.upper(), other.upper()) ;
        if(lower < upper || (grading == NeighborGrading::vertices && lower == upper))
          required.insert(own.leafIndex()) ;
      }
    }
    return {required.begin(), required.end()} ;
  }

  /// Maximum touching leaf depth at each original vertex, in native vertex order.
  std::vector<int> parametricVertexDepths(const CellTopology &topology, const AffineSubdivision &history) {
    const auto contacts = cellBoundaryContacts(topology, history, true, meshLimits) ;
    const auto depths = leafDepths(history) ;
    std::vector<int> result(topology.vertexCount(), 0) ;
    for(const auto &vertex : contacts.vertices)
      result[vertex[0]] = std::max(result[vertex[0]], depths.at(vertex[1])) ;
    return result ;
  }

  /// Find leaves too coarse for the shared depths at original vertices.
  std::vector<int> parametricVertexRequests(const CellTopology &topology, const AffineSubdivision &history,
      const std::map<EntityId, int> &depths, unsigned difference) {
    const auto contacts = cellBoundaryContacts(topology, history, true, meshLimits) ;
    const auto own = leafDepths(history) ;
    std::set<int> result ;
    for(const auto &vertex : contacts.vertices) {
      const int other = depths.at(topology.vertexId(vertex[0])), depth = own.at(vertex[1]) ;
      if(other > depth && unsigned(other-depth) > difference) result.insert(int(vertex[1])) ;
    }
    return {result.begin(), result.end()} ;
  }

  /// Sorted unique nodes owned by the original cell or face, including matching-cut intersections.
  std::vector<VertexKey> parametricCellNodes(const CellTopology &topology, const AffineSubdivision &history) {
    std::set<VertexKey> result ;
    for(const auto &face : assembleBoundaries(topology, history, meshLimits).faces)
      for(const auto &key : face.vertices)
        if(key.kind == EntityKind::cell)
          result.insert(key) ;
    return {result.begin(), result.end()} ;
  }

  /// List generated nodes in the reconciled shared-face subdivision.
  std::vector<VertexKey> parametricFaceNodes(EntityId face, const CellTopology &left,
      const AffineSubdivision &lh, const CellTopology *right, const AffineSubdivision *rh) {
    std::set<VertexKey> result ;
    for(const auto &piece : parametricFacePieces(face, left, lh, {}, right, rh))
      for(const auto &key : piece.vertices)
        if(key.kind == EntityKind::face)
          result.insert(key) ;
    return {result.begin(), result.end()} ;
  }

  /// Indexed interior polygons in output leaf order.
  IndexedMeshFaces indexedCellFaces(const CellTopology &topology, const AffineSubdivision &history,
                                    const std::vector<VertexKey> &boundaryNodes) {
    auto indexed = indexedInteriorFaces(topology, history, boundaryNodes, meshLimits) ;
    const auto numbers = leafNumbers(history) ;
    IndexedMeshFaces result ;
    result.nodes = std::move(indexed.nodes) ;
    result.coordinates = std::move(indexed.coordinates) ;
    result.faces.reserve(indexed.faces.size()) ;
    for(const auto &face : indexed.faces) {
      std::vector<int> row{numbers.at(face.sides[0].leaf), numbers.at(face.sides[1].leaf)} ;
      row.reserve(2+face.vertices.size()) ;
      row.insert(row.end(), face.vertices.begin(), face.vertices.end()) ;
      result.faces.push_back(std::move(row)) ;
    }
    return result ;
  }

  /// Interior polygons; supply agreed original face and edge nodes.
  std::vector<ParametricFace> parametricCellFaces(const CellTopology &topology,
      const AffineSubdivision &history, const std::vector<VertexKey> &boundaryNodes) {
    return expandFaces(indexedCellFaces(topology, history, boundaryNodes)) ;
  }

  /// Indexed common original-face polygons; supply agreed original edge nodes.
  IndexedMeshFaces indexedFacePieces(EntityId face, const CellTopology &left,
      const AffineSubdivision &lh, const std::vector<VertexKey> &edgeNodes,
      const CellTopology *right, const AffineSubdivision *rh) {
    if((right == nullptr) != (rh == nullptr))
      throw std::invalid_argument("parametric neighbor needs topology and history") ;
    const auto first = nativeFaceCoverage(face, left, lh) ;
    NativeFaceData second ;
    if(right) {
      checkSharedFace(face, left, *right) ;
      second = nativeFaceCoverage(face, *right, *rh) ;
    }
    const auto matches = matchNativeFaces(face, left, first, right ? second : first) ;
    return indexedFaceDivisions(face, left, matches, edgeNodes, right != nullptr) ;
  }

  /// Complete retained interior divisions using the same ordering as direct construction.
  IndexedMeshFaces indexedFacePieces(EntityId face, const CellTopology &left, const CellTopology &right,
      const std::vector<BoundaryMatch> &divisions, const std::vector<VertexKey> &edgeNodes) {
    return indexedFacePieces(face, left, divisions, edgeNodes, &right) ;
  }

  /// Complete retained native divisions without requiring expanded cell histories.
  IndexedMeshFaces indexedFacePieces(EntityId face, const CellTopology &left,
      const std::vector<BoundaryMatch> &divisions, const std::vector<VertexKey> &edgeNodes, const CellTopology *right) {
    if(divisions.empty()) throw std::invalid_argument("native face divisions are empty") ;
    if(right) checkSharedFace(face, left, *right) ;
    return indexedFaceDivisions(face, left, divisions, edgeNodes, right != nullptr) ;
  }

  /// Keep tensor divisions as rectangles through point indexing and edge completion.
  IndexedMeshFaces indexedFacePieces(EntityId face, const CellTopology &left,
      std::vector<GridRectangle> divisions, const std::vector<VertexKey> &edgeNodes, const CellTopology *right) {
    if(divisions.empty()) throw std::invalid_argument("native face divisions are empty") ;
    if(right) checkSharedFace(face, left, *right) ;
    const unsigned original = faceIndex(left, face) ;
    if(left.faceShape(original) != Shape::quad)
      throw std::invalid_argument("rectangle output requires a quadrilateral face") ;

    const bool reversed = left.faceOrientation(original) >= 4 ;
    for(auto &piece : divisions) piece.reversed = reversed ;
    auto indexed = indexedRectangles(left, divisions, edgeNodes, false, meshLimits, original) ;
    if(indexed) {
      IndexedMeshFaces result ;
      result.nodes = std::move(indexed->nodes) ;
      result.coordinates = std::move(indexed->coordinates) ;
      result.faces.reserve(indexed->faces.size()) ;
      for(const auto &piece : indexed->faces) {
        std::vector<int> row{int(piece.sides[0].leaf), right ? int(piece.sides[1].leaf) : -1} ;
        row.insert(row.end(), piece.vertices.begin(), piece.vertices.end()) ;
        result.faces.push_back(std::move(row)) ;
      }
      return result ;
    }

    // Supplied non-dyadic points require the general exact segment completion.
    std::vector<BoundaryMatch> polygons ;
    polygons.reserve(divisions.size()) ;
    for(const auto &piece : divisions) {
      const Fraction u0(piece.lower[0], HexPlan::extent), u1(piece.upper[0], HexPlan::extent),
        v0(piece.lower[1], HexPlan::extent), v1(piece.upper[1], HexPlan::extent) ;
      polygons.push_back({{{{u0, v0, 0}}, {{u1, v0, 0}}, {{u1, v1, 0}}, {{u0, v1, 0}}},
        {unsigned(piece.sides[0].leaf), original}, {unsigned(piece.sides[1].leaf), 0}, reversed, !reversed}) ;
    }
    return indexedFaceDivisions(face, left, polygons, edgeNodes, right != nullptr) ;
  }

  /// Expanded original-face polygons from the same indexed construction.
  std::vector<ParametricFace> parametricFacePieces(EntityId face, const CellTopology &left,
      const AffineSubdivision &lh, const std::vector<VertexKey> &edgeNodes,
      const CellTopology *right, const AffineSubdivision *rh) {
    return expandFaces(indexedFacePieces(face, left, lh, edgeNodes, right, rh)) ;
  }
}
}
