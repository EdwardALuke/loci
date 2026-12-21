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

#include <FVMAdapt/cell_boundary.h>
#include <FVMAdapt/parametric/hex_plan.h>
#include "parametric/exact_geometry.h"
#include "parametric/subdivision_internal.h"

#include <algorithm>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace Loci {
namespace FVMAdapt {
  namespace {

    using detail::Exact ;
    using detail::exact ;

    /// Borrow the original topology and accepted subdivision for this assembly.
    struct CellPartitionView {
      const CellTopology &topology ;
      const AffineSubdivision &subdivision ;
    } ;

    /// One original cell's coverage of a shared boundary.
    struct Cover {
      Placement toRoot ;
      std::vector<BoundaryUse> uses ;
    } ;

    /// Original-face covers in the common orientation of that face.
    struct Interface {
      Shape shape ;
      std::map<EntityId, Cover> covers ;
    } ;

    typedef std::pair<EntityKind, EntityId> Entity ;

    /// Require shared entity IDs and connectivity to identify each other uniquely.
    void recordEntity(std::map<Entity, std::vector<EntityId>> &entities,
                      std::map<std::pair<EntityKind, std::vector<EntityId>>, EntityId> &ids,
                      Entity key, const std::vector<EntityId> &vertices) {
      const auto found = entities.emplace(key, vertices) ;
      if(!found.second && found.first->second != vertices)
        throw std::invalid_argument("shared entity IDs have inconsistent connectivity") ;
      const auto inverse = ids.emplace(std::make_pair(key.first, vertices), key.second) ;
      if(!inverse.second && inverse.first->second != key.second)
        throw std::invalid_argument("shared connectivity has inconsistent entity IDs") ;
    }

    /// Check that cell partitions agree on original shared vertices, edges, and faces.
    void checkTopology(const std::vector<CellPartitionView> &cells) {
      std::set<EntityId> roots ;
      std::map<Entity, std::vector<EntityId>> entities ;
      std::map<std::pair<EntityKind, std::vector<EntityId>>, EntityId> ids ;
      unsigned dimension = 0 ;
      for(const CellPartitionView &cell : cells) {
        const CellTopology &topology = cell.topology ;
        const Shape shape = topology.shape() ;
        if(shape != Shape::triangle && shape != Shape::quad && shape != Shape::tet &&
           shape != Shape::prism && shape != Shape::pyramid && shape != Shape::hex)
          throw std::invalid_argument("boundary assembly requires a native area or volume cell") ;
        if(cell.subdivision.shape() != shape)
          throw std::invalid_argument("subdivision shape differs from its original topology") ;

        const ReferenceElement &element = referenceElement(shape) ;
        if(dimension && dimension != element.dimension)
          throw std::invalid_argument("boundary assembly requires one cell dimension") ;
        dimension = element.dimension ;
        if(!roots.insert(topology.id()).second)
          throw std::invalid_argument("original cell IDs must be unique") ;

        std::vector<EntityId> vertices ;
        for(unsigned v = 0; v < element.vertexCount; ++v)
          vertices.push_back(topology.vertexId(v)) ;
        for(unsigned e = 0; e < element.edgeCount; ++e) {
          std::vector<EntityId> ends = {vertices[element.edges[e][0]], vertices[element.edges[e][1]]} ;
          std::sort(ends.begin(), ends.end()) ;
          recordEntity(entities, ids, {EntityKind::edge, topology.edgeId(e)}, ends) ;
        }

        if(dimension == 3)
          for(unsigned b = 0; b < element.boundaryCount; ++b) {
            const Boundary &face = element.boundaries[b] ;
            std::vector<EntityId> loop(face.vertexCount) ;
            const unsigned orientation = topology.faceOrientation(b) ;
            for(unsigned v = 0; v < face.vertexCount; ++v)
              loop[orientedVertex(face.shape, orientation, v)] = vertices[face.vertices[v]] ;
            recordEntity(entities, ids, {EntityKind::face, topology.faceId(b)}, loop) ;
          }
      }
    }

    /// Map reference face coordinates into the original cell's reference coordinates.
    Placement facePlacement(const std::vector<ReferencePoint> &vertices) {
      Placement result ;
      result.origin = vertices[0] ;
      result.columns = {{ {{0,0,0}}, {{0,0,0}}, {{0,0,0}} }} ;
      for(unsigned d = 0; d < 3; ++d) {
        result.columns[0][d] = Fraction(exact(vertices[1][d])-exact(vertices[0][d])) ;
        if(vertices.size() > 2)
          result.columns[1][d] = Fraction(exact(vertices.back()[d])-exact(vertices[0][d])) ;
      }
      return result ;
    }

    /// Test whether a boundary placement reverses the reference orientation.
    bool reverses(Shape shape, const Placement &placement) {
      if(shape == Shape::segment) return placement.columns[0][0] < 0 ;
      const Exact determinant = exact(placement.columns[0][0])*exact(placement.columns[1][1])
                              -exact(placement.columns[0][1])*exact(placement.columns[1][0]) ;
      if(determinant == 0) throw std::logic_error("degenerate boundary placement") ;
      return determinant < 0 ;
    }

    /// Embed local boundary coordinates in the parent reference element.
    Placement boundaryPlacement(Shape parent, unsigned boundary) {
      const auto &side = referenceElement(parent).boundaries[boundary] ;
      std::vector<ReferencePoint> vertices ;
      for(unsigned v = 0; v < side.vertexCount; ++v)
        vertices.push_back(referenceVertex(parent, side.vertices[v])) ;
      return facePlacement(vertices) ;
    }

    /// Express one face orientation as an affine coordinate change.
    Placement orientationPlacement(Shape shape, unsigned orientation) {
      std::vector<ReferencePoint> vertices ;
      for(unsigned v = 0; v < referenceElement(shape).vertexCount; ++v)
        vertices.push_back(orientReferencePoint(shape, orientation, referenceVertex(shape, v))) ;
      return facePlacement(vertices) ;
    }

    /// Cube-face axes and origin, in the requested face orientation.
    struct HexFaceFrame {
      std::array<unsigned, 3> origin ;
      std::array<unsigned, 2> axes ;
      unsigned normal ;
    } ;

    HexFaceFrame hexFaceFrame(unsigned boundary, unsigned orientation = 0) {
      const auto &element = referenceElement(Shape::hex) ;
      const auto &face = element.boundaries[boundary] ;
      std::array<unsigned, 4> vertices ;
      for(unsigned v = 0; v < 4; ++v)
        vertices[orientedVertex(Shape::quad, orientation, v)] = face.vertices[v] ;

      HexFaceFrame frame ;
      for(unsigned d = 0; d < 3; ++d) {
        frame.origin[d] = element.vertices[vertices[0]][d] ;
        if(element.vertices[vertices[1]][d] != frame.origin[d]) frame.axes[0] = d ;
        if(element.vertices[vertices[3]][d] != frame.origin[d]) frame.axes[1] = d ;
      }
      frame.normal = 3-frame.axes[0]-frame.axes[1] ;
      return frame ;
    }

    /// Restrict an axis-aligned hex placement by selecting and reversing its coordinates.
    Placement hexBoundaryPlacement(const Placement &cell, const std::array<unsigned, 3> &localAxes,
                                   unsigned boundary, const HexFaceFrame &frame) {
      const auto &element = referenceElement(Shape::hex) ;
      const auto &face = element.boundaries[boundary] ;
      Placement result ;
      result.columns = {{ {{0,0,0}}, {{0,0,0}}, {{0,0,0}} }} ;
      for(unsigned d = 0; d < 2; ++d) {
        const unsigned axis = frame.axes[d], local = localAxes[axis] ;
        const Fraction &scale = cell.columns[local][axis] ;
        const int start = element.vertices[face.vertices[0]][local] ;
        result.origin[d] = cell.origin[axis] ;
        if(start) result.origin[d] = result.origin[d]+scale ;
        if(frame.origin[axis]) result.origin[d] = Fraction(1)-result.origin[d] ;

        for(unsigned column = 0; column < 2; ++column) {
          const int direction = element.vertices[face.vertices[column == 0 ? 1 : 3]][local]-start ;
          if(direction) result.columns[column][d] = direction > 0 ? scale : -scale ;
          if(frame.origin[axis]) result.columns[column][d] = -result.columns[column][d] ;
        }
      }
      return result ;
    }

    /// Preserve side ordering in the root's dominant coordinate projection.
    bool projectedReversed(const Placement &placement, unsigned dimension) {
      const auto &a = placement.columns[0], &b = placement.columns[1] ;
      std::array<Exact, 3> normal = {{exact(a[1]), -exact(a[0]), 0}} ;
      if(dimension == 3)
        for(unsigned d = 0; d < 3; ++d)
          normal[d] = exact(a[(d+1)%3])*exact(b[(d+2)%3])
                     -exact(a[(d+2)%3])*exact(b[(d+1)%3]) ;
      unsigned drop = 0 ;
      for(unsigned d = 1; d < dimension; ++d)
        if(abs(normal[d]) > abs(normal[drop])) drop = d ;
      if(dimension == 2) return a[1-drop] < 0 ;
      const unsigned u = drop == 0 ? 1 : 0, v = drop == 2 ? 1 : 2 ;
      return exact(a[u])*exact(b[v])-exact(a[v])*exact(b[u]) < 0 ;
    }

    /// Follow accepted face connections; scratch belongs to this traversal only.
    class BoundaryTraversal {
      const AffineSubdivision &subdivision_ ;
      bool includeIncidence_ ;
      std::map<TreeNodeId, unsigned> numbers_ ;
      std::map<TreeNodeId, SplitConnectivity> connections_ ;

      /// Follow active hex children and retain only leaves on the original face.
      bool hexCover(unsigned boundary, unsigned orientation, std::size_t limit,
                    std::vector<BoundaryUse> &uses) const {
        static const std::array<HexFaceFrame, 6> frames = {{hexFaceFrame(0), hexFaceFrame(1),
          hexFaceFrame(2), hexFaceFrame(3), hexFaceFrame(4), hexFaceFrame(5)}} ;
        const auto frame = hexFaceFrame(boundary, orientation) ;
        const Fraction plane(frame.origin[frame.normal]) ;
        std::vector<TreeNodeId> pending{0} ;
        while(!pending.empty()) {
          const auto node = pending.back() ;
          pending.pop_back() ;
          const auto &cell = subdivision_.node(node).cell ;
          if(cell.shape != Shape::hex) return false ;

          // Map root directions to local axes. Other placements use the general traversal.
          std::array<unsigned, 3> localAxes{{3,3,3}} ;
          for(unsigned local = 0; local < 3; ++local) {
            unsigned count = 0 ;
            for(unsigned axis = 0; axis < 3; ++axis)
              if(cell.placement.columns[local][axis] != 0) {
                if(localAxes[axis] != 3) return false ;
                localAxes[axis] = local ;
                ++count ;
              }
            if(count != 1) return false ;
          }

          const unsigned normal = localAxes[frame.normal] ;
          const Fraction &start = cell.placement.origin[frame.normal] ;
          const Fraction end = start+cell.placement.columns[normal][frame.normal] ;
          if(start != plane && end != plane) continue ;

          const auto children = subdivision_.history().children(node) ;
          if(!children.empty()) {
            for(std::size_t i = children.size(); i > 0; --i)
              pending.push_back(children[i-1]) ;
            continue ;
          }

          if(uses.size() == limit) throw std::length_error("boundary cover limit exceeded") ;
          const unsigned side = start == plane ? 0 : 1 ;
          unsigned localFace = 0 ;
          while(frames[localFace].normal != normal || frames[localFace].origin[normal] != side)
            ++localFace ;
          uses.push_back(leafFace(node, localFace, hexBoundaryPlacement(cell.placement, localAxes, localFace, frame))) ;
        }
        return true ;
      }

      /// Compose boundary placements only along descendants touching this face.
      void descend(TreeNodeId node, unsigned boundary, const Placement &frame,
                   std::vector<BoundaryUse> &uses, std::size_t limit) {
        const auto children = subdivision_.history().children(node) ;
        if(children.empty()) {
          if(uses.size() == limit) throw std::length_error("boundary cover limit exceeded") ;
          uses.push_back(leafFace(node, boundary, frame)) ;
          return ;
        }
        for(const auto &piece : connections(node).boundaryFaces)
          if(piece.boundary == boundary)
            descend(children[piece.face.child], piece.face.boundary,
                    frame.compose(subdivision_.history().boundaryPlacement(node, piece)), uses, limit) ;
      }

    public:
      /// Index retained leaves in the caller's output order.
      BoundaryTraversal(const AffineSubdivision &subdivision, const std::vector<TreeNodeId> &leaves,
                        unsigned offset = 0, bool includeIncidence = false)
        : subdivision_(subdivision), includeIncidence_(includeIncidence) {
        for(unsigned i = 0; i < leaves.size(); ++i) numbers_.emplace(leaves[i], offset+i) ;
      }

      /// Identify an active leaf face in the supplied interface frame.
      BoundaryUse leafFace(TreeNodeId node, unsigned boundary, const Placement &frame) const {
        const auto shape = referenceElement(subdivision_.node(node).cell.shape).boundaries[boundary].shape ;
        return {{numbers_.at(node), boundary}, shape, frame} ;
      }

      /// Build immediate connections once for each visited accepted split.
      const SplitConnectivity &connections(TreeNodeId node) {
        auto found = connections_.find(node) ;
        if(found == connections_.end())
          found = connections_.emplace(node, subdivision_.history().connectivity(node, includeIncidence_)).first ;
        return found->second ;
      }

      /// Active leaf faces in the supplied parent-face coordinate frame.
      std::vector<BoundaryUse> cover(TreeNodeId node, unsigned boundary, const Placement &frame,
                                     std::size_t limit) {
        std::vector<BoundaryUse> uses ;
        descend(node, boundary, frame, uses, limit) ;
        return uses ;
      }

      /// Follow original-face incidence, then restrict each retained leaf placement once.
      std::vector<BoundaryUse> originalCover(unsigned boundary, unsigned orientation,
                                             std::size_t limit) const {
        // An undivided root already uses the original-face frame.
        if(subdivision_.isLeaf(0)) {
          if(limit == 0) throw std::length_error("boundary cover limit exceeded") ;

          const auto shape = referenceElement(subdivision_.shape()).boundaries[boundary].shape ;
          return {leafFace(0, boundary, orientationPlacement(shape, orientation))} ;
        }
        std::vector<BoundaryUse> uses ;
        if(subdivision_.shape() == Shape::hex) {
          if(hexCover(boundary, orientation, limit, uses)) return uses ;
          uses.clear() ;
        }

        std::vector<std::pair<TreeNodeId, unsigned>> pending{{0, boundary}} ;
        while(!pending.empty()) {
          const auto side = pending.back() ;
          pending.pop_back() ;
          const auto children = subdivision_.history().children(side.first) ;
          if(children.empty()) {
            if(uses.size() == limit)
              throw std::length_error("boundary cover limit exceeded") ;

            const auto &cell = subdivision_.node(side.first).cell ;
            const auto placement = detail::boundaryPlacement(subdivision_.shape(), cell, side.second, boundary, orientation) ;
            uses.push_back(leafFace(side.first, side.second, placement)) ;
          } else {
            const auto connectivity = subdivision_.history().connectivity(side.first) ;
            for(auto it = connectivity.boundaryFaces.rbegin(); it != connectivity.boundaryFaces.rend(); ++it)
              if(it->boundary == side.second)
                pending.emplace_back(children[it->face.child], it->face.boundary) ;
          }
        }
        return uses ;
      }

      /// Visit accepted sibling interfaces, reconciling only divided descendants.
      template<class Visit, class Direct> void interfaces(std::size_t limit, Visit visit, Direct direct) {
        const unsigned dimension = referenceElement(subdivision_.shape()).dimension ;
        std::vector<TreeNodeId> pending{0} ;
        std::size_t count = 0 ;
        while(!pending.empty()) {
          const auto parent = pending.back() ;
          pending.pop_back() ;
          const auto children = subdivision_.history().children(parent) ;
          if(children.empty()) continue ;
          for(const auto &connection : connections(parent).internalFaces) {
            const auto first = children[connection.first.child], second = children[connection.second.child] ;
            if(subdivision_.isLeaf(first) && subdivision_.isLeaf(second) && direct(first, second, connection)) {
              if(count == limit)
                throw std::length_error("assembled boundary limit exceeded") ;
              ++count ;
              continue ;
            }

            const auto &child = subdivision_.node(first).cell ;
            const auto shape = referenceElement(child.shape).boundaries[connection.first.boundary].shape ;
            const auto toRoot = child.placement.compose(boundaryPlacement(child.shape, connection.first.boundary)) ;
            const auto secondFrame = orientationPlacement(shape, inverseOrientation(shape, connection.orientation)) ;
            const bool swapSides = projectedReversed(toRoot, dimension) ;
            const auto emit = [&](const BoundaryMatch &match) {
              if(count == limit)
                throw std::length_error("assembled boundary limit exceeded") ;
              visit(match, toRoot, swapSides) ;
              ++count ;
            } ;

            if(subdivision_.history().node(first).isLeaf() && subdivision_.history().node(second).isLeaf()) {
              BoundaryMatch match{{}, {numbers_.at(first), connection.first.boundary},
                                     {numbers_.at(second), connection.second.boundary}, false, reverses(shape, secondFrame)} ;
              for(unsigned v = 0; v < referenceElement(shape).vertexCount; ++v)
                match.vertices.push_back(referenceVertex(shape, v)) ;
              emit(match) ;
            } else {
              const auto a = cover(first, connection.first.boundary, Placement(), limit-count) ;
              const auto b = cover(second, connection.second.boundary, secondFrame, limit-count) ;
              for(const auto &match : matchBoundaryCovers(shape, a, b, limit-count))
                emit(match) ;
            }
          }

          for(auto child : children) pending.push_back(child) ;
        }
      }

      /// Materialize coordinates only for callers constructing face polygons.
      template<class Visit> void interfaces(std::size_t limit, Visit visit) {
        interfaces(limit, visit, [](TreeNodeId, TreeNodeId, const InternalFace &) {
          return false ;
        }) ;
      }
    } ;

    /// Express a matched face piece in one incident root's coordinates.
    FaceSide makeSide(const std::vector<LeafUse> &leaves, FaceUse use, bool reversed,
                      const Placement &toRoot, const std::vector<ReferencePoint> &points) {
      LeafUse owner = leaves[use.child] ;
      owner.boundary = use.boundary ;
      FaceSide result ;
      result.cell = owner ;
      result.reversed = reversed ;
      for(const auto &point : points) result.points.push_back(toRoot.apply(point)) ;
      return result ;
    }

    /// Emit matched face coordinates and enforce output limits.
    void appendFace(const std::vector<LeafUse> &leaves,
                     const BoundaryMatch &match, const Placement &firstMap,
                     const Placement *secondMap, bool swapSides, CellBoundaries &result,
                     std::size_t &vertices, BoundaryLimits limits) {
      if(result.faces.size() == limits.faces || match.vertices.size() > limits.vertices-vertices)
        throw std::length_error("assembled boundary limit exceeded") ;
      vertices += match.vertices.size() ;
      CellFace face ;
      face.sides.push_back(makeSide(leaves, match.first, match.firstReversed, firstMap, match.vertices)) ;
      if(secondMap)
        face.sides.push_back(makeSide(leaves, match.second, match.secondReversed, *secondMap, match.vertices)) ;
      if(swapSides) std::swap(face.sides[0], face.sides[1]) ;
      if(secondMap && face.sides[0].reversed == face.sides[1].reversed)
        throw std::invalid_argument("shared boundaries require opposite outward orientations") ;
      result.faces.push_back(std::move(face)) ;
    }

    /// Assemble sibling interfaces and collect covers of the original boundaries.
    void collect(const std::vector<CellPartitionView> &cells, std::vector<LeafUse> &leaves,
                 std::map<Entity, Interface> &interfaces, CellBoundaries &result,
                 std::size_t &vertices, BoundaryLimits limits) {
      for(unsigned root = 0; root < cells.size(); ++root) {
        const auto &cell = cells[root] ;
        const auto &topology = cell.topology ;
        const auto &element = referenceElement(topology.shape()) ;
        const auto ids = cell.subdivision.leafIdsInCreationOrder() ;
        BoundaryTraversal traversal(cell.subdivision, ids, unsigned(leaves.size())) ;
        for(auto id : ids) leaves.push_back({root, id, 0}) ;

        for(unsigned b = 0; b < element.boundaryCount; ++b) {
          const auto shape = element.boundaries[b].shape ;
          const unsigned orientation = element.dimension == 3 ? topology.faceOrientation(b) : topology.edgeOrientation(b) ;
          const Entity entity = element.dimension == 3 ? Entity{EntityKind::face, topology.faceId(b)}
                                                      : Entity{EntityKind::edge, topology.edgeId(b)} ;
          auto &interface = interfaces.emplace(entity, Interface{shape, {}}).first->second ;
          if(interface.shape != shape)
            throw std::invalid_argument("shared boundary shapes disagree") ;
          const auto toRoot = boundaryPlacement(topology.shape(), b).compose(
              orientationPlacement(shape, inverseOrientation(shape, orientation))) ;
          interface.covers.emplace(topology.id(), Cover{toRoot, traversal.cover(0, b,
              orientationPlacement(shape, orientation), limits.faces-result.faces.size())}) ;
        }

        traversal.interfaces(limits.faces-result.faces.size(), [&](const BoundaryMatch &match,
            const Placement &toRoot, bool swapSides) {
          appendFace(leaves, match, toRoot, &toRoot, swapSides, result, vertices, limits) ;
        }) ;
      }
    }

    /// Distinct active points and child corners, shared by local grading and boundary queries.
    class CellPoints {
      struct PointData {
        const ReferencePoint *point ;
        VertexKey key ;
        unsigned edges, boundaries ;
      } ;

      const CellTopology &topology_ ;
      const AffineSubdivision &subdivision_ ;
      std::size_t limit_ ;
      bool checkTransport_ ;
      std::map<ReferencePoint, unsigned> indices_ ;
      std::vector<PointData> points_ ;
      std::map<TreeNodeId, std::array<unsigned, 8>> corners_ ;

      /// Intern one accepted point and check the coordinates carried by the module.
      unsigned insert(ReferencePoint point, VertexKey key, unsigned edges, unsigned boundaries) {
        auto found = indices_.emplace(std::move(point), points_.size()) ;
        if(found.second) {
          if(points_.size() == limit_)
            throw std::length_error("assembled face vertex limit exceeded") ;
          if(checkTransport_)
            for(const auto &coordinate : key.point) {
              checkedExactInteger<int>(coordinate.numerator()) ;
              checkedExactInteger<int>(coordinate.denominator()) ;
            }
          points_.push_back({&found.first->first, std::move(key), edges, boundaries}) ;
        }
        return found.first->second ;
      }

      /// Canonical coordinates on a known original owner; accepted incidence supplies membership.
      VertexKey key(const ReferencePoint &point, unsigned edges, unsigned boundaries) const {
        const auto &root = referenceElement(topology_.shape()) ;
        if(edges) {
          unsigned edge = 0 ;
          while(!(edges & (1u << edge))) ++edge ;
          const auto ends = root.edges[edge] ;
          unsigned axis = 0 ;
          while(root.vertices[ends[0]][axis] == root.vertices[ends[1]][axis]) ++axis ;
          const bool reverse = (root.vertices[ends[0]][axis] != 0) != bool(topology_.edgeOrientation(edge)) ;
          return {EntityKind::edge, topology_.edgeId(edge), {{reverse ? 1-point[axis] : point[axis], 0, 0}}} ;
        }

        if(root.dimension == 3 && boundaries) {
          unsigned face = 0 ;
          while(!(boundaries & (1u << face))) ++face ;
          return {EntityKind::face, topology_.faceId(face), orientReferencePoint(root.boundaries[face].shape,
              topology_.faceOrientation(face), boundaryCoordinates(topology_.shape(), face, point))} ;
        }
        return {EntityKind::cell, topology_.id(), point} ;
      }

    public:
      CellPoints(const CellTopology &topology, const AffineSubdivision &subdivision,
                 BoundaryTraversal &traversal, std::size_t limit, bool checkTransport = true)
        : topology_(topology), subdivision_(subdivision), limit_(limit), checkTransport_(checkTransport) {
        const auto &root = referenceElement(topology.shape()) ;
        auto &corners = corners_[0] ;
        for(unsigned v = 0; v < root.vertexCount; ++v) {
          unsigned edges = 0, boundaries = 0 ;
          for(unsigned e = 0; e < root.edgeCount; ++e)
            if(root.edges[e][0] == int(v) || root.edges[e][1] == int(v)) edges |= 1u << e ;
          for(unsigned f = 0; f < root.boundaryCount; ++f)
            for(unsigned i = 0; i < root.boundaries[f].vertexCount; ++i)
              if(root.boundaries[f].vertices[i] == int(v)) boundaries |= 1u << f ;
          corners[v] = insert(referenceVertex(topology.shape(), v),
            {EntityKind::vertex, topology.vertexId(v), {{0,0,0}}}, edges, boundaries) ;
        }

        std::vector<TreeNodeId> pending{0} ;
        while(!pending.empty()) {
          const auto parent = pending.back() ;
          pending.pop_back() ;
          const auto children = subdivision.history().children(parent) ;
          if(children.empty()) continue ;
          const auto &cell = subdivision.node(parent).cell ;
          const auto &element = referenceElement(cell.shape) ;
          const auto &connection = traversal.connections(parent) ;
          const auto &vertices = corners_.at(parent) ;
          std::vector<unsigned> local ;
          local.reserve(connection.points.size()) ;
          for(const auto &point : connection.points) {
            if(point.parent.dimension == 0) {
              local.push_back(vertices[point.parent.index]) ;
              continue ;
            }

            unsigned edges = 0, boundaries = 0 ;
            if(point.parent.dimension < element.dimension) {
              edges = boundaries = ~0u ;
              const auto inherit = [&](unsigned v) {
                edges &= points_[vertices[v]].edges ;
                boundaries &= points_[vertices[v]].boundaries ;
              } ;

              if(point.parent.dimension == 1)
                for(auto v : element.edges[point.parent.index]) inherit(v) ;
              else {
                const auto &face = element.boundaries[point.parent.index] ;
                for(unsigned v = 0; v < face.vertexCount; ++v) inherit(face.vertices[v]) ;
              }
            }
            auto position = parent == 0 ? point.point : cell.placement.apply(point.point) ;
            const auto identity = key(position, edges, boundaries) ;
            local.push_back(insert(std::move(position), identity, edges, boundaries)) ;
          }

          for(const auto &use : connection.childVertices)
            corners_[children[use.child]][use.vertex] = local[use.point] ;
          for(auto child : children) pending.push_back(child) ;
        }
      }

      std::size_t size() const { return points_.size() ; }

      const ReferencePoint &point(unsigned index) const { return *points_[index].point ; }

      const VertexKey &key(unsigned index) const { return points_[index].key ; }

      unsigned edgeMask(unsigned index) const { return points_[index].edges ; }

      const std::array<unsigned, 8> &corners(TreeNodeId node) const { return corners_.at(node) ; }

      /// Leaf face corners in their outward order, without coordinate evaluation.
      std::vector<unsigned> face(TreeNodeId node, unsigned boundary) const {
        const auto &face = referenceElement(subdivision_.node(node).cell.shape).boundaries[boundary] ;
        const auto &vertices = corners(node) ;
        std::vector<unsigned> result ;
        for(unsigned v = 0; v < face.vertexCount; ++v)
          result.push_back(vertices[face.vertices[v]]) ;
        return result ;
      }

      /// All corners on one original boundary imply the whole accepted affine face lies there.
      bool exterior(const std::vector<unsigned> &vertices) const {
        unsigned boundaries = ~0u ;
        for(auto v : vertices) boundaries &= points_[v].boundaries ;
        return boundaries != 0 ;
      }

      /// Original-edge intervals and vertex memberships in the caller's leaf order.
      CellConnections boundaryContacts(const std::vector<TreeNodeId> &leaves, bool includeVertices) const {
        CellConnections result ;
        const auto &element = referenceElement(topology_.shape()) ;
        for(unsigned leaf = 0; leaf < leaves.size(); ++leaf) {
          const auto id = leaves[leaf] ;
          const auto &child = referenceElement(subdivision_.node(id).cell.shape) ;
          const auto &vertices = corners(id) ;
          for(unsigned edge = 0; edge < element.edgeCount; ++edge) {
            bool found = false ;
            Fraction lower, upper ;
            const auto ends = element.edges[edge] ;
            const auto lowId = std::min(topology_.vertexId(ends[0]), topology_.vertexId(ends[1])) ;
            for(unsigned v = 0; v < child.vertexCount; ++v) {
              const auto point = vertices[v] ;
              if(!(edgeMask(point) & (1u << edge))) continue ;
              const auto &key = this->key(point) ;
              const auto coordinate = key.kind == EntityKind::vertex ? Fraction(key.entity == lowId ? 0 : 1) : key.point[0] ;
              if(!found) {
                lower = upper = coordinate ;
                found = true ;
              } else {
                lower = std::min(lower, coordinate) ;
                upper = std::max(upper, coordinate) ;
              }
            }

            if(found) result.edges.push_back({edge, leaf, lower, upper}) ;
          }
          if(includeVertices)
            for(unsigned v = 0; v < child.vertexCount; ++v) {
              const auto &key = this->key(vertices[v]) ;
              if(key.kind != EntityKind::vertex) continue ;
              for(unsigned original = 0; original < element.vertexCount; ++original)
                if(topology_.vertexId(original) == key.entity)
                  result.vertices.push_back({{original, leaf}}) ;
            }
        }
        return result ;
      }

      /// Reconciled cuts may add points not present in either incident leaf's corners.
      unsigned intersection(ReferencePoint point) {
        const auto found = indices_.find(point) ;
        if(found != indices_.end()) return found->second ;
        const auto identity = topology_.vertexKey(point) ;
        return insert(std::move(point), identity, 0, 0) ;
      }
    } ;

    /// Test exact containment of a reference point in a segment.
    bool onSegment(const ReferencePoint &point, const ReferencePoint &first, const ReferencePoint &second, unsigned axis) {
      for(unsigned d = 0; d < 3; ++d)
        if(point[d] < std::min(first[d], second[d]) || point[d] > std::max(first[d], second[d]))
          return false ;
      const Exact coordinate = (exact(point[axis])-exact(first[axis]))/(exact(second[axis])-exact(first[axis])) ;
      for(unsigned d = 0; d < 3; ++d)
        if(exact(point[d])-exact(first[d]) != coordinate*(exact(second[d])-exact(first[d])))
          return false ;
      return true ;
    }

    /// Leaf contacts use one coordinate table and indexed segments, without output polygons.
    class ContactIndex {
      using Leaves = std::set<unsigned> ;
      using Ends = std::pair<std::size_t, std::size_t> ;
      struct Segment {
        Leaves leaves ;
        std::size_t uses = 0 ;
      } ;

      CellPoints &points_ ;
      NeighborGrading grading_ ;
      BoundaryLimits limits_ ;
      unsigned dimension_ ;
      std::size_t faces_ = 0, vertices_ = 0, edgeUses_ = 0 ;
      std::vector<Leaves> vertexLeaves_ ;
      std::map<Ends, Segment> segments_ ;
      std::vector<std::vector<unsigned>> contacts_ ;

    public:
      ContactIndex(CellPoints &points, NeighborGrading grading, BoundaryLimits limits, unsigned dimension)
        : points_(points), grading_(grading), limits_(limits), dimension_(dimension) {}

      std::size_t remainingFaces() const { return limits_.faces-faces_ ; }

      /// Record one face using shared local point indices.
      void face(const std::vector<unsigned> &nodes, const Leaves &leaves) {
        if(faces_ == limits_.faces || nodes.size() > limits_.vertices-vertices_)
          throw std::length_error("assembled boundary limit exceeded") ;
        ++faces_ ;
        vertices_ += nodes.size() ;
        if(leaves.size() > 1) contacts_.emplace_back(leaves.begin(), leaves.end()) ;

        const auto edges = dimension_ == 2 ? nodes.size()-1 : nodes.size() ;
        for(std::size_t edge = 0; edge < edges; ++edge) {
          const auto first = nodes[edge], second = nodes[(edge+1)%nodes.size()] ;
          if(first == second) throw std::logic_error("zero-length assembled face edge") ;
          auto &segment = segments_[std::minmax(first, second)] ;
          ++segment.uses ;
          ++edgeUses_ ;
          if(grading_ != NeighborGrading::faces)
            segment.leaves.insert(leaves.begin(), leaves.end()) ;
        }
      }

      /// Split contact segments at observed hanging points and collect their incident leaves.
      std::vector<std::vector<unsigned>> finish(bool conforming) {
        if(grading_ == NeighborGrading::vertices) vertexLeaves_.resize(points_.size()) ;
        if(conforming) {
          for(const auto &segment : segments_) {
            const auto &leaves = segment.second.leaves ;
            if(grading_ == NeighborGrading::vertices) {
              vertexLeaves_[segment.first.first].insert(leaves.begin(), leaves.end()) ;
              vertexLeaves_[segment.first.second].insert(leaves.begin(), leaves.end()) ;
            } else if(grading_ == NeighborGrading::edges && leaves.size() > 1)
              contacts_.emplace_back(leaves.begin(), leaves.end()) ;
          }
          if(grading_ == NeighborGrading::vertices)
            for(const auto &leaves : vertexLeaves_)
              if(leaves.size() > 1) contacts_.emplace_back(leaves.begin(), leaves.end()) ;
          return std::move(contacts_) ;
        }

        const std::size_t endpoints = dimension_ == 2 ? faces_ : 0 ;
        // Each segment contains at most all observed points; usually this proves the output limit.
        if(grading_ == NeighborGrading::faces &&
            (points_.size() == 0 || edgeUses_ <= (limits_.vertices-endpoints)/(points_.size()-1)))
          return std::move(contacts_) ;

        std::array<std::vector<std::size_t>, 3> order ;
        for(unsigned d = 0; d < 3; ++d) {
          for(std::size_t i = 0; i < points_.size(); ++i) order[d].push_back(i) ;
          std::sort(order[d].begin(), order[d].end(), [&](std::size_t a, std::size_t b) {
            return points_.point(a)[d] < points_.point(b)[d] ;
          }) ;
        }

        std::map<Ends, Leaves> edges ;
        std::size_t count = endpoints ;
        for(const auto &entry : segments_) {
          const auto &first = points_.point(entry.first.first), &second = points_.point(entry.first.second) ;
          unsigned axis = 0 ;
          while(first[axis] == second[axis]) ++axis ;
          auto begin = order[0].begin(), end = order[0].end() ;
          for(unsigned d = 0; d < 3; ++d) {
            const auto lower = std::lower_bound(order[d].begin(), order[d].end(), std::min(first[d], second[d]),
                [&](std::size_t node, const Fraction &value) {
                  return points_.point(node)[d] < value ;
                }) ;
            const auto upper = std::upper_bound(lower, order[d].end(), std::max(first[d], second[d]),
                [&](const Fraction &value, std::size_t node) {
                return value < points_.point(node)[d] ;
                }) ;
            if(upper-lower < end-begin) {
              begin = lower ;
              end = upper ;
            }
          }

          std::vector<std::size_t> nodes ;
          for(auto node = begin; node != end; ++node)
            if(onSegment(points_.point(*node), first, second, axis)) nodes.push_back(*node) ;
          if(nodes.size()-1 > (limits_.vertices-count)/entry.second.uses)
            throw std::length_error("assembled face vertex limit exceeded") ;
          count += (nodes.size()-1)*entry.second.uses ;

          const auto &leaves = entry.second.leaves ;
          if(grading_ == NeighborGrading::vertices) {
            for(auto node : nodes) vertexLeaves_[node].insert(leaves.begin(), leaves.end()) ;
          } else if(grading_ == NeighborGrading::edges) {
            std::sort(nodes.begin(), nodes.end(), [&](std::size_t a, std::size_t b) {
              return points_.point(a)[axis] < points_.point(b)[axis] ;
            }) ;
            for(std::size_t i = 1; i < nodes.size(); ++i) {
              auto &owners = edges[std::minmax(nodes[i-1], nodes[i])] ;
              owners.insert(leaves.begin(), leaves.end()) ;
            }
          }
        }

        if(grading_ == NeighborGrading::vertices) {
          for(const auto &leaves : vertexLeaves_)
            if(leaves.size() > 1) contacts_.emplace_back(leaves.begin(), leaves.end()) ;
        } else {
          for(const auto &edge : edges)
            if(edge.second.size() > 1)
              contacts_.emplace_back(edge.second.begin(), edge.second.end()) ;
        }

        return std::move(contacts_) ;
      }
    } ;

    /// Complete each distinct face segment once, then reuse it in either direction.
    template<class Points> class SegmentPoints {
      const Points &points_ ;
      std::array<std::vector<unsigned>, 3> order_ ;
      std::map<std::pair<unsigned, unsigned>, std::vector<unsigned>> segments_ ;

    public:
      SegmentPoints(const Points &points, const std::vector<unsigned> &candidates) : points_(points) {
        for(unsigned d = 0; d < 3; ++d) {
          order_[d] = candidates ;
          std::sort(order_[d].begin(), order_[d].end(), [&](unsigned a, unsigned b) {
            return points_.point(a)[d] < points_.point(b)[d] ;
          }) ;
        }
      }

      /// Inclusive point indices, directed from the smaller endpoint index to the larger.
      const std::vector<unsigned> &segment(unsigned a, unsigned b) {
        const auto ends = std::minmax(a, b) ;
        auto found = segments_.find(ends) ;
        if(found != segments_.end()) return found->second ;

        const auto &first = points_.point(ends.first), &second = points_.point(ends.second) ;
        unsigned axis = 0 ;
        while(axis < 3 && first[axis] == second[axis]) ++axis ;
        if(axis == 3) throw std::logic_error("zero-length assembled face edge") ;
        std::vector<unsigned> nodes{ends.first, ends.second} ;
        if(!order_[0].empty()) {
          auto begin = order_[0].begin(), end = order_[0].end() ;
          for(unsigned d = 0; d < 3; ++d) {
            const auto lower = std::lower_bound(order_[d].begin(), order_[d].end(), std::min(first[d], second[d]),
                [&](unsigned node, const Fraction &value) {
                  return points_.point(node)[d] < value ;
                }) ;
            const auto upper = std::upper_bound(lower, order_[d].end(), std::max(first[d], second[d]),
                [&](const Fraction &value, unsigned node) {
                return value < points_.point(node)[d] ;
                }) ;
            if(upper-lower < end-begin) {
              begin = lower ;
              end = upper ;
            }
          }

          for(auto node = begin; node != end; ++node)
            if(*node != ends.first && *node != ends.second && onSegment(points_.point(*node), first, second, axis))
              nodes.push_back(*node) ;
          std::sort(nodes.begin(), nodes.end(), [&](unsigned i, unsigned j) {
            return first[axis] < second[axis] ? points_.point(i)[axis] < points_.point(j)[axis]
                                            : points_.point(j)[axis] < points_.point(i)[axis] ;
          }) ;
        }

        return segments_.emplace(ends, std::move(nodes)).first->second ;
      }
    } ;

    /// Starting vertex and direction of a canonical polygon loop.
    template<class Key>
    std::pair<std::size_t, bool> loopOrder(const std::vector<Key> &vertices, unsigned dimension) {
      const std::size_t count = vertices.size() ;
      std::size_t start = 0 ;
      bool reverse = false ;
      if(dimension == 2) {
        reverse = vertices.back() < vertices.front() ;
        if(reverse) start = count-1 ;
      } else {
        start = std::size_t(std::min_element(vertices.begin(), vertices.end())-vertices.begin()) ;
        reverse = vertices[(start+count-1)%count] < vertices[(start+1)%count] ;
      }
      return {start, reverse} ;
    }

    /// Rotate a polygon loop to a consistent starting vertex and orientation.
    void canonicalLoop(CellFace &face, unsigned dimension) {
      const std::size_t count = face.vertices.size() ;
      const auto order = loopOrder(face.vertices, dimension) ;
      const auto start = order.first ;
      const bool reverse = order.second ;
      std::vector<VertexKey> vertices ;
      for(std::size_t i = 0; i < count; ++i)
        vertices.push_back(face.vertices[reverse ? (start+count-i)%count : (start+i)%count]) ;
      face.vertices.swap(vertices) ;

      for(FaceSide &side : face.sides) {
        std::vector<ReferencePoint> points ;
        for(std::size_t i = 0; i < count; ++i)
          points.push_back(side.points[reverse ? (start+count-i)%count : (start+i)%count]) ;
        side.points.swap(points) ;
        side.reversed = side.reversed != reverse ;
      }
    }

    /// Root coordinates and canonical identities shared by all faces in one root.
    struct PointIndex {
      using Node = std::map<VertexKey, ReferencePoint>::value_type ;
      std::map<VertexKey, ReferencePoint> nodes ;
      std::array<std::vector<const Node *>, 3> order ;

      PointIndex() = default ;
      PointIndex(PointIndex &&) = default ;
      PointIndex &operator=(PointIndex &&) = default ;
      PointIndex(const PointIndex &) = delete ;
      PointIndex &operator=(const PointIndex &) = delete ;

      /// Index completed entries; the map remains unchanged while these pointers are used.
      void buildIndex() {
        for(const auto &node : nodes) order[0].push_back(&node) ;
        std::sort(order[0].begin(), order[0].end(), [](const Node *a, const Node *b) {
          return a->second < b->second ;
        }) ;
        for(unsigned d = 1; d < 3; ++d) {
          order[d] = order[0] ;
          std::sort(order[d].begin(), order[d].end(), [d](const Node *a, const Node *b) {
            return a->second[d] < b->second[d] ;
          }) ;
        }
      }

      /// Find an observed coordinate without repeating its canonical classification.
      const Node &at(const ReferencePoint &point) const {
        const auto found = std::lower_bound(order[0].begin(), order[0].end(), point,
            [](const Node *node, const ReferencePoint &value) {
            return node->second < value ;
            }) ;
        if(found == order[0].end() || (*found)->second != point)
          throw std::logic_error("face point is absent from its root index") ;
        return **found ;
      }

      /// Find indexed points on a segment, excluding its second endpoint.
      std::vector<const Node *> pointsOnEdge(const ReferencePoint &first, const ReferencePoint &second, unsigned axis) const {
        using Iterator = std::vector<const Node *>::const_iterator ;
        Iterator begin = order[0].begin(), end = order[0].end() ;
        std::size_t count = nodes.size() ;

        // Query the narrowest coordinate range before testing exact collinearity.
        for(unsigned d = 0; d < 3; ++d) {
          const auto lower = std::lower_bound(order[d].begin(), order[d].end(), std::min(first[d], second[d]),
              [d](const Node *node, const Fraction &value) {
                return node->second[d] < value ;
              }) ;
          const auto upper = std::upper_bound(lower, order[d].end(), std::max(first[d], second[d]),
              [d](const Fraction &value, const Node *node) {
              return value < node->second[d] ;
              }) ;
          if(std::size_t(upper-lower) < count) {
            begin = lower ;
            end = upper ;
            count = std::size_t(upper-lower) ;
          }
        }

        std::vector<const Node *> result ;
        for(auto p = begin; p != end; ++p)
          if((*p)->second != second && onSegment((*p)->second, first, second, axis))
            result.push_back(*p) ;

        std::sort(result.begin(), result.end(), [&](const Node *a, const Node *b) {
          return first[axis] < second[axis] ? a->second[axis] < b->second[axis] : b->second[axis] < a->second[axis] ;
        }) ;
        return result ;
      }
    } ;

    /// Collect shared boundary points in each incident original cell's coordinates.
    std::vector<PointIndex> indexPoints(const std::vector<CellPartitionView> &cells, const std::vector<CellFace> &faces) {
      std::map<Entity, std::vector<unsigned>> incident ;
      for(unsigned root = 0; root < cells.size(); ++root) {
        const CellTopology &topology = cells[root].topology ;
        const ReferenceElement &element = referenceElement(topology.shape()) ;
        incident[{EntityKind::cell, topology.id()}].push_back(root) ;
        for(unsigned v = 0; v < element.vertexCount; ++v)
          incident[{EntityKind::vertex, topology.vertexId(v)}].push_back(root) ;

        for(unsigned e = 0; e < element.edgeCount; ++e)
          incident[{EntityKind::edge, topology.edgeId(e)}].push_back(root) ;
        if(element.dimension == 3)
          for(unsigned f = 0; f < element.boundaryCount; ++f)
            incident[{EntityKind::face, topology.faceId(f)}].push_back(root) ;
      }

      std::vector<std::set<ReferencePoint>> observed(cells.size()) ;
      for(const auto &face : faces)
        for(const auto &side : face.sides)
          observed[side.cell.root].insert(side.points.begin(), side.points.end()) ;

      std::vector<PointIndex> result(cells.size()) ;
      std::set<VertexKey> vertices ;
      for(unsigned root = 0; root < cells.size(); ++root) {
        // Move each distinct coordinate into its owning table after classifying it once.
        while(!observed[root].empty()) {
          auto point = observed[root].extract(observed[root].begin()) ;
          auto key = cells[root].topology.vertexKey(point.value()) ;
          vertices.insert(key) ;
          result[root].nodes.emplace(std::move(key), std::move(point.value())) ;
        }
      }

      // A neighbor's edge or vertex point also belongs to roots that did not emit it.
      for(const auto &key : vertices)
        for(unsigned root : incident.at({key.kind, key.entity})) {
          auto &nodes = result[root].nodes ;
          if(nodes.find(key) != nodes.end()) continue ;
          ReferencePoint point ;
          if(!cells[root].topology.locateVertex(key, point))
            throw std::logic_error("vertex entity is absent from an incident root") ;
          nodes.emplace(key, std::move(point)) ;
        }
      for(auto &index : result) index.buildIndex() ;

      for(const auto &face : faces)
        if(face.sides.size() == 2) {
          const auto &first = face.sides[0], &second = face.sides[1] ;
          if(first.cell.root == second.cell.root) continue ;
          for(std::size_t v = 0; v < first.points.size(); ++v)
            if(result[first.cell.root].at(first.points[v]).first != result[second.cell.root].at(second.points[v]).first)
              throw std::invalid_argument("shared boundary vertices disagree") ;
        }
      return result ;
    }

    /// Insert shared refinement points into each matching polygon edge.
    void closeEdges(const std::vector<CellPartitionView> &cells, std::vector<CellFace> &faces, std::size_t limit) {
      const std::vector<PointIndex> points = indexPoints(cells, faces) ;
      std::size_t count = 0 ;
      for(CellFace &face : faces) {
        const unsigned root = face.sides[0].cell.root ;
        const unsigned dimension = referenceElement(cells[root].topology.shape()).dimension ;
        const std::vector<ReferencePoint> &old = face.sides[0].points ;
        std::vector<VertexKey> loop ;
        const std::size_t edges = dimension == 2 ? old.size()-1 : old.size() ;
        for(std::size_t e = 0; e < edges; ++e) {
          const ReferencePoint &first = old[e], &second = old[(e+1)%old.size()] ;
          unsigned axis = 0 ;
          while(axis < 3 && first[axis] == second[axis]) ++axis ;
          if(axis == 3) throw std::logic_error("zero-length assembled face edge") ;

          for(const auto *node : points[root].pointsOnEdge(first, second, axis)) {
            if(count == limit)
              throw std::length_error("assembled face vertex limit exceeded") ;
            loop.push_back(node->first) ;
            ++count ;
          }
        }

        if(dimension == 2) {
          if(count == limit) throw std::length_error("assembled face vertex limit exceeded") ;
          loop.push_back(points[root].at(old.back()).first) ;
          ++count ;
        }
        face.vertices.swap(loop) ;
        for(FaceSide &side : face.sides) {
          side.points.clear() ;
          for(const auto &key : face.vertices)
            side.points.push_back(points[side.cell.root].nodes.at(key)) ;
        }

        canonicalLoop(face, dimension) ;
      }
    }

    /// Assemble connectivity without owning or modifying the source cells.
    CellBoundaries assemble(const std::vector<CellPartitionView> &cells, BoundaryLimits limits) {
      checkTopology(cells) ;
      if(cells.size() > std::numeric_limits<unsigned>::max())
        throw std::length_error("too many original cells") ;

      std::size_t leafCount = 0 ;
      for(const CellPartitionView &cell : cells) {
        const std::size_t count = cell.subdivision.leafIdsInCreationOrder().size() ;
        if(count > std::numeric_limits<unsigned>::max()-leafCount || count > limits.faces-leafCount)
          throw std::length_error("too many leaves for boundary assembly") ;
        leafCount += count ;
      }

      std::vector<LeafUse> leaves ;
      std::map<Entity, Interface> interfaces ;
      CellBoundaries result ;
      std::size_t vertexCount = 0 ;
      collect(cells, leaves, interfaces, result, vertexCount, limits) ;
      for(const auto &entry : interfaces) {
        const auto &interface = entry.second ;
        if(interface.covers.size() > 2)
          throw std::invalid_argument("interface has an invalid number of incident roots") ;

        const auto &first = interface.covers.begin()->second ;
        const bool paired = interface.covers.size() == 2 ;
        const auto &second = paired ? std::next(interface.covers.begin())->second : first ;
        const auto matches = matchBoundaryCovers(interface.shape, first.uses, second.uses, limits.faces-result.faces.size()) ;
        for(const auto &match : matches)
          appendFace(leaves, match, first.toRoot, paired ? &second.toRoot : nullptr, false, result, vertexCount, limits) ;
      }
      closeEdges(cells, result.faces, limits.vertices) ;
      std::sort(result.faces.begin(), result.faces.end(), [](const CellFace &a, const CellFace &b) {
        return a.vertices < b.vertices ;
      }) ;

      std::map<std::pair<unsigned, TreeNodeId>, std::size_t> indices ;
      for(const LeafUse &leaf : leaves) {
        indices[{leaf.root, leaf.leaf}] = result.leaves.size() ;
        result.leaves.push_back({leaf.root, leaf.leaf, {}}) ;
      }

      for(std::size_t f = 0; f < result.faces.size(); ++f)
        for(const FaceSide &side : result.faces[f].sides)
          result.leaves[indices.at({side.cell.root, side.cell.leaf})].faces.push_back({f, side.reversed}) ;
      return result ;
    }

  }

  /// Derive local contacts without constructing numbered output polygons.
  CellConnections cellConnections(const CellTopology &topology, const AffineSubdivision &subdivision,
                                   NeighborGrading grading, BoundaryLimits limits) {
    checkTopology({{topology, subdivision}}) ;
    const auto leaves = subdivision.history().leafIds() ;
    if(leaves.size() > std::size_t(std::numeric_limits<int>::max()) || leaves.size() > limits.faces)
      throw std::length_error("too many leaves for boundary assembly") ;
    BoundaryTraversal traversal(subdivision, leaves, 0, true) ;
    CellPoints points(topology, subdivision, traversal, limits.vertices) ;
    const auto &element = referenceElement(topology.shape()) ;
    ContactIndex contacts(points, grading, limits, element.dimension) ;
    std::map<TreeNodeId, unsigned> numbers ;
    for(unsigned leaf = 0; leaf < leaves.size(); ++leaf) numbers.emplace(leaves[leaf], leaf) ;
    // Complete matching leaf faces imply matching edges and vertices throughout this partition.
    bool conforming = true ;

    traversal.interfaces(contacts.remainingFaces(), [&](const BoundaryMatch &match,
        const Placement &toRoot, bool) {
      if(match.firstReversed == match.secondReversed)
        throw std::invalid_argument("shared boundaries require opposite outward orientations") ;
      std::vector<unsigned> vertices ;
      for(const auto &point : match.vertices)
        vertices.push_back(points.intersection(toRoot.apply(point))) ;
      contacts.face(vertices, {match.first.child, match.second.child}) ;
      auto sorted = vertices ;
      std::sort(sorted.begin(), sorted.end()) ;

      for(const auto &side : {match.first, match.second}) {
        auto own = points.face(leaves[side.child], side.boundary) ;
        std::sort(own.begin(), own.end()) ;
        if(own != sorted) conforming = false ;
      }
    }, [&](TreeNodeId first, TreeNodeId second, const InternalFace &connection) {
      // Accepted sibling incidence already establishes matching corners and opposite orientations.
      contacts.face(points.face(first, connection.first.boundary), {numbers.at(first), numbers.at(second)}) ;
      return true ;
    }) ;

    auto result = points.boundaryContacts(leaves, grading == NeighborGrading::vertices) ;
    for(unsigned leaf = 0; leaf < leaves.size(); ++leaf) {
      const auto id = leaves[leaf] ;
      const auto &child = referenceElement(subdivision.node(id).cell.shape) ;
      for(unsigned boundary = 0; boundary < child.boundaryCount; ++boundary) {
        const auto face = points.face(id, boundary) ;
        if(points.exterior(face)) contacts.face(face, {leaf}) ;
      }
    }
    result.neighbors = contacts.finish(conforming) ;
    return result ;
  }

  /// Query original-edge and vertex contacts without assembling local faces.
  CellConnections cellBoundaryContacts(const CellTopology &topology, const AffineSubdivision &subdivision,
                                       bool includeVertices, BoundaryLimits limits) {
    checkTopology({{topology, subdivision}}) ;
    const auto leaves = subdivision.history().leafIds() ;
    if(leaves.size() > std::size_t(std::numeric_limits<int>::max()) || leaves.size() > limits.faces)
      throw std::length_error("too many leaves for boundary assembly") ;
    BoundaryTraversal traversal(subdivision, leaves, 0, true) ;
    CellPoints points(topology, subdivision, traversal, limits.vertices) ;
    return points.boundaryContacts(leaves, includeVertices) ;
  }

  /// Incident leaf groups for callers that only need local grading.
  std::vector<std::vector<unsigned>> cellContacts(const CellTopology &topology, const AffineSubdivision &subdivision,
                                                 NeighborGrading grading, BoundaryLimits limits) {
    return cellConnections(topology, subdivision, grading, limits).neighbors ;
  }

  namespace {
    struct FaceLoop {
      IndexedCellFace face ;
      bool reversed ;
    } ;

    /// Complete indexed loops and preserve their established node and face ordering.
    template<class Points, class Segments>
    IndexedCellFaces finishFaceLoops(const Points &points, std::vector<FaceLoop> faces,
        const std::vector<bool> &observed, const std::vector<unsigned> &orderedNodes,
        Segments &segments, unsigned dimension, bool shared, BoundaryLimits limits) {
      std::vector<unsigned> rank(points.size()) ;
      for(unsigned i = 0; i < orderedNodes.size(); ++i) rank[orderedNodes[i]] = i ;
      std::vector<std::pair<std::vector<unsigned>, IndexedCellFace>> ordered ;
      ordered.reserve(faces.size()) ;
      std::size_t vertexCount = 0 ;

      std::vector<bool> used(orderedNodes.size(), false) ;
      for(auto &entry : faces) {
        auto &face = entry.face ;
        const auto &old = face.vertices ;
        std::vector<unsigned> loop, local ;
        const auto add = [&](unsigned node) {
          if(vertexCount == limits.vertices)
            throw std::length_error("assembled face vertex limit exceeded") ;
          ++vertexCount ;
          loop.push_back(rank[node]) ;
          used[rank[node]] = true ;
          if(observed[node]) local.push_back(rank[node]) ;
        } ;

        const auto edges = dimension == 2 ? old.size()-1 : old.size() ;
        for(std::size_t e = 0; e < edges; ++e) {
          const auto i = shared && entry.reversed ? old.size()-1-e : e ;
          const auto j = shared && entry.reversed ? (i+old.size()-1)%old.size() : (i+1)%old.size() ;
          const auto first = old[i], second = old[j] ;
          const auto &nodes = segments.segment(first, second) ;
          if(first < second)
            for(std::size_t i = 0; i+1 < nodes.size(); ++i) add(nodes[i]) ;
          else
            for(std::size_t i = nodes.size()-1; i > 0; --i)
              add(nodes[i]) ;
        }

        if(dimension == 2) add(old.back()) ;
        if(shared) local = loop ;
        else {
          const auto orientation = loopOrder(local, dimension) ;
          std::rotate(local.begin(), local.begin()+orientation.first, local.end()) ;
          if(orientation.second) std::reverse(local.begin()+1, local.end()) ;
          const auto start = entry.reversed != orientation.second ? local.back() : local.front() ;
          if(entry.reversed) std::reverse(loop.begin(), loop.end()) ;
          if(dimension == 3)
            std::rotate(loop.begin(), std::find(loop.begin(), loop.end(), start), loop.end()) ;
        }

        face.vertices = std::move(loop) ;
        ordered.emplace_back(std::move(local), std::move(face)) ;
      }
      std::sort(ordered.begin(), ordered.end(), [](const auto &a, const auto &b) {
        return a.first < b.first ;
      }) ;

      IndexedCellFaces result ;
      std::vector<unsigned> outputIndex(orderedNodes.size()) ;
      for(unsigned i = 0; i < orderedNodes.size(); ++i)
        if(used[i]) {
          outputIndex[i] = result.nodes.size() ;
          result.nodes.push_back(points.key(orderedNodes[i])) ;
          result.coordinates.push_back(points.point(orderedNodes[i])) ;
        }
      result.faces.reserve(ordered.size()) ;
      for(auto &entry : ordered) {
        for(auto &node : entry.second.vertices) node = outputIndex[node] ;
        result.faces.push_back(std::move(entry.second)) ;
      }
      return result ;
    }

    /// Add supplied boundary points before completing general native polygons.
    template<class Points>
    IndexedCellFaces finishInteriorFaces(const CellTopology &topology, Points &points, std::vector<FaceLoop> faces,
        std::vector<bool> observed, const std::vector<VertexKey> &boundaryNodes, bool conforming, BoundaryLimits limits) {
      std::map<VertexKey, unsigned> selected ;
      for(unsigned node = 0; node < observed.size(); ++node)
        if(observed[node]) selected.emplace(points.key(node), node) ;
      for(const auto &key : boundaryNodes) {
        if(selected.find(key) != selected.end()) continue ;
        ReferencePoint point ;
        if(!topology.locateVertex(key, point))
          throw std::invalid_argument("supplied boundary node is absent from parametric root") ;
        if(selected.size() == limits.vertices)
          throw std::length_error("assembled face vertex limit exceeded") ;
        selected.emplace(key, points.intersection(std::move(point))) ;
      }
      observed.resize(points.size(), false) ;

      std::vector<unsigned> orderedNodes, candidates ;
      for(const auto &entry : selected) {
        orderedNodes.push_back(entry.second) ;
        if(!conforming || !observed[entry.second]) candidates.push_back(entry.second) ;
      }
      SegmentPoints segments(points, candidates) ;
      return finishFaceLoops(points, std::move(faces), observed, orderedNodes, segments,
        referenceElement(topology.shape()).dimension, false, limits) ;
    }

    /// Distinct root-coordinate points for supplied native polygons.
    class PolygonPoints {
      const CellTopology &topology_ ;
      std::map<ReferencePoint, unsigned> indices_ ;
      std::vector<ReferencePoint> points_ ;
      std::vector<VertexKey> keys_ ;

    public:
      explicit PolygonPoints(const CellTopology &topology) : topology_(topology) {}

      unsigned intersection(ReferencePoint point) {
        const auto found = indices_.emplace(point, points_.size()) ;
        if(found.second) {
          keys_.push_back(topology_.vertexKey(point)) ;
          points_.push_back(std::move(point)) ;
        }
        return found.first->second ;
      }

      std::size_t size() const { return points_.size() ; }

      const ReferencePoint &point(unsigned i) const { return points_.at(i) ; }

      const VertexKey &key(unsigned i) const { return keys_.at(i) ; }
    } ;

    using GridPoint = std::array<std::uint32_t, 3> ;

    /// Convert a valid reference point without rounding it onto the grid.
    bool onIntegerGrid(const ReferencePoint &point, GridPoint &grid) {
      for(unsigned d = 0; d < 3; ++d) {
        const auto denominator = point[d].denominator() ;
        if(denominator > HexPlan::extent) return false ;
        const auto divisor = denominator.convert_to<std::uint32_t>() ;
        if(HexPlan::extent%divisor) return false ;
        grid[d] = checkedExactInteger<std::uint32_t>(point[d].numerator()*(HexPlan::extent/divisor)) ;
      }
      return true ;
    }

    /// Deduplicate integer coordinates before creating exact point identities.
    class GridPoints {
      const CellTopology &topology_ ;
      std::optional<FaceTopology> face_ ;
      std::map<GridPoint, unsigned> indices_ ;
      std::vector<GridPoint> grid_ ;
      std::vector<ReferencePoint> points_ ;
      std::vector<VertexKey> keys_ ;

    public:
      GridPoints(const CellTopology &topology, std::optional<unsigned> face) : topology_(topology) {
        if(face) face_.emplace(topology, *face) ;
      }

      /// Locate an incident key; valid root points outside this face return false.
      bool locate(const VertexKey &key, ReferencePoint &point) const {
        if(face_ && face_->locateVertex(key, point)) return true ;
        if(!topology_.locateVertex(key, point))
          throw std::invalid_argument("supplied boundary node is absent from parametric root") ;
        return !face_ ;
      }

      unsigned intersection(const GridPoint &grid, const VertexKey *key = nullptr) {
        const auto found = indices_.emplace(grid, points_.size()) ;
        if(found.second) {
          ReferencePoint point{{Fraction(grid[0], HexPlan::extent), Fraction(grid[1], HexPlan::extent),
            Fraction(grid[2], HexPlan::extent)}} ;
          keys_.push_back(key ? *key : face_ ? face_->vertexKey(point) : topology_.vertexKey(point)) ;
          points_.push_back(std::move(point)) ;
          grid_.push_back(grid) ;
        }
        return found.first->second ;
      }

      std::size_t size() const { return points_.size() ; }

      const GridPoint &grid(unsigned i) const { return grid_[i] ; }

      const ReferencePoint &point(unsigned i) const { return points_[i] ; }

      const VertexKey &key(unsigned i) const { return keys_[i] ; }
    } ;

    /// Order points by their line, then their position along that line.
    bool lineLess(const GridPoint &a, const GridPoint &b, unsigned axis) {
      for(unsigned i = 1; i <= 3; ++i) {
        const auto d = (axis+i)%3 ;
        if(a[d] != b[d]) return a[d] < b[d] ;
      }
      return false ;
    }

    /// Complete axis-aligned segments by a range lookup on their common line.
    class GridSegments {
      const GridPoints &points_ ;
      std::array<std::vector<unsigned>, 3> order_ ;
      std::map<std::pair<unsigned, unsigned>, std::vector<unsigned>> segments_ ;

    public:
      GridSegments(const GridPoints &points, const std::vector<unsigned> &candidates) : points_(points) {
        for(unsigned d = 0; d < 3; ++d) {
          order_[d] = candidates ;
          std::sort(order_[d].begin(), order_[d].end(), [&](unsigned a, unsigned b) {
            return lineLess(points_.grid(a), points_.grid(b), d) ;
          }) ;
        }
      }

      /// Include endpoints and reuse the completed segment in either direction.
      const std::vector<unsigned> &segment(unsigned a, unsigned b) {
        const auto ends = std::minmax(a, b) ;
        const auto found = segments_.find(ends) ;
        if(found != segments_.end()) return found->second ;

        const auto &first = points_.grid(ends.first), &second = points_.grid(ends.second) ;
        unsigned axis = 0 ;
        while(axis < 3 && first[axis] == second[axis]) ++axis ;
        if(axis == 3) throw std::logic_error("zero-length assembled face edge") ;
        const bool forward = first[axis] < second[axis] ;
        const auto &low = forward ? first : second, &high = forward ? second : first ;
        const auto &order = order_[axis] ;
        const auto begin = std::lower_bound(order.begin(), order.end(), low, [&](unsigned node, const GridPoint &point) {
          return lineLess(points_.grid(node), point, axis) ;
        }) ;
        const auto end = std::upper_bound(begin, order.end(), high, [&](const GridPoint &point, unsigned node) {
          return lineLess(point, points_.grid(node), axis) ;
        }) ;

        std::vector<unsigned> nodes{forward ? ends.first : ends.second} ;
        for(auto i = begin; i != end; ++i)
          if(*i != ends.first && *i != ends.second) nodes.push_back(*i) ;
        nodes.push_back(forward ? ends.second : ends.first) ;
        if(!forward) std::reverse(nodes.begin(), nodes.end()) ;
        return segments_.emplace(ends, std::move(nodes)).first->second ;
      }
    } ;
  }

  /// Assemble integer rectangles without constructing repeated rational polygons.
  std::optional<IndexedCellFaces> indexedRectangles(const CellTopology &topology,
      const std::vector<GridRectangle> &rectangles, const std::vector<VertexKey> &required,
      bool conforming, BoundaryLimits limits, std::optional<unsigned> originalFace) {
    if(rectangles.size() > limits.faces || rectangles.size() > limits.vertices/4)
      throw std::length_error("assembled boundary limit exceeded") ;

    GridPoints points(topology, originalFace) ;
    std::vector<FaceLoop> faces ;
    faces.reserve(rectangles.size()) ;
    for(const auto &rectangle : rectangles) {
      std::array<unsigned, 2> axes ;
      unsigned dimension = 0 ;
      for(unsigned d = 0; d < 3; ++d) {
        if(rectangle.lower[d] > rectangle.upper[d] || rectangle.upper[d] > HexPlan::extent)
          throw std::invalid_argument("invalid reference rectangle bounds") ;
        if(rectangle.lower[d] != rectangle.upper[d]) {
          if(dimension == 2)
            throw std::invalid_argument("reference rectangle must have two varying coordinates") ;
          axes[dimension++] = d ;
        }
      }

      if(dimension != 2)
        throw std::invalid_argument("reference rectangle must have two varying coordinates") ;
      const auto u = axes[0], v = axes[1] ;
      std::array<GridPoint, 4> corners{{rectangle.lower, rectangle.lower, rectangle.upper, rectangle.lower}} ;
      corners[1][u] = rectangle.upper[u] ;
      corners[3][v] = rectangle.upper[v] ;
      IndexedCellFace face{rectangle.sides, {}} ;
      for(const auto &corner : corners) face.vertices.push_back(points.intersection(corner)) ;
      faces.push_back({std::move(face), rectangle.reversed}) ;
    }
    std::vector<bool> observed(points.size(), true) ;

    std::map<VertexKey, unsigned> selected ;
    for(unsigned i = 0; i < points.size(); ++i) selected.emplace(points.key(i), i) ;
    for(const auto &key : required) {
      // Observed points already have validated canonical keys.
      if(selected.find(key) != selected.end()) continue ;
      ReferencePoint point ;
      if(!points.locate(key, point)) continue ;
      GridPoint grid ;
      if(!onIntegerGrid(point, grid)) return std::nullopt ;
      selected.emplace(key, points.intersection(grid, &key)) ;
      if(points.size() > limits.vertices)
        throw std::length_error("assembled face vertex limit exceeded") ;
    }
    observed.resize(points.size(), false) ;

    std::vector<unsigned> orderedNodes, candidates ;
    orderedNodes.reserve(points.size()) ;
    for(const auto &entry : selected) {
      const auto i = entry.second ;
      orderedNodes.push_back(i) ;
      if(!conforming || !observed[i]) candidates.push_back(i) ;
    }
    GridSegments segments(points, candidates) ;
    return finishFaceLoops(points, std::move(faces), observed, orderedNodes, segments, 3, originalFace.has_value(), limits) ;
  }

  /// Build indexed interior loops; accepted points alone determine their ordering.
  IndexedCellFaces indexedInteriorFaces(const CellTopology &topology,
      const AffineSubdivision &subdivision, const std::vector<VertexKey> &boundaryNodes,
      BoundaryLimits limits) {
    checkTopology({{topology, subdivision}}) ;
    const auto ids = subdivision.leafIdsInCreationOrder() ;
    if(ids.size() > std::numeric_limits<unsigned>::max())
      throw std::length_error("too many leaves for boundary assembly") ;

    const unsigned dimension = referenceElement(topology.shape()).dimension ;
    // A connected partition has at least leaves-1 interfaces, each with at least dimension vertices.
    if(ids.size()-1 > limits.faces || ids.size()-1 > limits.vertices/dimension)
      throw std::length_error("assembled boundary limit exceeded") ;
    BoundaryTraversal traversal(subdivision, ids, 0, true) ;

    // Output limits apply to observed or supplied points, not exterior corners in this scratch table.
    CellPoints points(topology, subdivision, traversal, std::numeric_limits<std::size_t>::max(), false) ;
    std::vector<FaceLoop> faces ;
    std::vector<bool> observed ;
    std::size_t vertexCount = 0 ;
    bool conforming = true ;
    const auto append = [&](std::vector<unsigned> vertices, std::array<LeafUse, 2> sides, bool reversed) {
      if(faces.size() == limits.faces || vertices.size() > limits.vertices-vertexCount)
        throw std::length_error("assembled boundary limit exceeded") ;
      vertexCount += vertices.size() ;
      observed.resize(points.size(), false) ;

      for(auto node : vertices) observed[node] = true ;
      faces.push_back({{sides, std::move(vertices)}, reversed}) ;
    } ;
    traversal.interfaces(limits.faces, [&](const BoundaryMatch &match, const Placement &toRoot, bool swapSides) {
      const bool firstReversed = match.firstReversed ;
      const bool secondReversed = match.secondReversed ;
      if(firstReversed == secondReversed)
        throw std::invalid_argument("shared boundaries require opposite outward orientations") ;

      std::vector<unsigned> vertices ;
      for(const auto &point : match.vertices)
        vertices.push_back(points.intersection(toRoot.apply(point))) ;
      auto sorted = vertices ;
      std::sort(sorted.begin(), sorted.end()) ;
      for(const auto &side : {match.first, match.second}) {
        auto own = points.face(ids[side.child], side.boundary) ;
        std::sort(own.begin(), own.end()) ;
        if(own != sorted) conforming = false ;
      }

      std::array<LeafUse, 2> sides{{{0, ids[match.first.child], match.first.boundary},
                                 {0, ids[match.second.child], match.second.boundary}}} ;
      if(swapSides) std::swap(sides[0], sides[1]) ;
      append(std::move(vertices), sides, swapSides ? secondReversed : firstReversed) ;
    }, [&](TreeNodeId first, TreeNodeId second, const InternalFace &connection) {
      auto vertices = points.face(first, connection.first.boundary) ;
      std::vector<ReferencePoint> coordinates ;
      for(auto node : vertices) coordinates.push_back(points.point(node)) ;
      const bool swapSides = projectedReversed(facePlacement(coordinates), dimension) ;
      std::array<LeafUse, 2> sides{{{0, first, connection.first.boundary}, {0, second, connection.second.boundary}}} ;
      if(swapSides) std::swap(sides[0], sides[1]) ;
      append(std::move(vertices), sides, swapSides) ;
      return true ;
    }) ;

    return finishInteriorFaces(topology, points, std::move(faces), std::move(observed), boundaryNodes, conforming, limits) ;
  }

  /// Complete compact native polygons through the common interior-output ordering.
  IndexedCellFaces indexedInteriorFaces(const CellTopology &topology, const std::vector<CellFace> &input,
      const std::vector<VertexKey> &boundaryNodes, bool conforming, BoundaryLimits limits) {
    PolygonPoints points(topology) ;
    std::vector<FaceLoop> faces ;
    std::size_t vertices = 0 ;
    for(const auto &face : input) {
      if(face.sides.size() != 2 || face.sides[0].points.size() < 3)
        throw std::invalid_argument("interior polygon requires two sides and three vertices") ;

      const auto &loop = face.sides[0].points ;
      if(faces.size() == limits.faces || loop.size() > limits.vertices-vertices)
        throw std::length_error("assembled boundary limit exceeded") ;
      vertices += loop.size() ;
      IndexedCellFace output{{{face.sides[0].cell, face.sides[1].cell}}, {}} ;
      for(const auto &point : loop) output.vertices.push_back(points.intersection(point)) ;
      faces.push_back({std::move(output), face.sides[0].reversed}) ;
    }

    return finishInteriorFaces(
      topology, points, std::move(faces), std::vector<bool>(points.size(), true), boundaryNodes, conforming, limits) ;
  }

  /// Expand the indexed result for callers needing per-face coordinates.
  std::vector<CellFace> assembleInteriorFaces(const CellTopology &topology,
      const AffineSubdivision &subdivision, const std::vector<VertexKey> &boundaryNodes,
      BoundaryLimits limits) {
    const auto indexed = indexedInteriorFaces(topology, subdivision, boundaryNodes, limits) ;
    std::vector<CellFace> result ;
    result.reserve(indexed.faces.size()) ;
    for(const auto &face : indexed.faces) {
      CellFace output ;

      for(auto node : face.vertices) output.vertices.push_back(indexed.nodes[node]) ;
      for(unsigned side = 0; side < 2; ++side) {
        FaceSide use ;
        use.cell = face.sides[side] ;
        use.reversed = side != 0 ;
        for(auto node : face.vertices) use.points.push_back(indexed.coordinates[node]) ;
        output.sides.push_back(std::move(use)) ;
      }

      result.push_back(std::move(output)) ;
    }
    return result ;
  }

  /// Leaf-side coverage in the original boundary's shared orientation.
  std::vector<BoundaryUse> boundaryCover(const CellTopology &topology, const AffineSubdivision &subdivision,
                                        unsigned boundary) {
    if(topology.shape() != subdivision.shape())
      throw std::invalid_argument("subdivision shape differs from its original topology") ;
    const auto &element = referenceElement(topology.shape()) ;
    if(boundary >= element.boundaryCount) throw std::out_of_range("original boundary index") ;
    const unsigned orientation =
      element.dimension == 3 ? topology.faceOrientation(boundary) : topology.edgeOrientation(boundary) ;
    const auto leaves = subdivision.history().leafIds() ;
    if(leaves.size() > std::numeric_limits<unsigned>::max())
      throw std::length_error("too many boundary leaves") ;
    BoundaryTraversal traversal(subdivision, leaves) ;
    return traversal.originalCover(boundary, orientation, leaves.size()) ;
  }

  /// Match identical accepted covers directly; reconcile genuinely different divisions.
  std::vector<BoundaryMatch> matchBoundaryCovers(Shape shape, const std::vector<BoundaryUse> &first,
      const std::vector<BoundaryUse> &second, std::size_t maxPieces) {
    if(first.size() == second.size()) {
      using Polygon = std::vector<ReferencePoint> ;
      struct Piece {
        Polygon vertices ;
        std::size_t input ;
        bool reversed ;
      } ;

      const auto ordered = [](const std::vector<BoundaryUse> &uses) {
        std::vector<Piece> pieces ;
        pieces.reserve(uses.size()) ;
        for(std::size_t i = 0; i < uses.size(); ++i) {
          const auto &use = uses[i] ;
          Polygon points ;
          for(unsigned v = 0; v < referenceElement(use.shape).vertexCount; ++v)
            points.push_back(use.placement.apply(referenceVertex(use.shape, v))) ;
          const bool reversed = reverses(use.shape, use.placement) ;
          if(reversed) std::reverse(points.begin(), points.end()) ;
          std::rotate(points.begin(), std::min_element(points.begin(), points.end()), points.end()) ;
          pieces.push_back({std::move(points), i, reversed}) ;
        }

        std::sort(pieces.begin(), pieces.end(), [](const Piece &a, const Piece &b) {
          return std::tie(a.vertices, a.input) < std::tie(b.vertices, b.input) ;
        }) ;
        return pieces ;
      } ;
      auto a = ordered(first) ;

      // A physical boundary uses one cover on both sides.
      const bool sameInput = &first == &second ;
      std::vector<Piece> b ;
      if(!sameInput) b = ordered(second) ;
      bool same = true ;
      if(!sameInput)
        for(std::size_t i = 0; i < a.size(); ++i)
          if(a[i].vertices != b[i].vertices) {
            same = false ;
            break ;
          }

      if(same) {
        if(a.size() > maxPieces) throw std::length_error("boundary piece limit exceeded") ;
        std::vector<BoundaryMatch> matches ;
        matches.reserve(a.size()) ;
        for(std::size_t i = 0; i < a.size(); ++i) {
          const auto &other = sameInput ? a[i] : b[i] ;
          matches.push_back({std::move(a[i].vertices), first[a[i].input].face,
                             second[other.input].face, a[i].reversed, other.reversed}) ;
        }

        return matches ;
      }
    }
    return reconcileBoundary(shape, first, second, maxPieces) ;
  }

  /// Reconcile the supplied cells without copying their histories.
  CellBoundaries assembleBoundaries(const std::vector<CellPartition> &cells, BoundaryLimits limits) {
    std::vector<CellPartitionView> views ;
    views.reserve(cells.size()) ;
    for(const CellPartition &cell : cells)
      views.push_back({cell.topology, cell.subdivision}) ;
    return assemble(views, limits) ;
  }

  /// Assemble local connectivity from one borrowed cell.
  CellBoundaries assembleBoundaries(const CellTopology &topology, const AffineSubdivision &subdivision,
                                   BoundaryLimits limits) {
    return assemble({{topology, subdivision}}, limits) ;
  }

}
}
