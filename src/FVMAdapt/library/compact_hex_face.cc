// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.
// Shared-face nodes and polygons from compact hex plans.
#include "compact_hex.h"
#include "parametric/face_plan_io.h"

namespace Loci {
namespace FVMAdapt {
  namespace {
    using detail::absent ;
    using IndexPoint = std::array<std::uint32_t, 2> ;

    void require(bool ok, const char *message) { if(!ok) throw std::invalid_argument(message) ; }

    template<class T> T midpoint(const T &a, const T &b) {
      T p ;
      for(unsigned d = 0; d < p.size(); ++d) p[d] = (a[d]+b[d])/2 ;
      return p ;
    }

    /// Find the local hex face corresponding to an original face ID.
    unsigned faceIndex(const CellTopology &topology, EntityId face) {
      for(unsigned f = 0; f < 6; ++f)
        if(topology.faceId(f) == face)
          return f ;
      throw std::invalid_argument("face is not incident to the hex") ;
    }

    // Temporary connectivity for one original face. Geometry is evaluated along its saved face path.
    struct FaceOutput {
      struct Edge {
        std::array<unsigned, 2> vertices ;
        std::array<unsigned, 2> children{{absent, absent}} ;
        unsigned parent = absent, middle = absent ;
        bool active = false ;
      } ;

      struct Face {
        std::array<unsigned, 4> vertices, edges{} ;
        std::array<unsigned, 4> children{{absent, absent, absent, absent}} ;

        // Midpoint boxes identify adjoining leaves; accepted centers determine physical positions.
        std::array<IndexPoint, 4> box ;
        unsigned parent = absent, corner = 0, centerVertex = absent ;
        Point center{{0,0,0}} ;
        bool active = false ;
        detail::FaceCoverage covers ;
      } ;
      EntityId owner ;
      struct Location {
        unsigned face ;
        Point point ;
      } ;

      std::shared_ptr<const GeometryMap> source ;
      std::vector<Location> locations ;
      std::vector<ParametricNodeKey> keys ;
      // Face-local node number to temporary vertex index.
      std::vector<unsigned> localNodes ;
      std::vector<Edge> edges ;
      std::vector<Face> faces ;
      std::map<std::array<std::uint32_t, 3>, unsigned> faceIds ;

      /// Each edge is created once and passed to both incident quads.
      unsigned addEdge(unsigned a, unsigned b, unsigned parent = absent) {
        const unsigned id = edges.size() ;
        Edge edge ;
        edge.vertices = {{a, b}} ;
        edge.parent = parent ;
        edges.push_back(edge) ;
        return id ;
      }

      /// Index a quad by its bounds in the original face.
      unsigned addFace(Face face) {
        const auto &a = face.box[0], &b = face.box[2] ;
        const unsigned id = faces.size() ;
        faceIds.emplace(std::array<std::uint32_t, 3>{{std::min(a[0], b[0]), std::min(a[1], b[1]),
                  std::max(a[0], b[0])-std::min(a[0], b[0])}},
          id) ;
        faces.push_back(std::move(face)) ;
        return id ;
      }

      /// Map descendant face coordinates through the retained face path to physical space.
      Point position(unsigned face, Point p, const GeometryMap &geometry) const {
        while(faces[face].parent != absent) {
          const auto &f = faces[face] ;
          p = detail::parentQuadPoint(f.corner, faces[f.parent].center, p) ;
          face = f.parent ;
        }
        return geometry.position(p) ;
      }

      /// Compose accepted face placements with the unchanged original-face map.
      std::shared_ptr<const GeometryMap> faceGeometry(unsigned id) const {
        const auto &face = faces[id] ;
        if(face.parent == absent) return source ;
        auto placement = std::make_shared<CornerMap>(quadChildMap(face.corner, faces[face.parent].center)) ;
        return std::make_shared<RestrictedMap>(faceGeometry(face.parent), std::move(placement)) ;
      }

      /// Allocate a temporary vertex with coordinates on its owning geometry.
      unsigned addPoint(unsigned face, const Point &p) {
        const unsigned id = locations.size() ;
        locations.push_back({face, p}) ;
        keys.push_back({{EntityKind::face, owner, {{0,0,0}}}, -1}) ;
        return id ;
      }

      /// Retain one midpoint and two children for a temporary edge.
      unsigned splitEdge(unsigned id, unsigned face, const Point &a, const Point &b) {
        if(edges[id].middle != absent) return edges[id].middle ;
        const auto ends = edges[id].vertices ;
        const unsigned mid = addPoint(face, midpoint(a, b)) ;
        edges[id].middle = mid ;
        const auto first = addEdge(ends[0], mid, id) ;
        const auto second = addEdge(mid, ends[1], id) ;
        edges[id].children = {{first, second}} ;
        return mid ;
      }

      /// Restore edge divisions in the requested endpoint direction.
      void readEdge(detail::FacePlanReader &in, unsigned id, unsigned start, unsigned face, Point a, Point b, unsigned depth) {
        if(!in.edge(depth)) return ;
        const unsigned mid = splitEdge(id, face, a, b) ;
        const auto e = edges[id] ;
        const bool reverse = e.vertices[0] != start ;
        const auto p = midpoint(a, b) ;
        readEdge(in, e.children[reverse ? 1 : 0], start, face, a, p, depth+1) ;
        readEdge(in, e.children[reverse ? 0 : 1], mid, face, p, b, depth+1) ;
      }

      /// Restore a quad's accepted division and its descendant face plans.
      void readFace(detail::FacePlanReader &in, unsigned id, unsigned depth) {
        const auto division = in.face(4, depth) ;
        const auto face = faces[id] ;
        const auto &q = referenceElement(Shape::quad) ;
        for(unsigned e = 0; e < 4; ++e)
          readEdge(in, face.edges[e], face.vertices[e], id, q.vertices[e], q.vertices[(e+1)%4], depth) ;
        if(!division.split) return ;
        faces[id].center = division.center ;
        const unsigned center = addPoint(id, division.center) ;
        faces[id].centerVertex = center ;
        std::array<unsigned, 4> mid, radial ;

        for(unsigned e = 0; e < 4; ++e) {
          mid[e] = splitEdge(face.edges[e], id, q.vertices[e], q.vertices[(e+1)%4]) ;
          radial[e] = addEdge(mid[e], center) ;
        }

        // Each child inherits two half edges and shares two edges to the center.
        const auto half = [&](unsigned e, unsigned vertex) {
          const auto &edge = edges[face.edges[e]] ;
          return edge.children[edge.vertices[0] == vertex ? 0 : 1] ;
        } ;
        for(unsigned v = 0; v < 4; ++v) {
          const unsigned prev = (v+3)%4, corner = face.vertices[v] ;
          Face child ;
          child.parent = id ;
          child.corner = v ;
          child.vertices = {{corner, mid[v], center, mid[prev]}} ;
          child.edges = {{half(v, corner), radial[v], radial[prev], half(prev, corner)}} ;
          child.box = {{face.box[v], midpoint(face.box[v], face.box[(v+1)%4]), midpoint(face.box[0], face.box[2]),
            midpoint(face.box[v], face.box[prev])}} ;
          const auto next = addFace(std::move(child)) ;
          faces[id].children[v] = next ;
        }

        const auto children = faces[id].children ;
        for(auto child : children) readFace(in, child, depth+1) ;
      }

      /// Assign an original-face-owned node its local face ID.
      void facePoint(unsigned vertex) {
        if(keys[vertex].reference.kind == EntityKind::face && keys[vertex].local < 0) {
          keys[vertex].local = localNodes.size() ;
          localNodes.push_back(vertex) ;
        }
      }

      /// Assign face-owned IDs along an internal face edge.
      void faceEdgeKeys(unsigned id, unsigned start) {
        const auto &e = edges[id] ;
        if(e.middle == absent) return ;
        facePoint(e.middle) ;
        const bool reverse = e.vertices[0] != start ;
        faceEdgeKeys(e.children[reverse ? 1 : 0], start) ;
        faceEdgeKeys(e.children[reverse ? 0 : 1], e.middle) ;
      }

      /// Assign face-owned IDs in retained subdivision order.
      void faceKeys(unsigned id) {
        const auto &face = faces[id] ;
        for(unsigned e = 0; e < 4; ++e) faceEdgeKeys(face.edges[e], face.vertices[e]) ;
        if(face.centerVertex == absent) return ;
        facePoint(face.centerVertex) ;
        for(auto child : face.children) faceKeys(child) ;
      }

      /// Attach active leaf faces to their retained shared-face divisions.
      void cover(const CompactHexCell &cell, bool right) {
        const bool reverse = cell.topology.faceOrientation(faceIndex(cell.topology, owner)) >= 4 ;
        for(const auto &leaf : cell.faceLeaves(owner)) {
          auto id = faceIds.at({{leaf.lower[0], leaf.lower[1], leaf.width}}) ;
          faces[id].covers.add({leaf.leaf, reverse, right}) ;
          while(faces[id].parent != absent) {
            id = faces[id].parent ;
            faces[id].active = true ;
          }
        }
      }

      /// Reconcile both incident hex histories on one original face.
      FaceOutput(EntityId face, const CompactHexCell &left, const CompactHexCell *right,
                 const std::vector<ParametricNodeKey> &required = {}) : owner(face) {
        // Put both cell histories in the original face's canonical vertex order.
        const auto f = faceIndex(left.topology, face), orientation = left.topology.faceOrientation(f) ;
        const auto &hex = referenceElement(Shape::hex) ;
        const auto &boundary = hex.boundaries[f] ;
        source = left.faceMap(f) ;
        keys.resize(4) ;
        std::array<unsigned, 4> native ;

        for(unsigned v = 0; v < 4; ++v) {
          const unsigned i = detail::quadCorner(orientation, v), vertex = boundary.vertices[v] ;
          native[i] = vertex ;
          keys[i] = {{EntityKind::vertex, left.topology.vertexId(vertex), {{0,0,0}}}, -1} ;
        }

        const auto &q = referenceElement(Shape::quad) ;
        for(unsigned v = 0; v < 4; ++v) locations.push_back({0, q.vertices[v]}) ;
        Face root ;
        root.vertices = {{0,1,2,3}} ;
        for(unsigned e = 0; e < 4; ++e) root.edges[e] = addEdge(e, (e+1)%4) ;
        constexpr auto n = HexPlan::extent ;
        root.box = {{{{0,0}}, {{n, 0}}, {{n, n}}, {{0, n}}}} ;
        addFace(root) ;

        // Reconstruct the union of accepted face divisions before selecting active leaves.
        const auto &a = left.faces[f] ;
        const auto &b = right ? right->faces[faceIndex(right->topology, face)] : a ;
        const auto record = a == b ? a : mergeFacePlans(a, b) ;
        if(!record.empty()) {
          BoundaryRecordLimits limits ;
          limits.maxBytes = left.limits.exact.maxBytes ;
          limits.maxSplits = limits.maxEntities ;
          detail::FacePlanReader in(record, limits) ;
          require(in.vertices == 4, "hex face requires four corners") ;
          readFace(in, 0, 0) ;
          in.input.finish() ;
        }

        for(unsigned e = 0; e < 4; ++e) {
          unsigned local = 0 ;
          const auto ends = std::minmax(native[e], native[(e+1)%4]) ;
          while(local < 12 && std::minmax(unsigned(hex.edges[local][0]), unsigned(hex.edges[local][1])) != ends)
            ++local ;
          require(local < 12, "invalid original hex edge") ;
          const auto edgeOwner = left.topology.edgeId(local) ;
          const bool reverse = keys[e].reference.entity > keys[(e+1)%4].reference.entity ;

          // A third incident cell can require original-edge points absent from this face plan.
          for(const auto &key : required)
            if(key.reference.kind == EntityKind::edge && key.reference.entity == edgeOwner) {
              auto id = faces[0].edges[e], start = e ;
              Point lo = q.vertices[e], hi = q.vertices[(e+1)%4] ;
              std::uint32_t low = 0, high = detail::edgeExtent ;
              const auto index = detail::edgePosition(key.reference.point[0]) ;
              const auto target = reverse ? detail::edgeExtent-index : index ;
              for(;;) {
                const auto mid = splitEdge(id, 0, lo, hi) ;
                const auto value = low+(high-low)/2 ;
                if(value == target) break ;
                const bool reversed = edges[id].vertices[0] != start ;
                const auto p = midpoint(lo, hi) ;
                if(target < value) {
                  id = edges[id].children[reversed ? 1 : 0] ;
                  high = value ;
                  hi = p ;
                } else {
                  id = edges[id].children[reversed ? 0 : 1] ;
                  start = mid ;
                  low = value ;
                  lo = p ;
                }
              }
            }

          detail::assignEdgeKeys(edges, keys, faces[0].edges[e], reverse ? (e+1)%4 : e, edgeOwner) ;
        }
        faceKeys(0) ;
        cover(left, false) ;
        if(right) cover(*right, true) ;
      }

      /// Visit active edge vertices in order from the supplied endpoint.
      template<class Visit> void visitEdgeVertices(unsigned id, unsigned start, const Visit &visit) const {
        const auto &e = edges[id] ;
        if(!e.active) {
          visit(start) ;
          return ;
        }
        require(e.middle != absent, "active face edge has no midpoint") ;
        const bool reverse = e.vertices[0] != start ;
        visitEdgeVertices(e.children[reverse ? 1 : 0], start, visit) ;
        visitEdgeVertices(e.children[reverse ? 0 : 1], e.middle, visit) ;
      }

      /// Select active faces and mark the edge divisions used by their polygons.
      std::vector<unsigned> prepareFaces(bool neighbor, const std::vector<ParametricNodeKey> &required = {}) {
        bool hasDividedEdges = false ;
        std::vector<unsigned> selected ;
        for(unsigned id = 0; id < faces.size(); ++id) {
          const auto &face = faces[id] ;
          if(face.active)
            for(auto child : face.children) {
              require(child != absent, "active face has no children") ;
              faces[child].covers.inherit(face.covers) ;
            } else if(face.covers.count) {
              require(face.covers.count == (neighbor ? 2u : 1u), "hex face coverage is incomplete") ;
              if(neighbor)
                require(face.covers[0].reverse != face.covers[1].reverse, "hex face orientations disagree") ;
              selected.push_back(id) ;
              for(auto edge : face.edges) {
                detail::activateEdge(edges, edges[edge].parent) ;
                hasDividedEdges |= edges[edge].middle != absent ;
              }
            }
        }

        // Only a divided edge can add a neighbor's point to a selected face.
        if(hasDividedEdges) detail::activateRequiredEdges(edges, keys, required) ;
        return selected ;
      }

      /// Describe shared patches in the same order and orientation as output polygons.
      std::vector<FacePatch> patches(const std::vector<unsigned> &selected) const {
        std::vector<FacePatch> result ;
        result.reserve(selected.size()) ;
        for(auto id : selected) {
          std::vector<unsigned> path ;
          for(auto face = id; faces[face].parent != absent; face = faces[face].parent)
            path.push_back(faces[face].corner) ;
          const auto &covers = faces[id].covers ;
          const auto &left = covers[0].right ? covers[1] : covers[0] ;
          FacePatch patch ;
          patch.surface = detail::originalFaceSurface(owner) ;
          patch.orientation = left.reverse ? -1 : 1 ;
          result.push_back(detail::cornerFacePatch(std::move(patch), path, *faceGeometry(id))) ;
        }
        return result ;
      }

      /// Build shared-face polygons with incident leaves and required edge nodes.
      CompactHexOutput output(const std::vector<unsigned> &selected, bool neighbor) const {
        std::vector<std::vector<int>> result ;
        result.reserve(selected.size()) ;
        for(auto id : selected) {
          const auto &face = faces[id] ;
          const unsigned left = face.covers[0].right ? 1 : 0 ;
          std::vector<int> output ;
          output.reserve(6) ;
          output.push_back(face.covers[left].leaf) ;
          output.push_back(neighbor ? face.covers[1-left].leaf : -1) ;
          const auto append = [&](unsigned vertex) {
            output.push_back(vertex) ;
          } ;

          for(unsigned e = 0; e < 4; ++e)
            visitEdgeVertices(face.edges[e], face.vertices[e], append) ;
          if(face.covers[left].reverse) std::reverse(output.begin()+2, output.end()) ;
          result.push_back(std::move(output)) ;
        }
        return detail::indexHexFaces(keys, std::move(result)) ;
      }

      /// Collect face-owned nodes needed by the reconciled output polygons.
      std::vector<ParametricNodeKey> nodes(bool neighbor) {
        const auto selected = prepareFaces(neighbor) ;
        std::vector<unsigned char> used(keys.size(), 0) ;
        std::size_t count = 0 ;
        const auto mark = [&](unsigned vertex) {
          if(!used[vertex] && keys[vertex].reference.kind == EntityKind::face) {
            used[vertex] = 1 ;
            ++count ;
          }
        } ;

        for(auto id : selected) {
          const auto &face = faces[id] ;
          for(unsigned e = 0; e < 4; ++e)
            visitEdgeVertices(face.edges[e], face.vertices[e], mark) ;
        }

        std::vector<ParametricNodeKey> result ;
        result.reserve(count) ;
        for(auto vertex : localNodes)
          if(used[vertex])
            result.push_back(keys[vertex]) ;
        return result ;
      }

      /// Evaluate face-owned nodes in their retained physical geometry.
      std::vector<Point> positions(const std::vector<ParametricNodeKey> &nodes) const {
        if(nodes.empty()) return {} ;
        std::vector<Point> result ;
        result.reserve(nodes.size()) ;
        for(const auto &key : nodes) {
          const auto vertex = localNodes.at(key.local) ;
          require(keys[vertex] == key, "face node does not belong to the output face") ;
          const auto &p = locations[vertex] ;
          result.push_back(position(p.face, p.point, *source)) ;
        }
        return result ;
      }
    } ;
  }

  /// Share reconciled face connectivity across mesh and optional history output.
  CompactHexOutput CompactHexCell::faceOutput(EntityId face, const std::vector<ParametricNodeKey> &required,
      const CompactHexCell *right, std::vector<Point> *positions, bool recordPatches) const {
    if(positions) positions->clear() ;
    FaceOutput view(face, *this, right, required) ;
    const auto selected = view.prepareFaces(right != nullptr, required) ;
    auto result = view.output(selected, right != nullptr) ;
    if(positions)
      for(const auto &key : result.nodes)
        if(key.reference.kind == EntityKind::face) {
          const auto vertex = view.localNodes.at(key.local) ;
          const auto &location = view.locations[vertex] ;
          positions->push_back(view.position(location.face, location.point, *view.source)) ;
        }

    if(recordPatches)
      try {
        result.patches = view.patches(selected) ;
      } catch(const std::exception &error) {
        result.patchError = error.what() ;
      }
    return result ;
  }

  /// Return shared-face output nodes, optionally with their physical positions.
  std::vector<ParametricNodeKey> CompactHexCell::faceNodes(
    EntityId face, const CompactHexCell *right, std::vector<Point> *positions) const {
    FaceOutput output(face, *this, right) ;
    auto nodes = output.nodes(right != nullptr) ;
    if(positions) *positions = output.positions(nodes) ;
    return nodes ;
  }

  /// Evaluate requested nodes on an original shared face.
  std::vector<Point> CompactHexCell::facePositions(EntityId face, const CompactHexCell *right) const {
    std::vector<Point> positions ;
    faceNodes(face, right, &positions) ;
    return positions ;
  }

  /// Construct polygons shared by the incident hex cells.
  std::vector<ParametricOutputFace> CompactHexCell::facePieces(
    EntityId face, const std::vector<ParametricNodeKey> &required, const CompactHexCell *right) const {
    return detail::hexOutputFaces(faceOutput(face, required, right)) ;
  }

  std::vector<FacePatch> CompactHexCell::facePatches(EntityId face, const CompactHexCell *right) const {
    FaceOutput view(face, *this, right) ;
    return view.patches(view.prepareFaces(right != nullptr)) ;
  }
}
}
