// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.
// Cell refinement and cell-interior output from compact hex plans.
#include "compact_hex.h"
#include "parametric/face_plan_io.h"
#include "parametric/geometry_validity.h"
#include "parametric/subdivision_internal.h"

#include <algorithm>
#include <optional>

namespace Loci {
namespace FVMAdapt {
  namespace {
    using detail::absent ;
    using Quad = std::array<unsigned, 4> ;

    void require(bool ok, const char *message) { if(!ok) throw std::invalid_argument(message) ; }

    Point midpoint(const Point &a, const Point &b) {
      Point p ;
      for(unsigned d = 0; d < 3; ++d) p[d] = (a[d]+b[d])/2 ;
      return p ;
    }

    /// Compose one child's reference placement with its parent geometry.
    std::shared_ptr<const GeometryMap> placedChild(std::shared_ptr<const GeometryMap> parent,
                                                  const VertexVolumeSplit &split, unsigned child) {
      std::vector<Point> points ;
      for(auto v : split.children.at(child).vertices) points.push_back(split.points[v]) ;
      return std::make_shared<RestrictedMap>(std::move(parent), std::make_shared<CornerMap>(Shape::hex, std::move(points))) ;
    }

    // Expand only for a boundary-singularity proof; ordinary cells use compact evaluators.
    std::shared_ptr<const GeometryMap> placedCell(std::shared_ptr<const GeometryMap> source, const HexPlan &plan, unsigned id) {
      std::vector<unsigned> path ;
      for(auto cell = id; cell != HexPlan::root; cell = plan.parent(cell))
        path.push_back(cell) ;
      std::shared_ptr<const GeometryMap> map = std::move(source) ;
      for(auto i = path.rbegin(); i != path.rend(); ++i) {
        const auto parent = plan.parent(*i) ;
        const auto siblings = plan.children(parent) ;
        map = placedChild(std::move(map), plan.construction(parent), *i-siblings.front()) ;
      }
      return map ;
    }

    /// Temporary cell/face/edge incidence shared by plan edits and mesh output.
    /// Geometry is borrowed from the source and accepted placements.
    struct HexBoundary {
      /// Coordinates on a face, or in a cell when face is absent.
      struct Location {
        unsigned face, cell ;
        Point point ;
        unsigned firstEdge = absent ;
      } ;

      /// Segment endpoints in the owning face's coordinates; children retain that map.
      struct Edge {
        std::array<unsigned, 2> vertices ;
        std::array<unsigned, 2> children{{absent, absent}} ;
        unsigned parent = absent, middle = absent, face, next = absent ;
        Point a, b ;
        bool active = false ;
      } ;

      /// Accepted quad subdivision and the active leaves using it.
      struct Face {
        Quad vertices, edges{} ;
        Quad children{{absent, absent, absent, absent}} ;
        unsigned parent = absent, corner = 0, centerVertex = absent, cell = 0, boundary = 0 ;
        bool exterior = false, active = false, affine = false ;
        Point center{} ;
        CenterMethod method = CenterMethod::reference ;
        detail::FaceCoverage covers ;
      } ;

      /// Face identity and native-to-face orientation.
      struct Use {
        unsigned face, orientation ;
      } ;

      /// Hex incidence in native vertex and face order.
      struct Cell {
        std::array<unsigned, 8> vertices ;
        std::array<Use, 6> faces ;
      } ;
      const CompactHexCell &saved ;
      const std::shared_ptr<const GeometryMap> source ;
      std::array<std::shared_ptr<const GeometryMap>, 6> sourceFaces ;
      std::vector<Location> locations ;
      std::vector<ParametricNodeKey> keys ;
      std::vector<Edge> edges ;
      std::vector<Face> faces ;
      std::vector<Cell> cells ;
      bool positiveSource = false ;
      bool centerOnly = false ;

      // Shared geometry stays fixed while this original hex is subdivided.
      std::vector<std::optional<Point>> vertexPositions ;
      std::vector<std::optional<detail::QuadSamples>> faceSamples ;

      /// Bound the temporary vertex, edge, and face storage.
      void checkEntity() const {
        if(locations.size()+edges.size()+faces.size() >= BoundaryRecordLimits().maxEntities)
          throw std::length_error("hex output entity limit exceeded") ;
      }

      /// Allocate a temporary vertex with coordinates on its owning geometry.
      unsigned addPoint(Location location) {
        checkEntity() ;
        const unsigned id = locations.size() ;
        locations.push_back(location) ;
        return id ;
      }

      /// Each edge belongs to its newer endpoint, so later splits keep the old lists short.
      unsigned findEdge(unsigned a, unsigned b) const {
        if(b < a) std::swap(a, b) ;
        for(auto id = locations[b].firstEdge; id != absent; id = edges[id].next)
          if(edges[id].vertices[0] == a) return id ;
        return absent ;
      }

      /// All twelve cell edges are present once its faces have been attached.
      unsigned cellEdge(const Cell &cell, unsigned e) const {
        const auto &ends = referenceElement(Shape::hex).edges[e] ;
        const auto id = findEdge(cell.vertices[ends[0]], cell.vertices[ends[1]]) ;
        require(id != absent, "hex cell edge is missing") ;
        return id ;
      }

      /// Keep both endpoints and their face coordinates in vertex ID order.
      unsigned addEdge(unsigned a, unsigned b, unsigned face, Point p, Point q, unsigned parent = absent) {
        if(b < a) {
          std::swap(a, b) ;
          std::swap(p, q) ;
        }

        checkEntity() ;
        const unsigned id = edges.size() ;
        Edge edge ;
        edge.vertices = {{a, b}} ;
        edge.parent = parent ;
        edge.face = face ;
        edge.a = p ;
        edge.b = q ;
        edge.next = locations[b].firstEdge ;
        edges.push_back(edge) ;
        locations[b].firstEdge = id ;
        return id ;
      }

      /// Add a quad and attach its shared temporary edges.
      unsigned addFace(Face f) {
        checkEntity() ;
        const unsigned id = faces.size() ;
        faces.push_back(f) ;
        const auto &quad = referenceElement(Shape::quad) ;
        for(unsigned e = 0; e < 4; ++e) {
          const auto a = f.vertices[e], b = f.vertices[(e+1)%4] ;
          const auto edge = findEdge(a, b) ;
          faces[id].edges[e] = edge == absent ? addEdge(a, b, id, quad.vertices[e], quad.vertices[(e+1)%4]) : edge ;
        }
        return id ;
      }

      /// Retain one midpoint and two children for a temporary edge.
      unsigned splitEdge(unsigned id) {
        if(edges[id].middle != absent) return edges[id].middle ;
        const auto edge = edges[id] ;
        const auto center = midpoint(edge.a, edge.b) ;
        const auto mid = addPoint({edge.face, absent, center}) ;
        edges[id].middle = mid ;
        const auto first = addEdge(edge.vertices[0], mid, edge.face, edge.a, center, id) ;
        const auto second = addEdge(mid, edge.vertices[1], edge.face, center, edge.b, id) ;
        edges[id].children = {{first, second}} ;
        return mid ;
      }

      /// Restore edge divisions in the requested endpoint direction.
      void readEdge(detail::FacePlanReader &in, unsigned id, unsigned start, unsigned depth) {
        if(!in.edge(depth)) return ;
        const auto mid = splitEdge(id) ;
        const auto e = edges[id] ;
        const bool reverse = e.vertices[0] != start ;
        readEdge(in, e.children[reverse ? 1 : 0], start, depth+1) ;
        readEdge(in, e.children[reverse ? 0 : 1], mid, depth+1) ;
      }

      /// Create four corner quads using one accepted face center.
      void divideFace(unsigned id, const Point &center, CenterMethod method) {
        const auto f = faces[id] ;
        if(f.centerVertex != absent) {
          require(f.center == center, "hex face centers disagree") ;
          return ;
        }
        faces[id].center = center ;
        faces[id].method = method ;
        const auto vertex = addPoint({id, absent, center}) ;
        faces[id].centerVertex = vertex ;
        Quad mid ;

        for(unsigned e = 0; e < 4; ++e) mid[e] = splitEdge(f.edges[e]) ;
        const auto &q = referenceElement(Shape::quad) ;
        for(unsigned e = 0; e < 4; ++e)
          addEdge(mid[e], vertex, id, midpoint(q.vertices[e], q.vertices[(e+1)%4]), center) ;
        for(unsigned v = 0; v < 4; ++v) {
          Face child ;
          child.parent = id ;
          child.corner = v ;
          child.exterior = f.exterior ;
          child.affine = f.affine && center == Point{{.5,.5,0}} ;
          child.vertices = {{f.vertices[v], mid[v], vertex, mid[(v+3)%4]}} ;
          const auto next = addFace(child) ;
          faces[id].children[v] = next ;
        }
      }

      /// Restore a quad's accepted division and its descendant face plans.
      void readFace(detail::FacePlanReader &in, unsigned id, unsigned depth) {
        const auto division = in.face(4, depth) ;
        const auto f = faces[id] ;
        for(unsigned e = 0; e < 4; ++e) readEdge(in, f.edges[e], f.vertices[e], depth) ;
        if(!division.split) return ;
        divideFace(id, division.center, division.method) ;
        const auto children = faces[id].children ;
        for(auto child : children) readFace(in, child, depth+1) ;
      }

      /// Merge a complete received face plan into temporary boundary incidence.
      void readFacePlan(unsigned face, const FacePlan &plan) {
        if(plan.empty()) return ;
        BoundaryRecordLimits limits ;
        limits.maxBytes = saved.limits.exact.maxBytes ;
        detail::FacePlanReader in(plan, limits) ;
        require(in.vertices == 4, "hex output requires quad faces") ;
        readFace(in, face, 0) ;
        in.input.finish() ;
      }

      /// List a cell face's temporary vertices in native hex order.
      Quad faceVertices(const Cell &cell, unsigned f) const {
        Quad vertices ;
        const auto &boundary = referenceElement(Shape::hex).boundaries[f] ;
        for(unsigned v = 0; v < 4; ++v) vertices[v] = cell.vertices[boundary.vertices[v]] ;
        return vertices ;
      }

      /// Attach the eight accepted children to shared boundary and interior faces.
      void buildChildren(unsigned split) {
        const auto parent = saved.plan.splitParent(split) ;
        const auto parentCell = cells.at(parent) ;
        const auto &pattern = detail::midpointHexSplit() ;

        // The split pattern numbers corners, edge midpoints, face centers, then the cell center.
        std::array<unsigned, 27> vertices ;
        std::copy(parentCell.vertices.begin(), parentCell.vertices.end(), vertices.begin()) ;
        for(unsigned e = 0; e < 12; ++e) vertices[8+e] = splitEdge(cellEdge(parentCell, e)) ;
        for(unsigned f = 0; f < 6; ++f) {
          vertices[20+f] = faces[parentCell.faces[f].face].centerVertex ;
          require(vertices[20+f] != absent, "hex output is missing an accepted face split") ;
        }

        vertices[26] = addPoint({absent, parent, saved.plan.centers(parent).cell}) ;
        const auto children = saved.plan.children(parent) ;
        require(children[0] == cells.size(), "hex output children are not contiguous") ;
        cells.resize(cells.size()+8) ;
        for(unsigned i = 0; i < 8; ++i)
          for(unsigned v = 0; v < 8; ++v)
            cells[children[i]].vertices[v] = vertices[pattern.children[i].vertices[v]] ;
        const auto assignFace = [&](FaceUse use, unsigned face) {
          auto &child = cells[children[use.child]] ;
          const auto order = detail::quadOrientation(faceVertices(child, use.boundary), faces[face].vertices) ;
          child.faces[use.boundary] = {face, order} ;
        } ;

        for(const auto &piece : pattern.boundaryPieces) {
          const auto use = parentCell.faces[piece.boundary] ;
          const auto corner = detail::quadCorner(use.orientation, piece.corner) ;
          assignFace(piece.face, faces[use.face].children[corner]) ;
        }

        const bool affine = positiveSource && HexCellMap(*source, saved.plan, children[0]).affine() ;
        for(const auto &pair : pattern.internalFaces) {
          Face face ;
          face.affine = affine ;
          face.cell = children[pair.first.child] ;
          face.boundary = pair.first.boundary ;
          face.vertices = faceVertices(cells[face.cell], face.boundary) ;
          const auto id = addFace(face) ;
          assignFace(pair.first, id) ;
          assignFace(pair.second, id) ;
        }
      }

      /// Assign an original-face-owned node its local face ID.
      void facePoint(unsigned vertex, EntityId owner, int &next) {
        auto &key = keys[vertex] ;
        if(key.reference.kind != EntityKind::cell) return ;
        key.reference.kind = EntityKind::face ;
        key.reference.entity = owner ;
        key.local = next++ ;
      }

      /// Assign face-owned IDs along an internal face edge.
      void faceEdgeKeys(unsigned id, unsigned start, EntityId owner, int &next) {
        const auto &edge = edges[id] ;
        if(edge.middle == absent) return ;
        facePoint(edge.middle, owner, next) ;
        const bool reverse = edge.vertices[0] != start ;
        faceEdgeKeys(edge.children[reverse ? 1 : 0], start, owner, next) ;
        faceEdgeKeys(edge.children[reverse ? 0 : 1], edge.middle, owner, next) ;
      }

      /// Assign face-owned IDs in retained subdivision order.
      void faceKeys(unsigned id, EntityId owner, int &next) {
        const auto &face = faces[id] ;
        for(unsigned e = 0; e < 4; ++e)
          faceEdgeKeys(face.edges[e], face.vertices[e], owner, next) ;
        if(face.centerVertex == absent) return ;
        facePoint(face.centerVertex, owner, next) ;
        for(auto child : face.children) faceKeys(child, owner, next) ;
      }

      /// Original edges run from the smaller vertex ID to the larger one.
      unsigned edgeStart(unsigned e) const {
        return referenceElement(Shape::hex).edges[e][saved.topology.edgeOrientation(e)] ;
      }

      /// Insert a midpoint required by a neighbor that shares only this edge.
      void addEdgePoint(unsigned current, unsigned start, const Fraction &target) {
        const auto targetIndex = detail::edgePosition(target) ;
        std::uint32_t lo = 0, hi = detail::edgeExtent ;
        for(;;) {
          const auto mid = splitEdge(current) ;
          const auto value = lo+(hi-lo)/2 ;
          if(value == targetIndex) return ;
          const auto &edge = edges[current] ;
          const bool flipped = edge.vertices[0] != start ;
          if(targetIndex < value) {
            current = edge.children[flipped ? 1 : 0] ;
            hi = value ;
          } else {
            current = edge.children[flipped ? 0 : 1] ;
            start = mid ;
            lo = value ;
          }
        }
      }

      /// Assign output identities once all required vertices are known.
      void assignKeys(const Cell &root) {
        const auto &topology = saved.topology ;
        keys.resize(locations.size(), {{EntityKind::cell, topology.id(), {}}, -1}) ;
        for(unsigned v = 0; v < 8; ++v)
          keys[v] = {{EntityKind::vertex, topology.vertexId(v), {}}, -1} ;
        for(unsigned v = 8; v < keys.size(); ++v) keys[v].local = int(v) ;
        for(unsigned e = 0; e < 12; ++e)
          detail::assignEdgeKeys(edges, keys, cellEdge(root, e), edgeStart(e), topology.edgeId(e)) ;

        for(unsigned f = 0; f < 6; ++f) {
          int ordinal = 0 ;
          faceKeys(f, topology.faceId(f), ordinal) ;
        }
      }

      /// Reconstruct temporary incidence for the retained hex cells and face divisions.
      explicit HexBoundary(const CompactHexCell &state, const std::vector<ParametricNodeKey> &required = {},
                           bool forOutput = true, std::size_t pending = 0)
        : saved(state), source(state.sourceMap()) {
        const auto &hex = referenceElement(Shape::hex) ;
        const auto &topology = saved.topology ;
        Cell root ;

        // Each isolated split adds 36 faces, 54 edges and 19 points. Neighbors reuse some of them.
        const auto splits = std::min(saved.plan.splitCount()+pending, BoundaryRecordLimits().maxEntities/(36+54+19)) ;
        cells.reserve(1+8*splits) ;
        faces.reserve(6+36*splits) ;
        edges.reserve(12+54*splits) ;
        locations.reserve(8+19*splits) ;
        if(!forOutput) {
          positiveSource = !saved.cubic && positiveHexJacobian(saved.corners) ;
          centerOnly = positiveSource && saved.normalScale() ;
          if(pending) {
            vertexPositions.reserve(8+19*splits) ;
            faceSamples.reserve(6+36*splits) ;
          }
        }

        for(unsigned v = 0; v < 8; ++v)
          root.vertices[v] = addPoint({absent, 0, hex.vertices[v]}) ;

        for(unsigned f = 0; f < 6; ++f) {
          sourceFaces[f] = saved.faceMap(f) ;
          Face face ;
          face.exterior = true ;
          face.affine = positiveSource && detail::affineCorners(*sourceFaces[f]) ;
          face.boundary = f ;
          const auto &boundary = hex.boundaries[f] ;
          for(unsigned v = 0; v < 4; ++v)
            face.vertices[detail::quadCorner(topology.faceOrientation(f), v)] = boundary.vertices[v] ;
          root.faces[f] = {addFace(face), topology.faceOrientation(f)} ;
        }
        cells.push_back(root) ;

        // Restore accepted cell and face divisions, including dormant splits.
        for(unsigned f = 0; f < 6; ++f) readFacePlan(f, saved.faces[f]) ;
        std::size_t nextInterior = 0 ;
        for(unsigned i = 0; i < saved.plan.splitCount(); ++i) {
          buildChildren(i) ;
          if(nextInterior < saved.interior.size() && saved.interior[nextInterior].split == i) {
            std::vector<unsigned> internal ;
            for(auto child : saved.plan.children(saved.plan.splitParent(i)))
              for(auto use : cells[child].faces)
                if(faces[use.face].parent == absent && !faces[use.face].exterior &&
                 std::find(internal.begin(), internal.end(), use.face) == internal.end()) internal.push_back(use.face) ;
            while(nextInterior < saved.interior.size() && saved.interior[nextInterior].split == i) {
              readFacePlan(internal.at(saved.interior[nextInterior].face), saved.interior[nextInterior].plan) ;
              ++nextInterior ;
            }
          }
        }
        require(nextInterior == saved.interior.size(), "unused hex output face plan") ;
        if(!forOutput) return ;

        for(const auto &key : required) {
          if(key.reference.kind != EntityKind::edge) continue ;
          for(unsigned e = 0; e < 12; ++e)
            if(key.reference.entity == topology.edgeId(e))
              addEdgePoint(cellEdge(root, e), edgeStart(e), key.reference.point[0]) ;
        }
        assignKeys(root) ;

        // Mark the faces used by active leaves.
        const auto leaves = saved.plan.leaves() ;
        for(unsigned i = 0; i < leaves.size(); ++i)
          for(auto use : cells[leaves[i]].faces) {
            faces[use.face].covers.add({int(i), use.orientation >= 4}) ;
            auto ancestor = use.face ;
            while(faces[ancestor].parent != absent) {
              ancestor = faces[ancestor].parent ;
              faces[ancestor].active = true ;
            }
          }
      }

      /// Compose a retained face placement with its original physical geometry.
      std::shared_ptr<const GeometryMap> faceGeometry(unsigned id) const {
        const auto &f = faces[id] ;
        const auto &q = referenceElement(Shape::quad) ;
        if(f.parent != absent) {
          const auto v = f.corner ;
          auto placement = std::make_shared<CornerMap>(quadChildMap(v, faces[f.parent].center)) ;
          return std::make_shared<RestrictedMap>(faceGeometry(f.parent), std::move(placement)) ;
        }
        std::vector<Point> corners ;
        if(f.exterior) return sourceFaces[f.boundary] ;
        for(unsigned v = 0; v < 4; ++v)
          corners.push_back(boundaryPoint(Shape::hex, f.boundary, q.vertices[v])) ;
        return std::make_shared<RestrictedMap>(std::make_shared<HexCellMap>(*source, saved.plan, f.cell),
          std::make_shared<CornerMap>(Shape::quad, std::move(corners))) ;
      }

      /// Encode edge divisions starting from the requested endpoint.
      void writeEdge(
        detail::RecordWriter &out, unsigned id, unsigned start, detail::FacePlanBudget &budget, unsigned depth) const {
        budget.visit(depth) ;
        const auto &e = edges[id] ;
        const bool divided = e.middle != absent ;
        budget.division(divided) ;
        out.byte(divided) ;
        if(!divided)
          return ;
        const bool reverse = e.vertices[0] != start ;
        writeEdge(out, e.children[reverse ? 1 : 0], start, budget, depth+1) ;
        writeEdge(out, e.children[reverse ? 0 : 1], e.middle, budget, depth+1) ;
      }

      /// Encode a quad's accepted center and its face and edge descendants.
      void writeFace(detail::RecordWriter &out, unsigned id, detail::FacePlanBudget &budget, unsigned depth) const {
        budget.visit(depth) ;
        const auto &f = faces[id] ;
        const bool divided = f.centerVertex != absent ;
        budget.division(divided) ;
        detail::writeDivision(out, {divided, f.method, f.center}, 4) ;
        for(unsigned e = 0; e < 4; ++e)
          writeEdge(out, f.edges[e], f.vertices[e], budget, depth) ;
        if(divided)
          for(auto child : f.children)
            writeFace(out, child, budget, depth+1) ;
      }

      /// Encode one temporary face tree, using an empty record for an unsplit face.
      FacePlan record(unsigned id) const {
        const auto &f = faces[id] ;
        bool divided = f.centerVertex != absent ;
        for(auto e : f.edges) divided = divided || edges[e].middle != absent ;
        if(!divided) return {} ;
        BoundaryRecordLimits limits ;
        limits.maxBytes = saved.limits.exact.maxBytes ;
        limits.maxSplits = limits.maxEntities ;
        detail::RecordWriter out(limits.maxBytes, limits.geometry.exact) ;
        detail::header(out, 4) ;
        detail::FacePlanBudget budget{limits} ;
        writeFace(out, id, budget, 0) ;
        return out.take() ;
      }

      /// Retain original and interior face plans after editing the temporary geometry.
      void save(CompactHexCell &target) const {
        for(unsigned f = 0; f < 6; ++f) target.faces[f] = record(f) ;
        target.interior.clear() ;
        for(unsigned i = 0; i < target.plan.splitCount(); ++i) {
          std::vector<unsigned> roots ;
          for(auto child : target.plan.children(target.plan.splitParent(i)))
            for(auto use : cells[child].faces)
              if(faces[use.face].parent == absent && !faces[use.face].exterior &&
               std::find(roots.begin(), roots.end(), use.face) == roots.end()) roots.push_back(use.face) ;
          require(roots.size() == 12, "hex construction requires twelve interior faces") ;
          for(unsigned f = 0; f < roots.size(); ++f) {
            auto bytes = record(roots[f]) ;
            if(!bytes.empty())
              target.interior.push_back({i, f, std::move(bytes)}) ;
          }
        }
      }

      /// Check agreement between a retained hex map and its shared boundary geometry.
      void checkCell(unsigned id) {
        HexCellMap map(*source, saved.plan, id) ;
        map.prepareSamples() ;
        const detail::HexBoundaryCheck check(map) ;
        for(unsigned v = 0; v < 8; ++v) {
          const auto vertex = cells[id].vertices[v] ;
          auto &point = vertexPositions[vertex] ;
          if(!point) point = position(vertex) ;
          check.checkVertex(v, *point) ;
        }

        for(unsigned f = 0; f < 6; ++f) {
          const auto use = cells[id].faces[f] ;
          auto &samples = faceSamples[use.face] ;
          // The first child defines the interior face. Its sibling checks against these samples.
          const auto &face = faces[use.face] ;
          if(!samples && !face.exterior && face.parent == absent && face.cell == id &&
             face.boundary == f && use.orientation == 0) {
            samples = check.faceSamples(f) ;
            continue ;
          }
          if(!samples) samples.emplace([&](const Point &p) { return facePosition(use.face, p) ; }) ;
          check.checkFace(f, use.orientation, *samples) ;
        }
      }

      /// Reuse accepted face centers in the cell's own coordinates.
      HexCenters splitCenters(unsigned id, CenterMethod method) {
        HexCenters centers ;
        std::vector<Point> faceCenters ;
        faceCenters.reserve(6) ;
        for(unsigned f = 0; f < 6; ++f) {
          const auto use = cells[id].faces[f] ;
          if(faces[use.face].centerVertex == absent) {
            const bool midpoint = method == CenterMethod::weighted && faces[use.face].affine ;
            const auto center = midpoint ? Point{{.5,.5,0}} : faceCenterCoordinates(*faceGeometry(use.face), method) ;
            divideFace(use.face, center, method) ;
          }
          const auto p = orientPoint(Shape::quad, inverseOrientation(Shape::quad, use.orientation), faces[use.face].center) ;
          centers.faces[f] = {{p[0], p[1]}} ;
          faceCenters.push_back(p) ;
        }

        HexCellMap parent(*source, saved.plan, id) ;
        // On an affine hex, opposite faces balance when their centers are midpoints.
        if(method != CenterMethod::weighted || !(centers == HexCenters()) || !positiveSource || !parent.affine()) {
          parent.prepareSamples() ;
          centers.cell = cellCenterCoordinates(parent, faceCenters, method) ;
        }
        return centers ;
      }

      /// Check the numerical evaluation after certifying the geometry.
      bool validSamples(unsigned id) const {
        HexCellMap map(*source, saved.plan, id) ;
        if(!centerOnly) map.prepareSamples() ;
        return detail::sampleHex(map, centerOnly).status == GeometryQualityStatus::sampled ;
      }

      /// Retain the full volume and centroid checks for curved or uncertain maps.
      void checkSplit(unsigned id) const {
        // A positive source Jacobian and positive child Jacobians give a positive product.
        const auto ids = saved.plan.children(id) ;
        if(positiveSource && validSamples(id) &&
           std::all_of(ids.begin(), ids.end(), [&](unsigned child) { return validSamples(child) ; })) return ;

        HexCellMap parent(*source, saved.plan, id) ;
        parent.prepareSamples() ;

        std::vector<std::shared_ptr<const GeometryMap>> children ;
        children.reserve(8) ;
        for(auto child : ids) {
          auto map = std::make_shared<HexCellMap>(*source, saved.plan, child) ;
          map->prepareSamples() ;
          children.push_back(std::move(map)) ;
        }
        auto assessment = splitQuality(parent, children) ;
        bool finite = !assessment.parent.quality.invalidEvaluation ;
        for(const auto &child : assessment.children)
          finite = finite && !child.quality.invalidEvaluation ;

        // Explicit compositions retain the information needed for interior-validity checks.
        if(assessment.status != GeometryQualityStatus::sampled && finite &&
           geometryValidity(*source, saved.limits.jacobian) == GeometryValidity::valid) {
          const auto geometry = placedCell(source, saved.plan, id) ;
          const auto construction = saved.plan.construction(id) ;
          children.clear() ;
          for(unsigned child = 0; child < 8; ++child)
            children.push_back(placedChild(geometry, construction, child)) ;
          assessment = splitQuality(*geometry, children) ;
        }
        requireSplitQuality(assessment) ;
      }

      /// Accept a hex split using shared face centers and validated mapped children.
      void refine(CompactHexCell &target, unsigned id, CenterMethod method) {
        require(target.plan.leaf(id), "hex refinement requires an active leaf") ;
        if(target.plan.accepted(id)) {
          target.plan.refine(id) ;
          return ;
        }

        const auto &limits = target.limits ;
        if(target.plan.depth(id) >= limits.maxDepth)
          throw std::length_error("refinement exceeds its depth limit") ;
        if(limits.maxNodes < 9 || target.plan.splitCount() >= (limits.maxNodes-1)/8 ||
           target.plan.splitCount() >= limits.maxSplits)
          throw std::length_error("refinement exceeds its node or split limit") ;

        const auto centers = splitCenters(id, method) ;
        const auto split = target.plan.splitCount() ;
        target.plan.refine(id, centers, limits.jacobian) ;
        checkSplit(id) ;

        // Attach shared incidence and check each child's agreement with its faces.
        buildChildren(split) ;
        vertexPositions.resize(locations.size()) ;
        faceSamples.resize(faces.size()) ;
        for(auto child : target.plan.children(id)) checkCell(child) ;
      }

      /// Evaluate a temporary vertex on its owning face or cell geometry.
      Point position(unsigned vertex) const {
        const auto &location = locations.at(vertex) ;
        if(location.face == absent)
          return HexCellMap(*source, saved.plan, location.cell).position(location.point) ;
        return facePosition(location.face, location.point) ;
      }

      /// Follow the saved face placements to the owning geometry.
      Point facePosition(unsigned id, Point p) const {
        while(faces[id].parent != absent) {
          const auto &f = faces[id] ;
          p = detail::parentQuadPoint(f.corner, faces[f.parent].center, p) ;
          id = f.parent ;
        }
        const auto &f = faces[id] ;
        if(f.exterior) return sourceFaces[f.boundary]->position(p) ;
        return HexCellMap(*source, saved.plan, f.cell).position(boundaryPoint(Shape::hex, f.boundary, p)) ;
      }

      /// Visit active edge vertices in order from the supplied endpoint.
      template<class Visit> void visitEdgeVertices(unsigned id, unsigned start, const Visit &visit) const {
        const auto &e = edges[id] ;
        if(!e.active) {
          visit(start) ;
          return ;
        }
        require(e.middle != absent, "active hex edge has no midpoint") ;
        const bool reverse = e.vertices[0] != start ;
        visitEdgeVertices(e.children[reverse ? 1 : 0], start, visit) ;
        visitEdgeVertices(e.children[reverse ? 0 : 1], e.middle, visit) ;
      }

      /// Select active faces and mark the edge divisions used by their polygons.
      std::vector<unsigned> prepareFaces(const std::vector<ParametricNodeKey> &required = {}) {
        bool hasDividedEdges = false ;
        std::vector<unsigned> selected ;
        for(unsigned id = 0; id < faces.size(); ++id) {
          const auto &f = faces[id] ;
          if(f.exterior)
            continue ;
          if(f.active)
            for(auto child : f.children) {
              require(child != absent, "active hex face has no children") ;
              faces[child].covers.inherit(f.covers) ;
            } else if(f.covers.count) {
              require(f.covers.count == 2 && f.covers[0].reverse != f.covers[1].reverse, "hex interior face coverage differs") ;
              selected.push_back(id) ;
              for(auto edge : f.edges) {
                detail::activateEdge(edges, edges[edge].parent) ;
                hasDividedEdges |= edges[edge].middle != absent ;
              }
            }
        }

        // Only a divided edge can add a neighbor's point to a selected face.
        if(hasDividedEdges) detail::activateRequiredEdges(edges, keys, required) ;
        return selected ;
      }

      /// Name each interior surface by its parent cell path and first child-face occurrence.
      std::map<unsigned, std::vector<long long>> surfaceNames() const {
        std::map<unsigned, std::vector<long long>> names ;
        for(unsigned split = 0; split < saved.plan.splitCount(); ++split) {
          const auto parent = saved.plan.splitParent(split) ;
          std::vector<unsigned> path ;
          for(auto cell = parent; cell != HexPlan::root; cell = saved.plan.parent(cell))
            path.push_back(cell-saved.plan.children(saved.plan.parent(cell)).front()) ;
          std::vector<long long> name{4, static_cast<long long>(saved.topology.id()), static_cast<long long>(path.size())} ;
          name.insert(name.end(), path.rbegin(), path.rend()) ;

          unsigned ordinal = 0 ;
          for(auto child : saved.plan.children(parent))
            for(auto use : cells[child].faces) {
              const auto &face = faces[use.face] ;
              if(face.exterior || face.parent != absent || names.count(use.face)) continue ;
              auto key = name ;
              key.push_back(ordinal++) ;
              names.emplace(use.face, std::move(key)) ;
            }
        }
        return names ;
      }

      /// Describe active interior faces using their retained maps and logical face paths.
      std::vector<FacePatch> patches(const std::vector<unsigned> &selected) const {
        const auto names = surfaceNames() ;
        std::vector<FacePatch> result ;
        result.reserve(selected.size()) ;
        for(auto id : selected) {
          std::vector<unsigned> path ;
          auto root = id ;
          while(faces[root].parent != absent) {
            path.push_back(faces[root].corner) ;
            root = faces[root].parent ;
          }

          FacePatch patch ;
          patch.surface = names.at(root) ;
          patch.orientation = faces[id].covers[0].reverse ? -1 : 1 ;
          result.push_back(detail::cornerFacePatch(std::move(patch), path, *faceGeometry(id))) ;
        }
        return result ;
      }

      /// Collect cell-owned nodes needed by the active interior faces.
      std::vector<ParametricNodeKey> nodes() {
        const auto selected = prepareFaces() ;
        std::vector<unsigned char> used(keys.size(), 0) ;
        std::size_t count = 0 ;
        const auto mark = [&](unsigned vertex) {
          if(!used[vertex] && keys[vertex].reference.kind == EntityKind::cell) {
            used[vertex] = 1 ;
            ++count ;
          }
        } ;

        for(auto id : selected) {
          const auto &f = faces[id] ;
          for(unsigned e = 0; e < 4; ++e) visitEdgeVertices(f.edges[e], f.vertices[e], mark) ;
        }
        // Cell-owned keys use the vertex index as their local ID.
        std::vector<ParametricNodeKey> result ;
        result.reserve(count) ;
        for(unsigned vertex = 0; vertex < keys.size(); ++vertex)
          if(used[vertex])
            result.push_back(keys[vertex]) ;
        return result ;
      }

      /// Build interior polygons with all required shared edge nodes.
      CompactHexOutput output(const std::vector<unsigned> &selected) const {
        std::vector<std::vector<int>> result ;
        result.reserve(selected.size()) ;
        for(auto id : selected) {
          const auto &f = faces[id] ;
          std::vector<int> face ;
          face.reserve(6) ;
          face.push_back(f.covers[0].leaf) ;
          face.push_back(f.covers[1].leaf) ;
          const auto append = [&](unsigned vertex) {
            face.push_back(vertex) ;
          } ;

          for(unsigned e = 0; e < 4; ++e)
            visitEdgeVertices(f.edges[e], f.vertices[e], append) ;
          if(f.covers[0].reverse) std::reverse(face.begin()+2, face.end()) ;
          result.push_back(std::move(face)) ;
        }

        return detail::indexHexFaces(keys, std::move(result)) ;
      }
    } ;
  }

  /// Replace temporary vertex IDs with indices into a distinct, ordered node table.
  CompactHexOutput detail::indexHexFaces(const std::vector<ParametricNodeKey> &keys, std::vector<std::vector<int>> faces) {
    if(keys.size() > std::size_t(std::numeric_limits<int>::max()))
      throw std::length_error("too many indexed output nodes") ;

    std::vector<int> indices(keys.size(), -1) ;
    std::size_t count = 0 ;
    for(const auto &face : faces)
      for(std::size_t i = 2; i < face.size(); ++i)
        if(indices[face[i]] < 0) {
          indices[face[i]] = 0 ;
        ++count ;
        }
    std::vector<unsigned> used ;
    used.reserve(count) ;
    for(unsigned i = 0; i < keys.size(); ++i)
      if(indices[i] == 0)
        used.push_back(i) ;
    std::sort(used.begin(), used.end(), [&](unsigned a, unsigned b) {
      return keys[a] < keys[b] ;
    }) ;

    CompactHexOutput result ;
    result.nodes.reserve(used.size()) ;
    for(auto vertex : used) {
      if(result.nodes.empty() || !(keys[vertex] == result.nodes.back()))
        result.nodes.push_back(keys[vertex]) ;
      indices[vertex] = int(result.nodes.size()-1) ;
    }
    for(auto &face : faces)
      for(std::size_t i = 2; i < face.size(); ++i)
        face[i] = indices[face[i]] ;
    result.faces = std::move(faces) ;
    return result ;
  }

  /// Expand indexed rows without changing polygon order or orientation.
  std::vector<ParametricOutputFace> detail::hexOutputFaces(CompactHexOutput output) {
    std::vector<ParametricOutputFace> result ;
    result.reserve(output.faces.size()) ;
    for(const auto &row : output.faces) {
      ParametricOutputFace face{{}, row[0], row[1]} ;
      face.vertices.reserve(row.size()-2) ;
      for(std::size_t i = 2; i < row.size(); ++i)
        face.vertices.push_back(output.nodes[row[i]]) ;
      result.push_back(std::move(face)) ;
    }
    return result ;
  }

  /// Merge face requirements and apply cell refinement or coarsening requests.
  bool CompactHexCell::edit(const std::vector<ParametricLeafRequest> &requests, int levels, CenterMethod method,
      const std::array<const FacePlan *, 6> &incoming, const GeometricRefinement *selection, double minEdgeLength) {
    require(!nativeCell(), "corner edits require a corner hex") ;
    std::unique_ptr<HexBoundary> boundary ;
    bool changed = false ;

    const auto makeBoundary = [&]() {
      const auto pending = std::count_if(requests.begin(), requests.end(), [](const auto &request) {
        return request.action != ParametricAction::coarsen ;
      }) ;
      return std::make_unique<HexBoundary>(*this, std::vector<ParametricNodeKey>{}, false, pending) ;
    } ;

    // Merge neighboring face requirements before applying local cell requests.
    for(unsigned f = 0; f < 6; ++f)
      if(incoming[f] && !incoming[f]->empty() && *incoming[f] != faces[f]) {
        if(!boundary)
          boundary = makeBoundary() ;
        const auto points = boundary->locations.size() ;
        boundary->readFacePlan(f, *incoming[f]) ;
        for(unsigned v = points; v < boundary->locations.size(); ++v)
          for(double x : boundary->position(v))
            require(std::isfinite(x), "nonfinite shared boundary point") ;
        changed = changed || boundary->locations.size() != points ;
      }

    std::vector<Point> points ;
    if(minEdgeLength > 0 || (selection && selection->select)) points.reserve(8) ;
    const auto &hex = referenceElement(Shape::hex) ;
    const auto leafGeometry = [&](HexPlan::Cell leaf) {
      points.clear() ;
      if(leaf == 0) points = corners ;
      else {
        if(!boundary)
          boundary = makeBoundary() ;

        for(auto vertex : boundary->cells[leaf].vertices)
          points.push_back(boundary->position(vertex)) ;
      }
      double shortest = std::numeric_limits<double>::max() ;
      for(unsigned e = 0; e < 12; ++e) {
        const auto &a = points[hex.edges[e][0]], &b = points[hex.edges[e][1]] ;
        double square = 0 ;
        for(unsigned d = 0; d < 3; ++d) square += (b[d]-a[d])*(b[d]-a[d]) ;
        shortest = std::min(shortest, std::sqrt(square)) ;
      }
      return shortest ;
    } ;

    const auto refine = [&](HexPlan::Cell leaf) {
      if(plan.accepted(leaf)) plan.refine(leaf) ;
      else {
        if(!boundary)
          boundary = makeBoundary() ;
        boundary->refine(*this, leaf, method) ;
      }
    } ;

    for(const auto &request : requests) {
      if(request.action == ParametricAction::coarsen) {
        plan.coarsen(request.cell) ;
        changed = true ;
        continue ;
      }

      std::vector<HexPlan::Cell> leaves{HexPlan::Cell(request.cell)} ;
      for(int level = 0; level < levels; ++level) {
        std::vector<HexPlan::Cell> next ;
        for(auto leaf : leaves) {
          if(minEdgeLength > 0 && leafGeometry(leaf)/2 < minEdgeLength) continue ;
          refine(leaf) ;
          changed = true ;
          if(level+1 < levels) {
            const auto children = plan.children(leaf) ;
            next.insert(next.end(), children.begin(), children.end()) ;
          }
        }

        leaves.swap(next) ;
      }
    }
    // Geometric selection can continue refining newly created leaves.
    if(selection && selection->select) {
      auto pending = plan.leaves() ;
      while(!pending.empty()) {
        const auto leaf = pending.back() ;
        pending.pop_back() ;
        const double shortest = leafGeometry(leaf) ;
        if(!selection->select(points, shortest) || shortest < 2*selection->minEdgeLength)
          continue ;
        refine(leaf) ;
        changed = true ;
        const auto children = plan.children(leaf) ;
        pending.insert(pending.end(), children.begin(), children.end()) ;
      }
    }

    if(boundary && changed) boundary->save(*this) ;
    return changed ;
  }

  /// Edit midpoint tensor plans directly; physical maps borrow the unchanged source geometry.
  bool CompactHexCell::editNative(const std::vector<ParametricLeafRequest> &requests, const CellRefinementOptions &options,
      const GeometricRefinement *selection) {
    require(nativeCell(), "native edits require a native hex") ;
    require(options.center == CenterMethod::reference, "native cuts support only reference centers") ;
    require(options.levels >= 1 && options.levels <= 30, "parametricRefinementLevels must be in [1,30]") ;
    require(std::isfinite(options.minEdgeLength) && options.minEdgeLength >= 0,
      "refinement requires a nonnegative finite minEdgeLength") ;
    if(selection && selection->select) {
      require(std::isfinite(selection->minEdgeLength) && selection->minEdgeLength >= 0,
        "geometric refinement requires a nonnegative finite minEdgeLength") ;
      if(options.automatic)
        require(std::isfinite(options.aspectRatio) && options.aspectRatio > 1,
          "automatic geometric refinement requires an aspect ratio greater than one") ;
    }

    const auto source = sourceMap() ;
    const unsigned allowed = nativeDirections(options.extrusionAxis) ;
    std::size_t retained = 1 ;
    for(std::size_t i = 0; i < plan.splitCount(); ++i)
      retained += plan.split(i).children.size() ;
    if(retained > limits.maxNodes)
      throw std::length_error("compact hex node limit exceeded") ;

    const auto refine = [&](HexPlan::Cell leaf, unsigned directions) {
      require(!(directions&~allowed), "parametric split divides the protected extrusion direction") ;
      if(!directions) return false ;
      const bool fresh = !plan.accepted(leaf, directions) ;
      unsigned count = 1 ;
      for(unsigned d = 0; d < 3; ++d)
        if(directions&(1u << d))
          count *= 2 ;
      if(fresh) {
        if(plan.depth(leaf) >= limits.maxDepth)
          throw std::length_error("compact hex depth limit exceeded") ;
        if(plan.splitCount() >= limits.maxSplits || count > limits.maxNodes-retained)
          throw std::length_error("compact hex history limit exceeded") ;
      }
      refineHex(plan, *source, leaf, directions, limits.jacobian) ;
      if(fresh) retained += count ;
      return true ;
    } ;

    std::vector<Point> points ;
    points.reserve(8) ;
    const auto &hex = referenceElement(Shape::hex) ;
    const auto leafGeometry = [&](HexPlan::Cell leaf) {
      const HexCellMap map(*source, plan, leaf) ;
      points.clear() ;
      for(unsigned v = 0; v < 8; ++v) points.push_back(map.position(hex.vertices[v])) ;
      double shortest = std::numeric_limits<double>::max() ;
      for(unsigned e = 0; e < 12; ++e) {
        const auto &a = points[hex.edges[e][0]], &b = points[hex.edges[e][1]] ;
        double full = 0, plane = 0 ;

        for(unsigned d = 0; d < 3; ++d) {
          const double square = (b[d]-a[d])*(b[d]-a[d]) ;
          full += square ;
          if(int(d) != options.extrusionAxis) plane += square ;
        }

        if(options.extrusionAxis >= 0 && plane <= 1e-24*full) continue ;
        shortest = std::min(shortest, std::sqrt(plane)) ;
      }
      return shortest ;
    } ;

    const auto selectedDirections = [&](HexPlan::Cell leaf, double cutoff) {
      if(!options.automatic) return allowed ;
      const auto request = automaticSplit(HexCellMap(*source, plan, leaf), options.aspectRatio, cutoff, allowed) ;
      return request ? *nativeSplitDirections(*request) : 0u ;
    } ;

    bool changed = false ;
    for(const auto &request : requests) {
      if(request.action == ParametricAction::coarsen) {
        plan.coarsen(request.cell) ;
        changed = true ;
      } else if(request.action == ParametricAction::split) {
        const auto directions = nativeSplitDirections(request.split) ;
        require(bool(directions), "compact hex requires midpoint tensor cuts") ;
        changed = refine(request.cell, *directions) || changed ;
      } else {
        std::vector<HexPlan::Cell> leaves{HexPlan::Cell(request.cell)} ;

        for(int level = 0; level < options.levels; ++level) {
          std::vector<HexPlan::Cell> next ;
          for(auto leaf : leaves) {
            if(!options.automatic && options.minEdgeLength > 0 && leafGeometry(leaf) < 2*options.minEdgeLength)
              continue ;
            if(!refine(leaf, selectedDirections(leaf, options.minEdgeLength))) continue ;
            changed = true ;
            if(level+1 < options.levels) {
              const auto children = plan.children(leaf) ;
              next.insert(next.end(), children.begin(), children.end()) ;
            }
          }

          leaves.swap(next) ;
        }
      }
    }
    if(selection && selection->select) {
      auto pending = plan.leaves() ;
      while(!pending.empty()) {
        const auto leaf = pending.back() ;
        pending.pop_back() ;
        const double shortest = leafGeometry(leaf), cutoff = selection->minEdgeLength ;
        if(!selection->select(points, shortest) || (!options.automatic && shortest < 2*cutoff))
          continue ;
        if(!refine(leaf, selectedDirections(leaf, cutoff))) continue ;
        changed = true ;
        const auto children = plan.children(leaf) ;
        pending.insert(pending.end(), children.begin(), children.end()) ;
      }
    }
    return changed ;
  }

  /// Return cell-owned output nodes, optionally with their physical positions.
  std::vector<ParametricNodeKey> CompactHexCell::cellNodes(std::vector<Point> *positions) const {
    if(positions) positions->clear() ;
    if(plan.leaf(0)) return {} ;
    HexBoundary view(*this) ;
    auto nodes = view.nodes() ;
    if(positions) {
      positions->reserve(nodes.size()) ;
      for(const auto &key : nodes) positions->push_back(view.position(key.local)) ;
    }
    return nodes ;
  }

  /// Share one interior connectivity construction across mesh and optional history output.
  CompactHexOutput CompactHexCell::cellOutput(const std::vector<ParametricNodeKey> &required,
      std::vector<Point> *positions, bool recordPatches) const {
    if(positions) positions->clear() ;
    if(plan.leaf(0)) return {} ;
    HexBoundary view(*this, required) ;
    const auto selected = view.prepareFaces(required) ;
    auto result = view.output(selected) ;
    if(positions)
      for(const auto &key : result.nodes)
        if(key.reference.kind == EntityKind::cell)
          positions->push_back(view.position(key.local)) ;

    if(recordPatches)
      try {
        result.patches = view.patches(selected) ;
      } catch(const std::exception &error) {
        result.patchError = error.what() ;
      }
    return result ;
  }

  /// Evaluate the physical positions of requested cell-owned nodes.
  std::vector<Point> CompactHexCell::cellPositions(const std::vector<ParametricNodeKey> &keys) const {
    if(keys.empty()) return {} ;
    const HexBoundary view(*this) ;
    std::vector<Point> result ;
    result.reserve(keys.size()) ;
    for(const auto &key : keys) {
      require(key.local >= 0 && unsigned(key.local) < view.keys.size() && view.keys[key.local] == key,
        "invalid hex interior node key") ;
      result.push_back(view.position(key.local)) ;
    }
    return result ;
  }

  /// Construct the active interior faces of one original hex.
  std::vector<ParametricOutputFace> CompactHexCell::cellFaces(const std::vector<ParametricNodeKey> &required) const {
    return detail::hexOutputFaces(cellOutput(required)) ;
  }

  std::vector<FacePatch> CompactHexCell::cellPatches() const {
    if(plan.leaf(0)) return {} ;
    HexBoundary view(*this) ;
    return view.patches(view.prepareFaces()) ;
  }
}
}
