// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#include "library/mixed_faces.h"
#include "cell_data.h"
#include "library/compact_hex.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>

namespace Loci {
namespace FVMAdapt {
  namespace {
    /// Read a packed node key without reconstructing its exact coordinates.
    class NodeRecordView {
      const NodeRecord &values_ ;

    public:
      explicit NodeRecordView(const NodeRecord &values) : values_(values) {}

      int kind() const { return values_[0] ; }

      int owner() const { return values_[1] ; }

      int numerator(unsigned axis) const { return values_[2+2*axis] ; }

      int denominator(unsigned axis) const { return values_[3+2*axis] ; }

      int localId() const { return values_[8] ; }

      bool hasOwner(EntityKind kind, EntityId entity) const {
        return this->kind() == int(kind) && EntityId(owner()) == entity ;
      }
    } ;

    /// The owner and the face loops use the same point identity.
    NodeRecord encodeNodeKey(const ParametricNodeKey &key) {
      NodeRecord row ;
      row[0] = int(key.reference.kind) ;
      row[1] = int(key.reference.entity) ;
      for(unsigned d = 0; d < 3; ++d) {
        row[2+2*d] = checkedExactInteger<int>(key.reference.point[d].numerator()) ;
        row[3+2*d] = checkedExactInteger<int>(key.reference.point[d].denominator()) ;
      }
      row[8] = key.local ;
      return row ;
    }

    /// Validate the packed form before comparing integer fractions or reading ownership.
    NodeRecordView checkedNodeRecord(const NodeRecord &row) {
      const NodeRecordView node(row) ;
      if(node.kind() < 0 || node.kind() > 3 || node.owner() < 0 ||
          node.denominator(0) <= 0 || node.denominator(1) <= 0 || node.denominator(2) <= 0)
        throw std::invalid_argument("invalid parametric node record") ;
      return node ;
    }
  }

  /// Decode original-entity node identities and exact reference coordinates from integer rows.
  std::vector<ParametricNodeKey> decodeParametricNodeKeys(const NodeRecords &record) {
    std::vector<ParametricNodeKey> keys ;
    keys.reserve(record.size()) ;
    for(const auto &row : record) {
      const NodeRecordView node(row) ;
      if(node.kind() < 0 || node.kind() > 3 || node.owner() < 0)
        throw std::invalid_argument("invalid parametric node record") ;
      keys.push_back({{EntityKind(node.kind()), EntityId(node.owner()),
        {{Fraction(node.numerator(0), node.denominator(0)), Fraction(node.numerator(1), node.denominator(1)),
          Fraction(node.numerator(2), node.denominator(2))}}}, node.localId()}) ;
    }
    return keys ;
  }

  /// Encode original-entity node identities and exact reference coordinates for Loci stores.
  NodeRecords encodeParametricNodeKeys(const std::vector<ParametricNodeKey> &keys) {
    NodeRecords record ;
    record.reserve(keys.size()) ;
    for(const auto &key : keys) record.push_back(encodeNodeKey(key)) ;
    return record ;
  }

  namespace {
    /// Native cells identify nodes by exact source coordinates, without retained local IDs.
    std::vector<VertexKey> nativeNodeKeys(const std::vector<ParametricNodeKey> &keys) {
      std::vector<VertexKey> result ;
      result.reserve(keys.size()) ;
      for(const auto &key : keys) {
        if(key.local >= 0)
          throw std::invalid_argument("native output received a center-based node") ;
        result.push_back(key.reference) ;
      }
      return result ;
    }

    /// Encode the unique point table and retain the producer's face indices.
    IndexedFaces encodeIndexedFaces(IndexedMeshFaces mesh) {
      NodeRecords nodes ;
      nodes.reserve(mesh.nodes.size()) ;
      for(auto &key : mesh.nodes) nodes.push_back(encodeNodeKey({std::move(key), -1})) ;
      return {std::move(nodes), std::move(mesh.faces)} ;
    }

    /// Evaluate only this cell's or face's owned nodes, using the assembled reference coordinates.
    std::vector<Point> ownedPositions(const IndexedMeshFaces &mesh, const CellTopology &topology,
        const GeometryMap &geometry, const EntityId *face = nullptr) {
      if(mesh.coordinates.size() != mesh.nodes.size())
        throw std::logic_error("indexed output coordinates do not match nodes") ;
      unsigned boundary = 0, orientation = 0 ;
      Shape shape = Shape::quad ;
      if(face) {
        while(boundary < topology.faceCount() && topology.faceId(boundary) != *face)
          ++boundary ;
        shape = topology.faceShape(boundary) ;
        orientation = inverseOrientation(shape, topology.faceOrientation(boundary)) ;
      }

      const auto kind = face ? EntityKind::face : EntityKind::cell ;
      const auto owner = face ? *face : topology.id() ;
      std::vector<Point> positions ;
      for(std::size_t i = 0; i < mesh.nodes.size(); ++i) {
        if(mesh.nodes[i].kind != kind || mesh.nodes[i].entity != owner) continue ;

        // Shared coordinates use the canonical face frame; the geometry uses the root cell frame.
        const auto point = face ? boundaryReferencePoint(topology.shape(), boundary,
          orientReferencePoint(shape, orientation, mesh.coordinates[i])): mesh.coordinates[i] ;
        positions.push_back(geometry.position(approximate(point))) ;
      }
      return positions ;
    }

    /// Expand indexed output only for callers that request individual face records.
    std::vector<ParametricOutputFace> outputFaces(const IndexedFaces &mesh) {
      const auto nodes = decodeParametricNodeKeys(mesh.nodes) ;
      std::vector<ParametricOutputFace> result ;
      result.reserve(mesh.faces.size()) ;
      for(const auto &row : mesh.faces) {
        ParametricOutputFace face ;
        face.left = row[0] ;
        face.right = row[1] ;
        for(std::size_t i = 2; i < row.size(); ++i)
          face.vertices.push_back(nodes.at(row[i])) ;
        result.push_back(std::move(face)) ;
      }
      return result ;
    }

    /// Store shared reference polygons without retaining arbitrary-precision coordinates.
    Loci::FineFaces encodeFaceDivisions(const std::vector<BoundaryMatch> &divisions) {
      Loci::FineFaces record ;
      record.reserve(divisions.size()) ;
      for(const auto &piece : divisions) {
        std::vector<int> row{int(piece.first.child), int(piece.first.boundary),
          int(piece.second.child), int(piece.second.boundary), int(piece.firstReversed)+2*int(piece.secondReversed)} ;
        row.reserve(5+4*piece.vertices.size()) ;
        for(const auto &point : piece.vertices)
          for(unsigned d = 0; d < 2; ++d) {
            row.push_back(checkedExactInteger<int>(point[d].numerator())) ;
            row.push_back(checkedExactInteger<int>(point[d].denominator())) ;
          }
        record.push_back(std::move(row)) ;
      }
      return record ;
    }

    /// Compact rows: -1, left leaf, right leaf, lower U/V, upper U/V.
    Loci::FineFaces encodeFaceDivisions(const std::vector<GridRectangle> &divisions) {
      Loci::FineFaces record ;
      record.reserve(divisions.size()) ;
      for(const auto &piece : divisions)
        record.push_back({-1, int(piece.sides[0].leaf), int(piece.sides[1].leaf),
          int(piece.lower[0]), int(piece.lower[1]), int(piece.upper[0]), int(piece.upper[1])}) ;
      return record ;
    }

    /// Restore bounded rectangle coordinates without constructing rational polygons.
    std::vector<GridRectangle> decodeFaceRectangles(const Loci::FineFaces &record,
        std::size_t leftLeaves, std::size_t rightLeaves) {
      std::vector<GridRectangle> result ;
      result.reserve(record.size()) ;
      for(const auto &row : record) {
        if(row.size() != 7 || row[0] != -1 || row[1] < 0 || std::size_t(row[1]) >= leftLeaves ||
            row[2] < 0 || std::size_t(row[2]) >= rightLeaves || row[3] < 0 || row[4] < 0 ||
            row[5] <= row[3] || row[6] <= row[4] || row[5] > int(HexPlan::extent) || row[6] > int(HexPlan::extent))
          throw std::invalid_argument("invalid native face rectangle record") ;
        result.push_back({{{unsigned(row[3]), unsigned(row[4]), 0}}, {{unsigned(row[5]), unsigned(row[6]), 0}},
          {{{0, unsigned(row[1]), 0}, {1, unsigned(row[2]), 0}}}, false}) ;
      }
      return result ;
    }

    /// Restore operation-scoped divisions in their original canonical order.
    std::vector<BoundaryMatch> decodeFaceDivisions(const Loci::FineFaces &record,
        std::size_t leftLeaves, std::size_t rightLeaves) {
      if(record.empty())
        throw std::invalid_argument("native interior face divisions are empty") ;

      std::vector<BoundaryMatch> divisions ;
      divisions.reserve(record.size()) ;
      for(const auto &row : record) {
        if(row.size() < 17 || (row.size()-5)%4 || row[0] < 0 || std::size_t(row[0]) >= leftLeaves ||
           row[2] < 0 || std::size_t(row[2]) >= rightLeaves || row[1] < 0 || row[3] < 0 || row[4] < 0 || row[4] > 3)
          throw std::invalid_argument("invalid native face division record") ;

        BoundaryMatch piece ;
        piece.first = {unsigned(row[0]), unsigned(row[1])} ;
        piece.second = {unsigned(row[2]), unsigned(row[3])} ;
        piece.firstReversed = row[4]&1 ;
        piece.secondReversed = row[4]&2 ;
        piece.vertices.reserve((row.size()-5)/4) ;
        for(std::size_t i = 5; i < row.size(); i += 4) {
          if(row[i+1] <= 0 || row[i+3] <= 0)
            throw std::invalid_argument("invalid native face division denominator") ;
          piece.vertices.push_back({{Fraction(row[i], row[i+1]), Fraction(row[i+2], row[i+3]), 0}}) ;
        }

        divisions.push_back(std::move(piece)) ;
      }
      return divisions ;
    }
  }

  /// Replace repeated face keys with indices into a sorted, distinct node table.
  IndexedFaces indexOutputFaces(const std::vector<ParametricOutputFace> &faces) {
    std::map<ParametricNodeKey, int> indices ;
    for(const auto &face : faces)
      for(const auto &key : face.vertices) indices.emplace(key, 0) ;
    if(indices.size() > std::size_t(std::numeric_limits<int>::max()))
      throw std::length_error("too many indexed output nodes") ;

    IndexedFaces result ;
    result.nodes.reserve(indices.size()) ;
    for(auto &entry : indices) {
      entry.second = int(result.nodes.size()) ;
      result.nodes.push_back(encodeNodeKey(entry.first)) ;
    }

    result.faces.reserve(faces.size()) ;
    for(const auto &face : faces) {
      std::vector<int> row{face.left, face.right} ;
      row.reserve(2+face.vertices.size()) ;
      for(const auto &key : face.vertices) row.push_back(indices.at(key)) ;
      result.faces.push_back(std::move(row)) ;
    }
    return result ;
  }

  /// Keep only node records owned by the requested original entity.
  NodeRecords ownedOutputNodes(const NodeRecords &nodes, EntityKind kind, EntityId owner) {
    NodeRecords result ;
    for(const auto &row : nodes) {
      if(NodeRecordView(row).hasOwner(kind, owner)) result.push_back(row) ;
    }
    return result ;
  }

  namespace {
    /// Order node records by owner, exact coordinates, and local node ID.
    struct NodeRecordLess {
      bool operator()(const NodeRecord &a, const NodeRecord &b) const {
        const NodeRecordView first(a), second(b) ;
        if(first.kind() != second.kind()) return first.kind() < second.kind() ;
        if(first.owner() != second.owner()) return first.owner() < second.owner() ;
        // Products of signed 32-bit numerators and positive denominators fit in 64 bits.
        static_assert(std::numeric_limits<int>::digits <= 31, "node records require at most 32-bit integers") ;
        for(unsigned axis = 0; axis < 3; ++axis) {
          const auto left = std::int64_t(first.numerator(axis))*second.denominator(axis),
            right = std::int64_t(second.numerator(axis))*first.denominator(axis) ;
          if(left != right) return left < right ;
        }
        return first.localId() < second.localId() ;
      }
    } ;

    /// Compare the owning entity of a node record with a requested owner.
    bool nodeOwnerLess(const NodeRecord &row, EntityKind kind, EntityId entity) {
      const NodeRecordView node(row) ;
      return node.kind() != int(kind) ? node.kind() < int(kind) : EntityId(node.owner()) < entity ;
    }
  }

  /// Borrow one owner's ordered node records and assign their output-number offset.
  void ParametricNodeNumbers::add(const NodeRecords &record, int offset) {
    if(record.empty()) return ;
    if(offset < 0 || record.size()-1 > std::size_t(std::numeric_limits<int>::max()-offset))
      throw std::overflow_error("parametric node numbers exceed output range") ;
    const NodeRecordLess less ;
    bool local = true ;
    const NodeRecordView first(record.front()) ;
    for(std::size_t i = 0; i < record.size(); ++i) {
      const auto &row = record[i] ;
      const auto node = checkedNodeRecord(row) ;
      if(node.kind() != first.kind() || node.owner() != first.owner() || (i && !less(record[i-1], row)))
        throw std::invalid_argument("parametric owner nodes are not strictly ordered") ;
      local = local && node.localId() >= 0 && node.numerator(0) == 0 && node.numerator(1) == 0 && node.numerator(2) == 0 ;
    }

    const auto kind = EntityKind(first.kind()) ;
    const auto entity = EntityId(first.owner()) ;
    const auto owner = std::lower_bound(owners_.begin(), owners_.end(), entity, [&](const Owner &item, EntityId id) {
      return nodeOwnerLess(item.record->front(), kind, id) ;
    }) ;
    if(owner != owners_.end() && NodeRecordView(owner->record->front()).hasOwner(kind, entity)) {
      if(owner->offset != offset || owner->record->size() != record.size())
        throw std::logic_error("parametric node owner has conflicting output numbers") ;
      if(owner->record != &record)
        for(std::size_t i = 0; i < record.size(); ++i)
          if(less((*owner->record)[i], record[i]) || less(record[i], (*owner->record)[i]))
            throw std::logic_error("parametric node owner has conflicting output numbers") ;
      return ;
    }
    owners_.insert(owner, {&record, offset, local}) ;
  }

  /// Find a node's output number from its retained identity.
  int ParametricNodeNumbers::at(const ParametricNodeKey &key) const {
    if(key.reference.entity > EntityId(std::numeric_limits<int>::max()))
      throw std::out_of_range("parametric output node owner is absent") ;
    return find(encodeNodeKey(key)) ;
  }

  /// Number packed rows without constructing exact-coordinate objects.
  std::vector<int> ParametricNodeNumbers::number(const NodeRecords &nodes) const {
    std::vector<int> result ;
    result.reserve(nodes.size()) ;
    for(const auto &row : nodes) {
      const auto node = checkedNodeRecord(row) ;
      result.push_back(node.kind() == int(EntityKind::vertex) ? node.owner() : find(row)) ;
    }
    return result ;
  }

  /// Search the owning entity, then its ordered node rows.
  int ParametricNodeNumbers::find(const NodeRecord &row) const {
    const NodeRecordView key(row) ;
    const auto kind = EntityKind(key.kind()) ;
    const auto entity = EntityId(key.owner()) ;
    const auto owner = std::lower_bound(owners_.begin(), owners_.end(), entity, [&](const Owner &item, EntityId id) {
      return nodeOwnerLess(item.record->front(), kind, id) ;
    }) ;
    if(owner == owners_.end() || !NodeRecordView(owner->record->front()).hasOwner(kind, entity))
      throw std::out_of_range("parametric output node owner is absent") ;

    const auto &record = *owner->record ;
    auto node = record.end() ;
    if(owner->local && key.localId() >= 0 && key.numerator(0) == 0 && key.numerator(1) == 0 && key.numerator(2) == 0) {
      node = std::lower_bound(record.begin(), record.end(), key.localId(), [](const auto &row, int local) {
        return NodeRecordView(row).localId() < local ;
      }) ;
      if(node == record.end() || NodeRecordView(*node).localId() != key.localId())
        throw std::out_of_range("parametric output node is absent") ;
    } else {
      const NodeRecordLess less ;
      node = std::lower_bound(record.begin(), record.end(), row, less) ;
      if(node == record.end() || less(row, *node))
        throw std::out_of_range("parametric output node is absent") ;
    }

    // Persistent local IDs may have gaps; output numbers follow the owned row order.
    return owner->offset+int(node-record.begin()) ;
  }

  namespace {
    /// Require at most one incoming plan for each original face.
    void checkIncomingFaces(const IncomingFacePlans &incoming) {
      if(incoming.size() < 2) return ;
      std::vector<EntityId> faces ;
      faces.reserve(incoming.size()) ;
      for(const auto &input : incoming) faces.push_back(input.face) ;
      std::sort(faces.begin(), faces.end()) ;
      if(std::adjacent_find(faces.begin(), faces.end()) != faces.end())
        throw std::invalid_argument("repeated incoming face") ;
    }

    /// Accumulate the longest endpoint chord in 3D and in the XY plane.
    void includeEdge(std::array<double, 2> &lengths, const Point &a, const Point &b) {
      const double xy = std::hypot(b[0]-a[0], b[1]-a[1]), xyz = std::hypot(xy, b[2]-a[2]) ;
      if(!std::isfinite(xyz) || xyz <= 0)
        throw std::invalid_argument("invalid leaf edge length") ;
      lengths[0] = std::max(lengths[0], xyz) ;
      lengths[1] = std::max(lengths[1], xy) ;
    }

    /// Return the longest mapped edge chord in 3D and XY.
    std::array<double, 2> mapEdgeLengths(const GeometryMap &map) {
      const auto &element = referenceElement(map.shape()) ;
      std::array<Point, 8> points ;
      std::array<double, 2> lengths{} ;
      for(unsigned i = 0; i < element.vertexCount; ++i)
        points[i] = map.position(element.vertices[i]) ;
      for(unsigned i = 0; i < element.edgeCount; ++i)
        includeEdge(lengths, points[element.edges[i][0]], points[element.edges[i][1]]) ;
      return lengths ;
    }
  }

  /// Shared cell state, or the error from a rejected receive.
  struct ParametricCellData::Data {
    struct ReceiveError {
      std::string message ;
    } ;

  private:
    using State = std::variant<ParametricCell, std::unique_ptr<CompactHexCell>, ReceiveError> ;
    State state_ ;

    /// Compact eligible hexes without changing their accepted geometry or history.
    static State retain(ParametricCell value) {
      const auto *corner = value.corner() ;
      if(corner && corner->topology.shape() == Shape::hex) {
        value.validate(-1) ;
        return std::make_unique<CompactHexCell>(*corner) ;
      }
      return std::move(value) ;
    }
  public:
    ParametricRecord savedRecord ; // Cached encoding for expanded, non-source cells.
    int maxDepth, maxNodes ;

    Data(ParametricCell value, int depth, int nodes)
      : state_(retain(std::move(value))), maxDepth(depth), maxNodes(nodes) {
      if(const auto *accepted = cell(); accepted && !accepted->source())
        savedRecord = encodeParametricCell(*accepted) ;
    }

    Data(std::unique_ptr<CompactHexCell> value, int depth, int nodes)
      : state_(std::move(value)), maxDepth(depth), maxNodes(nodes) {}

    Data(ReceiveError error, int depth, int nodes)
      : state_(std::move(error)), maxDepth(depth), maxNodes(nodes) {}

    const ParametricCell *cell() const { return std::get_if<ParametricCell>(&state_) ; }

    /// An untouched hex has its original corners and no split plan.
    const ParametricSource *originalHex() const {
      const auto *source = cell() ? cell()->source() : nullptr ;
      return source && source->topology.isStandard() && source->topology.shape() == Shape::hex ? source : nullptr ;
    }

    const CompactHexCell *hex() const {
      const auto *value = std::get_if<std::unique_ptr<CompactHexCell>>(&state_) ;
      return value ? value->get() : nullptr ;
    }

    const std::string &error() const { return std::get<ReceiveError>(state_).message ; }
  } ;

  /// Restore received cell state, retaining an error when its record is invalid.
  ParametricCellData::ParametricCellData(ParametricRecord record, int maxDepth, int maxNodes) {
    try {
      const auto limits = parametricHistoryLimits(maxDepth, maxNodes) ;
      if(CompactHexCell::saved(record)) {
        auto hex = std::make_unique<CompactHexCell>(CompactHexCell::decode(record, limits)) ;
        if(needsFacePatches(hex->topology, hex->corners))
          throw std::invalid_argument("saved compact hex geometry differs from the source face representation") ;
        data_ = std::make_shared<Data>(std::move(hex), maxDepth, maxNodes) ;
      } else data_ = std::make_shared<Data>(decodeParametricCell(record, limits), maxDepth, maxNodes) ;
    } catch(const std::exception &error) {
      data_ = std::make_shared<Data>(Data::ReceiveError{error.what()}, maxDepth, maxNodes) ;
    }
  }

  /// Retain accepted working state, compacting eligible hex geometry.
  ParametricCellData::ParametricCellData(ParametricCell cell) {
    const auto &limits = cell.limits() ;
    if(limits.maxDepth > 30 || limits.maxNodes > std::size_t(std::numeric_limits<int>::max()))
      throw std::length_error("parametric cell limits exceed module range") ;
    const int depth = limits.maxDepth, nodes = limits.maxNodes ;
    data_ = std::make_shared<Data>(std::move(cell), depth, nodes) ;
  }

  /// Build or restore a cell after matching its source geometry and split family.
  ParametricCellData ParametricCellData::initial(const CellTopology &topology, const std::vector<Point> &corners,
      const ParametricRecord &record, int maxDepth, int maxNodes, const std::string &requested, int axis,
      const ParametricEdgeControls &controls) {
    const auto selection = ParametricCell::select(topology, corners, requested, axis) ;
    const auto limits = parametricHistoryLimits(maxDepth, maxNodes) ;
    const bool unspecified = controls.empty() || (controls.size() == topology.edgeCount() &&
      std::all_of(controls.begin(), controls.end(), [](const auto &row) {
        return row.empty() ;
      })) ;
    if(CompactHexCell::saved(record)) {
      if(selection.facePatches)
        throw std::invalid_argument("saved compact hex geometry differs from the source face representation") ;

      ParametricCellData result(record, maxDepth, maxNodes) ;
      if(!result.data_->hex()) throw std::invalid_argument(result.data_->error()) ;
      const auto &hex = *result.data_->hex() ;
      const bool native = selection.representation == ParametricCell::CellRepresentation::native ;
      if(hex.nativeCell() != native || (!native && (!selection.corner() || axis >= 0)) || hex.topology != topology ||
         hex.corners != corners)
        throw std::invalid_argument("saved compact hex source or split family differs") ;
      if(!controls.empty())
        checkParametricSource(topology, corners, *hex.sourceMap(), controls, limits.jacobian) ;
      if(native) hex.nativeDirections(axis) ;
      return result ;
    }

    const bool nativeHex = topology.isStandard() && topology.shape() == Shape::hex &&
      selection.representation == ParametricCell::CellRepresentation::native ;
    if(record.empty() && nativeHex) {
      auto cubic = std::dynamic_pointer_cast<const CubicHexMap>(parametricCubicGeometry(topology, corners, controls)) ;
      auto hex = std::make_unique<CompactHexCell>(topology, corners, limits, std::move(cubic), true) ;
      hex->nativeDirections(axis) ;
      ParametricCellData result ;
      result.data_ = std::make_shared<Data>(std::move(hex), maxDepth, maxNodes) ;
      return result ;
    }

    if(record.empty() && selection.corner() && unspecified) {
      return ParametricCellData(ParametricCell::original(topology, corners, limits, selection)) ;
    }
    auto cell = ParametricCell::make(topology, corners, record, limits, selection, axis, controls) ;
    if(nativeHex)
      if(auto compact = CompactHexCell::fromNative(topology, corners, *cell.native())) {
        ParametricCellData result ;
        result.data_ = std::make_shared<Data>(std::make_unique<CompactHexCell>(std::move(*compact)), maxDepth, maxNodes) ;
        return result ;
      }
    return ParametricCellData(std::move(cell)) ;
  }

  /// Return accepted source controls in original-edge order.
  ParametricEdgeControls ParametricCellData::sourceEdgeControls(const CellTopology &topology) const {
    if(compactHex())
      return data_->hex()->cubic ? parametricSourceEdgeControls(topology, *data_->hex()->cubic)
              : ParametricEdgeControls(topology.edgeCount()) ;
    const auto cell = workingCell() ;
    if(const auto *boundary = cell->boundary()) {
      const auto source = boundary->sourceGeometry() ;
      return source ? parametricSourceEdgeControls(topology, *source) : ParametricEdgeControls(topology.edgeCount()) ;
    }
    if(cell->source() || cell->extruded())
      return ParametricEdgeControls(topology.edgeCount()) ;
    const auto &history = cell->history() ;
    return parametricSourceEdgeControls(topology, *history.geometry().map(history.node(0).map)) ;
  }

  /// Compact hexes and corner cells retain the connectivity checked at initialization.
  std::shared_ptr<const CellTopology> ParametricCellData::sourceTopology(const std::vector<int> &record) const {
    if(compactHex()) return {data_, &data_->hex()->topology} ;
    const auto cell = workingCell() ;
    if(cell->source() || cell->hasCornerGeometry()) return {data_, &cell->cornerTopology()} ;
    return std::make_shared<const CellTopology>(decodeParametricTopology(record)) ;
  }

  /// Share accepted working geometry or expand a compact hex into an owned temporary.
  std::shared_ptr<const ParametricCell> ParametricCellData::workingCell() const {
    if(!data_) throw std::invalid_argument("parametric cell is not initialized") ;
    if(data_->hex()) return std::make_shared<const ParametricCell>(data_->hex()->expand()) ;
    if(!data_->cell()) throw std::invalid_argument(data_->error()) ;
    // Alias the accepted cell while keeping its owning Data alive.
    return std::shared_ptr<const ParametricCell>(data_, data_->cell()) ;
  }

  /// Return independent working geometry for a proposed edit.
  ParametricCell ParametricCellData::workingCopy() const {
    if(data_ && data_->hex()) return data_->hex()->expand() ;
    return *workingCell() ;
  }

  /// Resolve persistent requests against the accepted cell history.
  std::vector<ParametricLeafRequest> ParametricCellData::decodeRequests(const ParametricRecord &record) const {
    if(const auto plan = hexPlan()) {
      const auto root = compactHex() ? data_->hex()->topology.id() : data_->cell()->source()->topology.id() ;
      const auto &limits = compactHex() ? data_->hex()->limits : data_->cell()->limits() ;
      return hexRequests(record, *plan, root, limits, compactHex() ? data_->hex()->geometryRevision : 0) ;
    }
    return decodeParametricRequests(record, *workingCell()) ;
  }

  /// Apply eligible requests directly to an independent compact hex plan.
  std::optional<ParametricCellData> ParametricCellData::tryEditCompactHex(const std::vector<ParametricLeafRequest> &requests,
      const CellRefinementOptions &options,
      const IncomingFacePlans &incoming, bool *changed, const GeometricRefinement *selection) const {
    if(changed) *changed = false ;
    if(!hexPlan()) {
      workingCell() ;
      return std::nullopt ;
    }

    if(options.levels < 1 || options.levels > 30)
      throw std::invalid_argument("parametricRefinementLevels must be in [1,30]") ;
    if(options.center != CenterMethod::reference && options.center != CenterMethod::weighted &&
       options.center != CenterMethod::integrated)
      throw std::invalid_argument("unknown parametric center method") ;

    for(const auto &request : requests)
      if(request.action != ParametricAction::isotropic && request.action != ParametricAction::coarsen)
        if(!nativeHex() || !nativeSplitDirections(request.split)) return std::nullopt ;
    if(selection && selection->select && (!std::isfinite(selection->minEdgeLength) || selection->minEdgeLength < 0))
      throw std::invalid_argument("geometric refinement requires a nonnegative finite minEdgeLength") ;
    if(requests.empty() && incoming.empty() && !(selection && selection->select))
      return *this ;

    std::unique_ptr<CompactHexCell> hex ;
    if(compactHex()) hex = std::make_unique<CompactHexCell>(*data_->hex()) ;
    else {
      const auto &source = *data_->cell()->source() ;
      hex = std::make_unique<CompactHexCell>(source.topology, source.corners, source.limits) ;
    }

    std::array<const FacePlan *, 6> faces{} ;
    for(const auto &input : incoming) {
      unsigned f = 0 ;
      while(f < 6 && hex->topology.faceId(f) != input.face) ++f ;
      if(f == 6 || faces[f])
        throw std::invalid_argument("invalid or repeated incoming hex face") ;
      faces[f] = &input.record.get() ;
    }

    bool edited ;
    if(hex->nativeCell()) {
      for(const auto *face : faces)
        if(face)
          validateMixedFacePlan(*face) ;
      edited = hex->editNative(requests, options, selection) ;
    } else edited = hex->edit(requests, options.levels, options.center, faces, selection, options.minEdgeLength) ;
    if(!edited) return *this ;

    ParametricCellData result ;
    result.data_ = std::make_shared<Data>(std::move(hex), data_->maxDepth, data_->maxNodes) ;
    if(changed) *changed = true ;
    return result ;
  }

  /// Apply shared-face and local cell requests while preserving the accepted state.
  ParametricCellData ParametricCellData::applyRequests(const ParametricRecord &record, const CellRefinementOptions &options,
      const IncomingFacePlans &incoming, const GeometricRefinement &selection) const {
    if(nativeOutput() && options.center != CenterMethod::reference)
      throw std::invalid_argument("native cuts support only reference centers") ;
    if(options.levels < 1 || options.levels > 30)
      throw std::invalid_argument("parametricRefinementLevels must be in [1,30]") ;
    if(!std::isfinite(options.minEdgeLength) || options.minEdgeLength < 0)
      throw std::invalid_argument("refinement requires a nonnegative finite minEdgeLength") ;
    if(record.empty() && incoming.empty() && !selection.select) return *this ;

    const bool compact = hexPlan() != nullptr ;
    auto requests = compact ? decodeRequests(record) : std::vector<ParametricLeafRequest>{} ;
    if(compact && (nativeHex() || options.extrusionAxis < 0)) {
      const auto edited = tryEditCompactHex(requests, options, incoming, nullptr, &selection) ;
      if(edited) return *edited ;
    }

    checkIncomingFaces(incoming) ;
    auto cell = workingCopy() ;
    bool changed = false ;
    for(const auto &face : incoming)
      changed = cell.mergeFace(face.face, face.record.get()) || changed ;
    if(!record.empty()) cell.expand() ;
    // Expansion may renumber retained cells; resolve keys against the expanded history.
    requests = decodeParametricRequests(record, cell) ;

    for(const auto &request : requests) {
      if(request.action == ParametricAction::coarsen) {
        cell.coarsen(request.cell) ;
        changed = true ;
      } else if(request.action == ParametricAction::isotropic) {
        std::vector<TreeNodeId> leaves{request.cell} ;
        for(int level = 0; level < options.levels; ++level) {
          std::vector<TreeNodeId> next ;
          for(auto leaf : leaves) {
            if(options.automatic && cell.native()) {
              const auto split = cell.automaticSplit(
                leaf, options.extrusionAxis, options.aspectRatio, options.minEdgeLength, options.prismBase) ;
              if(!split) continue ;
              cell.refine(leaf, *split, options.center) ;
            } else {
              if(options.minEdgeLength > 0 &&
                 cell.shortestEdgeLength(leaf, options.extrusionAxis)/2 < options.minEdgeLength)
                continue ;
              cell.refineIsotropic(leaf, options.center, options.extrusionAxis) ;
            }

            changed = true ;
            if(level+1 < options.levels)
              for(auto child : cell.children(leaf)) next.push_back(child) ;
          }
          leaves.swap(next) ;
        }
      } else {
        cell.refine(request.cell, request.split, options.center) ;
        changed = true ;
      }
    }

    changed = selection.refine(cell, options.center, options.extrusionAxis, options.automatic,
                               options.aspectRatio, options.prismBase) || changed ;
    return changed ? ParametricCellData(std::move(cell)) : *this ;
  }

  /// Apply balancing splits and restore coarsened families rejected by neighbor requirements.
  ParametricCellData ParametricCellData::balance(const std::set<int> &required, const std::map<int, unsigned> &directions,
      const ParametricCellData &previous, CenterMethod method, int axis,
      const IncomingFacePlans &incoming, bool &changed, PrismBase base) const {
    changed = false ;
    if(required.empty() && incoming.empty()) return *this ;

    if(const auto plan = hexPlan()) {
      const auto leaves = plan->leaves() ;
      std::vector<ParametricLeafRequest> requests ;
      const unsigned allowed = nativeHex() ? data_->hex()->nativeDirections(axis) : 0 ;
      for(int index : required) {
        const auto leaf = leaves.at(index) ;
        if(!nativeHex()) {
          requests.push_back({leaf, TensorSplit(), ParametricAction::isotropic}) ;
          continue ;
        }

        unsigned mask = allowed ;
        if(previous.nativeHex() && previous.hexPlan()->contains(leaf) && previous.hexPlan()->active(leaf) &&
           !previous.hexPlan()->leaf(leaf))
          mask = previous.hexPlan()->directions(leaf) ;
        else if(const auto selected = directions.find(index); selected != directions.end() && (selected->second&mask))
          mask &= selected->second ;
        TensorSplit split ;
        for(unsigned d = 0; d < 3; ++d)
          if(mask&(1u << d))
            split.cuts[d].emplace_back(1, 2) ;
        requests.push_back({leaf, std::move(split), ParametricAction::split}) ;
      }

      CellRefinementOptions options ;
      options.center = method ;
      options.extrusionAxis = axis ;
      const auto edited = tryEditCompactHex(requests, options, incoming, &changed) ;
      if(edited) return *edited ;
    }

    checkIncomingFaces(incoming) ;
    auto cell = workingCopy() ;
    bool faceChanged = false ;
    for(const auto &face : incoming)
      faceChanged = cell.mergeFace(face.face, face.record.get()) || faceChanged ;

    if(!required.empty()) {
      cell.expand() ;
      const auto leaves = cell.leafIds() ;
      const auto previousCell = previous.workingCell() ;
      for(int index : required) {
        // Restore an accepted split before choosing a new balancing split.
        if(previousCell->source() || !cell.restoreSplit(leaves.at(index), *previousCell)) {
          const auto selected = directions.find(index) ;
          cell.refineForBalance(leaves.at(index), method, axis, selected == directions.end() ? 0 : selected->second, base) ;
        }
      }
    }

    if(required.empty() && !faceChanged) return *this ;
    ParametricCellData result(std::move(cell)) ;
    changed = true ;
    return result ;
  }

  /// Convert active-leaf tags to persistent refinement and coarsening requests.
  ParametricRecord ParametricCellData::tagRequests(const std::vector<char> &tags) const {
    if(const auto plan = hexPlan()) {
      const auto root = compactHex() ? data_->hex()->topology.id() : data_->cell()->source()->topology.id() ;
      const auto &limits = compactHex() ? data_->hex()->limits : data_->cell()->limits() ;
      return hexTagRequests(*plan, root, limits, tags, compactHex() ? data_->hex()->geometryRevision : 0) ;
    }
    return encodeParametricTags(*workingCell(), tags) ;
  }

  /// Refine on any marked own vertex and coarsen only when all own vertices request it.
  ParametricRecord ParametricCellData::nodeTagRequests(
    const std::vector<int> &topology, const std::map<ParametricNodeKey, char> &marking) const {
    if(nativeHex()) {
      const auto &hex = *data_->hex() ;
      std::vector<char> tags ;
      for(const auto &box : hex.plan.leafBoxes()) {
        bool refine = false, coarsen = true ;
        for(const auto &vertex : referenceElement(Shape::hex).vertices) {
          ReferencePoint point ;
          for(unsigned d = 0; d < 3; ++d)
            point[d] = Fraction(box.lower[d]+unsigned(vertex[d])*box.width(d), HexPlan::extent) ;
          const auto tag = marking.at({hex.topology.vertexKey(point), -1}) ;
          if(tag < 0 || tag > 2) throw std::invalid_argument("unknown parametric node tag") ;
          refine = refine || tag == 1 ;
          coarsen = coarsen && tag == 2 ;
        }

        tags.push_back(refine ? 1 : coarsen ? 2 : 0) ;
      }
      return tagRequests(tags) ;
    }
    const auto cell = workingCell() ;
    auto vertices = parametricLeafVertices(decodeParametricTopology(topology), *cell) ;
    if(cell->hasCornerGeometry()) {
      std::vector<ParametricNodeKey> keys ;
      keys.reserve(marking.size()) ;

      for(const auto &entry : marking) keys.push_back(entry.first) ;
      mixedCornerVertices(*cell, keys, vertices) ;
    }
    std::vector<char> tags ;
    tags.reserve(vertices.size()) ;
    for(const auto &leaf : vertices) {
      bool refine = false, coarsen = true ;
      for(const auto &vertex : leaf) {
        const int tag = marking.at(vertex) ;
        if(tag < 0 || tag > 2) throw std::invalid_argument("unknown parametric node tag") ;
        refine = refine || tag == 1 ;
        coarsen = coarsen && tag == 2 ;
      }

      tags.push_back(refine ? 1 : coarsen ? 2 : 0) ;
    }
    return tagRequests(tags) ;
  }

  /// Return original-cell-owned output nodes and optional positions in the same order.
  std::vector<ParametricNodeKey> ParametricCellData::cellNodes(
    const std::vector<int> &topology, std::vector<Point> *positions) const {
    if(nativeHex()) {
      const auto output = indexedCellFaces(topology, {}, positions) ;
      const auto nodes = ownedOutputNodes(output.nodes, EntityKind::cell, data_->hex()->topology.id()) ;
      return decodeParametricNodeKeys(nodes) ;
    }
    if(compactHex()) return data_->hex()->cellNodes(positions) ;
    const auto cell = workingCell() ;
    auto keys = parametricCellNodes(decodeParametricTopology(topology), *cell) ;
    if(positions) *positions = parametricCellPositions(*cell, keys) ;
    return keys ;
  }

  /// Return child-ordinal paths in the current output leaf order.
  std::vector<CellPath> ParametricCellData::leafPaths() const {
    std::vector<CellPath> result ;
    if(const auto *plan = hexPlan()) {
      for(auto leaf : plan->leaves()) {
        CellPath path ;
        while(leaf != 0) {
          const auto parent = plan->parent(leaf) ;
          const auto children = plan->children(parent) ;
          path.push_back(leaf-children.front()) ;
          leaf = parent ;
        }

        std::reverse(path.begin(), path.end()) ;
        result.push_back(std::move(path)) ;
      }
    } else {
      const auto cell = workingCell() ;
      for(auto leaf : cell->leafIds()) result.push_back(cell->path(leaf)) ;
    }
    return result ;
  }

  /// Evaluate requested original-cell-owned nodes in physical space.
  std::vector<Point> ParametricCellData::cellPositions(const std::vector<ParametricNodeKey> &keys) const {
    if(nativeHex())
      return nativePositions(encodeParametricTopology(data_->hex()->topology), encodeParametricNodeKeys(keys)) ;
    return compactHex() ? data_->hex()->cellPositions(keys) : parametricCellPositions(*workingCell(), keys) ;
  }

  /// Build cell-interior polygons containing all required shared-boundary nodes.
  std::vector<ParametricOutputFace> ParametricCellData::cellFaces(
    const std::vector<int> &topology, const std::vector<ParametricNodeKey> &required) const {
    if(nativeHex()) return outputFaces(indexedCellFaces(topology, required)) ;
    return compactHex() ? data_->hex()->cellFaces(required)
              : parametricCellFaces(decodeParametricTopology(topology), *workingCell(), required) ;
  }

  /// Return original-face-owned output nodes and optional physical positions.
  std::vector<ParametricNodeKey> ParametricCellData::faceNodes(EntityId face, const std::vector<int> &topology,
      const ParametricCellData *right, const std::vector<int> *rightTopology, std::vector<Point> *positions) const {
    if(nativeOutput() && (!right || right->nativeOutput())) {
      const auto output = indexedFacePieces(face, topology, {}, right, rightTopology, positions) ;
      const auto nodes = ownedOutputNodes(output.nodes, EntityKind::face, face) ;
      return decodeParametricNodeKeys(nodes) ;
    }
    if(cornerHex() && (!right || right->cornerHex()))
      return data_->hex()->faceNodes(face, right ? right->data_->hex() : nullptr, positions) ;
    const auto left = decodeParametricTopology(topology) ;
    const auto other = rightTopology ? std::make_optional(decodeParametricTopology(*rightTopology)) : std::nullopt ;
    const auto leftCell = workingCell(), rightCell = right ? right->workingCell() : nullptr ;
    return parametricFaceNodes(face, left, *leftCell, other ? &*other : nullptr, rightCell.get(), positions) ;
  }

  /// Evaluate the output nodes owned by one original face.
  std::vector<Point> ParametricCellData::facePositions(EntityId face, const std::vector<int> &topology,
      const ParametricCellData *right, const std::vector<int> *rightTopology) const {
    std::vector<Point> positions ;
    faceNodes(face, topology, right, rightTopology, &positions) ;
    return positions ;
  }

  /// Build original-face polygons shared by the incident cells.
  std::vector<ParametricOutputFace> ParametricCellData::facePieces(EntityId face, const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &required, const ParametricCellData *right,
      const std::vector<int> *rightTopology) const {
    if(nativeOutput() && (!right || right->nativeOutput()))
      return outputFaces(indexedFacePieces(face, topology, required, right, rightTopology)) ;
    if(cornerHex() && (!right || right->cornerHex()))
      return data_->hex()->facePieces(face, required, right ? right->data_->hex() : nullptr) ;
    const auto left = decodeParametricTopology(topology) ;
    const auto other = rightTopology ? std::make_optional(decodeParametricTopology(*rightTopology)) : std::nullopt ;
    const auto leftCell = workingCell(), rightCell = right ? right->workingCell() : nullptr ;
    return parametricFacePieces(face, left, *leftCell, required, other ? &*other : nullptr, rightCell.get()) ;
  }

  /// Return retained geometry patches in cell-interior output-face order.
  std::vector<FacePatch> ParametricCellData::cellPatches(const std::vector<int> &topology) const {
    if(nativeHex()) {
      const auto output = indexedCellFaces(topology, {}) ;
      return nativePatches(topology, output.nodes, output.faces) ;
    }
    if(compactHex()) return data_->hex()->cellPatches() ;
    const auto cell = workingCell() ;
    const auto faces = parametricCellFaces(decodeParametricTopology(topology), *cell, {}, true) ;
    std::vector<FacePatch> patches ;
    patches.reserve(faces.size()) ;
    for(const auto &face : faces) patches.push_back(face.patch) ;
    return patches ;
  }

  /// Return retained geometry patches in shared output-face order.
  std::vector<FacePatch> ParametricCellData::facePatches(EntityId face, const std::vector<int> &topology,
      const ParametricCellData *right, const std::vector<int> *rightTopology) const {
    if(bool(right) != bool(rightTopology))
      throw std::invalid_argument("shared face requires both neighbor state and topology") ;
    if(nativeOutput() && (!right || right->nativeOutput())) {
      const auto output = indexedFacePieces(face, topology, {}, right, rightTopology) ;
      return nativePatches(topology, output.nodes, output.faces, &face) ;
    }

    if(cornerHex() && (!right || right->cornerHex()))
      return data_->hex()->facePatches(face, right ? right->data_->hex() : nullptr) ;
    const auto left = decodeParametricTopology(topology) ;
    const auto other = rightTopology ? std::make_optional(decodeParametricTopology(*rightTopology)) : std::nullopt ;
    const auto leftCell = workingCell(), rightCell = right ? right->workingCell() : nullptr ;
    const auto faces = parametricFacePieces(face, left, *leftCell, {}, other ? &*other : nullptr, rightCell.get(), true) ;
    std::vector<FacePatch> patches ;
    patches.reserve(faces.size()) ;
    for(const auto &piece : faces) patches.push_back(piece.patch) ;
    return patches ;
  }

  /// Inspect retained state without creating a temporary expanded cell.
  bool ParametricCellData::nativeOutput() const {
    if(!data_) throw std::invalid_argument("parametric cell is not initialized") ;
    if(data_->hex()) return data_->hex()->nativeCell() ;
    if(!data_->cell()) throw std::invalid_argument(data_->error()) ;
    return data_->cell()->native() != nullptr ;
  }

  namespace {
    /// Compact hexes already supply indexed faces and matching patches.
    void setCornerFaces(MeshOutput &output, CompactHexOutput split) {
      output.mesh = {encodeParametricNodeKeys(split.nodes), std::move(split.faces)} ;
      output.patches = std::move(split.patches) ;
      output.patchError = std::move(split.patchError) ;
    }

    /// Native patches follow the final indexed loops, including shared edge points.
    void setNativePatches(MeshOutput &output, const ParametricCellData &cell,
                          const std::vector<int> &topology, const EntityId *face = nullptr) {
      try {
        output.patches = cell.nativePatches(topology, output.mesh.nodes, output.mesh.faces, face) ;
      } catch(const std::exception &error) {
        output.patchError = error.what() ;
      }
    }

    /// Index the same polygons used to record history. A patch error still permits mesh validation.
    template<class BuildFaces>
    void setGeneralFaces(MeshOutput &output, bool recordPatches, BuildFaces build) {
      if(!recordPatches) {
        output.mesh = indexOutputFaces(build(false)) ;
        return ;
      }

      std::vector<ParametricOutputFace> faces ;
      try {
        faces = build(true) ;
      } catch(const std::exception &error) {
        output.mesh = indexOutputFaces(build(false)) ;
        output.patchError = error.what() ;
        return ;
      }
      output.mesh = indexOutputFaces(faces) ;
      output.patches.reserve(faces.size()) ;
      for(auto &face : faces) output.patches.push_back(std::move(face.patch)) ;
    }
  }

  /// Build each cell's interior polygons in output order.
  MeshOutput ParametricCellData::cellOutput(EntityId cell, const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &boundary, bool recordPatches) const {
    MeshOutput result ;
    if(nativeOutput()) {
      result.mesh = indexedCellFaces(topology, boundary, &result.positions) ;
      if(recordPatches) setNativePatches(result, *this, topology) ;
    } else if(compactHex()) {
      setCornerFaces(result, data_->hex()->cellOutput(boundary, &result.positions, recordPatches)) ;
    } else {
      const auto source = sourceTopology(topology) ;
      const auto current = workingCell() ;
      const auto nodes = parametricCellNodes(*source, *current) ;
      result.ownedNodes = encodeParametricNodeKeys(nodes) ;
      result.positions = parametricCellPositions(*current, nodes) ;
      setGeneralFaces(result, recordPatches, [&](bool patches) {
        return parametricCellFaces(*source, *current, boundary, patches) ;
      }) ;
      return result ;
    }

    result.ownedNodes = ownedOutputNodes(result.mesh.nodes, EntityKind::cell, cell) ;
    return result ;
  }

  /// Use the divisions agreed by both cells on a shared face.
  MeshOutput ParametricCellData::faceOutput(EntityId face, const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &edges, bool recordPatches, const FaceNeighbor *neighbor) const {
    MeshOutput result ;
    const auto *leftHex = cornerHex() ? data_->hex() : nullptr ;
    const auto *rightHex = neighbor && neighbor->cell.cornerHex() ? neighbor->cell.data_->hex() : nullptr ;

    // An unsplit hex can retain cuts on another face. Its untouched neighbor has an empty plan.
    std::optional<CompactHexCell> original ;
    if(neighbor && bool(leftHex) != bool(rightHex)) {
      const auto *hex = leftHex ? leftHex : rightHex ;
      const auto &other = leftHex ? neighbor->cell : *this ;
      const auto *source = other.data_ ? other.data_->originalHex() : nullptr ;
      if(source && !hex->cubic && hex->plan.leafCount() == 1) {
        original.emplace(source->topology, source->corners, source->limits) ;
        if(leftHex) rightHex = &*original ;
        else leftHex = &*original ;
      }
    }

    if(nativeOutput() && (!neighbor || neighbor->cell.nativeOutput())) {
      if(neighbor)
        result.mesh = indexedFacePieces(
          face, topology, edges, neighbor->divisions, neighbor->cell, neighbor->topology, &result.positions) ;
      else
        result.mesh = indexedFacePieces(face, topology, edges, nullptr, nullptr, &result.positions) ;
      if(recordPatches) setNativePatches(result, *this, topology, &face) ;
    } else if(leftHex && (!neighbor || rightHex)) {
      setCornerFaces(result, leftHex->faceOutput(face, edges, rightHex, &result.positions, recordPatches)) ;
    } else {
      const auto left = sourceTopology(topology) ;
      const auto right = neighbor ? neighbor->cell.sourceTopology(neighbor->topology) : nullptr ;
      const auto leftCell = workingCell(), rightCell = neighbor ? neighbor->cell.workingCell() : nullptr ;
      result.ownedNodes = encodeParametricNodeKeys(
        parametricFaceNodes(face, *left, *leftCell, right.get(), rightCell.get(), &result.positions)) ;
      setGeneralFaces(result, recordPatches, [&](bool patches) {
        return parametricFacePieces(face, *left, *leftCell, edges, right.get(), rightCell.get(), patches) ;
      }) ;
      return result ;
    }

    result.ownedNodes = ownedOutputNodes(result.mesh.nodes, EntityKind::face, face) ;
    return result ;
  }

  /// Retain the native producer's indices through the Loci node-record encoding.
  IndexedFaces ParametricCellData::indexedCellFaces(const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &required, std::vector<Point> *positions) const {
    if(!nativeOutput()) throw std::invalid_argument("indexed output requires a native cell") ;
    if(nativeHex()) {
      auto output = data_->hex()->nativeCellFaces(nativeNodeKeys(required)) ;
      if(positions)
        *positions = ownedPositions(output, data_->hex()->topology, *data_->hex()->sourceMap()) ;
      return encodeIndexedFaces(std::move(output)) ;
    }
    const auto source = decodeParametricTopology(topology) ;
    auto output = FVMAdapt::indexedCellFaces(source, *data_->cell()->native(), nativeNodeKeys(required)) ;
    if(positions)
      *positions = ownedPositions(output, source, *data_->cell()->history().cellMap(0)) ;
    return encodeIndexedFaces(std::move(output)) ;
  }

  /// Reconcile native neighbors directly into indexed shared-face output.
  IndexedFaces ParametricCellData::indexedFacePieces(EntityId face, const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &required, const ParametricCellData *right, const std::vector<int> *rightTopology,
      std::vector<Point> *positions) const {
    if(bool(right) != bool(rightTopology))
      throw std::invalid_argument("shared face requires both neighbor state and topology") ;
    if(!nativeOutput() || (right && !right->nativeOutput()))
      throw std::invalid_argument("indexed output requires native cells") ;

    const auto left = decodeParametricTopology(topology) ;
    const auto other = right ? std::make_optional(decodeParametricTopology(*rightTopology)) : std::nullopt ;
    IndexedMeshFaces output ;
    if(nativeHex() && (!right || right->nativeHex())) {
      std::vector<GridRectangle> rectangles ;
      if(right) data_->hex()->nativeFaceRequests(face, *right->data_->hex(),
        std::numeric_limits<unsigned>::max(), NeighborGrading::faces, false, false, &rectangles) ;
      else rectangles = data_->hex()->nativeFaceRectangles(face) ;
      output = FVMAdapt::indexedFacePieces(
        face, left, std::move(rectangles), nativeNodeKeys(required), other ? &*other : nullptr) ;
    } else if(nativeHex() || (right && right->nativeHex())) {
      const auto first =
        nativeHex() ? data_->hex()->nativeFaceData(face) : nativeFaceCoverage(face, left, *data_->cell()->native()) ;
      const auto second = right->nativeHex() ? right->data_->hex()->nativeFaceData(face)
                : nativeFaceCoverage(face, *other, *right->data_->cell()->native()) ;
      const auto matches = matchNativeFaces(face, left, first, second) ;
      output = FVMAdapt::indexedFacePieces(face, left, matches, nativeNodeKeys(required), &*other) ;
    } else {
      output = FVMAdapt::indexedFacePieces(face, left, *data_->cell()->native(), nativeNodeKeys(required),
        other ? &*other : nullptr, right ? right->data_->cell()->native() : nullptr) ;
    }

    if(positions) {
      const auto geometry = nativeHex() ? data_->hex()->sourceMap() : data_->cell()->history().cellMap(0) ;
      *positions = ownedPositions(output, left, *geometry, &face) ;
    }
    return encodeIndexedFaces(std::move(output)) ;
  }

  /// Complete the native divisions retained by the final successful grading round.
  IndexedFaces ParametricCellData::indexedFacePieces(EntityId face, const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &required, const Loci::FineFaces &divisions,
      const ParametricCellData &right, const std::vector<int> &rightTopology, std::vector<Point> *positions) const {
    if(!nativeOutput() || !right.nativeOutput())
      throw std::invalid_argument("retained face output requires native cells") ;

    const auto left = decodeParametricTopology(topology), other = decodeParametricTopology(rightTopology) ;
    IndexedMeshFaces output ;
    if(!divisions.empty() && !divisions.front().empty() && divisions.front()[0] == -1) {
      output = FVMAdapt::indexedFacePieces(face, left,
        decodeFaceRectangles(divisions, leafCount(), right.leafCount()), nativeNodeKeys(required), &other) ;
    } else {
      const auto pieces = decodeFaceDivisions(divisions, leafCount(), right.leafCount()) ;
      output = FVMAdapt::indexedFacePieces(face, left, other, pieces, nativeNodeKeys(required)) ;
    }

    if(positions) {
      const auto geometry = nativeHex() ? data_->hex()->sourceMap() : data_->cell()->history().cellMap(0) ;
      *positions = ownedPositions(output, left, *geometry, &face) ;
    }
    return encodeIndexedFaces(std::move(output)) ;
  }

  /// Evaluate canonical face or cell points in their native root coordinates.
  std::vector<Point> ParametricCellData::nativePositions(const std::vector<int> &topology, const NodeRecords &nodes) const {
    if(!nativeOutput())
      throw std::invalid_argument("output positions require a native cell") ;
    const auto source = decodeParametricTopology(topology) ;
    const auto geometry = nativeHex() ? data_->hex()->sourceMap() : data_->cell()->history().cellMap(0) ;
    const auto keys = decodeParametricNodeKeys(nodes) ;
    std::vector<Point> positions ;
    positions.reserve(keys.size()) ;
    for(const auto &key : keys) {
      ReferencePoint point ;
      if(key.local >= 0 || !source.locateVertex(key.reference, point))
        throw std::invalid_argument("native output point is outside its root") ;
      positions.push_back(geometry->position(approximate(point))) ;
    }
    return positions ;
  }

  /// Evaluate patches on already assembled polygons, preserving their order.
  std::vector<FacePatch> ParametricCellData::nativePatches(const std::vector<int> &topology, const NodeRecords &nodes,
      const Loci::FineFaces &faces, const EntityId *originalFace) const {
    if(!nativeOutput()) throw std::invalid_argument("output patches require a native cell") ;
    if(nativeHex())
      return parametricNativeFacePatches(nativeNodeKeys(decodeParametricNodeKeys(nodes)), faces,
      decodeParametricTopology(topology), data_->hex()->sourceMap(), originalFace) ;
    return parametricNativeFacePatches(nativeNodeKeys(decodeParametricNodeKeys(nodes)), faces,
      decodeParametricTopology(topology), *data_->cell()->native(), originalFace) ;
  }

  /// Return a compact plan, an empty original-hex plan, or null for other cells.
  const HexPlan *ParametricCellData::hexPlan() const {
    if(data_ && data_->hex()) return &data_->hex()->plan ;
    if(data_ && data_->originalHex()) {
      static const HexPlan empty ;
      return &empty ;
    }
    return nullptr ;
  }

  /// Collect local grading and shared-edge contacts, retaining vertex membership when requested.
  LocalCellQueries ParametricCellData::localQueries(const CellTopology &topology, unsigned difference,
      NeighborGrading grading, int axis) const {
    LocalCellQueries result ;
    if(compactHex()) {
      if(nativeHex()) data_->hex()->nativeDirections(axis) ;
      else if(axis >= 0)
        throw std::invalid_argument("corner splitting requires full 3D refinement") ;
      result.requests = data_->hex()->localRequests(difference, grading) ;
      result.edges = data_->hex()->edgeTrace() ;
    } else {
      const auto cell = workingCell() ;
      cell->validate(axis) ;
      if(const auto *native = cell->native())
        return parametricLocalQueries(topology, *native, difference, grading) ;
      result.requests = parametricLocalRequests(topology, *cell, difference, grading) ;
      result.edges = parametricEdgeTrace(topology, *cell) ;
    }

    // An interval ending at zero or one also identifies an original-vertex contact.
    if(grading == NeighborGrading::vertices) {
      std::map<int, std::array<int, 2>> endpoints ;
      for(unsigned edge = 0; edge < topology.edgeCount(); ++edge) {
        const auto vertices = topology.edgeVertices(edge) ;
        const int first = topology.vertexId(vertices[0]), second = topology.vertexId(vertices[1]) ;
        endpoints[int(topology.edgeId(edge))] = {{std::min(first, second), std::max(first, second)}} ;
      }

      for(const auto &row : result.edges) {
        const auto &vertices = endpoints.at(row[0]) ;
        if(row[4] == 0) result.vertices.push_back({{vertices[0], row[2], row[3]}}) ;
        if(row[6] == row[7]) result.vertices.push_back({{vertices[1], row[2], row[3]}}) ;
      }

      std::sort(result.vertices.begin(), result.vertices.end()) ;
      result.vertices.erase(std::unique(result.vertices.begin(), result.vertices.end()), result.vertices.end()) ;
    }
    return result ;
  }

  /// Find leaves needing refinement to satisfy the selected local neighbor grading.
  std::vector<int> ParametricCellData::localRequests(
    const CellTopology &topology, unsigned difference, NeighborGrading grading, int axis) const {
    if(compactHex()) {
      if(nativeHex()) data_->hex()->nativeDirections(axis) ;
      else if(axis >= 0)
        throw std::invalid_argument("corner splitting requires full 3D refinement") ;
      return data_->hex()->localRequests(difference, grading) ;
    }
    const auto cell = workingCell() ;
    cell->validate(axis) ;
    return parametricLocalRequests(topology, *cell, difference, grading) ;
  }

  /// Describe active leaf contacts on original edges for neighbor grading.
  ParametricTrace ParametricCellData::edgeTrace(const CellTopology &topology) const {
    return compactHex() ? data_->hex()->edgeTrace() : parametricEdgeTrace(topology, *workingCell()) ;
  }

  /// Return the active refinement depth at each original vertex.
  std::vector<int> ParametricCellData::vertexDepths(const CellTopology &topology) const {
    return compactHex() ? data_->hex()->vertexDepths() : parametricVertexDepths(topology, *workingCell()) ;
  }

  /// Find leaves too coarse for the depths shared at original vertices.
  std::vector<int> ParametricCellData::vertexRequests(
    const CellTopology &topology, const std::map<EntityId, int> &depth, unsigned difference) const {
    return compactHex() ? data_->hex()->vertexRequests(depth, difference)
              : parametricVertexRequests(topology, *workingCell(), depth, difference) ;
  }

  /// Find depth and optional divided-face requests across a shared original face.
  std::vector<FaceBalanceRequest> ParametricCellData::faceRequests(EntityId face, const CellTopology &left,
      const ParametricCellData &rightData, const CellTopology &right, unsigned difference, NeighborGrading grading,
      bool divisions, bool directions) const {
    if(nativeOutput() && rightData.nativeOutput())
      return faceQueries(face, left, rightData, right, difference, grading, divisions, directions).requests ;

    const auto a = hexPlan(), b = rightData.hexPlan() ;
    if(a && b && !nativeHex() && !rightData.nativeHex()) {
      const auto leftPlan = facePlan(face), rightPlan = rightData.facePlan(face) ;
      if(leftPlan != rightPlan) mergeFacePlans(leftPlan, rightPlan) ;
      auto result = hexFaceRequests(face, left, *a, right, *b, difference, grading) ;
      if(divisions || directions) {
        const auto divided = dividedFaces(face, left, rightData, right, directions) ;
        result.insert(result.end(), divided.begin(), divided.end()) ;
      }

      return result ;
    }
    const auto l = workingCell(), r = rightData.workingCell() ;
    return parametricFaceRequests(face, left, *l, right, *r, difference, grading, divisions, directions) ;
  }

  /// Share native face matching between grading and accepted output.
  SharedFaceQueries ParametricCellData::faceQueries(EntityId face, const CellTopology &left,
      const ParametricCellData &rightData, const CellTopology &right, unsigned difference, NeighborGrading grading,
      bool divisions, bool directions) const {
    SharedFaceQueries result ;
    if(nativeHex() && rightData.nativeHex()) {
      std::vector<GridRectangle> rectangles ;
      result.requests = data_->hex()->nativeFaceRequests(
        face, *rightData.data_->hex(), difference, grading, divisions, directions, &rectangles) ;
      result.divisions = encodeFaceDivisions(rectangles) ;
    } else if(nativeOutput() && rightData.nativeOutput()) {
      std::vector<BoundaryMatch> matches ;
      if(nativeHex() || rightData.nativeHex()) {
        const auto first = nativeHex() ? data_->hex()->nativeFaceData(face)
                  : FVMAdapt::nativeFaceData(face, left, *data_->cell()->native()) ;
        const auto second = rightData.nativeHex()
                  ? rightData.data_->hex()->nativeFaceData(face)
                  : FVMAdapt::nativeFaceData(face, right, *rightData.data_->cell()->native()) ;
        result.requests = parametricFaceRequests(
          face, left, first, right, second, difference, grading, divisions, directions, &matches) ;
      } else
        result.requests = parametricFaceRequests(face, left, *data_->cell()->native(), right,
          *rightData.data_->cell()->native(),
          difference, grading, divisions, directions, &matches) ;
      result.divisions = encodeFaceDivisions(matches) ;
    } else {
      result.requests = faceRequests(face, left, rightData, right, difference, grading, divisions, directions) ;
    }
    return result ;
  }

  /// Identify leaf faces divided by the opposing cell's active leaves.
  std::vector<FaceBalanceRequest> ParametricCellData::dividedFaces(EntityId face, const CellTopology &left,
      const ParametricCellData &rightData, const CellTopology &right, bool directions) const {
    if(nativeOutput() && rightData.nativeOutput())
      return faceQueries(
        face, left, rightData, right, std::numeric_limits<unsigned>::max(), NeighborGrading::faces, true, directions)
        .requests ;
    const auto a = hexPlan(), b = rightData.hexPlan() ;
    if(a && b && !directions && !nativeHex() && !rightData.nativeHex())
      return hexDividedFaces(face, left, *a, right, *b) ;
    return parametricDividedFaces(face, left, *workingCell(), right, *rightData.workingCell(), directions) ;
  }

  /// Combine local and shared divided-face requirements into leaf requests.
  std::vector<int> ParametricCellData::faceBalanceRequests(const CellTopology &topology,
      const std::vector<FaceBalanceRequest> &shared, FaceBalance policy, std::map<int, unsigned> *directions) const {
    if(policy == FaceBalance::none && !directions) return {} ;
    const auto plan = hexPlan() ;
    if(!plan || (directions && !nativeHex()))
      return parametricFaceBalanceRequests(topology, *workingCell(), shared, policy, directions) ;
    if(directions) directions->clear() ;
    std::map<int, std::vector<unsigned>> divided ;

    std::set<int> fullSplit ;
    const auto collect = [&](const FaceBalanceRequest &use) {
      if(use.face < 0)
        throw std::invalid_argument("face balancing received a level-grading request") ;
      divided[use.leaf].push_back(use.face) ;
      if(directions) {
        if(use.directions >= 8) throw std::invalid_argument("invalid balancing directions") ;
        if(!use.directions) fullSplit.insert(use.leaf) ;
        (*directions)[use.leaf] |= use.directions ;
      }
    } ;

    const auto local = nativeHex() ? data_->hex()->nativeDividedFaces(bool(directions)) : hexDividedFaces(topology, *plan) ;
    for(const auto &use : local) collect(use) ;
    for(const auto &use : shared)
      if(use.root == int(topology.id()))
        collect(use) ;

    // A full split takes precedence over directional requests for the same leaf.
    if(directions)
      for(int leaf : fullSplit)
        (*directions)[leaf] = 0 ;
    const auto &element = referenceElement(Shape::hex) ;
    std::vector<std::vector<unsigned>> faces ;
    for(unsigned f = 0; f < 6; ++f) {
      const auto &b = element.boundaries[f] ;
      faces.emplace_back(b.vertices.begin(), b.vertices.begin()+b.vertexCount) ;
    }

    const auto count = plan->leafCount() ;
    std::vector<int> out ;
    for(const auto &use : divided) {
      if(use.first < 0 || std::size_t(use.first) >= count)
        throw std::invalid_argument("divided face has invalid leaf index") ;
      if(faceBalanceRequired(faces, use.second, policy)) out.push_back(use.first) ;
    }
    return out ;
  }

  /// Identify old leaf donors for every new leaf in output order.
  std::vector<std::vector<int>> ParametricCellData::donorsFrom(const ParametricCellData &previous) const {
    const auto old = previous.hexPlan(), next = hexPlan() ;
    if(old && next) {
      const auto topology = [](const Data &d) -> const CellTopology & {
        return d.hex() ? d.hex()->topology : d.cell()->source()->topology ;
      } ;

      const auto corners = [](const Data &d) -> const std::vector<Point> & {
        return d.hex() ? d.hex()->corners : d.cell()->source()->corners ;
      } ;
      if(topology(*data_) != topology(*previous.data_) || corners(*data_) != corners(*previous.data_))
        throw std::invalid_argument("cell correspondence requires the same original geometry") ;

      const auto *first = data_->hex() ? data_->hex()->cubic.get() : nullptr ;
      const auto *second = previous.data_->hex() ? previous.data_->hex()->cubic.get() : nullptr ;
      if(bool(first) != bool(second) || (first && !sameParametricSource(*first, *second)))
        throw std::invalid_argument("cell correspondence requires the same source curves") ;
      if((data_->hex() ? data_->hex()->geometryRevision : 0) !=
         (previous.data_->hex() ? previous.data_->hex()->geometryRevision : 0))
        throw std::invalid_argument("cell correspondence requires the same geometry revision") ;
      if(!data_->hex() && previous.data_->hex())
        throw std::invalid_argument("accepted refinement history cannot be replaced by an untouched source") ;
      return hexCellDonors(*old, *next) ;
    }

    const auto oldCell = previous.workingCell(), newCell = workingCell() ;
    return parametricCellDonors(*oldCell, *newCell) ;
  }

  bool ParametricCellData::compactHex() const { return data_ && bool(data_->hex()) ; }

  bool ParametricCellData::nativeHex() const { return compactHex() && data_->hex()->nativeCell() ; }

  bool ParametricCellData::cornerHex() const { return compactHex() && !data_->hex()->nativeCell() ; }

  std::size_t ParametricCellData::leafCount() const {
    return compactHex() ? data_->hex()->plan.leafCount() : workingCell()->leafCount() ;
  }

  /// Return active refinement depths in output leaf order.
  std::vector<int> ParametricCellData::leafDepths() const {
    std::vector<int> depths ;
    if(compactHex()) {
      for(auto leaf : data_->hex()->plan.leaves())
        depths.push_back(data_->hex()->plan.depth(leaf)) ;
    } else {
      const auto cell = workingCell() ;
      if(cell->source()) return {0} ;
      for(auto leaf : cell->leafIds()) depths.push_back(cell->path(leaf).size()) ;
    }
    return depths ;
  }

  /// Return the accepted subdivision of one original face.
  ParametricRecord ParametricCellData::facePlan(EntityId face) const {
    if(compactHex()) {
      for(unsigned f = 0; f < 6; ++f)
        if(data_->hex()->topology.faceId(f) == face)
          return data_->hex()->faces[f] ;
      throw std::invalid_argument("face is not incident to the compact hex") ;
    }
    return parametricFacePlan(face, *workingCell()) ;
  }

  /// Test whether incoming face divisions require a merge with accepted state.
  bool ParametricCellData::needsFaceMerge(EntityId face, const ParametricRecord &record) const {
    if(record.empty()) return false ;
    if(nativeHex()) {
      validateMixedFacePlan(record) ;
      return false ;
    }

    if(compactHex()) {
      for(unsigned f = 0; f < 6; ++f)
        if(data_->hex()->topology.faceId(f) == face)
          return data_->hex()->faces[f] != record ;
      throw std::invalid_argument("face is not incident to the compact hex") ;
    }

    if(workingCell()->native()) {
      validateMixedFacePlan(record) ;
      return false ;
    }
    return facePlan(face) != record ;
  }

  /// Return the longest own edge chord per leaf in 3D and XY.
  std::vector<std::array<double, 2>> ParametricCellData::edgeLengths() const {
    std::vector<std::array<double, 2>> lengths ;
    if(compactHex()) {
      const auto &hex = *data_->hex() ;
      CornerMap source(Shape::hex, hex.corners) ;
      const GeometryMap &geometry = hex.cubic ? static_cast<const GeometryMap &>(*hex.cubic) : source ;
      lengths.reserve(hex.plan.leafCount()) ;
      for(auto leaf : hex.plan.leaves())
        lengths.push_back(mapEdgeLengths(HexCellMap(geometry, hex.plan, leaf))) ;
      return lengths ;
    }

    const auto cell = workingCell() ;
    if(const auto *source = cell->source()) {
      std::array<double, 2> value{} ;
      for(unsigned edge = 0; edge < source->topology.edgeCount(); ++edge) {
        const auto vertices = source->topology.edgeVertices(edge) ;
        includeEdge(value, source->corners[vertices[0]], source->corners[vertices[1]]) ;
      }

      return {value} ;
    }
    lengths.reserve(cell->leafCount()) ;
    if(const auto *extruded = cell->extruded()) {
      const int axis = extruded->axis ;
      double low = extruded->corners.front()[axis], high = low ;
      for(const auto &point : extruded->corners) {
        low = std::min(low, point[axis]) ;
        high = std::max(high, point[axis]) ;
      }

      Point height{} ;
      height[axis] = high-low ;
      for(auto leaf : extruded->planar.leafIds()) {
        std::array<double, 2> value{} ;
        includeEdge(value, Point{}, height) ;
        const auto &corners = extruded->planar.node(leaf).corners ;
        const auto position = [&](const PlanarVertexKey &key) {
          const auto p = extruded->planar.evaluate(key) ;
          Point q{} ;
          q[(axis+1)%3] = p[0] ;
          q[(axis+2)%3] = p[1] ;
          return q ;
        } ;

        for(std::size_t i = 0; i < corners.size(); ++i)
          includeEdge(value, position(corners[i]), position(corners[(i+1)%corners.size()])) ;
        lengths.push_back(value) ;
      }
    } else if(cell->boundary()) {
      const auto &state = cell->cornerGeometry() ;
      for(auto leaf : cell->leafIds()) {
        std::array<double, 2> value{} ;
        for(const auto &edge : state.cellEdges(cell->cornerCell(leaf)))
          includeEdge(value, cell->cornerPosition(edge.first.first), cell->cornerPosition(edge.first.second)) ;
        lengths.push_back(value) ;
      }
    } else {
      const auto &history = cell->history() ;

      for(auto leaf : cell->leafIds())
        lengths.push_back(mapEdgeLengths(*history.geometry().map(history.node(leaf).map))) ;
    }
    return lengths ;
  }

  /// Encode accepted state without retaining temporary working geometry.
  ParametricRecord ParametricCellData::record() const {
    return compactHex() ? data_->hex()->record() : (data_ ? data_->savedRecord : ParametricRecord{}) ;
  }

  int ParametricCellData::maxDepth() const { return data_ ? data_->maxDepth : 10 ; }

  int ParametricCellData::maxNodes() const { return data_ ? data_->maxNodes : 1000000 ; }

  /// Cache the serialized cell record before sizing or transferring it.
  void ParametricCellDataConverter::encode() {
    record_ = value_.record() ;
    if(value_.data_ && value_.data_->cell() && value_.data_->cell()->source())
      record_ = encodeParametricCell(*value_.data_->cell()) ;
  }

  ParametricCellDataConverter::ParametricCellDataConverter(ParametricCellData &value) : value_(value) { encode() ; }

  /// Return the encoded record size including its depth and node limits.
  int ParametricCellDataConverter::getSize() const {
    if(record_.size() > 64*1024*1024)
      throw std::length_error("parametric cell record exceeds module limit") ;
    return 8+record_.size() ;
  }

  /// Write limits and the cached cell record to the Loci transfer buffer.
  void ParametricCellDataConverter::getState(unsigned char *buffer, int &size) const {
    size = getSize() ;
    const unsigned limits[2] = {unsigned(value_.maxDepth()), unsigned(value_.maxNodes())} ;
    for(unsigned i = 0; i < 2; ++i)
      for(unsigned b = 0; b < 4; ++b)
        buffer[4*i+b] = (limits[i] >> (8*b))&255 ;
    std::copy(record_.begin(), record_.end(), buffer+8) ;
  }

  /// Restore cell state or retain a receive error for collective rejection.
  void ParametricCellDataConverter::setState(const unsigned char *buffer, int size) {
    record_.clear() ;
    if(size < 8 || size > 8+64*1024*1024) {
      value_ = ParametricCellData({}, 0, 1) ;
      return ;
    }
    unsigned limits[2] = {0,0} ;
    for(unsigned i = 0; i < 2; ++i)
      for(unsigned b = 0; b < 4; ++b)
        limits[i] |= unsigned(buffer[4*i+b]) << (8*b) ;
    const int depth = limits[0] <= 30 ? int(limits[0]) : -1 ;
    const int nodes = limits[1] <= unsigned(std::numeric_limits<int>::max()) ? int(limits[1]) : 0 ;
    value_ = ParametricCellData(ParametricRecord(buffer+8, buffer+size), depth, nodes) ;
    encode() ;
  }

  std::ostream &operator<<(std::ostream &out, const ParametricCellData &value) {
    return out << "parametric cell (" << value.record().size() << " saved bytes)" ;
  }

  std::istream &operator>>(std::istream &in, ParametricCellData &) {
    in.setstate(std::ios::failbit) ;
    return in ;
  }
}
}
