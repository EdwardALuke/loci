// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#include <FVMAdapt/parametric/hex_plan.h>
#include <FVMAdapt/parametric/geometry_quality.h>
#include "record_io.h"
#include "subdivision_internal.h"

#include <algorithm>
#include <cmath>

namespace Loci {
namespace FVMAdapt {
  namespace {
    void require(bool ok, const char *message) { if(!ok) throw std::invalid_argument(message) ; }

    /// Expand the six two-coordinate face centers to reference-face points.
    std::vector<Point> facePoints(const HexCenters &centers) {
      std::vector<Point> result ;
      result.reserve(6) ;
      for(const auto &p : centers.faces) result.push_back({{p[0], p[1], 0}}) ;
      return result ;
    }

    /// The origin and axes of each midpoint child are fixed in its parent.
    const MapValue &midpointPlacement(unsigned ordinal) {
      static const auto placements = [] {
        std::array<MapValue, 8> result ;
        const auto &split = detail::midpointHexSplit() ;
        for(unsigned i = 0; i < 8; ++i)
          result[i] = split.children[i].placement->evaluate({{0,0,0}}) ;
        return result ;
      }() ;
      return placements[ordinal] ;
    }

    /// Map a point without copying the child's Jacobian.
    Point midpointPosition(const MapValue &placement, const Point &point) {
      auto p = placement.position ;
      for(unsigned d = 0; d < 3; ++d)
        for(unsigned j = 0; j < 3; ++j)
          p[d] += placement.jacobian[j][d]*point[j] ;
      return p ;
    }

    /// Corner splits have eight children; directional splits have two per selected axis.
    unsigned childCount(unsigned directions) {
      if(!directions) return 8 ;
      unsigned count = 1 ;
      for(unsigned d = 0; d < 3; ++d)
        if(directions & (1u << d))
          count *= 2 ;
      return count ;
    }

    /// Directional children keep their parent's axes, with X varying fastest.
    MapValue tensorValue(unsigned directions, unsigned ordinal, const Point &point) {
      MapValue result{point, {}, true} ;
      for(unsigned d = 0; d < 3; ++d) {
        const bool cut = directions & (1u << d) ;
        result.jacobian[d][d] = cut ? .5 : 1 ;
        if(cut) {
          result.position[d] = (point[d]+(ordinal & 1u))*.5 ;
          ordinal >>= 1 ;
        }
      }
      return result ;
    }

    /// Evaluate the fixed reference placement for one child.
    MapValue childValue(unsigned directions, unsigned ordinal, const Point &point) {
      if(directions) return tensorValue(directions, ordinal, point) ;
      auto result = midpointPlacement(ordinal) ;
      result.position = midpointPosition(result, point) ;
      return result ;
    }

    // Child corner order is fixed even when the accepted centers are off midpoint.
    const std::array<std::array<unsigned, 8>, 8> &childOrientations() {
      static const auto result = [] {
        std::array<std::array<unsigned, 8>, 8> order{} ;
        const auto &e = referenceElement(Shape::hex) ;
        for(unsigned c = 0; c < 8; ++c)
          for(unsigned v = 0; v < 8; ++v) {
            auto p = midpointPosition(midpointPlacement(c), e.vertices[v]) ;
            for(unsigned d = 0; d < 3; ++d) p[d] = 2*p[d]-e.vertices[c][d] ;
            const auto found = std::find(e.vertices.begin(), e.vertices.begin()+8, p) ;
            require(found != e.vertices.begin()+8, "invalid hex child orientation") ;
            order[c][v] = found-e.vertices.begin() ;
          }
        return order ;
      }() ;
      return result ;
    }

    /// Integer bounds and corner orientation of a hex within the original cube.
    struct LogicalBox {
      std::array<std::uint32_t, 3> lower{} ;
      std::array<std::uint32_t, 3> widths{{HexPlan::extent, HexPlan::extent, HexPlan::extent}} ;
      std::array<unsigned char, 8> orientation{{0,1,2,3,4,5,6,7}} ;

      /// Find the root axis and direction of one local reference axis.
      std::pair<unsigned, bool> axis(unsigned local) const {
        static const unsigned ends[] = {1,3,4} ;
        const auto &vertices = referenceElement(Shape::hex).vertices ;
        const auto &first = vertices[orientation[0]], &last = vertices[orientation[ends[local]]] ;
        for(unsigned d = 0; d < 3; ++d)
          if(first[d] != last[d])
            return {d, last[d] > first[d]} ;
        throw std::logic_error("invalid hex axis orientation") ;
      }

      /// Apply a split to logical bounds without evaluating physical geometry.
      LogicalBox child(unsigned directions, unsigned ordinal) const {
        LogicalBox result = *this ;
        if(directions) {
          for(unsigned local = 0; local < 3; ++local)
            if(directions & (1u << local)) {
              const auto direction = axis(local) ;
              const unsigned d = direction.first ;
              result.widths[d] /= 2 ;
              const bool high = bool(ordinal & 1u) == direction.second ;
              ordinal >>= 1 ;
              if(high) result.lower[d] += result.widths[d] ;
            }
        } else {
          const auto &corner = referenceElement(Shape::hex).vertices[orientation[ordinal]] ;
          for(unsigned d = 0; d < 3; ++d) {
            result.widths[d] /= 2 ;
            result.lower[d] += unsigned(corner[d])*result.widths[d] ;
          }

          for(unsigned v = 0; v < 8; ++v)
            result.orientation[v] = orientation[childOrientations()[ordinal][v]] ;
        }
        return result ;
      }

      /// Find the child containing an integer probe point.
      unsigned childAt(unsigned directions, const std::array<std::uint32_t, 3> &point) const {
        if(directions) {
          unsigned child = 0, bit = 0 ;
          for(unsigned local = 0; local < 3; ++local)
            if(directions & (1u << local)) {
              const auto direction = axis(local) ;
              const unsigned d = direction.first ;
              const bool high = point[d] >= lower[d]+widths[d]/2 ;
              if(high == direction.second) child |= 1u << bit ;
              ++bit ;
            }

          return child ;
        }
        const auto &e = referenceElement(Shape::hex) ;
        for(unsigned c = 0; c < 8; ++c) {
          bool match = true ;
          for(unsigned d = 0; d < 3; ++d)
            match = match && (point[d] >= lower[d]+widths[d]/2) == bool(e.vertices[orientation[c]][d]) ;
          if(match) return c ;
        }

        throw std::logic_error("invalid hex adjacency point") ;
      }
    } ;

    /// Add two finite coordinates and report whether the sum is exact.
    bool exactSum(double a, double b, double &sum) {
      sum = a+b ;
      const double part = sum-a ;
      if(!std::isfinite(sum) || !std::isfinite(part)) return false ;
      return (a-(sum-part))+(b-part) == 0 ;
    }

    /// Prove that the supplied hex corners form an exact affine image of the cube.
    bool affineCorners(const GeometryMap &map) {
      const auto *corner = dynamic_cast<const CornerMap*>(&map) ;
      if(!corner || corner->shape() != Shape::hex) return false ;
      const auto &p = corner->corners() ;
      const auto &e = referenceElement(Shape::hex) ;
      std::array<Point, 3> edges ;
      const unsigned ends[3] = {1,3,4} ;

      // Require exact edge differences and sums; uncertain cases use the full geometry checks.
      for(unsigned j = 0; j < 3; ++j)
        for(unsigned d = 0; d < 3; ++d)
          if(!exactSum(p[ends[j]][d], -p[0][d], edges[j][d])) return false ;
      for(unsigned v = 0; v < 8; ++v)
        for(unsigned d = 0; d < 3; ++d) {
          double value = p[0][d] ;
          for(unsigned j = 0; j < 3; ++j)
            if(e.vertices[v][j] == 1 && !exactSum(value, edges[j][d], value)) return false ;
          if(value != p[v][d]) return false ;
        }
      return true ;
    }

    /// Recognize an affine hex map for constant-Jacobian assessment.
    bool affineHex(const GeometryMap &map) {
      if(const auto *cell = dynamic_cast<const HexCellMap*>(&map)) return cell->affine() ;
      return affineCorners(map) ;
    }

    /// Place a face-local point in the parent reference cube.
    Point facePoint(unsigned face, const std::array<double, 2> &point) {
      const auto &e = referenceElement(Shape::hex) ;
      const auto &f = e.boundaries[face] ;
      Point result = e.vertices[f.vertices[0]] ;
      for(unsigned d = 0; d < 3; ++d)
        for(unsigned j = 0; j < 2; ++j) {
          const auto direction = e.vertices[f.vertices[j == 0 ? 1 : 3]][d]-e.vertices[f.vertices[0]][d] ;
          if(direction) result[d] = direction > 0 ? point[j] : 1-point[j] ;
        }
      return result ;
    }

    /// Gather one child's reference corners using the accepted split centers.
    std::array<Point, 8> childCorners(const HexCenters &centers, unsigned ordinal) {
      const auto &fixed = detail::midpointHexSplit() ;
      std::array<Point, 8> corners ;
      for(unsigned v = 0; v < 8; ++v) {
        const auto i = fixed.children[ordinal].vertices[v] ;
        if(i < 20) corners[v] = fixed.points[i] ;
        else if(i < 26) {
          corners[v] = facePoint(i-20, centers.faces[i-20]) ;
        } else corners[v] = centers.cell ;
      }
      return corners ;
    }

    /// Require valid child placements for the accepted hex centers.
    void certify(const HexCenters &centers, JacobianCheckLimits limits) {
      require(limits.maxBoxes > 0, "hex certification requires a positive box limit") ;
      if(centers == HexCenters()) {
        detail::midpointHexSplit() ;
        return ;
      }
      validateVertexVolumeSplit(Shape::hex, facePoints(centers), centers.cell, limits) ;
    }

    /// Restrict a hex map to one original quadrilateral face.
    class HexFaceMap final : public GeometryMap {
      const GeometryMap &cell_ ;
      unsigned face_ ;

    public:
      HexFaceMap(const GeometryMap &cell, unsigned face) : cell_(cell), face_(face) {}

      Shape shape() const override { return Shape::quad ; }

      MapValue evaluate(const Point &point) const override {
        const auto &element = referenceElement(Shape::hex) ;
        const auto &face = element.boundaries[face_] ;

        MapValue local{boundaryPoint(Shape::hex, face_, point), {}, true} ;
        for(unsigned d = 0; d < 3; ++d) {
          local.jacobian[0][d] = element.vertices[face.vertices[1]][d]-element.vertices[face.vertices[0]][d] ;
          local.jacobian[1][d] = element.vertices[face.vertices[3]][d]-element.vertices[face.vertices[0]][d] ;
        }
        return composeMapValues(cell_.evaluate(local.position), local) ;
      }
    } ;

    /// Evaluate a retained child through its parent hex map.
    class HexChildMap final : public GeometryMap {
      const GeometryMap &parent_ ;
      std::array<Point, 8> corners_ ;
      unsigned ordinal_ ;
      unsigned directions_ ;
      bool midpoint_ ;

    public:
      HexChildMap(const GeometryMap &parent, const HexCenters &centers, unsigned ordinal, unsigned directions = 0)
        : parent_(parent), ordinal_(ordinal), directions_(directions), midpoint_(centers == HexCenters()) {
        if(!midpoint_) corners_ = childCorners(centers, ordinal) ;
      }

      Shape shape() const override { return Shape::hex ; }

      MapValue evaluate(const Point &point) const override {
        const auto local = midpoint_ ? childValue(directions_, ordinal_, point) : evaluateHexCorners(corners_, point) ;
        return composeMapValues(parent_.evaluate(local.position), local) ;
      }
    } ;

    /// Assess mapped geometry, using one sample for a proven affine hex.
    GeometryQuality physicalQuality(const GeometryMap &map, bool affine = false) {
      static const GeometryQualityOptions constantJacobian{{{{.5,.5,.5}}}, 1} ;
      return affine ? geometryQuality(map, constantJacobian) : geometryQuality(map) ;
    }

    /// Check physical children against the unchanged original geometry.
    void validateChildren(const HexPlan &plan, const GeometryMap &source, HexPlan::Cell cell,
                          unsigned directions, const HexCenters &centers, JacobianCheckLimits limits) {
      const auto *corners = dynamic_cast<const CornerMap*>(&source) ;
      // Positive source and reference-map Jacobians stay positive under composition.
      if(corners && positiveHexJacobian(corners->corners())) return ;

      auto status = GeometryQualityStatus::sampled ;
      const auto check = [&](const GeometryMap &map, bool affine = false) {
        const auto quality = physicalQuality(map, affine) ;
        if(quality.invalidEvaluation)
          throw std::length_error("hex split geometry evaluation is not finite") ;
        if(status == GeometryQualityStatus::sampled || quality.status == GeometryQualityStatus::invalid)
          status = quality.status ;
      } ;

      const HexCellMap parent(source, plan, cell) ;
      check(parent, parent.affine()) ;
      for(unsigned child = 0; child < childCount(directions); ++child)
        check(HexChildMap(parent, centers, child, directions)) ;
      if(status != GeometryQualityStatus::sampled && geometryValidity(source, limits) != GeometryValidity::valid) {
        if(status == GeometryQualityStatus::invalid)
          throw std::domain_error("hex split has invalid physical geometry") ;
        throw std::length_error("hex split physical quality is unresolved") ;
      }
    }
  }

  /// Find the retained split belonging to a cell, including dormant splits.
  std::uint32_t HexPlan::splitId(Cell cell) const {
    if(cell == root) return empty() ? absent : data_->rootSplit ;
    if(!contains(cell)) throw std::out_of_range("hex cell does not exist") ;
    const auto &owner = data_->splits[(cell-1)/8] ;
    return owner.children[(cell-1)%8] ;
  }

  bool HexPlan::contains(Cell cell) const {
    if(cell == root) return true ;
    if(!data_ || (cell-1)/8 >= data_->splits.size()) return false ;
    return (cell-1)%8 < childCount(data_->splits[(cell-1)/8].directions) ;
  }

  /// Find an accepted pattern without changing the parent's selection.
  std::uint32_t HexPlan::findSplit(Cell cell, unsigned directions) const {
    const auto first = splitId(cell) ;
    if(first == absent) return absent ;
    auto id = first ;
    do {
      if(data_->splits[id].directions == directions) return id ;
      id = data_->splits[id].alternate ;
    } while(id != first) ;
    return absent ;
  }

  bool HexPlan::accepted(Cell cell, unsigned directions) const {
    require(directions <= 7, "invalid hex split directions") ;
    return findSplit(cell, directions) != absent ;
  }

  /// Find the parent of a nonroot retained cell.
  HexPlan::Cell HexPlan::parent(Cell cell) const {
    require(cell != root, "root hex has no parent") ;
    splitId(cell) ;
    return data_->splits[(cell-1)/8].parent ;
  }

  /// Count parent links back to the original hex.
  unsigned HexPlan::depth(Cell cell) const {
    unsigned result = 0 ;
    while(cell != root) {
      cell = parent(cell) ;
      ++result ;
    }
    return result ;
  }

  /// Test whether every ancestor selects the path to this cell.
  bool HexPlan::active(Cell cell) const {
    splitId(cell) ;
    while(cell != root) {
      const auto id = (cell-1)/8 ;
      const auto &owner = data_->splits[id] ;
      if(!owner.active || splitId(owner.parent) != id) return false ;
      cell = owner.parent ;
    }
    return true ;
  }

  /// Test whether this cell is active and has no selected children.
  bool HexPlan::leaf(Cell cell) const {
    const auto split = splitId(cell) ;
    return active(cell) && (split == absent || !data_->splits[split].active) ;
  }

  /// Return selected child IDs in the accepted pattern's order.
  NodeRange HexPlan::children(Cell cell) const {
    const auto split = splitId(cell) ;
    require(split != absent, "hex has no accepted children") ;
    return {1+8*split, childCount(data_->splits[split].directions)} ;
  }

  unsigned HexPlan::directions(Cell cell) const {
    const auto split = splitId(cell) ;
    require(split != absent, "hex has no accepted split") ;
    return data_->splits[split].directions ;
  }

  /// Recover accepted split centers, using implicit midpoints when possible.
  HexCenters HexPlan::centers(Cell cell) const {
    const auto split = splitId(cell) ;
    require(split != absent, "hex has no accepted centers") ;
    return splitCenters(split) ;
  }

  /// List active leaves in child traversal order.
  std::vector<HexPlan::Cell> HexPlan::leaves() const {
    std::vector<Cell> result ;
    const auto visit = [&](const auto &self, Cell cell) -> void {
      const auto split = splitId(cell) ;
      if(split == absent || !data_->splits[split].active) result.push_back(cell) ;
      else
        for(auto child : children(cell)) self(self, child) ;
    } ;
    visit(visit, root) ;
    return result ;
  }

  /// Bound active leaf depths without constructing leaf boxes.
  std::pair<unsigned, unsigned> HexPlan::depthRange() const {
    unsigned low = maxDepth, high = 0 ;
    const auto visit = [&](const auto &self, std::uint32_t id, unsigned depth) -> void {
      if(id == absent || !data_->splits[id].active) {
        low = std::min(low, depth) ;
        high = std::max(high, depth) ;
        return ;
      }
      const auto &split = data_->splits[id] ;
      const auto count = childCount(split.directions) ;
      for(unsigned child = 0; child < count; ++child)
        self(self, split.children[child], depth+1) ;
    } ;
    visit(visit, splitId(root), 0) ;
    return {low, high} ;
  }

  /// Pair active leaves with their integer bounds in the original cube.
  std::vector<HexPlan::Box> HexPlan::leafBoxes() const {
    std::vector<Box> result ;
    const auto visit = [&](const auto &self, const Box &box) -> void {
      const auto split = splitId(box.cell) ;
      if(split == absent || !data_->splits[split].active) result.push_back(box) ;
      else {
        const auto directions = data_->splits[split].directions ;
        for(unsigned c = 0; c < childCount(directions); ++c)
          self(self, childBox(box, c)) ;
      }
    } ;
    visit(visit, rootBox()) ;
    return result ;
  }

  /// Carry integer bounds and child orientation along an accepted tree edge.
  HexPlan::Box HexPlan::childBox(const Box &parent, unsigned ordinal) const {
    const auto split = splitId(parent.cell) ;
    require(split != absent && ordinal < childCount(data_->splits[split].directions), "invalid hex child ordinal") ;
    const LogicalBox box{parent.lower, parent.widths, parent.orientation} ;
    const auto child = box.child(data_->splits[split].directions, ordinal) ;
    Box result ;
    result.cell = 1+8*split+ordinal ;
    result.depth = parent.depth+1 ;
    result.lower = child.lower ;
    result.widths = child.widths ;
    result.orientation = child.orientation ;
    return result ;
  }

  /// Find the active leaf containing an integer point in the original cube.
  HexPlan::Cell HexPlan::findLeaf(const std::array<std::uint32_t, 3> &point) const {
    for(auto x : point) require(x < extent, "hex adjacency point is outside the root") ;
    Cell cell = root ;
    LogicalBox box ;
    for(;;) {
      const auto split = splitId(cell) ;
      if(split == absent || !data_->splits[split].active) return cell ;
      const auto directions = data_->splits[split].directions ;
      const auto c = box.childAt(directions, point) ;
      cell = 1+8*split+c ;
      box = box.child(directions, c) ;
    }
  }

  /// Count active leaves without constructing the leaf list.
  std::size_t HexPlan::leafCount() const {
    const auto visit = [&](const auto &self, Cell cell) -> std::size_t {
      const auto split = splitId(cell) ;
      if(split == absent || !data_->splits[split].active) return 1 ;
      std::size_t count = 0 ;
      for(auto child : children(cell)) count += self(self, child) ;
      return count ;
    } ;
    return visit(visit, root) ;
  }

  /// Reactivate retained corner children or save their certified centers.
  void HexPlan::refine(Cell cell, const HexCenters &centers, JacobianCheckLimits limits) {
    refine(cell, 0, centers, limits) ;
  }

  /// Accept midpoint cuts in the requested local reference directions.
  void HexPlan::refine(Cell cell, unsigned directions) {
    require(directions > 0 && directions <= 7, "invalid hex split directions") ;
    refine(cell, directions, {}, {}) ;
  }

  /// Retain each accepted pattern once and select its children without restoring deeper splits.
  void HexPlan::refine(Cell cell, unsigned directions, const HexCenters &centers, JacobianCheckLimits limits) {
    require(leaf(cell), "hex refinement requires an active leaf") ;
    const auto previous = splitId(cell) ;
    auto id = findSplit(cell, directions) ;
    if(id != absent) {
      data_->splits[id].active = true ;
      if(cell == root) data_->rootSplit = id ;
      else data_->splits[(cell-1)/8].children[(cell-1)%8] = id ;
      return ;
    }

    if(depth(cell) >= maxDepth)
      throw std::length_error("hex refinement depth limit exceeded") ;
    if(splitCount() >= (absent-1)/8)
      throw std::length_error("hex plan exceeds its cell index range") ;
    if(!directions) certify(centers, limits) ;
    auto created = data_ ? nullptr : std::make_unique<Data>() ;
    auto &data = data_ ? *data_ : *created ;
    id = data.splits.size() ;
    Split split{cell, {}, absent, id, static_cast<unsigned char>(directions), true} ;
    split.children.fill(absent) ;
    if(previous != absent) split.alternate = data.splits[previous].alternate ;
    const bool custom = !(centers == HexCenters()) ;
    if(custom) {
      split.centers = data.centers.size() ;
      data.centers.push_back(centers) ;
    }

    try {
      data.splits.push_back(split) ;
    } catch(...) {
      if(custom)
        data.centers.pop_back() ;
      throw ;
    }

    if(previous != absent) data.splits[previous].alternate = id ;
    if(cell == root) data.rootSplit = id ;
    else data.splits[(cell-1)/8].children[(cell-1)%8] = id ;
    if(created) data_ = std::move(created) ;
  }

  /// Replace active leaf children with their retained parent.
  void HexPlan::coarsen(Cell cell) {
    const auto id = splitId(cell) ;
    require(active(cell) && id != absent && data_->splits[id].active, "hex coarsening requires an active parent") ;
    for(auto child : children(cell))
      require(leaf(child), "hex coarsening requires a complete leaf family") ;
    data_->splits[id].active = false ;
  }

  HexPlan::Cell HexPlan::splitParent(std::size_t index) const {
    if(!data_) throw std::out_of_range("hex has no accepted splits") ;
    return data_->splits.at(index).parent ;
  }

  HexPlan::SplitInfo HexPlan::split(std::size_t index) const {
    if(!data_) throw std::out_of_range("hex has no accepted splits") ;
    const auto &record = data_->splits.at(index) ;
    return {record.parent, {1+8*index, childCount(record.directions)}, record.directions,
            splitId(record.parent) == index, record.active} ;
  }

  HexCenters HexPlan::splitCenters(std::size_t index) const {
    if(!data_) throw std::out_of_range("hex has no accepted splits") ;
    const auto id = data_->splits.at(index).centers ;
    return id == absent ? HexCenters() : data_->centers[id] ;
  }

  /// Recreate a retained split from its accepted reference centers.
  VertexVolumeSplit HexPlan::construction(Cell cell) const {
    require(directions(cell) == 0, "directional hex has no corner construction") ;
    const auto accepted = centers(cell) ;
    auto result = detail::midpointHexSplit() ;
    if(accepted == HexCenters()) return result ;
    for(unsigned f = 0; f < 6; ++f) result.points[20+f] = facePoint(f, accepted.faces[f]) ;
    result.points.back() = accepted.cell ;
    for(unsigned c = 0; c < 8; ++c) {
      const auto corners = childCorners(accepted, c) ;
      result.children[c].placement =
        std::make_shared<CornerMap>(Shape::hex, std::vector<Point>(corners.begin(), corners.end())) ;
    }
    return result ;
  }

  /// Report allocated plan storage, including unused vector capacity.
  std::size_t HexPlan::storageBytes() const {
    return sizeof(*this)+(data_ ? sizeof(Data)+data_->splits.capacity()*sizeof(Split)+
              data_->centers.capacity()*sizeof(HexCenters)
              : 0) ;
  }

  /// Write retained splits, accepted centers, and active selections.
  std::vector<unsigned char> HexPlan::encode() const {
    if(empty()) return {} ;
    detail::RecordWriter out(std::numeric_limits<std::size_t>::max(), {}) ;
    out.u32(0x4858504c) ;
    out.u32(2) ;
    out.u64(data_->splits.size()) ;
    out.u64(data_->centers.size()) ;
    out.u32(data_->rootSplit) ;

    for(const auto &split : data_->splits) {
      out.u32(split.parent) ;
      for(auto child : split.children) out.u32(child) ;
      out.u32(split.centers) ;
      out.u32(split.alternate) ;
      out.byte(split.directions) ;
      out.byte(split.active) ;
    }

    for(const auto &center : data_->centers) {
      for(const auto &face : center.faces)
        for(double x : face)
          out.real(x) ;
      for(double x : center.cell) out.real(x) ;
    }
    return out.take() ;
  }

  /// Read and validate retained hex constructions and selections.
  HexPlan HexPlan::decode(const std::vector<unsigned char> &bytes, std::size_t maxSplits, JacobianCheckLimits limits) {
    HexPlan result ;
    if(bytes.empty()) return result ;
    detail::RecordReader in(bytes, bytes.size(), {}) ;
    require(in.u32() == 0x4858504c, "unsupported hex plan format") ;
    const auto version = in.u32() ;
    require(version == 1 || version == 2, "unsupported hex plan format") ;
    const unsigned recordBytes = version == 1 ? 41 : 46 ;
    const auto count = in.count(std::min(maxSplits, std::size_t((absent-1)/8)), recordBytes) ;
    const auto centers = in.count(count, 120) ;
    require(count > 0, "noncanonical empty hex plan") ;
    const auto rootSplit = version == 1 ? 0 : in.u32() ;
    require(rootSplit < count, "invalid hex root selection") ;
    require(in.remaining() == recordBytes*count+120*centers, "invalid hex plan length") ;
    result.data_ = std::make_unique<Data>() ;
    result.data_->splits.resize(count) ;
    result.data_->centers.resize(centers) ;
    result.data_->rootSplit = rootSplit ;

    std::size_t nextCenter = 0 ;
    for(std::size_t i = 0; i < count; ++i) {
      auto &split = result.data_->splits[i] ;
      split.parent = in.u32() ;
      for(auto &child : split.children) {
        child = in.u32() ;
        require(child == absent || (child > i && child < count), "invalid hex child link") ;
      }

      split.centers = in.u32() ;
      split.alternate = version == 1 ? i : in.u32() ;
      split.directions = version == 1 ? 0 : in.byte() ;
      require(split.alternate < count && split.directions <= 7, "invalid hex split pattern") ;
      require(!split.directions || split.centers == absent, "directional hex cannot have corner centers") ;
      for(unsigned c = childCount(split.directions); c < 8; ++c)
        require(split.children[c] == absent, "unused hex child has a split") ;
      const auto active = in.byte() ;
      require(active <= 1, "invalid hex selection") ;
      split.active = active ;
      if(split.centers != absent)
        require(split.centers == nextCenter++ && split.centers < centers, "invalid hex center index") ;
      if(i == 0) require(split.parent == root, "invalid hex root") ;
      if(split.parent != root) {
        require(split.parent > 0 && (split.parent-1)/8 < i, "invalid hex parent link") ;
        const auto &owner = result.data_->splits[(split.parent-1)/8] ;
        require((split.parent-1)%8 < childCount(owner.directions), "invalid hex parent ordinal") ;
        require(!split.active || owner.active, "active hex below a coarsened parent") ;
      }

      require(!split.active || result.splitId(split.parent) == i, "unselected hex split is active") ;
      if(result.depth(split.parent) >= maxDepth)
        throw std::length_error("hex refinement depth limit exceeded") ;
    }
    require(nextCenter == centers, "unused hex center records") ;

    // Each parent's alternatives form one ring with at most one of each pattern.
    std::vector<bool> visited(count, false) ;
    const auto checkAlternatives = [&](Cell parent, std::uint32_t first) {
      unsigned patterns = 0 ;
      auto id = first ;
      do {
        const auto &split = result.data_->splits[id] ;
        require(!visited[id] && split.parent == parent, "hex parent and child links disagree") ;
        const unsigned bit = 1u << split.directions ;
        require(!(patterns & bit), "duplicate accepted hex pattern") ;
        patterns |= bit ;
        visited[id] = true ;
        id = split.alternate ;
      } while(id != first) ;
    } ;

    checkAlternatives(root, rootSplit) ;
    for(std::size_t i = 0; i < count; ++i)
      for(unsigned c = 0; c < childCount(result.data_->splits[i].directions); ++c) {
        const auto child = result.data_->splits[i].children[c] ;
        if(child != absent) checkAlternatives(1+8*i+c, child) ;
      }
    require(std::find(visited.begin(), visited.end(), false) == visited.end(), "unlinked hex construction") ;

    for(auto &center : result.data_->centers) {
      for(auto &face : center.faces)
        for(double &x : face)
          x = in.real() ;
      for(double &x : center.cell) x = in.real() ;
      require(!(center == HexCenters()), "redundant midpoint center record") ;
      certify(center, limits) ;
    }
    in.finish() ;
    return result ;
  }

  /// Bind one retained cell to the original hex geometry.
  HexCellMap::HexCellMap(const GeometryMap &source, const HexPlan &plan, HexPlan::Cell cell)
    : source_(source), plan_(plan), cell_(cell) {
    require(source.shape() == Shape::hex, "hex plan requires hex source geometry") ;
    plan.splitId(cell) ;
  }

  /// Recognize an affine source with only midpoint constructions in its ancestry.
  bool HexCellMap::affine() const {
    if(!affineCorners(source_)) return false ;
    auto cell = cell_ ;
    while(cell != HexPlan::root) {
      const auto &split = plan_.data_->splits[(cell-1)/8] ;
      if(split.centers != HexPlan::absent) return false ;
      cell = split.parent ;
    }
    return true ;
  }

  /// Compose accepted child placements and evaluate the original hex map.
  MapValue HexCellMap::evaluate(const Point &point) const {
    MapValue local{point, {{{{1,0,0}}, {{0,1,0}}, {{0,0,1}}}}, true} ;
    auto cell = cell_ ;
    while(cell != HexPlan::root) {
      const auto &split = plan_.data_->splits[(cell-1)/8] ;
      const unsigned ordinal = (cell-1)%8 ;
      const auto placement = split.centers == HexPlan::absent ? childValue(split.directions, ordinal, local.position)
        : evaluateHexCorners(childCorners(plan_.data_->centers[split.centers], ordinal), local.position) ;
      local = composeMapValues(placement, local) ;
      cell = split.parent ;
    }
    return composeMapValues(source_.evaluate(local.position), local) ;
  }

  /// Evaluate physical position without retaining intermediate derivatives.
  Point HexCellMap::position(const Point &point) const {
    auto local = point ;
    auto cell = cell_ ;
    while(cell != HexPlan::root) {
      const auto &split = plan_.data_->splits[(cell-1)/8] ;
      const unsigned ordinal = (cell-1)%8 ;
      if(split.centers != HexPlan::absent)
        local = hexCornerPosition(childCorners(plan_.data_->centers[split.centers], ordinal), local) ;
      else if(split.directions)
        local = tensorValue(split.directions, ordinal, local).position ;
      else
        local = midpointPosition(midpointPlacement(ordinal), local) ;
      cell = split.parent ;
    }
    return source_.position(local) ;
  }

  /// Compute reference-space face and cell split points using the selected method.
  HexCenters hexCenters(const GeometryMap &geometry, CenterMethod method, MeasureOptions options) {
    require(geometry.shape() == Shape::hex, "hex centers require hex geometry") ;
    HexCenters result ;
    require(method == CenterMethod::reference || method == CenterMethod::weighted || method == CenterMethod::integrated,
      "unknown hex center method") ;
    if(method == CenterMethod::reference || affineHex(geometry)) return result ;
    for(unsigned f = 0; f < 6; ++f) {
      const auto p = faceCenterCoordinates(HexFaceMap(geometry, f), method, options) ;
      result.faces[f] = {{p[0], p[1]}} ;
    }
    result.cell = cellCenterCoordinates(geometry, facePoints(result), method, options) ;
    return result ;
  }

  /// Validate proposed physical children before retaining the accepted hex split.
  void refineHex(HexPlan &plan, const GeometryMap &source, HexPlan::Cell cell, const HexCenters &centers,
    JacobianCheckLimits limits) {
    require(plan.leaf(cell), "hex refinement requires an active leaf") ;
    require(source.shape() == Shape::hex, "hex plan requires hex source geometry") ;
    if(plan.accepted(cell, 0)) {
      plan.refine(cell) ;
      return ;
    }
    validateChildren(plan, source, cell, 0, centers, limits) ;
    plan.refine(cell, centers, limits) ;
  }

  void refineHex(HexPlan &plan, const GeometryMap &source, HexPlan::Cell cell, unsigned directions,
                 JacobianCheckLimits limits) {
    require(directions > 0 && directions <= 7, "invalid hex split directions") ;
    require(plan.leaf(cell), "hex refinement requires an active leaf") ;
    require(source.shape() == Shape::hex, "hex plan requires hex source geometry") ;
    if(!plan.accepted(cell, directions))
      validateChildren(plan, source, cell, directions, {}, limits) ;
    plan.refine(cell, directions) ;
  }

  /// Validate proposed physical children before retaining the accepted hex split.
  void refineHex(HexPlan &plan, const GeometryMap &source, HexPlan::Cell cell, CenterMethod method, MeasureOptions options,
                 JacobianCheckLimits limits) {
    const HexCellMap parent(source, plan, cell) ;
    const auto centers = plan.accepted(cell, 0) ? HexCenters() : hexCenters(parent, method, options) ;
    refineHex(plan, source, cell, centers, limits) ;
  }
}
}
