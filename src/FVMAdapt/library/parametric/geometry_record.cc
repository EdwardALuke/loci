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

#include <FVMAdapt/parametric/geometry_record.h>
#include <FVMAdapt/parametric/surface_map.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace Loci {
namespace FVMAdapt {
  namespace {
    /// Grow table storage geometrically without exceeding container capacity.
    template<class T> void reserve(std::vector<T> &values, std::size_t count) {
      if(count <= values.capacity()) return ;
      if(count > values.max_size())
        throw std::length_error("geometry table exceeds container capacity") ;
      const std::size_t growth = values.capacity() > values.max_size()/2 ?
        values.max_size() : 2*values.capacity() ;
      values.reserve(std::max(count, growth)) ;
    }

    /// Capture keeps the original evaluator. Only saved records need a new one.
    template<class T, class... Args>
    std::shared_ptr<const GeometryMap> evaluator(const std::shared_ptr<const GeometryMap> &source, Args &&... args) {
      if(source) return source ;
      return std::make_shared<T>(std::forward<Args>(args)...) ;
    }

    /// Count bytes in the unsigned magnitude of an exact integer.
    std::size_t integerBytes(Fraction::Integer value) {
      if(value < 0) value = -value ;
      if(value == 0) return 0 ;
      const std::size_t bits = std::size_t(boost::multiprecision::msb(value))+1 ;
      return bits/8+(bits%8 != 0) ;
    }

    /// Validate exact affine coordinates and account for their retained byte cost.
    template<class Retain> void checkPlacement(const Placement &placement,
                                              const ExactLimits &limits, Retain retain) {
      const auto check = [&](const ReferencePoint &point) {
        for(const Fraction &value : point) {
          checkExact(value, limits) ;
          if(!std::isfinite(value.value()))
            throw std::invalid_argument("affine geometry must have finite numerical coordinates") ;
          retain(integerBytes(value.numerator())) ;
          retain(integerBytes(value.denominator())) ;
        }
      } ;

      check(placement.origin) ;
      for(const ReferencePoint &column : placement.columns) check(column) ;
      if(placement.uv) {
        retain(sizeof(ReferencePoint)) ;
        check(*placement.uv) ;
      }
    }

    /// Validate one record's controls and charge its retained payload.
    template<class Retain, class CountControls>
    void checkRecordPayload(const GeometryRecord &record, const GeometryLimits &limits,
                            Retain retain, CountControls countControls) {
      std::visit([&](const auto &description) {
        using Record = std::decay_t<decltype(description)> ;

        if constexpr(std::is_same<Record, CornerRecord>::value) {
          // A polygon also retains its source record and reference polygon.
          countControls(description.corners, description.shape == Shape::polygon ? 3 : 1) ;
        } else if constexpr(std::is_same<Record, TensorBezierRecord>::value) {
          for(unsigned degree : description.degree)
            if(degree > limits.maxDegree)
              throw std::length_error("geometry degree limit exceeded") ;
          countControls(description.controls) ;
        } else if constexpr(std::is_same_v<Record, CubicTriangleRecord>) {
          if(description.controls.size() != 10)
            throw std::invalid_argument("cubic triangle requires ten controls") ;
          if(limits.maxDegree < 3) throw std::length_error("geometry degree limit exceeded") ;
          countControls(description.controls) ;
        } else if constexpr(isCubicVolumeRecord<Record>) {
          if(description.reversed() >= (1u << description.edges().size()))
            throw std::invalid_argument("cubic volume has an invalid edge reversal mask") ;
          if(limits.maxDegree < 3) throw std::length_error("geometry degree limit exceeded") ;
          retain(description.payloadBytes()) ;
        } else if constexpr(std::is_same<Record, AffineRecord>::value) {
          retain(sizeof(Placement)) ;
          checkPlacement(description.placement(), limits.exact, retain) ;
        } else if constexpr(std::is_same_v<Record, ConeRecord>) {
          countControls({description.apex}) ;
        } else if constexpr(std::is_same_v<Record, BoundaryFanRecord>) {
          retain(sizeof(std::array<MapId, 4>)) ;
          countControls({description.center()}) ;
        } else if constexpr(std::is_same_v<Record, FanRecord>) {
          retain(sizeof(std::vector<Point>)+sizeof(Point)) ;
          countControls(description.corners()) ;
          countControls({description.center()}) ;
          retain(description.corners().size()*sizeof(Point)) ;
        } else if constexpr(std::is_same_v<Record, SurfacePatchRecord>) {
          countControls(description.chartCorners) ;
          retain(description.chartCorners.size()*sizeof(Point)) ;
          if(description.chartCorners.size() > 4)
            retain(description.chartCorners.size()*sizeof(Point)) ;
        }
      }, record) ;
    }

  }

  /// List the earlier maps required to construct this geometry record.
  std::vector<MapId> geometryDependencies(const GeometryRecord &record) {
    return std::visit([](const auto &value) -> std::vector<MapId> {
      using T = std::decay_t<decltype(value)> ;
      if constexpr(std::is_same_v<T, ComposeRecord>) return {value.parent, value.placement} ;
      else if constexpr(std::is_same_v<T, BoundarySurfaceRecord>) return {value.edges.begin(), value.edges.end()} ;
      else if constexpr(std::is_same_v<T, BoundaryFanRecord>) return {value.edges().begin(), value.edges().end()} ;
      else if constexpr(isCubicVolumeRecord<T>) return {value.edges().begin(), value.edges().end()} ;
      else if constexpr(std::is_same_v<T, ConeRecord>) return {value.base} ;
      else if constexpr(std::is_same_v<T, SurfacePatchRecord>) return {value.source} ;
      else return {} ;
    }, record) ;
  }

  /// Rebuild the export record from the data used for evaluation.
  GeometryRecord GeometryStore::describe(MapId id) const {
    const auto &entry = maps_.at(id) ;
    if(const auto *pair = std::get_if<ComposeRecord>(&entry.description)) return *pair ;
    if(const auto *saved = std::get_if<std::shared_ptr<const GeometryRecord>>(&entry.description))
      return **saved ;

    const auto &corner = dynamic_cast<const CornerMap &>(*entry.value) ;
    return CornerRecord{corner.shape(), corner.corners()} ;
  }

  /// Export in dependency order so IDs can be used in a new store.
  std::vector<GeometryRecord> GeometryStore::records() const {
    std::vector<GeometryRecord> result ;
    result.reserve(size()) ;
    for(MapId id = 0; id < size(); ++id) result.push_back(describe(id)) ;
    return result ;
  }

  /// Validate and retain one record, returning its map ID.
  MapId GeometryStore::append(GeometryRecord record) {
    std::vector<GeometryRecord> records ;
    records.push_back(std::move(record)) ;
    return append(std::move(records)) ;
  }

  /// Check retained records and evaluator costs against destination limits.
  void GeometryStore::checkLimits(const GeometryLimits &limits, std::size_t maxBytes) const {
    if(size() > limits.maxRecords || controls_ > limits.maxControls ||
       bytes_ > std::min(maxBytes, limits.exact.maxBytes))
      throw std::length_error("geometry table exceeds its destination limits") ;

    for(const auto &entry : maps_) {
      if(entry.depth > limits.maxCompositionDepth || entry.evaluationCost > limits.exact.maxOperations)
        throw std::length_error("geometry evaluation exceeds its destination limits") ;
      const auto *saved = std::get_if<std::shared_ptr<const GeometryRecord>>(&entry.description) ;
      if(!saved) continue ;
      const auto &record = **saved ;
      if(const auto *tensor = std::get_if<TensorBezierRecord>(&record)) {
        for(unsigned degree : tensor->degree)
          if(degree > limits.maxDegree)
            throw std::length_error("geometry degree limit exceeded") ;
      } else if(std::holds_alternative<CubicTriangleRecord>(record) ||
                std::holds_alternative<CubicHexRecord>(record) ||
                std::holds_alternative<CubicTetRecord>(record) ||
                std::holds_alternative<CubicPrismRecord>(record) ||
                std::holds_alternative<CubicPyramidRecord>(record)) {
        if(limits.maxDegree < 3) throw std::length_error("geometry degree limit exceeded") ;
      } else if(const auto *affine = std::get_if<AffineRecord>(&record)) {
        checkPlacement(affine->placement(), limits.exact, [](std::size_t) {}) ;
      }
    }
  }

  /// Apply new limits only after validating the retained table.
  void GeometryStore::setLimits(GeometryLimits limits, std::size_t maxBytes) {
    checkLimits(limits, maxBytes) ;
    limits_ = limits ;
  }

  /// A corner map is fully defined by its shape and ordered coordinates.
  std::size_t GeometryStore::MapHash::operator()(const GeometryMap *map) const noexcept {
    const auto *corner = dynamic_cast<const CornerMap*>(map) ;
    if(!corner) return std::hash<const GeometryMap*>{}(map) ;

    std::size_t hash = static_cast<std::size_t>(corner->shape()) ;
    for(const auto &point : corner->corners())
      for(double x : point)
        hash ^= std::hash<double>{}(x)+0x9e3779b9+(hash << 6)+(hash >> 2) ;
    return hash ;
  }

  /// Never infer equality of curved maps from their vertices.
  bool GeometryStore::SameMap::operator()(const GeometryMap *a, const GeometryMap *b) const noexcept {
    if(a == b) return true ;
    const auto *first = dynamic_cast<const CornerMap*>(a) ;
    const auto *second = dynamic_cast<const CornerMap*>(b) ;
    return first && second && first->shape() == second->shape() && first->corners() == second->corners() ;
  }

  /// Removing a later copy must preserve the first map's index entry.
  void GeometryStore::forget(const GeometryMap *map) {
    const auto it = captured_.find(map) ;
    if(it != captured_.end() && it->first == map) captured_.erase(it) ;
  }

  /// Share the placement itself as well as its record in the saved table.
  std::shared_ptr<const RestrictedMap> GeometryStore::restriction(std::shared_ptr<const GeometryMap> parent,
                                                                Shape shape, std::vector<Point> corners) const {
    std::shared_ptr<const GeometryMap> placement = std::make_shared<CornerMap>(shape, std::move(corners)) ;
    const auto found = captured_.find(placement.get()) ;
    if(found != captured_.end()) placement = map(found->second) ;
    return std::make_shared<RestrictedMap>(std::move(parent), std::move(placement)) ;
  }

  /// Retain supported map descriptions and their shared dependencies.
  MapId GeometryStore::capture(std::shared_ptr<const GeometryMap> map) {
    std::vector<GeometryRecord> records ;
    std::vector<std::shared_ptr<const GeometryMap>> sources ;
    MapIndex ids ;

    const auto retain = [&](GeometryRecord record, std::shared_ptr<const GeometryMap> source) {
      if(records.size() >= limits_.maxRecords-size())
        throw std::length_error("geometry record limit exceeded") ;
      const MapId id = size()+records.size() ;
      records.push_back(std::move(record)) ;
      ids.emplace(source.get(), id) ;
      sources.push_back(std::move(source)) ;
      return id ;
    } ;

    std::function<MapId(const std::shared_ptr<const GeometryMap> &, std::size_t)> visit ;
    visit = [&](const std::shared_ptr<const GeometryMap> &value, std::size_t depth) -> MapId {
      if(!value) throw std::invalid_argument("cannot retain a null geometry map") ;
      const auto saved = captured_.find(value.get()) ;
      if(saved != captured_.end()) return saved->second ;

      const auto found = ids.find(value.get()) ;
      if(found != ids.end()) return found->second ;
      if(depth > limits_.maxCompositionDepth)
        throw std::length_error("geometry composition depth limit exceeded") ;

      if(const auto *polygon = dynamic_cast<const PolygonMap*>(value.get()))
        return retain(CornerRecord{Shape::polygon, polygon->corners()}, value) ;
      if(const auto *corner = dynamic_cast<const CornerMap*>(value.get()))
        return retain(CornerRecord{corner->shape(), corner->corners()}, value) ;
      if(const auto *fan = dynamic_cast<const FanMap *>(value.get()))
        return retain(FanRecord{fan->shape(), fan->corners(), fan->center()}, value) ;
      if(const auto *patch = dynamic_cast<const SurfacePatchMap *>(value.get()))
        return retain(SurfacePatchRecord{visit(patch->source(), depth+1), patch->chartCorners()}, value) ;
      if(const auto *bezier = dynamic_cast<const BezierMap*>(value.get())) {
        if(bezier->controls().size() > limits_.maxControls-controls_)
          throw std::length_error("geometry control limit exceeded") ;

        for(unsigned degree : bezier->degree())
          if(degree > limits_.maxDegree)
            throw std::length_error("geometry degree limit exceeded") ;
        return retain(TensorBezierRecord{bezier->shape(), bezier->degree(), bezier->controls()}, value) ;
      }
      if(const auto *triangle = dynamic_cast<const CubicTriangleMap*>(value.get()))
        return retain(CubicTriangleRecord{{triangle->controls().begin(), triangle->controls().end()}}, value) ;

      const auto retainVolume = [&](const auto &uses) {
        constexpr auto count = std::tuple_size_v<std::decay_t<decltype(uses)>> ;
        std::array<MapId, count> edges ;
        std::uint16_t reversed = 0 ;
        for(unsigned e = 0; e < count; ++e) {
          edges[e] = visit(uses[e].edge, depth+1) ;
          if(uses[e].reversed) reversed |= std::uint16_t(1u << e) ;
        }
        return retain(CubicVolumeRecord<count>{edges, reversed}, value) ;
      } ;

      if(const auto *hex = dynamic_cast<const CubicHexMap*>(value.get()))
        return retainVolume(hex->edges()) ;
      if(const auto *tet = dynamic_cast<const CubicTetMap*>(value.get()))
        return retainVolume(tet->edges()) ;
      if(const auto *prism = dynamic_cast<const CubicPrismMap*>(value.get()))
        return retainVolume(prism->edges()) ;
      if(const auto *pyramid = dynamic_cast<const CubicPyramidMap*>(value.get()))
        return retainVolume(pyramid->edges()) ;

      if(const auto *composed = dynamic_cast<const RestrictedMap*>(value.get())) {
        const MapId parent = visit(composed->parent(), depth+1) ;
        const MapId placement = visit(composed->referenceMap(), depth+1) ;
        return retain(ComposeRecord{parent, placement}, value) ;
      }

      if(const auto *surface = dynamic_cast<const BoundarySurfaceMap*>(value.get())) {
        BoundarySurfaceRecord record ;
        for(unsigned e = 0; e < 4; ++e)
          record.edges[e] = visit(surface->edges()[e], depth+1) ;
        return retain(record, value) ;
      }

      if(const auto *fan = dynamic_cast<const BoundaryFanMap *>(value.get())) {
        std::array<MapId, 4> edges ;
        for(unsigned e = 0; e < 4; ++e) edges[e] = visit(fan->edges()[e], depth+1) ;
        return retain(BoundaryFanRecord{edges, fan->center()}, value) ;
      }

      if(const auto *cone = dynamic_cast<const ConeMap*>(value.get()))
        return retain(ConeRecord{visit(cone->base(), depth+1), cone->apex()}, value) ;
      throw std::invalid_argument("geometry map has no retained description") ;
    } ;
    const MapId result = visit(map, 0) ;
    if(!records.empty())
      append(std::move(records), limits_.exact.maxBytes, std::move(sources)) ;
    return result ;
  }

  /// Check dependency order, depth and evaluation cost before publishing the map.
  GeometryStore::CachedMap GeometryStore::prepare(GeometryRecord &record, const std::vector<CachedMap> &pending,
                                                const std::shared_ptr<const GeometryMap> &source) const {
    const MapId first = size() ;
    const auto lookup = [&](MapId id) -> const CachedMap & {
      if(id < first) return maps_[id] ;
      if(id-first < pending.size()) return pending[id-first] ;
      throw std::invalid_argument("geometry references must precede their composition") ;
    } ;

    return std::visit([&](auto &description) -> CachedMap {
      using Record = std::decay_t<decltype(description)> ;
      std::size_t cost = 0 ;
      const auto work = [&](std::size_t amount) {
        if(amount > limits_.exact.maxOperations-cost)
          throw std::length_error("geometry evaluation work limit exceeded") ;
        cost += amount ;
      } ;

      work(1) ;
      if constexpr(std::is_same<Record, CornerRecord>::value) {
        work(description.corners.size()) ;
        if(description.shape == Shape::polygon) {
          const auto n = description.corners.size() ;
          if(n && n > (limits_.exact.maxOperations-cost)/n)
            throw std::length_error("polygon evaluation work limit exceeded") ;
          work(n*n) ;
          return {evaluator<PolygonMap>(source, description.corners), 0, cost} ;
        }

        return {evaluator<CornerMap>(source, description.shape, std::move(description.corners)), 0, cost} ;
      } else if constexpr(std::is_same_v<Record, FanRecord>) {
        work(description.corners().size()) ;
        return {evaluator<FanMap>(source, description.shape, description.corners(), description.center()), 0, cost} ;
      } else if constexpr(std::is_same<Record, TensorBezierRecord>::value) {
        work(description.controls.size()) ;
        for(std::size_t degree : description.degree) {
          if(degree && degree > (limits_.exact.maxOperations-cost)/degree)
            throw std::length_error("geometry evaluation work limit exceeded") ;
          work(degree*degree) ;
        }

        return {evaluator<BezierMap>(source, description.shape, description.degree, description.controls), 0, cost} ;
      } else if constexpr(std::is_same_v<Record, CubicTriangleRecord>) {
        work(description.controls.size()) ;
        work(3*3) ;
        std::array<Point, 10> points ;
        std::copy(description.controls.begin(), description.controls.end(), points.begin()) ;
        return {evaluator<CubicTriangleMap>(source, points), 0, cost} ;
      } else if constexpr(std::is_same<Record, AffineRecord>::value) {
        return {description.placement().map(description.shape), 0, cost} ;
      } else {
        std::size_t depth = 0 ;

        for(auto id : geometryDependencies(record)) {
          const auto &dependency = lookup(id) ;
          depth = std::max(depth, dependency.depth) ;
          // Cubic volumes read shared controls directly, without evaluating the edge maps.
          if constexpr(!isCubicVolumeRecord<Record>) work(dependency.evaluationCost) ;
        }

        if(depth >= limits_.maxCompositionDepth)
          throw std::length_error("geometry composition depth limit exceeded") ;
        if constexpr(std::is_same_v<Record, ComposeRecord>)
          return {
            evaluator<RestrictedMap>(source, lookup(description.parent).value, lookup(description.placement).value),
            depth+1, cost} ;
        else if constexpr(std::is_same_v<Record, BoundarySurfaceRecord>) {
          std::array<std::shared_ptr<const GeometryMap>, 4> edges ;
          for(unsigned e = 0; e < 4; ++e) edges[e] = lookup(description.edges[e]).value ;
          work(4) ;
          return {evaluator<BoundarySurfaceMap>(source, std::move(edges)), depth+1, cost} ;
        } else if constexpr(std::is_same_v<Record, BoundaryFanRecord>) {
          std::array<std::shared_ptr<const GeometryMap>, 4> edges ;
          for(unsigned e = 0; e < 4; ++e) edges[e] = lookup(description.edges()[e]).value ;
          work(4) ;
          return {evaluator<BoundaryFanMap>(source, std::move(edges), description.center()), depth+1, cost} ;
        } else if constexpr(isCubicVolumeRecord<Record>) {
          constexpr auto count = std::tuple_size_v<std::decay_t<decltype(description.edges())>> ;
          std::array<CubicEdgeUse, count> edges ;
          for(unsigned e = 0; e < count; ++e) {
            edges[e].edge = std::dynamic_pointer_cast<const BezierMap>(lookup(description.edges()[e]).value) ;
            edges[e].reversed = (description.reversed() & (1u << e)) != 0 ;
          }

          if constexpr(std::is_same_v<Record, CubicHexRecord>) {
            work(3*3*3+48+8) ;
            return {evaluator<CubicHexMap>(source, std::move(edges)), depth+1, cost} ;
          } else if constexpr(std::is_same_v<Record, CubicTetRecord>) {
            work(4*3+20) ;
            return {evaluator<CubicTetMap>(source, std::move(edges)), depth+1, cost} ;
          } else if constexpr(std::is_same_v<Record, CubicPrismRecord>) {
            work(2*3*3+32) ;
            return {evaluator<CubicPrismMap>(source, std::move(edges)), depth+1, cost} ;
          } else {
            static_assert(std::is_same_v<Record, CubicPyramidRecord>, "cubic volume needs an evaluator") ;
            work(4*3*3+25+16) ;
            return {evaluator<CubicPyramidMap>(source, std::move(edges)), depth+1, cost} ;
          }
        } else if constexpr(std::is_same_v<Record, ConeRecord>) {
          return {evaluator<ConeMap>(source, lookup(description.base).value, description.apex), depth+1, cost} ;
        } else {
          const auto n = description.chartCorners.size() ;
          work(n) ;
          if(n > 4) {
            if(n > (limits_.exact.maxOperations-cost)/n)
              throw std::length_error("polygon evaluation work limit exceeded") ;
            work(n*n) ;
          }

          return {evaluator<SurfacePatchMap>(source, lookup(description.source).value, description.chartCorners),
            depth+1, cost} ;
        }
      }
    }, record) ;
  }

  /// Validate a dependency-ordered batch before appending its records and evaluators.
  MapId GeometryStore::append(std::vector<GeometryRecord> records, std::size_t maxBytes) {
    return append(std::move(records), maxBytes, {}) ;
  }

  /// Stage the whole batch so a failed append leaves the accepted maps intact.
  MapId GeometryStore::append(std::vector<GeometryRecord> records, std::size_t maxBytes,
                              std::vector<std::shared_ptr<const GeometryMap>> sources) {
    maxBytes = std::min(maxBytes, limits_.exact.maxBytes) ;
    if(bytes_ > maxBytes) throw std::length_error("geometry payload limit exceeded") ;
    const MapId first = size() ;
    if(records.size() > limits_.maxRecords-first)
      throw std::length_error("geometry record limit exceeded") ;

    // Charge each accepted control array once per retained copy.
    std::size_t controls = controls_, bytes = bytes_ ;
    const auto retain = [&](std::size_t count) {
      if(count > maxBytes-bytes)
        throw std::length_error("geometry payload limit exceeded") ;
      bytes += count ;
    } ;

    const auto countControls = [&](const std::vector<Point> &points, unsigned copies = 2) {
      if(points.size() > limits_.maxControls-controls)
        throw std::length_error("geometry control limit exceeded") ;
      if(points.size() > (maxBytes-bytes)/(copies*sizeof(Point)))
        throw std::length_error("geometry payload limit exceeded") ;
      retain(copies*sizeof(Point)*points.size()) ;
      controls += points.size() ;
      for(const Point &point : points)
        for(double value : point)
          if(!std::isfinite(value))
            throw std::invalid_argument("geometry controls must be finite") ;
    } ;

    constexpr auto entryBytes = sizeof(CachedMap)+sizeof(MapIndex::value_type) ;
    if(records.size() > (maxBytes-bytes)/entryBytes)
      throw std::length_error("geometry payload limit exceeded") ;
    retain(records.size()*entryBytes) ;

    std::vector<CachedMap> maps ;
    maps.reserve(records.size()) ;
    for(auto &record : records) {
      const auto *corner = std::get_if<CornerRecord>(&record) ;
      const auto *composition = std::get_if<ComposeRecord>(&record) ;
      const bool needsRecord = !composition && (!corner || corner->shape == Shape::polygon) ;
      if(needsRecord) retain(sizeof(GeometryRecord)) ;
      checkRecordPayload(record, limits_, retain, countControls) ;

      auto entry = prepare(record, maps, sources.empty() ? nullptr : sources[maps.size()]) ;
      if(composition) entry.description = *composition ;
      if(needsRecord)
        entry.description = std::make_shared<const GeometryRecord>(std::move(record)) ;
      maps.push_back(std::move(entry)) ;
    }

    // Publish only after validation and registration both succeed.
    static_assert(std::is_nothrow_move_constructible<CachedMap>::value,
                  "geometry entries must support a no-throw commit") ;
    reserve(maps_, first+maps.size()) ;
    try {
      for(std::size_t i = 0; i < maps.size(); ++i)
        captured_.emplace(maps[i].value.get(), first+i) ;
    } catch(...) {
      for(const auto &map : maps) forget(map.value.get()) ;
      throw ;
    }

    for(CachedMap &map : maps) maps_.push_back(std::move(map)) ;
    controls_ = controls ;
    bytes_ = bytes ;
    return first ;
  }

  /// Restore the accepted prefix and its resource totals.
  void GeometryStore::rollback(Checkpoint before) {
    if(before.owner != this)
      throw std::invalid_argument("geometry checkpoint belongs to a different store") ;
    if(before.count > size())
      throw std::out_of_range("geometry checkpoint exceeds the table") ;
    for(MapId id = before.count; id < size(); ++id) forget(maps_[id].value.get()) ;
    maps_.resize(before.count) ;
    controls_ = before.controls ;
    bytes_ = before.bytes ;
  }

  /// Exchange records, evaluators and accounting as one store state.
  void GeometryStore::swap(GeometryStore &other) noexcept {
    using std::swap ;
    swap(limits_, other.limits_) ;
    maps_.swap(other.maps_) ;
    captured_.swap(other.captured_) ;
    swap(controls_, other.controls_) ;
    swap(bytes_, other.bytes_) ;
  }

}
}
