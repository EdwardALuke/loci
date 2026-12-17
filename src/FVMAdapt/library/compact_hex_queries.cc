// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.
// Neighbor queries and cell correspondence from compact hex plans.
#include "compact_hex.h"

#include <algorithm>
#include <numeric>
#include <set>
#include <unordered_map>

namespace Loci {
namespace FVMAdapt {
  namespace {
    constexpr auto extent = HexPlan::extent ;
    using IndexPoint = std::array<std::uint32_t, 3> ;

    /// Return how many coordinate directions may change at a selected neighbor contact.
    unsigned contactAxes(NeighborGrading grading) {
      return grading == NeighborGrading::faces ? 1 : grading == NeighborGrading::edges ? 2 : 3 ;
    }

    // Translate retained plan-node IDs to the current output leaf order.
    struct LeafIndex {
      const HexPlan &plan ;
      std::vector<HexPlan::Box> boxes ;
      std::unordered_map<HexPlan::Cell, unsigned> indices ;

      /// Index active hex leaves by retained plan-node ID.
      explicit LeafIndex(const HexPlan &p) : plan(p), boxes(p.leafBoxes()) {
        indices.reserve(boxes.size()) ;
        for(unsigned i = 0; i < boxes.size(); ++i) indices.emplace(boxes[i].cell, i) ;
      }

      /// Find the output leaf index containing an integer reference point.
      unsigned at(const IndexPoint &point) const { return indices.at(plan.findLeaf(point)) ; }

      /// Request the probed leaf when its depth is more than difference levels coarser.
      void grade(std::set<int> &required, const IndexPoint &point, unsigned depth, unsigned difference) const {
        const auto i = at(point) ;
        const auto own = boxes[i].depth ;
        if(depth > own && depth-own > difference) required.insert(i) ;
      }

      /// Visit touching leaves, pruning whole branches by their integer bounds.
      template<class Touches, class Visit>
      void visit(const Touches &touches, const Visit &leaf) const {
        const auto descend = [&](const auto &self, const HexPlan::Box &box) -> void {
          if(!touches(box)) return ;
          if(plan.leaf(box.cell)) leaf(box, indices.at(box.cell)) ;
          else {
            const auto count = plan.children(box.cell).size() ;
            for(unsigned i = 0; i < count; ++i)
              self(self, plan.childBox(box, i)) ;
          }
        } ;
        descend(descend, plan.rootBox()) ;
      }
    } ;

    /// Dimension of a closed box intersection; -1 means disjoint.
    template<std::size_t N>
    int contactDimension(const std::array<std::uint32_t, N> &a, const std::array<std::uint32_t, N> &aEnd,
        const std::array<std::uint32_t, N> &b, const std::array<std::uint32_t, N> &bEnd) {
      int dimension = 0 ;
      for(unsigned d = 0; d < N; ++d) {
        const auto low = std::max(a[d], b[d]), high = std::min(aEnd[d], bEnd[d]) ;
        if(low > high) return -1 ;
        dimension += low < high ;
      }
      return dimension ;
    }

    /// Upper bounds in the original hex's integer cube.
    IndexPoint upper(const HexPlan::Box &box) {
      IndexPoint result ;
      for(unsigned d = 0; d < 3; ++d) result[d] = box.lower[d]+box.width(d) ;
      return result ;
    }

    /// Request the coarser leaf when the depth gap exceeds the policy.
    void grade(std::set<int> &required, unsigned leaf, unsigned depth, unsigned other, unsigned difference) {
      if(other > depth && other-depth > difference) required.insert(leaf) ;
    }

    /// Choose an integer reference point just inside an original hex vertex.
    IndexPoint vertexPoint(unsigned vertex) {
      IndexPoint p ;
      const auto &v = referenceElement(Shape::hex).vertices[vertex] ;
      for(unsigned d = 0; d < 3; ++d) p[d] = v[d] ? extent-1 : 0 ;
      return p ;
    }

    // Canonical face coordinates use the same vertex orientation as shared face plans.
    struct FaceAxes {
      unsigned normal, u, v ;
      bool high, reverseU, reverseV ;

      /// Align integer hex coordinates with the original face's shared orientation.
      FaceAxes(const CellTopology &t, EntityId face) {
        const auto &e = referenceElement(Shape::hex) ;
        unsigned f = 0 ;
        while(f < e.boundaryCount && t.faceId(f) != face) ++f ;
        if(f == e.boundaryCount)
          throw std::invalid_argument("face is not incident to the hex") ;

        std::array<Point, 4> corners ;
        for(unsigned i = 0; i < 4; ++i)
          corners[detail::quadCorner(t.faceOrientation(f), i)] = e.vertices[e.boundaries[f].vertices[i]] ;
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

      /// Test whether a leaf box touches this original face.
      bool incident(const HexPlan::Box &box) const {
        return high ? box.lower[normal]+box.width(normal) == extent : box.lower[normal] == 0 ;
      }

      /// Return the leaf face's lower corner in shared integer face coordinates.
      std::array<std::uint32_t, 2> lower(const HexPlan::Box &box) const {
        return {{reverseU ? extent-box.lower[u]-box.width(u) : box.lower[u],
                 reverseV ? extent-box.lower[v]-box.width(v) : box.lower[v]}} ;
      }

      std::array<std::uint32_t, 2> upper(const HexPlan::Box &box) const {
        const auto low = lower(box) ;
        return {{low[0]+box.width(u), low[1]+box.width(v)}} ;
      }
    } ;
  }

  /// Find active leaves that are too coarse for neighboring descendants of this hex.
  std::vector<int> CompactHexCell::localRequests(unsigned difference, NeighborGrading grading) const {
    const auto [minDepth, maxDepth] = plan.depthRange() ;
    if(maxDepth-minDepth <= difference) return {} ;

    const LeafIndex index(plan) ;

    std::set<int> required ;
    const int dimension = 3-contactAxes(grading) ;
    for(const auto &box : index.boxes) {
      const auto high = upper(box) ;
      index.visit([&](const HexPlan::Box &other) {
        return contactDimension(box.lower, high, other.lower, upper(other)) >= dimension ;
      }, [&](const HexPlan::Box &other, unsigned i) {
        grade(required, i, other.depth, box.depth, difference) ;
      }) ;
    }
    return {required.begin(), required.end()} ;
  }

  /// Find divided leaf faces between descendants of one original hex.
  std::vector<FaceBalanceRequest> hexDividedFaces(const CellTopology &topology, const HexPlan &plan) {
    const LeafIndex index(plan) ;
    std::set<std::pair<int, int>> divided ;
    for(unsigned f = 0; f < 6; ++f) {
      const FaceAxes axes(topology, topology.faceId(f)) ;
      for(unsigned i = 0; i < index.boxes.size(); ++i) {
        const auto &box = index.boxes[i] ;
        auto low = box.lower, high = upper(box) ;
        low[axes.normal] = high[axes.normal] = axes.high ? high[axes.normal] : low[axes.normal] ;
        if(low[axes.normal] == 0 || low[axes.normal] == extent) continue ;
        index.visit([&](const HexPlan::Box &other) {
          return contactDimension(low, high, other.lower, upper(other)) >= 2 ;
        }, [&](const HexPlan::Box &other, unsigned j) {
          if(i == j) return ;

          const auto end = upper(other) ;
          if(other.lower[axes.u]>low[axes.u] || end[axes.u]<high[axes.u] ||
             other.lower[axes.v]>low[axes.v] || end[axes.v]<high[axes.v]) divided.emplace(i, f) ;
        }) ;
      }
    }

    std::vector<FaceBalanceRequest> out ;
    for(const auto &use : divided)
      out.push_back({int(topology.id()), use.first, use.second}) ;
    return out ;
  }

  /// Find divided leaf faces across a shared original face.
  std::vector<FaceBalanceRequest> hexDividedFaces(EntityId face, const CellTopology &left, const HexPlan &lp,
      const CellTopology &right, const HexPlan &rp) {
    const LeafIndex a(lp), b(rp) ;
    const FaceAxes af(left, face), bf(right, face) ;
    std::vector<FaceBalanceRequest> out ;
    const auto visit = [&](const LeafIndex &from, const FaceAxes &ff, const LeafIndex &to, const FaceAxes &tf,
              const CellTopology &t) {
      unsigned f = 0 ;

      while(t.faceId(f) != face) ++f ;
      std::set<int> divided ;
      for(const auto &box : from.boxes)
        if(ff.incident(box)) {
          const auto low = ff.lower(box), high = ff.upper(box) ;
          to.visit([&](const HexPlan::Box &other) {
            return tf.incident(other) && contactDimension(low, high, tf.lower(other), tf.upper(other)) == 2 ;
          }, [&](const HexPlan::Box &other, unsigned i) {
            const auto otherLow = tf.lower(other), otherHigh = tf.upper(other) ;
            if(low[0]>otherLow[0] || high[0]<otherHigh[0] || low[1]>otherLow[1] || high[1]<otherHigh[1])
              divided.insert(i) ;
          }) ;
        }

      for(int leaf : divided) out.push_back({int(t.id()), leaf, int(f)}) ;
    } ;
    visit(a, af, b, bf, right) ;
    visit(b, bf, a, af, left) ;
    return out ;
  }

  /// Describe active leaf faces in shared integer face coordinates.
  std::vector<CompactHexCell::FaceLeaf> CompactHexCell::faceLeaves(EntityId face) const {
    const auto boxes = plan.leafBoxes() ;
    const FaceAxes axes(topology, face) ;
    std::vector<FaceLeaf> result ;
    for(unsigned i = 0; i < boxes.size(); ++i)
      if(axes.incident(boxes[i]))
        result.push_back({axes.lower(boxes[i]), boxes[i].width(axes.u), int(i)}) ;
    return result ;
  }

  /// Record leaf depth and exact intervals along each original edge.
  ParametricTrace CompactHexCell::edgeTrace() const {
    const auto boxes = plan.leafBoxes() ;
    const auto &e = referenceElement(Shape::hex) ;
    ParametricTrace result ;
    for(unsigned i = 0; i < boxes.size(); ++i)
      for(unsigned edge = 0; edge < e.edgeCount; ++edge) {
        const auto &box = boxes[i] ;
        const auto &a = e.vertices[e.edges[edge][0]], &b = e.vertices[e.edges[edge][1]] ;
        bool touches = true ;
        unsigned axis = 0 ;

        for(unsigned d = 0; d < 3; ++d) {
          if(a[d] != b[d]) axis = d ;
          else touches = touches && (a[d] ? box.lower[d]+box.width(d) == extent : box.lower[d] == 0) ;
        }
        if(!touches) continue ;
        auto lo = box.lower[axis], hi = lo+box.width(axis) ;
        const bool forward = (topology.vertexId(e.edges[edge][0]) < topology.vertexId(e.edges[edge][1])) == (a[axis] < b[axis]) ;
        if(!forward) {
          const auto old = lo ;
          lo = extent-hi ;
          hi = extent-old ;
        }

        const auto lg = std::gcd(lo, extent), hg = std::gcd(hi, extent) ;
        result.push_back({int(topology.edgeId(edge)), int(topology.id()), int(i), int(box.depth), int(lo/lg),
          int(extent/lg), int(hi/hg), int(extent/hg)}) ;
      }
    return result ;
  }

  /// Return active leaf depths at the eight original vertices.
  std::vector<int> CompactHexCell::vertexDepths() const {
    std::vector<int> result ;
    for(unsigned v = 0; v < 8; ++v)
      result.push_back(plan.depth(plan.findLeaf(vertexPoint(v)))) ;
    return result ;
  }

  /// Find leaves too coarse for neighboring depths at original vertices.
  std::vector<int> CompactHexCell::vertexRequests(const std::map<EntityId, int> &depth, unsigned difference) const {
    const LeafIndex index(plan) ;
    std::set<int> result ;
    for(unsigned v = 0; v < 8; ++v) {
      const int other = depth.at(topology.vertexId(v)) ;
      if(other > 0) index.grade(result, vertexPoint(v), other, difference) ;
    }
    return {result.begin(), result.end()} ;
  }

  /// Find grading requests across a shared original hex face.
  std::vector<FaceBalanceRequest> hexFaceRequests(EntityId face, const CellTopology &left, const HexPlan &lp,
      const CellTopology &right, const HexPlan &rp, unsigned difference, NeighborGrading grading) {
    const FaceAxes af(left, face), bf(right, face) ;

    // Bound every possible contact, including pairs on the same side of the face.
    const auto [leftMin, leftMax] = lp.depthRange() ;
    const auto [rightMin, rightMax] = rp.depthRange() ;
    if(std::max(leftMax, rightMax)-std::min(leftMin, rightMin) <= difference) return {} ;

    const LeafIndex a(lp), b(rp) ;

    std::set<int> ar, br ;
    const int dimension = 3-contactAxes(grading) ;
    const auto visit = [&](const LeafIndex &from, const FaceAxes &ff, std::set<int> &own,
                           const LeafIndex &to, const FaceAxes &tf, std::set<int> &other) {
      for(const auto &box : from.boxes)
        if(ff.incident(box)) {
          const auto low = ff.lower(box), high = ff.upper(box) ;
          const auto contacts = [&](const LeafIndex &target, const FaceAxes &axes, std::set<int> &required) {
            target.visit([&](const HexPlan::Box &neighbor) {
              return axes.incident(neighbor) &&
                     contactDimension(low, high, axes.lower(neighbor), axes.upper(neighbor)) >= dimension ;
            }, [&](const HexPlan::Box &neighbor, unsigned i) {
              grade(required, i, neighbor.depth, box.depth, difference) ;
            }) ;
          } ;

          contacts(to, tf, other) ;
          if(grading != NeighborGrading::faces) contacts(from, ff, own) ;
        }
    } ;
    visit(a, af, ar, b, bf, br) ;
    visit(b, bf, br, a, af, ar) ;
    std::vector<FaceBalanceRequest> result ;
    for(int i : ar) result.push_back({int(left.id()), i, -1}) ;
    for(int i : br) result.push_back({int(right.id()), i, -1}) ;
    return result ;
  }

  /// Match each new hex leaf to its contributing old leaves.
  std::vector<std::vector<int>> hexCellDonors(const HexPlan &oldPlan, const HexPlan &newPlan) {
    std::vector<std::vector<int>> result ;
    int oldIndex = 0 ;
    // Both traversals use output leaf order; a coarsened cell collects all old descendants.
    const auto collectOld = [&](const auto &self, HexPlan::Cell cell, std::vector<int> &donors) -> void {
      if(oldPlan.leaf(cell)) donors.push_back(oldIndex++) ;
      else
        for(auto child : oldPlan.children(cell)) self(self, child, donors) ;
    } ;

    const auto collectNew = [&](const auto &self, HexPlan::Cell cell) -> void {
      if(newPlan.leaf(cell)) result.push_back({oldIndex}) ;
      else
        for(auto child : newPlan.children(cell)) self(self, child) ;
    } ;
    const auto visit = [&](const auto &self, HexPlan::Cell oldCell, HexPlan::Cell newCell) -> void {
      if(newPlan.leaf(newCell)) {
        result.emplace_back() ;
        collectOld(collectOld, oldCell, result.back()) ;
      } else if(oldPlan.leaf(oldCell)) {
        collectNew(collectNew, newCell) ;
        ++oldIndex ;
      } else {
        if(oldPlan.directions(oldCell) != newPlan.directions(newCell) ||
           !(oldPlan.centers(oldCell) == newPlan.centers(newCell)))
          throw std::invalid_argument("new cell has no ancestral donors") ;

        const auto a = oldPlan.children(oldCell), b = newPlan.children(newCell) ;
        for(unsigned i = 0; i < a.size(); ++i) self(self, a[i], b[i]) ;
      }
    } ;
    visit(visit, 0, 0) ;
    return result ;
  }
}
}
