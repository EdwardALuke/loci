// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#ifndef LOCI_FVMADAPT_HEX_PLAN_H
#define LOCI_FVMADAPT_HEX_PLAN_H

#include "geometry_center.h"
#include "history_types.h"
#include "vertex_volume_split.h"

#include <cstdint>
#include <limits>
#include <utility>

namespace Loci {
namespace FVMAdapt {

  /// Accepted centers in face-local and cell-local coordinates. Defaults give midpoint splits.
  struct HexCenters {
    std::array<std::array<double, 2>, 6> faces{{{{.5,.5}}, {{.5,.5}}, {{.5,.5}}, {{.5,.5}}, {{.5,.5}}, {{.5,.5}}}} ;
    Point cell{{.5,.5,.5}} ;

    bool operator==(const HexCenters &other) const { return faces == other.faces && cell == other.cell ; }
  } ;

  /// One root's corner or midpoint directional subdivisions. Geometry belongs to the caller.
  /// Coarsening retains accepted centers and child identities. An empty plan allocates no storage.
  class HexPlan {
  public:
    using Cell = std::uint32_t ;
    static constexpr Cell root = 0 ;
    static constexpr unsigned maxDepth = 30 ; ///< Total splits along one parent-to-child path.
    static constexpr std::uint32_t extent = 1u << maxDepth ;

    /// Integer boxes describe adjacency, not physical positions or selected centers.
    struct Box {
      Cell cell = root ;
      std::array<std::uint32_t, 3> lower{} ;
      std::array<std::uint32_t, 3> widths{{extent, extent, extent}} ;
      unsigned depth = 0 ;

      std::uint32_t width(unsigned axis) const { return widths[axis] ; }
    private:
      std::array<unsigned char, 8> orientation{{0,1,2,3,4,5,6,7}} ;
      friend class HexPlan ;
    } ;

    /// One retained construction; selected identifies the parent's current choice.
    struct SplitInfo {
      Cell parent ;
      NodeRange children ;
      unsigned directions ; ///< Zero for corner splitting; otherwise X=1, Y=2, Z=4.
      bool selected ; ///< Current choice, even when the parent has been coarsened.
      bool active ; ///< This split currently selects its children.
    } ;

  private:
    static constexpr std::uint32_t absent = std::numeric_limits<std::uint32_t>::max() ;
    struct Split {
      Cell parent ;

      /// Accepted split at each child; absent denotes an unsplit child.
      std::array<std::uint32_t, 8> children ;

      /// Optional coordinates; midpoint centers need no record.
      std::uint32_t centers ;

      /// Other retained construction of this parent; a lone construction links to itself.
      std::uint32_t alternate ;
      unsigned char directions ;
      bool active ;
    } ;

    struct Data {
      std::vector<Split> splits ;
      std::vector<HexCenters> centers ;
      std::uint32_t rootSplit = absent ;
    } ;

    std::unique_ptr<Data> data_ ;

    std::uint32_t splitId(Cell cell) const ;
    std::uint32_t findSplit(Cell cell, unsigned directions) const ;
    void refine(Cell cell, unsigned directions, const HexCenters &centers, JacobianCheckLimits limits) ;
    friend class HexCellMap ;

  public:
    HexPlan() = default ;

    HexPlan(const HexPlan &other) : data_(other.data_ ? std::make_unique<Data>(*other.data_) : nullptr) {}

    HexPlan &operator=(const HexPlan &other) {
      HexPlan copy(other) ;
      data_.swap(copy.data_) ;
      return *this ;
    }

    HexPlan(HexPlan &&) noexcept = default ;

    HexPlan &operator=(HexPlan &&) noexcept = default ;

    /// No accepted subdivision is stored. Coarsening retains stored subdivisions.
    bool empty() const { return !data_ ; }

    /// Reachable through the selected ancestor splits.
    bool active(Cell cell) const ;

    /// Valid retained cell ID, including dormant children.
    bool contains(Cell cell) const ;

    /// Active cell with no selected children.
    bool leaf(Cell cell) const ;

    /// A split is retained for this cell, including after coarsening.
    bool accepted(Cell cell) const { return splitId(cell) != absent ; }

    /// A specific pattern is retained for this cell, including unselected alternatives.
    bool accepted(Cell cell, unsigned directions) const ;

    Cell parent(Cell cell) const ;

    unsigned depth(Cell cell) const ;

    /// Active leaves in depth-first child order. IDs remain stable across coarsening and reload.
    std::vector<Cell> leaves() const ;

    /// Boxes in leaf order, within [0,extent) on each axis.
    std::vector<Box> leafBoxes() const ;

    Box rootBox() const { return {} ; }

    /// Follow one retained child from a box obtained through this plan's traversal.
    Box childBox(const Box &parent, unsigned ordinal) const ;

    /// Active leaf containing an integer point in the adjacency boxes.
    Cell findLeaf(const std::array<std::uint32_t, 3> &point) const ;

    std::size_t leafCount() const ;

    /// Minimum and maximum depths of the active leaves.
    std::pair<unsigned, unsigned> depthRange() const ;

    /// Currently selected retained children, including dormant ones.
    NodeRange children(Cell cell) const ;

    /// Selected retained pattern: zero for corners; otherwise X=1, Y=2, Z=4.
    unsigned directions(Cell cell) const ;

    HexCenters centers(Cell cell) const ;

    /// Certify the reference subdivision before appending. Existing subdivisions reuse their centers.
    /// The caller checks physical geometry and supplies agreed shared-face centers before this operation.
    /// Reactivation selects leaves; it does not restore their deeper selections.
    void refine(Cell cell, const HexCenters &centers = {}, JacobianCheckLimits limits = {}) ;

    /// Bisect the selected reference axes. Reusing a pattern restores its accepted child IDs.
    void refine(Cell cell, unsigned directions) ;

    /// Collapse a complete family of active leaves without discarding accepted constructions.
    void coarsen(Cell cell) ;

    /// Parent of an accepted split, in creation order.
    Cell splitParent(std::size_t index) const ;

    /// Retained constructions in creation order, including unselected alternatives.
    SplitInfo split(std::size_t index) const ;

    HexCenters splitCenters(std::size_t index) const ;

    /// Recreate a selected corner construction; directional splits use their axis mask.
    VertexVolumeSplit construction(Cell cell) const ;

    std::size_t splitCount() const { return data_ ? data_->splits.size() : 0 ; }

    std::size_t centerCount() const { return data_ ? data_->centers.size() : 0 ; }

    /// Live object and vector capacity, excluding allocator metadata and caller-owned source geometry.
    std::size_t storageBytes() const ;

    /// Explicit links and accepted centers only; the empty plan has an empty encoding.
    std::vector<unsigned char> encode() const ;

    static HexPlan decode(const std::vector<unsigned char> &bytes, std::size_t maxSplits = 1000000,
                          JacobianCheckLimits limits = {}) ;
  } ;

  /// Temporary evaluator borrowing an unchanged source map and plan; neither may be destroyed or edited during use.
  /// A descendant composes its accepted child placements with the original map, without refitting corners.
  class HexCellMap final : public GeometryMap {
    const GeometryMap &source_ ;
    const HexPlan &plan_ ;
    HexPlan::Cell cell_ ;
    std::vector<std::array<Point, 8>> placements_ ; ///< Non-midpoint corners from leaf to root.

  public:
    HexCellMap(const GeometryMap &source, const HexPlan &plan, HexPlan::Cell cell) ;

    Shape shape() const override { return Shape::hex ; }

    /// An affine corner source and midpoint-only ancestry give a constant Jacobian.
    bool affine() const ;

    /// Prepare fixed reference corners for repeated evaluations of this cell.
    void prepareSamples() ;

    MapValue evaluate(const Point &point) const override ;

    Point position(const Point &point) const override ;
  } ;

  /// Choose centers on one hex. Callers reconcile shared face choices before accepting a mesh-wide split.
  HexCenters hexCenters(const GeometryMap &geometry, CenterMethod method, MeasureOptions options = {}) ;

  /// Certify reference children; bound the physical Jacobian where possible, otherwise sample it.
  /// This does not perform neighbor agreement, balancing, or certify global injectivity.
  void refineHex(HexPlan &plan, const GeometryMap &source, HexPlan::Cell cell,
                 const HexCenters &centers, JacobianCheckLimits limits = {}) ;

  /// Validate physical children before accepting a midpoint directional split.
  void refineHex(HexPlan &plan, const GeometryMap &source, HexPlan::Cell cell,
                 unsigned directions, JacobianCheckLimits limits = {}) ;

  /// Choose centers only for new splits; reactivation keeps the accepted construction.
  void refineHex(HexPlan &plan, const GeometryMap &source, HexPlan::Cell cell,
                 CenterMethod method, MeasureOptions options = {}, JacobianCheckLimits limits = {}) ;

}
}

#endif
