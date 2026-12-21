// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#ifndef LOCI_FVMADAPT_CELL_H
#define LOCI_FVMADAPT_CELL_H

#include "mesh.h"
#include "corner_refinement.h"
#include "face_patch.h"
#include "parametric/planar_subdivision.h"
#include <variant>
#include <functional>
#include "spacing_source.h"

namespace Loci {
namespace FVMAdapt {

  /// Cell-local controls; neighbor policies and stopping conditions belong to the rules.
  struct CellRefinementOptions {
    CenterMethod center = CenterMethod::reference ;
    int levels = 1, extrusionAxis = -1 ;
    bool automatic = false ;
    double aspectRatio = 2, minEdgeLength = 0 ;
    PrismBase prismBase = PrismBase::triangles ;
  } ;

  /// A planar subdivision extended between two fixed planes along a physical axis.
  struct ExtrudedSubdivision {
    Shape shape ;
    std::vector<Point> corners ;
    int axis ;
    PlanarSubdivision planar ;
  } ;

  /// Original corner-cell geometry, with no subdivision or accepted split choices.
  struct ParametricSource {
    CellTopology topology ;
    std::vector<Point> corners ;
    HistoryLimits limits ;
  } ;

  /// Local cell operations used by the distributed rules; contains no MPI state.
  /// Each cell has one subdivision form; untouched cells retain only their source.
  class ParametricCell {
    /// Working geometry selected for a source cell; compact storage is chosen separately.
    enum class CellRepresentation { native, mappedCorner, boundary, extruded } ;

    /// Source geometry and split family resolved before constructing the cell.
    struct CellSelection {
      CellRepresentation representation ;
      bool facePatches ; ///< Source faces need piecewise maps and cannot use deferred corner geometry.

      bool corner() const {
        return representation == CellRepresentation::mappedCorner || representation == CellRepresentation::boundary ;
      }
    } ;

    using Subdivision = std::variant<AffineSubdivision, ExtrudedSubdivision, ParametricCorner, ParametricBoundary> ;
    std::shared_ptr<const ParametricSource> source_ ;
    std::unique_ptr<Subdivision> cell_ ;

    explicit ParametricCell(std::shared_ptr<const ParametricSource> source) : source_(std::move(source)) {}

    /// Choose the corner-cell form required by its source faces.
    static CellRepresentation cornerRepresentation(const CellTopology &topology, bool facePatches) ;

    /// Resolve split family, source-face representation and extrusion compatibility.
    static CellSelection select(
      const CellTopology &topology, const std::vector<Point> &corners, const std::string &family, int axis) ;

    /// Construct from a resolved selection, checking saved history and physical geometry.
    static ParametricCell make(const CellTopology &topology, const std::vector<Point> &corners,
        const ParametricRecord &record, HistoryLimits limits, const CellSelection &selection, int axis,
        const ParametricEdgeControls &controls) ;

    static ParametricCell original(const CellTopology &topology, const std::vector<Point> &corners,
        HistoryLimits limits, const CellSelection &selection) ;

    friend class ParametricCellData ;

    friend ParametricCell makeParametricCell(const CellTopology &topology, const std::vector<Point> &corners,
        const ParametricRecord &record, HistoryLimits limits, const std::string &family, int axis,
        const ParametricEdgeControls &controls) ;

  public:
    ParametricCell(AffineSubdivision cell) : cell_(std::make_unique<Subdivision>(std::move(cell))) {}

    ParametricCell(ExtrudedSubdivision cell) : cell_(std::make_unique<Subdivision>(std::move(cell))) {}

    ParametricCell(ParametricCorner cell) : cell_(std::make_unique<Subdivision>(std::move(cell))) {}

    ParametricCell(ParametricBoundary cell) : cell_(std::make_unique<Subdivision>(std::move(cell))) {}

    ParametricCell(const ParametricCell &) ;

    ParametricCell &operator=(const ParametricCell &) ;

    ParametricCell(ParametricCell &&) noexcept = default ;

    ParametricCell &operator=(ParametricCell &&) noexcept = default ;

    static ParametricCell original(const CellTopology &topology, const std::vector<Point> &corners, HistoryLimits limits) ;

    /// Deferred, unexpanded source state; null when a working subdivision exists.
    const ParametricSource *source() const { return source_.get() ; }

    /// Construct a working subdivision before editing an original cell.
    void expand() ;

    std::size_t leafCount() const ;

    std::vector<TreeNodeId> leafIds() const ;

    const HistoryLimits &limits() const ;

    const ParametricCorner *corner() const { return std::get_if<ParametricCorner>(cell_.get()) ; }

    const ParametricBoundary *boundary() const { return std::get_if<ParametricBoundary>(cell_.get()) ; }

    bool hasCornerGeometry() const { return corner() || boundary() ; }

    /// Shape-independent cell ancestry; untouched sources contain only node zero.
    std::uint64_t rootKey() const ;

    CellPath path(TreeNodeId) const ;

    TreeNodeId parent(TreeNodeId) const ;

    /// Selected children; empty after coarsening even when their records are retained.
    NodeRange children(TreeNodeId) const ;

    /// Reachable through the selected ancestor splits.
    bool active(TreeNodeId) const ;

    /// Active cell with no selected children.
    bool leaf(TreeNodeId) const ;

    /// Retained constructions, including dormant subdivisions.
    std::size_t splitCount() const ;

    TreeNodeId splitParent(std::size_t) const ;

    NodeRange splitChildren(std::size_t) const ;

    /// Shared-boundary operations used by corner output and grading.
    const CellTopology &cornerTopology() const ;

    const CornerCell &cornerCell(TreeNodeId) const ;

    /// Construction tables; mapped boundary cells store source-reference coordinates.
    const CornerBoundary &cornerGeometry() const ;

    CornerBoundary &cornerGeometry() ;

    /// Physical geometry, including the retained source map of a boundary-defined child.
    Point cornerPosition(BoundaryId vertex) const ;

    std::shared_ptr<const GeometryMap> cornerEdgeGeometry(BoundaryId edge) const ;

    std::shared_ptr<const GeometryMap> cornerFaceGeometry(BoundaryId face) const ;

    BoundaryId cornerFaceId(EntityId) const ;

    /// Accept shared boundary divisions; return whether the saved construction changed.
    bool mergeFace(EntityId face, const ParametricRecord &record) ;

    const AffineSubdivision *native() const { return std::get_if<AffineSubdivision>(cell_.get()) ; }

    const ExtrudedSubdivision *extruded() const { return std::get_if<ExtrudedSubdivision>(cell_.get()) ; }

    /// Standard-element history; unavailable for untouched or boundary-defined cells.
    const RefinementHistory &history() const ;

    void refine(TreeNodeId leaf, const SplitOperation &request, CenterMethod method) ;

    void refineIsotropic(TreeNodeId leaf, CenterMethod method, int axis) ;

    /// Choose eligible native cuts from leaf edge lengths, preserving the physical extrusion axis.
    std::optional<SplitOperation> automaticSplit(TreeNodeId leaf, int axis, double aspectRatio, double minEdgeLength,
                                                 PrismBase base = PrismBase::triangles) const ;

    /// Shortest own edge chord; protected-axis edges do not limit planar refinement.
    double shortestEdgeLength(TreeNodeId leaf, int axis) const ;

    /// Restrict native hex/prism balancing to X/Y/Z bits, preserving the extrusion axis.
    /// Zero or no eligible direction uses the full balancing split; other shapes stay isotropic.
    void refineForBalance(TreeNodeId leaf, CenterMethod method, int axis, unsigned directions,
                          PrismBase base = PrismBase::triangles) ;

    /// Select the parent of a complete leaf family, retaining its split for reuse.
    void coarsen(TreeNodeId parent) ;

    /// Undo a merge refused by balancing by selecting its previous accepted children.
    bool restoreSplit(TreeNodeId parent, const RefinementHistory &previous) ;

    bool restoreSplit(TreeNodeId parent, const ParametricCell &previous) ;

    void validate(int axis) const ;
  } ;

  /// Resolve edits without requiring a standard-element map for every child.
  ParametricRecord encodeParametricRequests(const ParametricCell &cell, const std::vector<ParametricLeafRequest> &requests) ;

  std::vector<ParametricLeafRequest> decodeParametricRequests(const ParametricRecord &record, const ParametricCell &cell) ;

  /// Tags: 0 keep, 1 refine, 2 coarsen a complete immediate family.
  ParametricRecord encodeParametricTags(const ParametricCell &cell, const std::vector<char> &tags) ;

  CenterMethod parametricCenterMethod(const std::string &name) ;

  FaceBalance parametricFaceBalance(const std::string &name) ;

  /// Active divided faces on both sides of an original face; unused saved cuts do not count.
  std::vector<FaceBalanceRequest> parametricDividedFaces(EntityId face, const CellTopology &leftTopology,
    const ParametricCell &leftCell,
      const CellTopology &rightTopology, const ParametricCell &rightCell, bool directions = false) ;

  /// Combine local face subdivisions with votes from original-cell neighbors.
  /// Optional output collects native leaf directions even when the face policy is none.
  std::vector<int> parametricFaceBalanceRequests(const CellTopology &topology, const ParametricCell &cell,
      const std::vector<FaceBalanceRequest> &shared, FaceBalance policy, std::map<int, unsigned> *directions = nullptr) ;

  ParametricCell decodeParametricCell(const ParametricRecord &record, HistoryLimits limits = {}) ;

  ParametricRecord encodeParametricCell(const ParametricCell &cell) ;

  /// Build or load a cell, verifying its original geometry and requested split family.
  ParametricCell makeParametricCell(const CellTopology &topology, const std::vector<Point> &corners,
      const ParametricRecord &record, HistoryLimits limits, const std::string &family, int axis,
      const ParametricEdgeControls &controls = {}) ;

  ParametricRecord initialParametricCell(const CellTopology &topology, const std::vector<Point> &corners,
      const ParametricRecord &record, HistoryLimits limits, const std::string &family, int axis,
      const ParametricEdgeControls &controls = {}) ;

  /// Output key within an original entity. local >= 0 indexes accepted corner or extruded points.
  /// Retained local IDs may have gaps; output node numbers are assigned separately.
  struct ParametricNodeKey {
    VertexKey reference ;
    int local = -1 ;

    bool operator<(const ParametricNodeKey &other) const ;

    bool operator==(const ParametricNodeKey &other) const ;
  } ;

  /// Polygon oriented from left to right; each cell index uses that side's current leaf list.
  /// A negative right index denotes an original boundary; patch identifies the retained surface.
  struct ParametricOutputFace {
    std::vector<ParametricNodeKey> vertices ;
    int left, right ;
    FacePatch patch{} ;
  } ;

  std::vector<int> parametricLocalRequests(const CellTopology &topology, const ParametricCell &cell,
      unsigned difference, NeighborGrading grading) ;

  /// Shared-face depth requests, optionally including divided faces and split directions.
  std::vector<FaceBalanceRequest> parametricFaceRequests(EntityId face, const CellTopology &leftTopology,
    const ParametricCell &leftCell,
      const CellTopology &rightTopology, const ParametricCell &rightCell, unsigned difference, NeighborGrading grading,
      bool divisions = false, bool directions = false) ;

  ParametricTrace parametricEdgeTrace(const CellTopology &topology, const ParametricCell &cell) ;

  std::vector<int> parametricVertexDepths(const CellTopology &topology, const ParametricCell &cell) ;

  std::vector<int> parametricVertexRequests(const CellTopology &topology, const ParametricCell &cell,
      const std::map<EntityId, int> &depths, unsigned difference) ;

  /// Recursive selection from own physical vertices and the shortest own edge; an empty selector makes no requests.
  struct GeometricRefinement {
    std::function<bool(const std::vector<Point> &, double)> select ;
    double minEdgeLength = 0 ; ///< Physical edge cutoff; isotropic splits require shortestEdge >= 2*minEdgeLength.
    static GeometricRefinement region(const std::function<bool(const Point &)> &contains, double minEdgeLength) ;

    /// Borrow a validated source list, which must outlive this selection.
    static GeometricRefinement sources(const std::vector<SpacingSource> &sources, double minEdgeLength) ;

    bool refine(ParametricCell &cell, CenterMethod method, int axis, bool automatic = false, double aspectRatio = 2,
                PrismBase base = PrismBase::triangles) const ;
  } ;

  /// Refine selected leaves and descendants to the edge cutoff; neighbor grading is separate.
  bool refineParametricRegion(ParametricCell &cell, const std::function<bool(const Point &)> &contains, double minEdgeLength,
      CenterMethod method, int axis, bool automatic = false, double aspectRatio = 2) ;

  /// Refine descendants using source spacing; cutoff may be zero to use only the source limits.
  bool refineParametricSources(ParametricCell &cell, const std::vector<SpacingSource> &sources, double minEdgeLength,
      CenterMethod method, int axis, bool automatic = false, double aspectRatio = 2) ;

  /// Own vertices in leaf order; excludes hanging vertices introduced by neighbors.
  std::vector<std::vector<ParametricNodeKey>> parametricLeafVertices(const CellTopology &topology, const ParametricCell &cell) ;

  /// Sorted interior nodes of an original edge from its accepted intervals.
  std::vector<ParametricNodeKey> parametricEdgeNodes(EntityId edge, const ParametricTrace &trace) ;

  std::vector<ParametricNodeKey> parametricCellNodes(const CellTopology &topology, const ParametricCell &cell) ;

  /// Original-face nodes, optionally with physical positions in the same order.
  std::vector<ParametricNodeKey> parametricFaceNodes(EntityId face, const CellTopology &leftTopology,
    const ParametricCell &leftCell,
      const CellTopology *right = nullptr, const ParametricCell *rightCell = nullptr, std::vector<Point> *positions = nullptr) ;

  /// Interior polygons, optionally with retained-surface identity and physical area.
  std::vector<ParametricOutputFace> parametricCellFaces(const CellTopology &topology, const ParametricCell &cell,
      const std::vector<ParametricNodeKey> &boundaryNodes, bool patches = false) ;

  std::vector<ParametricOutputFace> parametricFacePieces(EntityId face, const CellTopology &leftTopology,
    const ParametricCell &leftCell,
      const std::vector<ParametricNodeKey> &edgeNodes,
      const CellTopology *right = nullptr, const ParametricCell *rightCell = nullptr,
      bool patches = false) ;

  /// Native patches in face-row order, locating each distinct source point once.
  std::vector<FacePatch> parametricNativeFacePatches(const std::vector<VertexKey> &nodes,
      const std::vector<std::vector<int>> &faces, const CellTopology &topology,
      const AffineSubdivision &cell, const EntityId *originalFace = nullptr) ;

  /// Evaluate native patches directly on the unchanged original geometry.
  std::vector<FacePatch> parametricNativeFacePatches(const std::vector<VertexKey> &nodes,
      const std::vector<std::vector<int>> &faces, const CellTopology &topology,
      std::shared_ptr<const GeometryMap> geometry, const EntityId *originalFace = nullptr) ;

  /// Populate retained-surface identity and area on existing native face polygons.
  void parametricNativeFacePatches(std::vector<ParametricOutputFace> &faces, const CellTopology &topology,
      const AffineSubdivision &cell, const EntityId *originalFace = nullptr) ;

  /// Physical positions in the supplied original-cell-owned output-key order.
  std::vector<Point> parametricCellPositions(const ParametricCell &cell, const std::vector<ParametricNodeKey> &nodes) ;

  /// Accepted source-face divisions; no geometry maps. Empty for other split families.
  ParametricRecord parametricFacePlan(EntityId face, const ParametricCell &cell) ;

  /// Positions for original-face-owned nodes, in parametricFaceNodes order.
  std::vector<Point> parametricFacePositions(EntityId face, const CellTopology &leftTopology, const ParametricCell &leftCell,
      const CellTopology *right = nullptr, const ParametricCell *rightCell = nullptr) ;

  /// Immediate old leaf indices contributing to each new leaf; complete sibling merges are supported.
  std::vector<std::vector<int>> parametricCellDonors(const RefinementHistory &oldHistory, const RefinementHistory &newHistory) ;

  std::vector<std::vector<int>> parametricCellDonors(const ParametricCell &oldCell, const ParametricCell &newCell) ;

}
}

#endif
