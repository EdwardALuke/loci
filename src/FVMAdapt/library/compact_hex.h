// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#ifndef LOCI_FVMADAPT_COMPACT_HEX_H
#define LOCI_FVMADAPT_COMPACT_HEX_H

#include <FVMAdapt/corner_refinement.h>
#include <FVMAdapt/parametric/face_plan.h>
#include <FVMAdapt/parametric/hex_plan.h>

#include <string>

namespace Loci {
namespace FVMAdapt {
  struct GeometricRefinement ;
  struct CellRefinementOptions ;
  struct NativeFaceData ;
  class ParametricCell ;

  /// Distinct node keys and face rows [left leaf, right leaf, node indices...].
  struct CompactHexOutput {
    std::vector<ParametricNodeKey> nodes ;
    std::vector<std::vector<int>> faces ;
    std::vector<FacePatch> patches ;

    /// Optional patch failures are returned for the caller's history validation.
    std::string patchError ;
  } ;

  namespace detail {
    /// Index used temporary vertices in canonical key order.
    CompactHexOutput indexHexFaces(const std::vector<ParametricNodeKey> &keys, std::vector<std::vector<int>> faces) ;

    /// Expand indexed rows for callers that require per-face node keys.
    std::vector<ParametricOutputFace> hexOutputFaces(CompactHexOutput output) ;
  }

  /// Hex source, compact cell plan and accepted corner-face choices.
  /// Working geometry is constructed locally and never retained here.
  struct CompactHexCell {
    struct InteriorFace {
      std::uint32_t split ;
      unsigned face ;
      FacePlan plan ;
    } ;

    CellTopology topology ;
    std::vector<Point> corners ;

    /// Curved source geometry; null retains the inexpensive corner-only source.
    std::shared_ptr<const CubicHexMap> cubic ;
    HistoryLimits limits ;
    std::uint64_t geometryRevision = 0 ;
    HexPlan plan ;
    std::array<FacePlan, 6> faces ;

    /// Only divided interior faces need records; ordinals follow child-face order.
    std::vector<InteriorFace> interior ;

    explicit CompactHexCell(const ParametricCorner &cell) ;

    /// Unsplit hex from validated source topology and coordinates.
    CompactHexCell(CellTopology topology, std::vector<Point> corners, HistoryLimits limits,
        std::shared_ptr<const CubicHexMap> cubic = {}, bool native = false) ;

    bool nativeCell() const { return native_ ; }

    /// Compact canonical midpoint tensor histories; other accepted constructions remain general.
    static std::optional<CompactHexCell> fromNative(const CellTopology &topology, const std::vector<Point> &corners,
        const AffineSubdivision &cell) ;

    /// Temporary source evaluator; curved sources retain their shared edge maps.
    std::shared_ptr<const GeometryMap> sourceMap() const ;

    /// Original face geometry in canonical face coordinates.
    std::shared_ptr<const GeometryMap> faceMap(unsigned face) const ;

    /// Merge borrowed face plans, then apply decoded requests to a private candidate; return whether it changed.
    /// Geometric selection follows explicit requests; failure may leave the candidate partially edited.
    bool edit(const std::vector<ParametricLeafRequest> &requests, int levels, CenterMethod method,
      const std::array<const FacePlan *, 6> &incoming,
        const GeometricRefinement *selection, double minEdgeLength = 0) ;

    bool editNative(const std::vector<ParametricLeafRequest> &requests, const CellRefinementOptions &options,
        const GeometricRefinement *selection) ;

    /// Allowed reference directions; verify that active leaves span any protected extrusion axis.
    unsigned nativeDirections(int axis) const ;

    /// Build temporary geometry within the working-history allocation limits.
    ParametricCell expand() const ;

    ParametricRecord record() const ;

    static bool saved(const ParametricRecord &record) ;

    /// Check bounded plans, shared choices and physical geometry without expanding the cell.
    static CompactHexCell decode(const ParametricRecord &record, HistoryLimits limits) ;

    /// Grading queries use only the split topology; no physical geometry is built.
    std::vector<int> localRequests(unsigned difference, NeighborGrading grading) const ;

    ParametricTrace edgeTrace() const ;

    std::vector<int> vertexDepths() const ;

    std::vector<int> vertexRequests(const std::map<EntityId, int> &depths, unsigned difference) const ;

    /// Active leaf coverage in canonical face coordinates; boxes describe adjacency only.
    struct FaceLeaf {
      std::array<std::uint32_t, 2> lower ;
      std::uint32_t width ;
      int leaf ; ///< Current output ordinal, not a retained plan-node ID.
    } ;

    std::vector<FaceLeaf> faceLeaves(EntityId face) const ;

    /// Build interior output once. Positions follow the cell-owned nodes in the node table.
    CompactHexOutput cellOutput(const std::vector<ParametricNodeKey> &required,
        std::vector<Point> *positions = nullptr, bool recordPatches = false) const ;

    /// Build shared output once. Positions follow the face-owned nodes in the node table.
    CompactHexOutput faceOutput(EntityId face, const std::vector<ParametricNodeKey> &required,
        const CompactHexCell *right = nullptr, std::vector<Point> *positions = nullptr, bool recordPatches = false) const ;

    /// Cell-interior nodes, optionally with positions in the same order, from accepted connectivity.
    std::vector<ParametricNodeKey> cellNodes(std::vector<Point> *positions = nullptr) const ;

    std::vector<Point> cellPositions(const std::vector<ParametricNodeKey> &nodes) const ;

    std::vector<ParametricOutputFace> cellFaces(const std::vector<ParametricNodeKey> &required) const ;

    /// Interior patches in output-face order, without expanding accepted cell geometry.
    std::vector<FacePatch> cellPatches() const ;

    /// Original-face nodes, optionally with positions in the same order, without expanding cell geometry.
    std::vector<ParametricNodeKey> faceNodes(EntityId face, const CompactHexCell *right = nullptr,
        std::vector<Point> *positions = nullptr) const ;

    std::vector<Point> facePositions(EntityId face, const CompactHexCell *right = nullptr) const ;

    std::vector<ParametricOutputFace> facePieces(EntityId face, const std::vector<ParametricNodeKey> &required,
        const CompactHexCell *right = nullptr) const ;

    /// Original-face patches from the incident cells' agreed face divisions.
    std::vector<FacePatch> facePatches(EntityId face, const CompactHexCell *right = nullptr) const ;

    NativeFaceData nativeFaceData(EntityId face) const ;

    /// Active boundary rectangles in canonical original-face coordinates.
    std::vector<GridRectangle> nativeFaceRectangles(EntityId face) const ;

    IndexedMeshFaces nativeCellFaces(const std::vector<VertexKey> &boundaryNodes) const ;

    std::vector<FaceBalanceRequest> nativeDividedFaces(bool directions = false) const ;

    std::vector<FaceBalanceRequest> nativeFaceRequests(EntityId face, const CompactHexCell &right,
        unsigned difference, NeighborGrading grading, bool divisions, bool directions,
        std::vector<GridRectangle> *matchedFaces = nullptr) const ;

  private:
    bool native_ = false ;

    ParametricCorner expandCorner() const ;

    AffineSubdivision expandNative() const ;

    void validate() const ;
  } ;

  /// Midpoint tensor directions, zero for no cuts, or no value for another construction.
  std::optional<unsigned> nativeSplitDirections(const SplitOperation &request) ;

  /// Resolve persistent requests against accepted hex constructions without expanding geometry.
  std::vector<ParametricLeafRequest> hexRequests(const ParametricRecord &record, const HexPlan &plan, EntityId root,
      const HistoryLimits &limits, std::uint64_t revision = 0) ;

  /// Cell tags to persistent requests using active leaves and accepted reference constructions.
  ParametricRecord hexTagRequests(const HexPlan &plan, EntityId root, const HistoryLimits &limits,
      const std::vector<char> &tags, std::uint64_t revision = 0) ;

  std::vector<FaceBalanceRequest> hexFaceRequests(EntityId face, const CellTopology &leftTopology, const HexPlan &leftPlan,
      const CellTopology &rightTopology, const HexPlan &rightPlan, unsigned difference, NeighborGrading grading) ;

  std::vector<FaceBalanceRequest> hexDividedFaces(const CellTopology &topology, const HexPlan &plan) ;

  std::vector<FaceBalanceRequest> hexDividedFaces(EntityId face, const CellTopology &leftTopology, const HexPlan &leftPlan,
      const CellTopology &rightTopology, const HexPlan &rightPlan) ;

  /// Old leaf indices for each new leaf; compare accepted centers along shared ancestry.
  std::vector<std::vector<int>> hexCellDonors(const HexPlan &oldPlan, const HexPlan &newPlan) ;
}
}

#endif
