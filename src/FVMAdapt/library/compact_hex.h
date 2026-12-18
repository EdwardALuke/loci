// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#ifndef LOCI_FVMADAPT_COMPACT_HEX_H
#define LOCI_FVMADAPT_COMPACT_HEX_H

#include <FVMAdapt/cell.h>
#include <FVMAdapt/parametric/face_plan.h>
#include <FVMAdapt/parametric/hex_plan.h>

#include <array>
#include <cstdint>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>

namespace Loci {
namespace FVMAdapt {
  struct GeometricRefinement ;
  struct NativeFaceData ;

  /// Distinct node keys and face rows [left leaf, right leaf, node indices...].
  struct CompactHexOutput {
    std::vector<ParametricNodeKey> nodes ;
    std::vector<std::vector<int>> faces ;
    std::vector<FacePatch> patches ;

    /// Optional patch failures are returned for the caller's history validation.
    std::string patchError ;
  } ;

  namespace detail {
    /// Corner permutations for the four rotations and four reflections of a quad.
    inline unsigned quadCorner(unsigned orientation, unsigned index) {
      static const auto order = [] {
        std::array<std::array<unsigned, 4>, 8> result{} ;
        for(unsigned o = 0; o < 8; ++o)
          for(unsigned i = 0; i < 4; ++i) result[o][i] = orientedVertex(Shape::quad, o, i) ;
        return result ;
      }() ;
      return order.at(orientation).at(index) ;
    }

    /// Match a local quad to the vertex order of its shared face.
    inline unsigned quadOrientation(const std::array<unsigned, 4> &local, const std::array<unsigned, 4> &canonical) {
      for(unsigned o = 0; o < 8; ++o) {
        unsigned v = 0 ;
        while(v < 4 && local[v] == canonical[quadCorner(o, v)]) ++v ;
        if(v == 4) return o ;
      }
      throw std::invalid_argument("hex face vertex orders disagree") ;
    }

    constexpr unsigned absent = std::numeric_limits<unsigned>::max() ;

    /// Integer coordinates on an original edge allow 31 successive bisections.
    constexpr std::uint32_t edgeExtent = std::uint32_t{1} << 31 ;

    /// A midpoint's reduced denominator must be a power of two.
    inline std::uint32_t edgePosition(const Fraction &target) {
      const auto numerator = target.numerator(), denominator = target.denominator() ;
      if(numerator <= 0 || numerator >= denominator)
        throw std::invalid_argument("original edge point is outside its edge") ;
      if(denominator > edgeExtent || (denominator & (denominator-1)) != 0)
        throw std::invalid_argument("corner edge point exceeds supported depth") ;
      return numerator.convert_to<std::uint32_t>()*(edgeExtent/denominator.convert_to<std::uint32_t>()) ;
    }

    /// Name edge midpoints in original vertex order. The children of n/d lie at (2n ± 1)/(2d).
    template<class Edge> void assignEdgeKeys(const std::vector<Edge> &edges, std::vector<ParametricNodeKey> &keys,
        unsigned id, unsigned start, EntityId owner, const Fraction::Integer &n = 1, const Fraction::Integer &d = 2) {
      const auto &edge = edges[id] ;
      if(edge.middle == absent) return ;
      keys[edge.middle] = {{EntityKind::edge, owner, {{Fraction(n, d), 0, 0}}}, -1} ;

      const bool reverse = edge.vertices[0] != start ;
      const auto first = edge.children[reverse ? 1 : 0], second = edge.children[reverse ? 0 : 1] ;
      if(edges[first].middle != absent)
        assignEdgeKeys(edges, keys, first, start, owner, 2*n-1, 2*d) ;
      if(edges[second].middle != absent)
        assignEdgeKeys(edges, keys, second, edge.middle, owner, 2*n+1, 2*d) ;
    }

    /// Include this midpoint and its ancestors in the output polygons.
    template<class Edge> void activateEdge(std::vector<Edge> &edges, unsigned id) {
      while(id != absent) {
        edges[id].active = true ;
        id = edges[id].parent ;
      }
    }

    /// Include edge points required by neighboring cells.
    template<class Edge> void activateRequiredEdges(std::vector<Edge> &edges,
        const std::vector<ParametricNodeKey> &keys, const std::vector<ParametricNodeKey> &required) {
      if(required.empty()) return ;
      const std::set<ParametricNodeKey> needed(required.begin(), required.end()) ;
      for(unsigned e = 0; e < edges.size(); ++e)
        if(edges[e].middle != absent && needed.count(keys[edges[e].middle]))
          activateEdge(edges, e) ;
    }

    /// Each face piece touches at most one active leaf per side.
    struct FaceCoverage {
      struct Side {
        int leaf ;
        bool reverse ;
        bool right = false ;
      } ;

      std::array<Side, 2> sides{} ;
      unsigned count = 0 ;

      void add(Side side) {
        if(count == sides.size()) throw std::invalid_argument("hex face has too many incident cells") ;
        sides[count++] = side ;
      }

      /// A coarser neighbor covers every child of this face.
      void inherit(const FaceCoverage &parent) {
        for(unsigned i = 0; i < parent.count; ++i) add(parent.sides[i]) ;
      }

      const Side &operator[](unsigned i) const { return sides[i] ; }
    } ;

    /// Map a quad child point into its parent's reference coordinates.
    Point parentQuadPoint(unsigned corner, const Point &center, const Point &point) ;

    /// Physical positions in the shared quad's own vertex order.
    struct QuadSamples {
      std::array<Point, 4> corners ;
      Point center ;

      QuadSamples() = default ;

      template<class Position> explicit QuadSamples(const Position &position) {
        const auto &quad = referenceElement(Shape::quad) ;
        for(unsigned v = 0; v < 4; ++v) corners[v] = position(quad.vertices[v]) ;
        center = position(Point{{.5, .5, 0}}) ;
      }
    } ;

    /// A certified map needs only a numerical check at the center.
    GeometryQuality sampleHex(const HexCellMap &map, bool centerOnly) ;

    /// Compare independent vertex and face positions with one evaluation of each hex corner.
    class HexBoundaryCheck {
      const HexCellMap &map ;
      std::array<Point, 8> corners ;
      double extent ;

    public:
      explicit HexBoundaryCheck(const HexCellMap &cell) ;

      void checkVertex(unsigned vertex, const Point &point) const ;

      /// Samples for an interior face defined by this cell in its own vertex order.
      QuadSamples faceSamples(unsigned face) const ;

      void checkFace(unsigned face, unsigned orientation, const QuadSamples &samples) const ;
    } ;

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

    /// Use the full sample grid when coordinate products approach the limits of double precision.
    bool normalScale() const ;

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
