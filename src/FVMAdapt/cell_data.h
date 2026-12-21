// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#ifndef LOCI_FVMADAPT_CELL_DATA_H
#define LOCI_FVMADAPT_CELL_DATA_H

#include <Loci.h>
#include <FVMAdapt/defines.h>
#include <FVMAdapt/cell.h>
#include <FVMAdapt/quality.h>
#include <functional>
#include <memory>
#include <optional>

namespace Loci {
namespace FVMAdapt {
  inline std::ostream &operator<<(std::ostream &out, const FaceBalanceRequest &r) {
    return out << r.root << ' ' << r.leaf << ' ' << r.face << ' ' << r.directions ;
  }

  inline std::istream &operator>>(std::istream &in, FaceBalanceRequest &r) {
    return in >> r.root >> r.leaf >> r.face >> r.directions ;
  }

  class HexPlan ;

  /// Entity kind, original ID, three numerator/denominator pairs and a local ID.
  using NodeRecord = Loci::Array<int, 9> ;
  using NodeRecords = std::vector<NodeRecord> ;

  /// Pack node keys in ownership order for Loci stores.
  NodeRecords encodeParametricNodeKeys(const std::vector<ParametricNodeKey> &keys) ;

  std::vector<ParametricNodeKey> decodeParametricNodeKeys(const NodeRecords &record) ;

  /// Unique node records and face rows [left leaf, right leaf, node indices...].
  struct IndexedFaces {
    NodeRecords nodes ;
    Loci::FineFaces faces ;
  } ;

  /// Faces of one original cell or face, with positions in owned-node order.
  struct MeshOutput {
    IndexedFaces mesh ;
    NodeRecords ownedNodes ;
    std::vector<Point> positions ;
    std::vector<FacePatch> patches ;
    std::string patchError ; ///< Patch failure leaves the mesh output available.
  } ;

  /// Shared-face requests and native divisions from the same candidate cells.
  struct SharedFaceQueries {
    std::vector<FaceBalanceRequest> requests ;

    /// Encoded rectangles or reference polygons, valid for this adaptation only.
    /// Empty when the neighboring split families do not use native divisions.
    Loci::FineFaces divisions ;
  } ;

  /// Index face vertices without changing face order or loop orientation.
  IndexedFaces indexOutputFaces(const std::vector<ParametricOutputFace> &faces) ;

  /// Select one original entity's node records, preserving their order.
  NodeRecords ownedOutputNodes(const NodeRecords &nodes, EntityKind kind, EntityId owner) ;

  /// Output numbers from sorted owner records, borrowed unchanged for this object's lifetime.
  class ParametricNodeNumbers {
    struct Owner {
      const NodeRecords *record ;
      int offset ; ///< Output number of the first owned row.
      bool local ; ///< Every row uses a retained local ID rather than reference coordinates.
    } ;

    std::vector<Owner> owners_ ;

    /// Look up a validated nine-integer node row.
    int find(const NodeRecord &row) const ;

  public:
    void add(const NodeRecords &record, int offset) ;

    int at(const ParametricNodeKey &key) const ;

    /// Number encoded nodes directly; original vertices retain their input IDs.
    std::vector<int> number(const NodeRecords &nodes) const ;
  } ;

  /// Parsed controls shared by every cell in one adaptation query.
  struct AdaptationControls {
    CellRefinementOptions refinement ;
    NeighborGrading grading = NeighborGrading::vertices ;
    FaceBalance faceBalance = FaceBalance::none ;
    int levelDifference = 1, maxRounds = 32 ;
    bool directionalBalance = false ;
    MeshQualityOptions quality ;
  } ;

  /// Face records borrowed for the duration of a cell edit.
  struct IncomingFacePlan {
    EntityId face ;
    std::reference_wrapper<const ParametricRecord> record ;
  } ;

  using IncomingFacePlans = std::vector<IncomingFacePlan> ;

  /// Immutable cell geometry and history shared by rules; edits return a new value.
  /// Copies share storage. Coarsening retains split choices for later reactivation.
  class ParametricCellData {
    struct Data ;
    std::shared_ptr<const Data> data_ ;
    friend class ParametricCellDataConverter ;

    /// Edit a compact hex; nullopt when the request needs a general construction.
    /// Requests name this state's cells; incoming face plans are borrowed for this call and merged before cell edits.
    /// Geometric selection then refines descendants to its cutoff. changed is true only when the candidate differs.
    std::optional<ParametricCellData> tryEditCompactHex(const std::vector<ParametricLeafRequest> &requests,
        const CellRefinementOptions &options, const IncomingFacePlans &incoming = {},
        bool *changed = nullptr, const GeometricRefinement *selection = nullptr) const ;

    /// Compact plan, or an empty plan for an original hex; null for other representations.
    const HexPlan *hexPlan() const ;

    /// Native midpoint hex stored as source geometry and a compact plan.
    bool nativeHex() const ;

    /// Compact hex using the corner split.
    bool cornerHex() const ;

  public:
    // Accepted state and temporary working geometry.
    ParametricCellData() = default ;

    /// False when source initialization left this cell empty.
    bool initialized() const { return bool(data_) ; }

    /// Validate received state with the current limits; workingCell() reports a failed receive.
    ParametricCellData(ParametricRecord record, int maxDepth, int maxNodes) ;

    /// Retain accepted state; hex working geometry is reduced to compact plans.
    explicit ParametricCellData(ParametricCell cell) ;

    /// Original corner cells retain source geometry and an empty saved history.
    static ParametricCellData initial(const CellTopology &topology, const std::vector<Point> &corners,
      const ParametricRecord &record,
        int maxDepth, int maxNodes, const std::string &family, int axis, const ParametricEdgeControls &controls = {}) ;

    /// Accepted source curves in canonical edge order; straight edges have empty rows.
    ParametricEdgeControls sourceEdgeControls(const CellTopology &topology) const ;

    /// Share the original connectivity, decoding the mesh record only for cells that omit it.
    std::shared_ptr<const CellTopology> sourceTopology(const std::vector<int> &record) const ;

    /// Read-only working geometry; each compact-cell call allocates a temporary expansion.
    /// Other cells share accepted storage. The returned handle owns either lifetime.
    std::shared_ptr<const ParametricCell> workingCell() const ;

    /// An independent working cell for an edit.
    ParametricCell workingCopy() const ;

    // Candidate edits preserve the accepted state on failure.
    /// Resolve persistent requests against this cell's accepted history.
    std::vector<ParametricLeafRequest> decodeRequests(const ParametricRecord &record) const ;

    /// Merge shared faces and apply requests atomically; failures preserve this state.
    ParametricCellData applyRequests(const ParametricRecord &record, const CellRefinementOptions &options,
        const IncomingFacePlans &incoming = {}, const GeometricRefinement &selection = {}) const ;

    /// Refine required leaf indices, restoring previous splits when coarsening was refused.
    /// changed reports whether the candidate differs; neighbor votes are supplied by the rules.
    ParametricCellData balance(const std::set<int> &required, const std::map<int, unsigned> &directions,
        const ParametricCellData &previous, CenterMethod method, int axis, const IncomingFacePlans &incoming, bool &changed,
        PrismBase base = PrismBase::triangles) const ;

    /// Tags 0/1/2 keep, refine or request complete-family coarsening in active leaf order.
    ParametricRecord tagRequests(const std::vector<char> &tags) const ;

    /// Refine if any own vertex is tagged 1; coarsen only if all are tagged 2.
    ParametricRecord nodeTagRequests(const std::vector<int> &topology, const std::map<ParametricNodeKey, char> &tags) const ;

    // Read accepted state without expanding compact geometry where possible.
    std::size_t leafCount() const ;

    std::vector<int> leafDepths() const ;

    /// Active child-ordinal paths in output leaf order, without expanding compact hex geometry.
    std::vector<CellPath> leafPaths() const ;

    /// Longest leaf edge chord in 3D and XY; ignores neighboring edge subdivisions.
    std::vector<std::array<double, 2>> edgeLengths() const ;

    ParametricRecord facePlan(EntityId face) const ;

    /// False when incoming divisions are empty or identical to the retained face plan.
    /// Other records still need merging and validation against the shared boundary.
    bool needsFaceMerge(EntityId face, const ParametricRecord &incoming) const ;

    /// Local grading, edge intervals and optional original-vertex contacts from one candidate.
    LocalCellQueries localQueries(const CellTopology &topology, unsigned difference, NeighborGrading grading, int axis) const ;

    /// Read accepted topology directly for hexes; other split families use their existing queries.
    std::vector<int> localRequests(const CellTopology &topology, unsigned difference, NeighborGrading grading, int axis) const ;

    ParametricTrace edgeTrace(const CellTopology &topology) const ;

    std::vector<int> vertexDepths(const CellTopology &topology) const ;

    std::vector<int> vertexRequests(
      const CellTopology &topology, const std::map<EntityId, int> &depths, unsigned difference) const ;

    /// Shared depth and optional divided-face requests from the accepted neighbors.
    std::vector<FaceBalanceRequest> faceRequests(EntityId face, const CellTopology &leftTopology,
      const ParametricCellData &rightCell,
        const CellTopology &rightTopology, unsigned difference, NeighborGrading grading,
        bool divisions = false, bool directions = false) const ;

    /// Retain native shared-face divisions alongside their grading requests.
    SharedFaceQueries faceQueries(EntityId face, const CellTopology &leftTopology, const ParametricCellData &rightCell,
        const CellTopology &rightTopology, unsigned difference, NeighborGrading grading,
        bool divisions = false, bool directions = false) const ;

    /// Active divided-face queries; compact hexes read split topology without physical geometry.
    std::vector<FaceBalanceRequest> dividedFaces(EntityId face, const CellTopology &leftTopology,
      const ParametricCellData &rightCell,
        const CellTopology &rightTopology, bool directions = false) const ;

    std::vector<int> faceBalanceRequests(const CellTopology &topology, const std::vector<FaceBalanceRequest> &shared,
      FaceBalance policy,
        std::map<int, unsigned> *directions = nullptr) const ;

    std::vector<std::vector<int>> donorsFrom(const ParametricCellData &previous) const ;

    /// Output uses encoded source topology; compact hexes use their retained topology.
    /// Cell-interior nodes, optionally with positions in the same order.
    std::vector<ParametricNodeKey> cellNodes(const std::vector<int> &topology, std::vector<Point> *positions = nullptr) const ;

    std::vector<Point> cellPositions(const std::vector<ParametricNodeKey> &nodes) const ;

    std::vector<ParametricOutputFace> cellFaces(
      const std::vector<int> &topology, const std::vector<ParametricNodeKey> &requiredNodes) const ;

    /// Original-face nodes, optionally with positions in the same order; compact hex pairs read accepted plans directly.
    std::vector<ParametricNodeKey> faceNodes(EntityId face, const std::vector<int> &topology,
      const ParametricCellData *right = nullptr,
        const std::vector<int> *rightTopology = nullptr, std::vector<Point> *positions = nullptr) const ;

    std::vector<Point> facePositions(EntityId face, const std::vector<int> &topology, const ParametricCellData *right = nullptr,
        const std::vector<int> *rightTopology = nullptr) const ;

    std::vector<ParametricOutputFace> facePieces(EntityId face, const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &requiredNodes,
        const ParametricCellData *right = nullptr, const std::vector<int> *rightTopology = nullptr) const ;

    /// Retained face patches in the same order as cellFaces() and facePieces().
    std::vector<FacePatch> cellPatches(const std::vector<int> &topology) const ;

    std::vector<FacePatch> facePatches(EntityId face, const std::vector<int> &topology,
      const ParametricCellData *right = nullptr,
        const std::vector<int> *rightTopology = nullptr) const ;

    /// True for retained native subdivisions, without expanding other cell forms.
    bool nativeOutput() const ;

    /// Data from the other side of a shared face after balancing.
    struct FaceNeighbor {
      const ParametricCellData &cell ;
      const std::vector<int> &topology ;
      const Loci::FineFaces &divisions ;
    } ;

    /// Construct the internal faces, owned nodes and optional face history together.
    MeshOutput cellOutput(EntityId cell, const std::vector<int> &topology,
        const std::vector<ParametricNodeKey> &boundary, bool recordPatches) const ;

    /// Omit the neighbor for a boundary face.
    MeshOutput faceOutput(EntityId face, const std::vector<int> &topology,
        const std::vector<ParametricNodeKey> &edges, bool recordPatches, const FaceNeighbor *neighbor = nullptr) const ;

    /// Native interior output, optionally with owned-node positions in node-record order.
    IndexedFaces indexedCellFaces(const std::vector<int> &topology, const std::vector<ParametricNodeKey> &requiredNodes,
        std::vector<Point> *ownedPositions = nullptr) const ;

    /// Native shared-face output, optionally with owned-node positions in node-record order.
    IndexedFaces indexedFacePieces(EntityId face, const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &requiredNodes,
        const ParametricCellData *right = nullptr, const std::vector<int> *rightTopology = nullptr,
        std::vector<Point> *ownedPositions = nullptr) const ;

    /// Complete retained native interior-face divisions without rebuilding their covers.
    IndexedFaces indexedFacePieces(EntityId face, const std::vector<int> &topology,
      const std::vector<ParametricNodeKey> &requiredNodes,
        const Loci::FineFaces &divisions, const ParametricCellData &right, const std::vector<int> &rightTopology,
        std::vector<Point> *ownedPositions = nullptr) const ;

    /// Evaluate supplied canonical node records on the native root map.
    std::vector<Point> nativePositions(const std::vector<int> &topology, const NodeRecords &nodes) const ;

    /// Describe indexed native faces without reconstructing their connectivity.
    std::vector<FacePatch> nativePatches(const std::vector<int> &topology, const NodeRecords &nodes,
        const Loci::FineFaces &faces, const EntityId *originalFace = nullptr) const ;

    bool compactHex() const ;

    // Serialization retains accepted constructions, not temporary expanded views.
    /// Accepted history bytes; empty for an untouched corner cell.
    ParametricRecord record() const ;

    int maxDepth() const ;

    int maxNodes() const ;
  } ;

  /// Loci transport of accepted history; invalid receives remain errors until collective checking.
  class ParametricCellDataConverter {
    ParametricCellData &value_ ;
    ParametricRecord record_ ;

    void encode() ;

  public:
    explicit ParametricCellDataConverter(ParametricCellData &value) ;

    int getSize() const ;

    void getState(unsigned char *buffer, int &size) const ;

    void setState(const unsigned char *buffer, int size) ;
  } ;

  std::ostream &operator<<(std::ostream &, const ParametricCellData &) ;

  std::istream &operator>>(std::istream &, ParametricCellData &) ;
}

  template<> struct data_schema_traits<FVMAdapt::FaceBalanceRequest> {
    typedef IDENTITY_CONVERTER Schema_Converter ;

    static DatatypeP get_type() {
      CompoundDatatypeP ct = CompoundFactory(FVMAdapt::FaceBalanceRequest()) ;
      LOCI_INSERT_TYPE(ct, FVMAdapt::FaceBalanceRequest, root) ;
      LOCI_INSERT_TYPE(ct, FVMAdapt::FaceBalanceRequest, leaf) ;
      LOCI_INSERT_TYPE(ct, FVMAdapt::FaceBalanceRequest, face) ;
      LOCI_INSERT_TYPE(ct, FVMAdapt::FaceBalanceRequest, directions) ;
      return DatatypeP(ct) ;
    }
  } ;

  template<> struct data_schema_traits<FVMAdapt::ParametricCellData> {
    typedef USER_DEFINED_CONVERTER Schema_Converter ;
    typedef unsigned char Converter_Base_Type ;
    typedef FVMAdapt::ParametricCellDataConverter Converter_Type ;
  } ;
}

#endif
