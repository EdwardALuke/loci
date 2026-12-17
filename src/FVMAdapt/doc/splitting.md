# FVMAdapt Geometric Splitting Reference {#fvmadapt_geometric_splitting}

Refinement divides a cell in local coordinates. Its geometry map places the
new points in physical space. Both neighbors use the same shared-face divisions
and accepted centers.

The figures use idealized reference shapes to expose topology. They do not
imply that physical mesh cells are regular or orthogonal. Local directions need
not align with physical axes.

By default (`-mode 0`), `marker` and `refine` choose split directions from
edge lengths on hexes and prisms. Other cells split around their vertices.

A prism can split along its height into two prisms. Joining the edge
midpoints to the center of each triangular end gives three hexes. Doing
both gives six hexes. Later cuts keep the two base directions together.

The isotropic construction (`-mode 2`) creates one child around each original
vertex. This is the `corner` split family.

## Isotropic Face Splitting

The usual isotropic construction splits an n-edge face into n quadrilateral
children:

1. Split each boundary edge at its midpoint.
2. Create one face-center node.
3. Connect the face center to every edge midpoint.
4. Each original vertex forms one quadrilateral child face with the two
   adjacent edge midpoints and the face center.

### Triangle Face

<img src="figures/faces/triangle/triangle_face_isotropic_split.svg"
     alt="Triangle face split into three quadrilateral child faces"
     width="300">

The parent has three edges, so the split creates three quadrilateral children.
One child is highlighted below.

<img src="figures/faces/triangle/triangle_face_isotropic_split_quad_face.svg"
     alt="One quadrilateral child face highlighted inside a split triangle"
     width="200">

### Quadrilateral Face

<img src="figures/faces/quadrilaterial/quadrilateral_face_isotropic_split.svg"
     alt="Quadrilateral face split into four quadrilateral child faces"
     width="300">

The parent has four edges, so the split creates four quadrilateral children.
One child is highlighted below.

<img src="figures/faces/quadrilaterial/quadrilaterial_face_isotropic_split_quad_face.svg"
     alt="One quadrilateral child face highlighted inside a split quadrilateral"
     width="200">

### Pentagon Face

<img src="figures/faces/pentagon/pentagon_face_isotropic_split.svg"
     alt="Pentagon face split into five quadrilateral child faces"
     width="300">

The parent has five edges, so the split creates five quadrilateral children.
One child is highlighted below.

<img src="figures/faces/pentagon/pentagon_face_isotropic_split_quad_face.svg"
     alt="One quadrilateral child face highlighted inside a split pentagon"
     width="200">

### General Polygonal Face

<img src="figures/faces/polyhedra/polyhedra_face_isotropic_split.svg"
     alt="General polygonal face split into quadrilateral child faces"
     width="300">

An n-edge parent produces n quadrilateral children. One child is highlighted
below.

<img src="figures/faces/polyhedra/polyhedra_face_isotropic_split_quad_face.svg"
     alt="One quadrilateral child face highlighted inside a split general polygon"
     width="200">

## Isotropic Cell Splitting

After splitting the boundary faces, create one cell-center node and connect it
to every face center. One interior quadrilateral face is formed around each
original edge. The resulting children surround the original vertices, with
one child per vertex.

### Hexahedron

An isotropic hex split divides all three local directions and creates eight
hex children.

Each boundary face is split in both face-local directions. The
construction uses the edge midpoints, six face centers, and one cell center to
form the child connectivity. In the figure below, red points mark the inserted
edge-midpoint and face-center nodes, while the green point marks the cell
center. Red segments connect edge midpoints to face centers, and green segments
connect face centers to the cell center.

<img src="figures/volume_cells/hexahedron/isotropic/hexahedron_midpoint_based_isotropic.svg"
     alt="Hexahedron midpoint-based isotropic split"
     width="300">

The animation separates the eight children.

<img src="figures/volume_cells/hexahedron/isotropic/hexahedron_midpoint_based_isotropic_exploded_motion_yaw_wire.gif"
     alt="Hexahedron midpoint-based isotropic split"
     width="600">

### Tetrahedron

A tetrahedron produces four children with hexahedral connectivity.

<img src="figures/volume_cells/tetrahedron/tetrahedron_midpoint_based_isotropic.svg"
     alt="Tetrahedron midpoint-based isotropic split"
     width="300">

The animation separates the four children.

<img src="figures/volume_cells/tetrahedron/tetrahedron_midpoint_based_isotropic_exploded_motion_yaw_wire.gif"
     alt="Tetrahedron midpoint-based isotropic split"
     width="600">

### Triangular Prism

A triangular prism produces six children with hexahedral connectivity.

<img src="figures/volume_cells/prism/isotropic/prism_midpoint_based_isotropic.svg"
     alt="Prism midpoint-based isotropic split"
     width="300">

The animation separates the six children.

<img src="figures/volume_cells/prism/isotropic/prism_midpoint_based_isotropic_exploded_motion_yaw_wire.gif"
     alt="Prism midpoint-based isotropic split"
     width="600">

### Pyramid

A pyramid produces five children: four hexes at the base vertices and a
child with ten vertices and eight quadrilateral faces at the apex.

<img src="figures/volume_cells/pyramid/pyramid_midpoint_based_isotropic.svg"
     alt="Pyramid midpoint-based isotropic split"
     width="300">

The animation separates the five children.

<img src="figures/volume_cells/pyramid/pyramid_midpoint_based_isotropic_exploded_motion_yaw_wire.gif"
     alt="Pyramid midpoint-based isotropic split"
     width="600">

For a curved pyramid, the library makes these divisions in the original
pyramid's coordinates and maps them to physical space. The ten-vertex child
can be split again while retaining that map.

### General Cell Topology

Each original vertex produces one child whose shape depends on that vertex's
incident-edge count. One split can therefore produce children with different
shapes.

| Incident edges | Child nodes | Child edges | Child faces | Example |
| --- | --- | --- | --- | --- |
| 3 | 8 | 12 | 6 | Tetrahedron child or pyramid base-vertex child |
| 4 | 10 | 16 | 8 | Pyramid apex child |
| n | `2*n + 2` | `4*n` | `2*n` | General-cell child |

All child faces are quadrilateral. Only the three-edge case has hexahedral
connectivity: eight nodes and six quadrilateral faces. The
[geometry description](@ref fvmadapt_reference_geometry) gives the requirements
on the source cell.

## Splits for Standard Cells

The `native` family provides these splits for standard cells:

| Parent | Available cuts and children |
| --- | --- |
| Hex | One cut in each of one, two or three local directions gives two, four or eight hexes |
| Triangular prism | Triangle subdivision and independent axial cuts give prism children |
| Tet | Edge bisection gives two tets; the eight-tet split has three central diagonal choices |
| Pyramid | Six pyramids and four tets; no directional split |

With `-family native`, a prism keeps triangular ends. Splitting each end
into four triangles and halving the height gives eight prisms.

A hex cut in one local direction produces two hexes:

<img src="figures/volume_cells/hexahedron/anisotropic/hexahedron_split_code_4_xi.svg"
     alt="Hex split in one local direction into two hexes"
     width="300">

Cutting in two local directions produces four hexes:

<img src="figures/volume_cells/hexahedron/anisotropic/hexahedron_split_code_6_xi_eta.svg"
     alt="Hex split in two local directions into four hexes"
     width="300">

An axial prism split inserts a triangular face between its two ends, producing
two prisms:

<img src="figures/volume_cells/prism/anisotropic/prism_split_code_1_axial.svg"
     alt="Triangular prism split along its axis into two prisms"
     width="300">

Neighbors using different patterns match their face pieces in the original
face's local coordinates. Both sides use the resulting points and the same
saved face map.

## Straight 2D Meshes

The `extruded` family splits a planar triangle or quad first. The same
points are used on both end faces, preserving the extrusion thickness.
The triangle produces three quads and the quad produces four, each extended
through that thickness.

Native splits can also protect the extrusion direction. Automatic selection
compares only the in-plane edge lengths: a long hex splits in its long direction,
while a prism subdivides its triangular ends. Both preserve the thickness.

## Supported Geometry and Splits {#fvmadapt_geometry_support}

The [center methods](@ref fvmadapt_reference_geometry) are reference, weighted
and integrated. The table gives the allowed combinations for original cells;
nonstandard children retain their parent's geometry.

| Input cells | Cubic edge input | Split families | Center methods |
| --- | --- | --- | --- |
| 3D tets, prisms and hexes | Yes | `native`, `corner` | Native: reference; corner: all three |
| Pyramids | Yes | `native`, `corner` | Native: reference; corner: all three for straight edges, reference for curved edges |
| General polyhedra | No; straight edges only | `corner` | All three |
| Straight 2D hex/prism extrusions | No; straight edges only | `native`, `extruded` | Native: reference; extruded: all three |

The `mixed` family uses directional cuts on hexes and prisms and corner
splits on other cells. It requires 3D refinement, reference centers and
midpoint cuts at mixed interfaces.

The `native` family uses `corner` splitting when a source face requires triangular
patches. This case requires full 3D refinement and straight edges.

A minimum size can limit tagged and geometric refinement. Without automatic
direction selection, a split stops when half the shortest edge is below this
size. Automatic hex/prism splitting checks each direction separately. Edge
lengths use endpoint distances and exclude the protected extrusion direction.
Explicit cuts and balancing may refine further.

Accepted split points remain in the [history](@ref fvmadapt_plans_and_balancing)
for reuse after coarsening.
