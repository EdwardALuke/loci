# Cell Geometry {#fvmadapt_reference_geometry}

A geometry map converts a point in a simple reference shape into its physical
position. The reference shape and map form a parametric representation.
For example, local coordinates in a unit cube describe positions inside a
distorted hex. Local directions need not align with physical X, Y and Z.

## Geometry from Corners

VOG supplies node positions and face connectivity. These define the following
geometry:

| Shape | Geometry from its corners |
| --- | --- |
| Triangle, tet | Linear |
| Quad | Bilinear; the corners need not be coplanar |
| Polygon with more than four vertices | Surface through the corners and straight boundary edges |
| Hex | Trilinear |
| Triangular prism | Linear over the triangle and along its axis |
| Pyramid | Bilinear base joined to the apex |
| General polyhedron | Shared face maps bounding one cell |

A polygon surface interpolates its corners and straight edges; noncoplanar
corners can produce a curved surface. Some faces use triangular patches
sharing one center. Both neighboring cells use the same face geometry.
Corners alone do not define an intended CAD surface. Cubic edge controls can
describe curved boundaries in addition to the original mesh.

## Straight and Cubic Edges

An edge's local coordinate `t` runs from zero at its first endpoint to one at
its second. A straight edge interpolates between these endpoints. A cubic
Bezier edge uses four ordered points: endpoints `P0`, `P3` and controls `P1`,
`P2`. The controls steer the curve and generally lie off it; they are not
additional mesh vertices.

<img src="figures/cubic_edge.svg"
     alt="Cubic edge from P0 to P3, with controls P1 and P2 off the curve and a split vertex at t=1/2"
     width="560">

The dashed lines join the controls. The red point splits the curve at `t = 1/2`.
Each physical coordinate is a polynomial of degree at most three in `t`:

```text
X(t) = (1-t)^3 P0 + 3(1-t)^2 t P1 + 3(1-t)t^2 P2 + t^3 P3
```

Placing the controls one-third and two-thirds along the straight segment gives
ordinary linear interpolation. Reversing an edge reverses all four points:
`P3, P2, P1, P0`, with local coordinate `1-t`.

Source geometry is supplied as displacements in the grid's XYZ coordinates.
A node displacement is added to its original VOG position. The two edge
displacements are added to the one-third and two-thirds points between the
displaced endpoints. Zero edge displacements give a straight edge. Reversing
an edge swaps its two displacement vectors without negating them.

Accepted displacements are saved with the adaptation state. Refinement and
coarsening reuse this geometry; loading a saved plan does not apply the
displacements to an already displaced mesh.

For a child retaining the interval `[a,b]`, its coordinate `s` evaluates the
original curve at `t = a + (b-a)*s`. A split at `t = 1/2` need not divide the
curve's physical length equally.

## Faces and Cells from Shared Edges

Each face is shaped by the curves along its edges. Faces sharing an edge use
the same curve, even when they follow it in opposite directions.

A cubic triangular face needs one additional control point to define its interior
shape. FVMAdapt computes this point from the vertices and edge controls. It
shapes the surface without changing its edges; it is not a mesh vertex or a
splitting point.

On a quadrilateral face, Gordon–Hall interpolation blends the two pairs of
opposite edge curves and subtracts the corner contributions counted twice.

Hexes, prisms, tetrahedra and pyramids use these same surfaces. For example,
a pyramid and a tetrahedron can share a curved triangular face.

- In the reference pyramid, each section parallel to the base uses the same
  Gordon–Hall blend. The four triangular sides supply its boundary curves.
- In the tetrahedron, the four cubic faces determine all 20 controls of the
  cubic map. These are the four vertices, two controls per edge and one per face.

Both cells place each point on the shared face at the same physical position.

Straight edges reduce these constructions to the ordinary corner maps.

## Keeping Geometry through Refinement

For a cell described by a volume map, each child retains its placement in
the original reference shape:

```text
point in child -> corresponding point in original shape -> physical position
```

Further refinement and coarsening use the same original geometry, including for
children that have no standard element shape. Rebuilding a child's geometry from
only its corners could change its shape. Faces made of several patches retain
those patches.

General cells retain their shared face maps. In straight 2D refinement, each
accepted triangle or quad has its own corner map.

Neighbors share the complete face and edge geometry and accepted split points.
Different local orientations must give the same physical positions. Surviving
points stay in place.

## Choosing a Center

A centroid is an area or volume average. A split point is where the new edges
meet. On a curved face, the centroid may be off the surface, while the split
point must lie on it.

| Method | Split point |
| --- | --- |
| Reference | Center of the reference shape, mapped to physical space |
| Weighted | Edge-length weighted face center or face-area weighted cell center, located on the face or inside the cell |
| Integrated | Area or volume centroid, located on the face or inside the cell |

For a general cell, the reference center is its retained interior point.
The weighted method estimates edge lengths and face areas from the endpoints
and face corners. A computed face center is placed on the saved surface without
changing its shape. Available methods depend on the cell and split; see
[splitting cells](@ref fvmadapt_geometric_splitting).

## General Cells

A general input polyhedron is bounded by shared face maps and uses straight
edges, although its faces may be nonplanar. The average of its vertex positions
must lie inside the cell and see the whole boundary without leaving it.

Splitting creates one child around each vertex. Internal quadrilateral faces
follow their four boundary curves; children need not have a standard element shape.
Nonstandard children of curved standard cells retain their original parent's
map; the straight-edge restriction applies to general input polyhedra.

## Geometry and Output Quality

The output mesh uses nodes and polygon faces whose straight connections
approximate the retained geometry. Children dividing a fixed mapped parent
reproduce its volume within integration accuracy, but coarse and fine polygonal
output meshes can have different volumes.

FVMAdapt checks cubic source cells for folding when they are created or read.
Adaptation is rejected if this check cannot establish valid geometry.

Map validity and output quality are separate requirements. The output cells
need positive volumes and acceptable face angles and skewness. A center method
determines split placement and does not guarantee good cell quality.
