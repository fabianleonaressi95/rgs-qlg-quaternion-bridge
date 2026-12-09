# WQ6-01 preflight: exact codimension-one obstruction

**Status:** `EXACT_CERTIFICATE` for the incidence obstruction; global 4D manifold resolution remains `OPEN`.

## 1. Input carrier

Let (Q_6=[0,1]^6). Its coordinate 4-faces form a 4-dimensional cubical subcomplex with
[
f_4=\binom64 2^2=60.
]
A coordinate 3-face is specified by three free axes and fixed values on the other three axes, hence
[
f_3=\binom63 2^3=160.
]
Each such 3-face lies in exactly three coordinate 4-faces: release, in turn, one of its three fixed coordinates. Therefore the exact incidence count is
[
I_{3,4}=160\cdot3=480=60\cdot8.
]
The dual incidence audit also verifies that each coordinate 4-cell has its eight expected cubical facets.

## 2. Manifold obstruction

For a PL 4-manifold with boundary, every point in the relative interior of a codimension-one face has a normal link consisting of:
- two points for an interior face; or
- one point for a boundary face.

Equivalently, a codimension-one face has one or two incident top-dimensional cells. Here every one of the 160 coordinate 3-faces has three incident 4-cells. Thus the Q6 coordinate 4-skeleton is not a PL 4-manifold with boundary.

This is a local obstruction, not a defect in the Freudenthal triangulation. A subdivision of the same underlying polyhedron preserves its local PL topology: subdividing a triple-incidence 3-face creates smaller faces with the same three local sides. In particular, replacing the 60 cubical 4-cells by 1440 Freudenthal 4-simplices does not by itself resolve the branch.

## 3. Exact executable certificate

Implementation: `src/q6_four_dimensional_branch_obstruction.py`.

The audit returns:
- 60 coordinate 4-cells;
- 160 coordinate 3-faces;
- 480 incidences;
- incidence degree set ({3}) for all 160 codimension-one faces;
- eight facets per 4-cell;
- zero codimension-one faces satisfying the PL-manifold-with-boundary incidence condition.

The tests reconstruct the catalogue and incidence relation directly from coordinate subsets; they do not hard-code the 160 face list.

## 4. What WQ6-01 must do next

A genuine repair must change the local attaching data, not merely subdivide them. At minimum it must:

1. choose and document a branch-resolution operation (for example, cut the three incident sectors apart and specify a globally coherent re-pairing of their boundary 3-faces);
2. construct all new 4-cells and complete attaching maps;
3. verify every codimension-one incidence is one or two;
4. compute every vertex link and certify (S^3) for interior vertices and (B^3) for boundary vertices;
5. check edge/face links, orientation compatibility, boundary closure, and shape regularity of the projected simplices;
6. preserve the Q6 labels, including the (1+7+7+49) partition, as labels on the carrier rather than silently deleting or reinterpreting the 49 mixed sector.

A local three-sector model with a triangular transverse link is not automatically a resolution of this obstruction: the current defect is a triple incidence along a 3-dimensional face. Any lower-dimensional branch-core replacement must explicitly specify how the 3-dimensional attaching maps are cut and re-paired globally.

## 5. Scope boundary

This certificate proves that **subdivision alone cannot turn the existing Q6 4-skeleton into a PL 4-manifold**. It does not prove that no modified carrier or branched/orbifold resolution exists. It does not construct a global resolution, a Lorentzian coframe, an independent Cartan connection, a PSU/Anti-Twin throat, or a continuum limit.

The T235 two-sheet Kathara–Q6 collar remains a separate exact 3-dimensional product-chain construction. It is not promoted to a 4-dimensional manifold by this audit.
