# An 864-chamber obstruction to tiling by octahedra and the 528-chamber polyhedron

Let $\mathcal O$ be the regular ideal octahedron and $P$ the 528-chamber polyhedron. The 672- and 720-chamber examples admit tilings by $P$ together with three and four copies of $\mathcal O$, respectively. There is also an ideal right-angled SW2 polyhedron $Q$ of 864 chambers which contains no isometric copy of $P$ and has no octahedral tiling. This rules out replacing the quarter-octahedron by the two tiles $\{\mathcal O,P\}$ in Theorem 1.5(1), even when tiles may meet along part of a face. [Theorem 1.5 and the definition of tiling](https://arxiv.org/html/2609.05349v1#S1.SS4) · [The 528-chamber polyhedron](COUNTEREXAMPLE.md)

## Constructing the polyhedron

In the upper half-space model take the convex hull of $\infty$ and all points $(\pm a\pm bi)/d$ in the following table. The signs are independent.

| $d$ | $(a,b)$ |
| ---: | --- |
| 1 | $(0,0),(0,1),(1,0),(1,1),(1,2),(2,0),(2,1),(3,0),(3,2)$ |
| 2 | $(1,1),(3,1)$ |
| 5 | $(4,7),(6,7),(12,1)$ |

The cusp at infinity has rectangle $[-3,3]\times[-2,2]$. Translating the displayed coordinates by $4+2i$ puts the walls in the integral SW2 frame. Starting from these cusps, the verifier computes their supporting planes and traverses all chambers inside them. It recovers the same 46 cusps, counts 864 chambers and checks that each of the 92 edges has angle $\pi/2$. There are 48 facets. Since $\mathcal O$ has 48 chambers, $Q$ has volume $18\operatorname{vol}(\mathcal O)$. [Exact construction and checks](counterexample_864.py) · [Chamber coordinates](METHOD.md#exact-coordinates)

## A face-to-face tiling using ideal tetrahedra

The ambient octahedral tessellation cuts $Q$ into **7 whole regular ideal octahedra and 44 copies of the ideal tetrahedron** $T=\operatorname{Hull}(0,1,i,\infty)$. Group the 864 SW2 chambers by their octahedron centres. Seven groups have 48 chambers and all six cusps of their octahedron. The other 44 groups have 12 chambers and four cusps forming $T$. The verifier checks the shapes and the matching triangular faces. Cutting each whole octahedron into four tetrahedra along an ideal diameter gives a face-to-face tiling by 72 copies of $T$. [Tetrahedral subdivision](EVEN_ANGLES.md#a-triangulation-theorem-at-every-size) · [Exact verification](counterexample_864.py)

The tetrahedron $T$ has dihedral angles $\pi/2$ and $\pi/4$ and all four vertices ideal. The authors' $\mathcal O/4$ is a right-angled triangular bipyramid with two finite vertices. Theorem 1.5(1) also gives a tiling of $Q$ by 72 of those bipyramids. [Bipyramid construction and Theorem 1.5](https://arxiv.org/html/2609.05349v1#S1.SS4)

## Two tiling obstructions

Every ideal vertex of a tile belongs to the given cusp set. In the Klein model a point of the boundary sphere is extreme, so it can lie in the convex hull of finitely many cusps only if it is one of them.

**Whole octahedra.** A tile meeting the relative interior of a boundary edge must have an edge with the same two ideal endpoints. Both supporting planes constrain the tile there. Enumerating the regular octahedra on the 46 cusps gives 49 placements. Boundary edges with a unique placement force 20 distinct tiles, exceeding the volume allowance of 18. The edges at $3$ and $2$ give a local proof.

| Boundary edge | Cusps of its unique octahedron |
| --- | --- |
| $3,\ 3+2i$ | $\infty,1,3,1+2i,3+2i,2+i$ |
| $2,\ (3+i)/2$ | $\infty,1,2,1+i,2+i,(3+i)/2$ |

On a sufficiently high horosphere at infinity their sections are the squares $[1,3]\times[0,2]$ and $[1,2]\times[0,1]$. Their interiors overlap. [Octahedral placement test](METHOD.md#what-a-positive-tiling-certificate-proves)

**Copies of $P$.** In the coordinates of the 528-chamber construction, $P$ has the four cusps $(-7-i)/5,\ (-1-7i)/5,\ (-1+7i)/5,\ (7-i)/5$. For four future null vectors $v_1,\ldots,v_4$, put $d_{ij}=-\langle v_i,v_j\rangle$. Form the unordered triple

$$
   d_{12}d_{34},\quad d_{13}d_{24},\quad d_{14}d_{23}.
$$

Rescaling the four vectors multiplies all three entries by the same factor. Lorentz isometries preserve the products, and reordering the cusps permutes them. Thus their sorted ratio is invariant under all hyperbolic isometries, including orientation reversal. For the four cusps of $P$ it is $576:625:2401$, or $24^2:25^2:49^2$. None of the $\binom{46}{4}=163{,}185$ quadruples of $Q$ has that ratio. This excludes even a single copy of $P$.

## Which ideal right-angled tiles are necessary

A second check enumerates all full-dimensional convex ideal right-angled polyhedra contained in $Q$. With one chosen cusp at infinity, the other cusps of such a polyhedron project into a rectangle. Its four corners are the cusp's neighbours. The checker tries every possible rectangle at the chosen cusp and follows the four neighbours. The edge graph is connected, so this enumerates every possible subpolyhedron. [Rectangle enumeration and tiling checks](check_minimality.py)

| Cusps of a proper subpolyhedron | 6 | 9 | 12 | 14 | 15 | 19 | 24 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Embedded subpolyhedra | 49 | 28 | 9 | 7 | 2 | 3 | 1 |
| Octahedra in each verified tiling | 1 | 2 | 3 | 4 | 4 | 6 | 8 |

All 99 proper subpolyhedra admit octahedral tilings. A tiling of $Q$ by any collection of proper ideal right-angled pieces could therefore be subdivided into an octahedral tiling of $Q$, which the forced edges exclude. Thus any universal list restricted to ideal right-angled tiles must include $Q$ itself up to isometry. The same test gives 42 proper subpolyhedra of $P$, all octahedrally tiled, so $P$ is necessary too. The quarter-octahedron in the original theorem has two finite vertices. [Description of the quarter-octahedron](https://arxiv.org/html/2609.05349v1#S1.SS4)

From the repository root, run the following to reconstruct $Q$ and verify both obstructions, then to check every proper subpolyhedron and the positive mixed tilings at 672 and 720.

~~~sh
python3 counterexample_864.py
python3 check_minimality.py
~~~

The existing cusp search also finds $Q$ in the rectangle $[1,7]\times[0,4]$ with curvature bound 4. It exhausts 8,683 configurations and flags 29 for the octahedral boundary-edge obstruction. The 864-chamber entry among the flagged configurations is unique for this rectangle and bound.

~~~sh
python3 cusp_search.py all3 6 4 4 flagged.jsonl --origin 1 0 --screen
~~~
