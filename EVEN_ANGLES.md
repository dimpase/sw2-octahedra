# Ideal arithmetic Coxeter polyhedra with even dihedral orders

Let $P$ be a convex, finite-volume hyperbolic 3-polyhedron. Assume all its vertices are ideal, every dihedral angle is $\pi/(2n)$, and its face reflections generate an arithmetic lattice. These are the ideal examples in the even-angle question of [Allcock, Devlin, Felikson, Kontorovich and Whitehead, §8(3)](https://arxiv.org/html/2609.05349v1#S8).

**Every such $P$ with a nonright angle is isometric to a finite convex union of SW2 chambers.** Conversely, every ideal Coxeter union of SW2 chambers with these angles has arithmetic reflection group. This gives a single tessellation in which to enumerate the entire nonright family. The all-right case also has the square-antiprism and rhombicuboctahedral commensurability classes of [Theorem 1.4](https://arxiv.org/html/2609.05349v1#S1.SS4).

Let $T$ be the ideal tetrahedron with vertices $\infty,0,1,i$. The exhaustive enumeration through 168 SW2 chambers gives 112 nonright types, all with face-to-face triangulations by $T$. An ideal cube of index 60 shows that requiring these triangulations to be reflective is too strong. Whether $T$ triangulates every member of the nonright family remains the general tiling question.

## A single ambient reflection group

1. A horosphere at a cusp cuts out a Euclidean Coxeter polygon with angles of even order. Such a polygon has at most four sides. A quadrilateral must be a rectangle. For a triangle the reciprocal orders sum to one, and the only even triple is $(2,4,4)$. Hence the only dihedral angles are $\pi/2,\pi/4$. Exactly two $\pi/4$-edges meet at each triangular cusp, so the $\pi/4$-edges form disjoint cycles. This part uses only the geometry of ideal vertices. [Cusp links in §4](https://arxiv.org/html/2609.05349v1#S4)

2. Write $\Gamma$ for the face reflection group. After conjugation its orientation-preserving subgroup is commensurable with $\mathrm{PSL}_2(\mathcal O_k)$ for an imaginary quadratic field $k$. All cusps of $P$ lie in $\mathbb P^1(k)$. Indeed, a parabolic fixing a cusp has a nonidentity power in the common finite-index subgroup, and the fixed point of a parabolic matrix over $k$ is $k$-rational. A face contains at least three cusps. A Möbius change of coordinates over $k$ takes these three to $0,1,\infty$, where reflection in their plane is complex conjugation. Thus each reflection is an anti-Möbius transformation over $k$. [Neumann–Reid, Proposition 4.1](https://www.math.columbia.edu/department/neumann/preprints/nrarith.pdf)

3. Send the two ends of an edge of order $m$ to $0,\infty$ by a Möbius map over $k$. The product of the two adjacent reflections now acts as multiplication by $e^{\pm 2\pi i/m}$. This multiplier belongs to $k$. One edge of order four therefore forces $k=\mathbb Q(i)$. Equivalently, its triangular cusp has a square translation lattice. [Maclachlan–Reid, Lemma 9.8.2](https://link.springer.com/chapter/10.1007/978-1-4757-6720-9_9)

4. To obtain **containment**, set $R=\mathbb Z[i]$. Choose coordinates over $k$ making one face reflection complex conjugation. For a semilinear map with matrix part $A$, write $\delta(A)$ for its determinant in $k^\times/k^{\times2}$. For adjacent reflections $r,s$, the determinant class of $rs$ is represented by the multiplier in step 3, hence by a unit of $R$. Composition gives $\delta(rs)=\delta(r)\overline{\delta(s)}$. Since our first reflection has determinant class 1 and face adjacency is connected, every reflection has a unit determinant class. Every element of $\Gamma$ therefore has a semilinear lift with determinant in $R^\times$.

5. The group of all these lifts preserves a common rank-two $R$-lattice. The rational coordinate change in step 4 preserves commensurability with the Bianchi group because any two full $R$-lattices in $k^2$ are commensurable and their stabilizers have a common finite-index subgroup. Thus $\Gamma\cap\mathrm{PSL}_2(R)$ still has finite index in $\Gamma$. Every lift with unit determinant of an element in this intersection preserves $R^2$, since it differs from an $\mathrm{SL}_2(R)$ representative by a scalar whose square is a unit. The orbit of $R^2$ under all the lifts is consequently finite. Its sum is an invariant lattice. It has an $R$-basis because $R$ is a principal ideal domain. In that basis the full group lies in $\mathrm{PGL}_2(R)\rtimes\langle\text{conjugation}\rangle$.

6. This last group is the SW2 reflection group. For an explicit model in upper half-space take the vertical planes over the real axis, the diagonal $y=x$, the line $x=1/2$, and the unit hemisphere. The region $0\le y\le x\le 1/2$ outside the hemisphere is a Coxeter simplex with diagram $[3,4,4]$. Its four boundary actions are $\bar z,\ i\bar z,\ 1-\bar z,\ 1/\bar z$. They generate conjugation, translations by $1,i$, unit rotations and inversion, which generate the claimed group by Gaussian Euclidean division. All faces of $P$ now lie in SW2 mirrors. The chamber interiors on its inside tile $P$, and the chamber count is the reflection-subgroup index. [SW2 diagram](https://arxiv.org/html/2609.05349v1#A2.SS1) · [Gaussian and Eisenstein Coxeter groups](https://arxiv.org/abs/1809.04181)

As a check on the distinction between commensurability and containment, the square-discriminant rows of the Scharlau–Walhorn table are SW2, SW16, SW31, SW42 and SW49, with discriminant magnitudes $4,36,100,196,900$. The cusp binary form in that table has field $\mathbb Q(\sqrt{-D})$. The lattice argument supplies an SW2 placement for every polyhedron under consideration, regardless of any additional placements it may admit. [Scharlau–Walhorn, Table 1, p. 286](https://www.numdam.org/item/AST_1992__209__279_0.pdf#page=9)

The same argument also applies to the nonright part of the broader ideal Coxeter question. The other Euclidean triangular cusp types are $(3,3,3)$ and $(2,3,6)$. An edge of order three or six forces $k=\mathbb Q(\sqrt{-3})$. The edge multipliers are again units, and the Eisenstein integers are a principal ideal domain, so the reflection group embeds in the extended Eisenstein Bianchi group, of Coxeter type $[3,3,6]$ (SW1). Combined with the three all-right classes in Theorem 1.4, the possible commensurability classes for ideal arithmetic Coxeter polyhedra are precisely those of the regular ideal tetrahedron, regular ideal octahedron, ideal right-angled square antiprism and ideal right-angled rhombicuboctahedron. Their fields are respectively $\mathbb Q(\sqrt{-3}),\mathbb Q(i),\mathbb Q(\sqrt{-2}),\mathbb Q(\sqrt{-6})$, as also seen from SW1, SW2, SW4 and SW12 in Table 1. [Theorem 1.4](https://arxiv.org/html/2609.05349v1#S1.SS4) · [Scharlau–Walhorn, Table 1](https://www.numdam.org/item/AST_1992__209__279_0.pdf#page=9)

## A triangulation theorem at every size

Use the paper's SW2 mirror labels. Suppose an ideal SW2 polyhedron has an embedding in which every boundary mirror has type 2 or 3. Then it admits a face-to-face triangulation by $T$.

Group the chambers into regular ideal octahedra as in §7.4 of the preprint. In the octahedron centred at $(1,0,0,0)$ in our Lorentz coordinates, the ideal vertices are the six signed spatial coordinate directions. The internal chamber mirrors come from signed permutations. The coordinate planes have type 3. The planes $x_j=\pm x_k$ have type 1 or 4. Type 2 occurs on octahedron faces. These types follow from the simple reflections and the odd-labelled bond joining only 1 and 4. [Chamber coordinates](METHOD.md#exact-coordinates) · [Octahedral tessellation in §7.4](https://arxiv.org/html/2609.05349v1#S7.SS4)

Thus $P$ cuts the interior of any octahedron it meets only by coordinate planes through its centre. Cutting in all three coordinate directions would make the centre a finite vertex of $P$. Choose a remaining coordinate diameter and subdivide the octahedron into the four tetrahedra on that diameter and consecutive equatorial vertices. They are copies of $T$, and each prescribed cut is a union of their faces. The octahedron's triangular boundary faces stay whole, so choices in neighbouring octahedra give a face-to-face triangulation of $P$. This proves the assertion without an index bound. Among the 116 types in the bounded SW2 census, 90 have such an embedding and 26 require another construction.

## Combinatorics and the unique ideal even-angled cube

Rivin's theorem also gives a finite test on a proposed labelled three-connected planar graph before checking arithmeticity. Require degree three or four and mark exactly two edges at each degree-three vertex and none at a degree-four vertex. A marked edge has exterior angle $3\pi/4$, and an unmarked edge has exterior angle $\pi/2$. The vertex sums are $2\pi$. A nonfacial simple dual circuit of length $l$ crossing $a$ marked edges must satisfy $2l+a>8$. Equivalently, every such dual triangle must cross three marked edges, and every such dual quadrilateral must cross at least one. Longer circuits satisfy the inequality automatically. These conditions are necessary and sufficient for a unique convex ideal realization with the assigned angles. Arithmeticity is a further condition. [Rivin's characterization](https://annals.math.princeton.edu/articles/13203)

At each cube vertex exactly one of the three incident edges is right-angled. The right edges therefore form a perfect matching. Each of the three coordinate cuts of the cube meets an even number of matching edges. Up to cube symmetry the possibilities are four parallel edges, or two edges in each of two directions. In the second case the two opposite squares perpendicular to the unused direction have different matching directions, which determines the pattern up to symmetry.

Four parallel right edges would give a nonfacial circuit in the dual graph with exterior angle sum $2\pi$, contrary to Rivin's strict circuit inequality. The remaining pattern has a single cycle of eight $\pi/4$-edges. Rivin's rigidity gives at most one realization up to isometry. The following eight cusps give existence and arithmeticity, the latter certified by the 60 SW2 chambers in the enumeration. [Rivin, *A characterization of ideal polyhedra in hyperbolic 3-space*](https://annals.math.princeton.edu/articles/13203)

| Cusp index | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Point | $0$ | $\infty$ | $i$ | $1$ | $(-1+i)/2$ | $1+2i$ | $1-i$ | $(2+i)/5$ |

A triangulation consists of the central tetrahedron 0123 and the tetrahedra 0124, 0136, 0237 and 1235, one on each face. A reflective triangulation would require the mirror image of each tile across each of its interior faces. Every copy of $T$ in the cube uses four of its eight ideal vertices. Testing all 70 quadruples gives the following ten possibilities. For each one, reflection of the opposite vertex in the indicated interior face gives the missing cusp in the last column. This rules out every choice of a first tile for a reflective triangulation.

| Tile | Interior face | Required reflected cusp |
| --- | --- | --- |
| 0123 | 012 | $-1$ |
| 0124 | 012 | $(1+i)/2$ |
| 0136 | 013 | $1+i$ |
| 0237 | 023 | $-i$ |
| 0467 | 467 | $(2+4i)/5$ |
| 1235 | 123 | $-1$ |
| 1456 | 456 | $1+i/2$ |
| 2457 | 457 | $-2-i$ |
| 3567 | 567 | $(-1-2i)/5$ |
| 4567 | 567 | $1+i/2$ |

The six boundary reflections can also be checked directly in the generators of [the SW2 coordinate model](METHOD.md#exact-coordinates). In the order of the facets 2357, 1356, 1245, 0367, 0146, 0247 their words are 232, 24342, 1432341, 3432343, 4134314, 132434231. Four copies of $T$ around a diameter triangulate the regular ideal octahedron of index 48, so $T$ has the volume of 12 SW2 chambers. Hence the five tetrahedra give index 60 independently of counting chamber words.

## Census and verification

The unrestricted SW2 search visited 1,278,269 convex configurations through index 168 and produced 407 chamber unions up to SW2. The previous run through index 144 agrees on all 163 embedded representatives up to SW2. The isometry count uses the full face incidence and dihedral orders and allows orientation reversal. [Enumeration and completeness proof](METHOD.md#why-the-bounded-search-is-exhaustive)

| SW2 chambers | Types with a $\pi/4$-edge | All-right types | Types with a reflective $T$-triangulation |
| ---: | ---: | ---: | ---: |
| 12 | 1 | 0 | 1 |
| 24 | 1 | 0 | 1 |
| 48 | 1 | 1 | 2 |
| 60 | 1 | 0 | 0 |
| 72 | 1 | 0 | 1 |
| 96 | 3 | 1 | 4 |
| 108 | 2 | 0 | 1 |
| 120 | 6 | 0 | 2 |
| 132 | 11 | 0 | 1 |
| 144 | 15 | 2 | 8 |
| 156 | 27 | 0 | 3 |
| 168 | 43 | 0 | 7 |
| **Total** | **112** | **4** | **31** |

All 116 types have face-to-face triangulations by copies of $T$. The 528-, 672- and 720-chamber right-angled examples also have face-to-face triangulations, with 44, 56 and 60 tiles respectively. Each requires some nonreflective gluing.

For the placement test, let $d_{ij}=-\langle v_i,v_j\rangle$ for four distinct future null cusp vectors. The three products
$$
d_{12}d_{34},\qquad d_{13}d_{24},\qquad d_{14}d_{23}
$$
are, up to a common scale, the squared side lengths of the Euclidean triangle seen on sending the fourth vertex to infinity. Indeed the squared distance between projected vertices $i,j$ is proportional to $d_{ij}/(d_{i4}d_{j4})$. The quadruple is a copy of $T$ precisely when the sorted products are $a,a,2a$. This finds every possible tile because the ideal boundary of a finite cusp hull consists only of its listed vertices, by strict convexity of the Klein ball.

Starting from any such tile, a reflective placement forces its neighbour across each interior face. For the general face-to-face search, an interior triangle must match a whole triangle of another tile. The checker rebuilds the target from its original SW2 words, recomputes the dihedral angles of each saved tetrahedron, checks pairwise disjoint interiors, matches the triangles, and verifies exact rational volume in the Klein model. These checks certify full coverage. [Triangulation search and replay](even_tetrahedra.py) · [Chamber words](results/even-168.toml.gz) · [Tetrahedra as cusp indices](results/even-triangulations.json.gz)

Run the following in the repository root to replay all 119 certificates.

~~~sh
python3 even_tetrahedra.py results/even-168.toml.gz \
  results/counterexample-528.toml.gz results/other-counterexamples.toml.gz \
  --check results/even-triangulations.json.gz
~~~

To enumerate from scratch and search for the bounded triangulations, run

~~~sh
julia --startup-file=no search.jl 168 even-168.toml raw-even
python3 even_tetrahedra.py even-168.toml --write triangulations.json.gz
~~~
