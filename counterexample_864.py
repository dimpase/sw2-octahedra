"""Verify the tile obstructions and a mixed octahedron-tetrahedron tiling at 864 chambers."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb

from counterexample import chambers, cusp_set, lorentz
from verify import CORNERS, act, evaluate, lor, octahedra, primitive, require, supporting_planes


def cusp_points():
    # Signs of the two coordinates are independent. The third entry is their denominator.
    representatives = (
        (0, 0, 1), (0, 1, 1), (1, 1, 2), (4, 7, 5), (1, 0, 1), (1, 1, 1),
        (1, 2, 1), (6, 7, 5), (3, 1, 2), (2, 0, 1), (2, 1, 1), (12, 1, 5),
        (3, 0, 1), (3, 2, 1),
    )
    finite = {(Fraction(s*x, q), Fraction(t*y, q)) for x, y, q in representatives
              for s, t in product((-1, 1), repeat=2)}
    return [None, *sorted(finite)]


def vertices_864():
    return [lorentz(z, translation=(4, 2)) for z in cusp_points()]


def four_cusp_ratios(vertices):
    """Remove the common projective scale from the three opposite pair products."""
    distances = [[-lor(a, b) for b in vertices] for a in vertices]
    for a, b, c, d in combinations(range(len(vertices)), 4):
        yield primitive(sorted((distances[a][b]*distances[c][d],
                                distances[a][c]*distances[b][d],
                                distances[a][d]*distances[b][c])))


def check_mixed_tiling(words, vertices, faces, octahedron_placements):
    # Each SW2 chamber has one ideal vertex and one ambient octahedron centre.
    ids = {v: i for i, v in enumerate(vertices)}
    by_centre = defaultdict(list)
    for word in words:
        frame = evaluate(word)
        by_centre[act(frame, CORNERS[1])].append(ids[act(frame, CORNERS[0])])

    counts = Counter()
    triangles = Counter()
    for chamber_cusps in by_centre.values():
        corners = sorted(set(chamber_cusps))
        solid = [vertices[i] for i in corners]
        if frozenset(corners) in octahedron_placements:
            volume = 48
        else:
            require(len(solid) == 4 and next(four_cusp_ratios(solid)) == (1, 1, 2),
                    "The partial octahedron is not the specified ideal tetrahedron")
            volume = 12
        # The cusp hull is contained in this convex intersection. Equal volume gives equality.
        require(len(chamber_cusps) == volume, "The cusp hull does not fill its chamber union")
        counts[volume] += 1
        for face in supporting_planes(solid):
            require(len(face) == 3, "Expected a triangular tile face")
            triangles[frozenset(corners[i] for i in face)] += 1
    for triangle, uses in triangles.items():
        require(uses == (1 if any(triangle <= face for face in faces) else 2), "Unmatched tile face")
    require(counts == {48: 7, 12: 44}, "Unexpected mixed tiling")
    print(f"Face-to-face tiling with {counts[48]} whole octahedra and {counts[12]} ideal tetrahedra.")


def main():
    points = cusp_points()
    vertices = vertices_864()
    record, faces, edges, word = chambers(vertices)
    require((record["index"], len(points), len(edges), len(faces)) == (864, 46, 92, 48),
            "Unexpected chamber count or boundary")
    print(f"{record['index']} SW2 chambers, {len(points)} ideal cusps, "
          f"{len(edges)} right-angled edges and {len(faces)} facets.")

    # chambers() indexes boundary edges by the sorted cusps in its translated frame.
    frame = evaluate(word)
    transformed = [act(frame, v) for v in vertices]
    ordered = sorted(transformed)
    cusp_id = {point: ordered.index(v) for point, v in zip(points, transformed)}
    tiles = list(map(frozenset, octahedra(ordered)))
    incident = {edge: [tile for tile in tiles if edge <= tile] for edge in edges}
    forced = {options[0] for options in incident.values() if len(options) == 1}
    capacity, remainder = divmod(record["index"], 48)
    require(remainder == 0 and len(forced) > capacity, "No forced-tile volume obstruction")
    print(f"{len(tiles)} octahedral placements, {len(forced)} distinct placements forced by "
          f"boundary edges, room for {capacity}.")

    # These particular forced octahedra also overlap on a high horosphere at infinity.
    half = Fraction(1, 2)
    for edge, tile in (
        (((3, 0), (3, 2)), (None, (1, 0), (3, 0), (1, 2), (3, 2), (2, 1))),
        (((2, 0), (3*half, half)), (None, (1, 0), (2, 0), (1, 1), (2, 1), (3*half, half))),
    ):
        edge_ids = frozenset(cusp_id[p] for p in edge)
        tile_ids = frozenset(cusp_id[p] for p in tile)
        require(incident.get(edge_ids) == [tile_ids], "The boundary edge does not force this octahedron")

    four = [(Fraction(x, 5), Fraction(y, 5)) for x, y in ((-7, -1), (-1, -7), (-1, 7), (7, -1))]
    require(set(four) <= set(cusp_set()), "The four-point witness is absent from P")
    ratio, = four_cusp_ratios(list(map(lorentz, four)))
    require(ratio == (576, 625, 2401), "Unexpected ratio for the four cusps of P")
    require(ratio not in four_cusp_ratios(vertices), "The four-point obstruction failed")
    print(f"None of the {comb(len(vertices), 4):,} cusp quadruples has ratio {ratio}. "
          "The hull contains no isometric copy of P.")
    check_mixed_tiling(record["words"], ordered, faces, set(tiles))


if __name__ == "__main__":
    main()
