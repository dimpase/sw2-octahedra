"""Check tiling minimality at 528 and 864 chambers and mixed tilings at 672 and 720.

Run with python3 check_minimality.py in the sw2-octahedra checkout.
All geometry uses exact rational coordinates of ideal points.
"""
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from counterexample import cusp_set, lorentz
from counterexample_864 import vertices_864
from tile_cusps import decide
from verify import (cusp_coord, dot, incidence_code, klein_volume, lor, octahedra,
                    read_file, require, separator, supporting_planes)


def rectangular_links(points, center):
    """Enumerate the four neighbours of a rectangular cusp link and all cusps it allows."""
    pole = points[center]
    chart = {}
    for i, point in enumerate(points):
        if i == center:
            continue
        if pole is None:
            chart[i] = point
        elif point is None:
            chart[i] = (Fraction(0), Fraction(0))
        else:
            x, y = point[0] - pole[0], point[1] - pole[1]
            norm = x*x + y*y
            chart[i] = (x/norm, -y/norm)  # z maps to 1/(z - pole).

    # Distinct diagonals of equal length with a common midpoint give a rectangle.
    diagonals = defaultdict(list)
    for (i, (x, y)), (j, (s, t)) in combinations(chart.items(), 2):
        diagonals[x+s, y+t, (x-s)**2 + (y-t)**2].append((i, j))

    for pairs in diagonals.values():
        for (a, c), (b, d) in combinations(pairs, 2):
            x, y = chart[a]
            ux, uy = chart[b][0]-x, chart[b][1]-y
            vx, vy = chart[d][0]-x, chart[d][1]-y
            inside = {center}
            for i, (s, t) in chart.items():
                along_u = (s-x)*ux + (t-y)*uy
                along_v = (s-x)*vx + (t-y)*vy
                if 0 <= along_u <= ux*ux + uy*uy and 0 <= along_v <= vx*vx + vy*vy:
                    inside.add(i)
            yield frozenset((center, a, b, c, d)), inside


def right_angled_subhulls(vertices):
    """Every ideal tile uses original cusps by strict convexity of the Klein ball.

    With one cusp sent to infinity, the vertical supporting planes give the planar
    convex hull of the other cusps. At a right-angled cusp this is a rectangle.
    Its four corners are exactly the neighbours of the cusp. Following them
    reaches every vertex because the edge graph of a convex polyhedron is connected.
    """
    points = [(Fraction(x, q), Fraction(y, q)) if q else None
              for x, y, q in map(cusp_coord, vertices)]
    links = [list(rectangular_links(points, i)) for i in range(len(points))]

    def complete(required, allowed, checked):
        if required == checked:
            yield required
            return
        choices = {}
        for i in required - checked:
            choices[i] = [(corners, inside) for corners, inside in links[i]
                          if corners <= allowed and required <= inside]
            if not choices[i]:
                return
        cusp = min(choices, key=lambda i: len(choices[i]))
        for corners, inside in choices[cusp]:
            yield from complete(required | corners, allowed & inside, checked | {cusp})

    hulls = set()
    for first in range(len(points)):
        hulls.update(complete(frozenset((first,)), set(range(first, len(points))), set()))
    return hulls


def shape(vertices):
    """A complete incidence invariant for ideal right-angled polyhedra by rigidity."""
    faces = supporting_planes(vertices)
    edges = {}
    for (f, a), (g, b) in combinations(faces.items(), 2):
        edge = f & g
        if len(edge) == 2:
            require(lor(a, b) == 0, "Subhull has a non-right dihedral angle")
            edges[edge] = 2
    return incidence_code(list(faces), edges, edges)


def volume(vertices):
    return klein_volume(vertices, supporting_planes(vertices))


def extended_tiling(vertices, original, original_shape):
    """Seek a positive certificate consisting of the original example and octahedra."""
    placements = octahedra(vertices)
    for indices in right_angled_subhulls(vertices):
        if len(indices) != len(original):
            continue
        core = [vertices[i] for i in sorted(indices)]
        if shape(core) != original_shape:
            continue
        # Only a positive certificate is needed. In both saved examples each
        # extra octahedron lies outside one of the core's supporting planes.
        walls = []
        for normal in supporting_planes(core).values():
            wall = (-normal[0], *normal[1:])
            if any(dot(wall, v) > 0 for v in core):
                wall = tuple(-x for x in wall)
            walls.append(wall)
        outside = []
        for placement in placements:
            tile = [vertices[i] for i in placement]
            if any(all(dot(wall, v) >= 0 for v in tile) for wall in walls):
                outside.append((placement, tile))
        if any(separator(a, b) is None for (_, a), (_, b) in combinations(outside, 2)):
            continue
        if volume(core) + sum(volume(tile) for _, tile in outside) == volume(vertices):
            return sorted(indices), [placement for placement, _ in outside]
    raise ValueError("No mixed tiling certificate found")


def check_proper_subhulls(points):
    hulls = right_angled_subhulls(points)
    whole = frozenset(range(len(points)))
    require(whole in hulls, "Missing the full polyhedron")
    counts = Counter()
    for indices in hulls - {whole}:
        vertices = [points[i] for i in sorted(indices)]
        shape(vertices)
        result = decide(vertices)
        require(result["status"] == "tiled", "A proper subhull has no octahedral tiling")
        counts[len(vertices), len(result["tiles"])] += 1
    for (cusps, tiles), number in sorted(counts.items()):
        noun = "octahedron" if tiles == 1 else "octahedra"
        print(f"{cusps} cusps: {number} proper subhulls, {tiles} {noun} per subhull")
    return sum(counts.values())


def main():
    original = list(map(lorentz, cusp_set()))
    require(check_proper_subhulls(original) == 42, "Unexpected proper subhull count in P")
    require(decide(original)["status"] == "no octahedral tiling", "Original example tiles")
    print("528 chambers: every proper ideal right-angled subhull tiles by octahedra, "
          "and the whole polyhedron does not.")
    records = Path(__file__).resolve().parent / "results" / "other-counterexamples.json.gz"
    original_shape = shape(original)
    for record in json.loads(read_file(records)):
        vertices = list(map(tuple, record["cusps"]))
        core, extra = extended_tiling(vertices, original, original_shape)
        print(f"{record['index']} chambers: one copy of the 528-chamber example and "
              f"{len(extra)} regular ideal octahedra.")
        print(f"  Core cusp indices {core}")
        print(f"  Octahedron cusp indices {extra}")
    require(check_proper_subhulls(vertices_864()) == 99, "Unexpected proper subhull count at 864")
    print("864 chambers: all 99 proper ideal right-angled subhulls tile by octahedra.")


if __name__ == "__main__":
    main()
