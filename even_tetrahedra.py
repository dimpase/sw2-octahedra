"""Find or replay face-to-face triangulations of SW2 cusp hulls by the ideal tetrahedron of shape i."""
import argparse
import gzip
import hashlib
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import prod
from pathlib import Path

from verify import (check_boundary, cross, dot, evaluate, incidence_code, klein_volume, load_input, lor,
                    primitive, read_file, require, separator, supporting_planes, through)


def placements(vertices):
    """The three opposite products are proportional to squared cusp-triangle sides."""
    lengths = [[-lor(v, w) for w in vertices] for v in vertices]
    for a, b, c, d in combinations(range(len(vertices)), 4):
        x, y, z = sorted((lengths[a][b]*lengths[c][d],
                          lengths[a][c]*lengths[b][d],
                          lengths[a][d]*lengths[b][c]))
        if x == y and z == 2*x:
            yield (a, b, c, d)


def inward_covectors(vertices):
    walls = []
    for i in range(4):
        normal = primitive(through(*(v for j, v in enumerate(vertices) if i != j)))
        if dot(normal, vertices[i]) < 0:
            normal = tuple(-x for x in normal)
        walls.append(normal)
    return walls


def separated(left, right, left_walls, right_walls):
    for walls, other in ((left_walls, right), (right_walls, left)):
        if any(all(dot(wall, v) <= 0 for v in other) for wall in walls):
            return True
    return separator(left, right) is not None


def find_triangulation(vertices, faces, edges, index):
    if index % 12:
        return None
    tiles = list(placements(vertices))
    solids = [[vertices[i] for i in tile] for tile in tiles]
    walls = [inward_covectors(solid) for solid in solids]
    center = tuple(map(sum, zip(*vertices)))
    probes = [*vertices, center]

    @cache
    def values(wall):
        return [dot(wall, p) for p in probes]

    evaluations = [[values(wall) for wall in group] for group in walls]
    # A flag gives a point v + eps*w + eps^2*u + eps^3*center inside the hull.
    # Its four vectors span R^4, so no probe is on a tile plane for small eps > 0.
    # Every tiling covers each such point. The volume test handles the interior.
    needed = set()
    for face in faces:
        for edge in edges:
            if not edge <= face:
                continue
            a, b = sorted(edge)
            u = min(face - edge)
            for i, j in ((a, b), (b, a)):
                flag = (i, j, u, len(vertices))
                mask = 0
                for k, group in enumerate(evaluations):
                    if all(next(row[t] for t in flag if row[t]) > 0 for row in group):
                        mask |= 1 << k
                if not mask:
                    return None
                needed.add(mask)

    @cache
    def compatible(i, j):
        return separated(solids[i], solids[j], walls[i], walls[j])

    @cache
    def compatible_mask(i):
        return sum(1 << j for j in range(len(tiles))
                   if i != j and compatible(min(i, j), max(i, j)))

    # Each triangle in the interior must occur as a whole face of two tiles.
    owners = {}
    internal = []
    for i, tile in enumerate(tiles):
        inner = []
        for face in combinations(tile, 3):
            if not any(set(face) <= f for f in faces):
                owners[face] = owners.get(face, 0) | (1 << i)
                inner.append(face)
        internal.append(set(inner))

    def select(options, remaining, pending, count):
        if count == 0:
            return [] if not remaining and not pending else None
        if options.bit_count() < count:
            return None
        masks = [mask & options for mask in remaining]
        masks.extend(owners[f] & options for f in pending)
        choices = min(masks, key=lambda mask: (mask.bit_count(), mask), default=options)
        while choices:
            bit = choices & -choices
            choices ^= bit
            options ^= bit
            i = bit.bit_length() - 1
            rest = select(options & compatible_mask(i), [mask for mask in remaining if not mask & bit],
                          pending ^ internal[i], count - 1)
            if rest is not None:
                return [tiles[i], *rest]
        return None

    return select((1 << len(tiles)) - 1, needed, set(), index // 12)


def reflective_triangulation(vertices, faces, index):
    """Try every possible first tile. Reflection forces the tile across each interior face."""
    tiles = set(placements(vertices))
    cusp_index = {v: i for i, v in enumerate(vertices)}

    @cache
    def interior(triangle):
        return not any(set(triangle) <= face for face in faces)

    visited = set()
    for root in sorted(tiles):
        if root in visited:
            continue
        component = [root]
        visited.add(root)
        complete = True
        for tile in component:
            for opposite in tile:
                triangle = tuple(i for i in tile if i != opposite)
                if not interior(triangle):
                    continue
                cov = through(*(vertices[i] for i in triangle))
                normal = (-cov[0], *cov[1:])
                norm = lor(normal, normal)
                vertex = vertices[opposite]
                height = lor(normal, vertex)
                reflected = primitive(tuple(norm*x - 2*height*y for x, y in zip(vertex, normal)))
                other = cusp_index.get(reflected)
                if other is None:
                    complete = False
                    continue
                neighbour = tuple(sorted((*triangle, other)))
                require(neighbour in tiles, "Reflected tetrahedron has a different shape")
                if neighbour not in visited:
                    visited.add(neighbour)
                    component.append(neighbour)
        if complete:
            require(len(component)*12 == index, "Closed reflective component has incorrect volume")
            return component
    return None


def verify_tiling(vertices, faces, index, tiles):
    """Replay via dihedral angles, separating planes and rational Klein volumes."""
    require(12*len(tiles) == index, "Tetrahedron count and chamber index disagree")
    solids, boundaries = [], []
    triangles = Counter()
    total = Fraction(0)
    for tile in tiles:
        require(len(tile) == 4 and len(set(tile)) == 4 and
                all(type(i) is int and 0 <= i < len(vertices) for i in tile),
                "Invalid tetrahedron cusp indices")
        triangles.update(combinations(sorted(tile), 3))
        solid = [vertices[i] for i in tile]
        determinant = abs(dot(through(*solid[:3]), solid[3]))
        require(determinant > 0, "Flat tetrahedron")
        walls = inward_covectors(solid)
        normals = [(-w[0], *w[1:]) for w in walls]
        right = 0
        for a, b in combinations(normals, 2):
            d = lor(a, b)
            if d == 0:
                right += 1
            else:
                require(d < 0 and 2*d*d == lor(a, a)*lor(b, b),
                        "Unexpected tetrahedron dihedral angle")
        require(right == 2, "Expected two right edges")
        for other, other_walls in zip(solids, boundaries):
            require(separated(solid, other, walls, other_walls), "Overlapping tiles")
        total += Fraction(determinant, prod(v[0] for v in solid))
        solids.append(solid)
        boundaries.append(walls)
    require(total == klein_volume(vertices, faces), "Incomplete cover in the Klein ball")
    for triangle, multiplicity in triangles.items():
        external = any(set(triangle) <= face for face in faces)
        require(multiplicity == (1 if external else 2), "Unmatched triangular face")


def representatives(paths):
    by_shape = {}
    coordinate_cuts = set()
    for path in paths:
        for group in load_input(path)["polyhedra"]:
            vertices, faces, edges, orders = check_boundary(group)
            code = incidence_code(faces, edges, orders)
            key = hashlib.sha256(repr(code).encode()).hexdigest()
            if key not in coordinate_cuts:
                cells = {evaluate(w) for w in group["words"]}
                if all(cross(g, i) in cells for g in cells for i in (1, 4)):
                    coordinate_cuts.add(key)
            if key not in by_shape or vertices < by_shape[key][0]:
                by_shape[key] = (vertices, faces, edges, group["index"], 4 in orders.values())
    return by_shape, coordinate_cuts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census", nargs="+", type=Path, help="SW2 chamber-word TOML or TOML.gz")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", type=Path, help="search and save the cusp-index witnesses")
    mode.add_argument("--check", type=Path, help="verify the saved witnesses against the chambers")
    args = parser.parse_args()
    shapes, coordinate_cuts = representatives(args.census)
    saved = json.loads(read_file(args.check)) if args.check else {}
    if args.check:
        require(set(saved) == set(shapes), "Certificate and census have different shapes")
    counts = Counter()
    for key, (vertices, faces, edges, index, has_quarter) in sorted(shapes.items()):
        reflected = reflective_triangulation(vertices, faces, index)
        if args.check:
            record = saved[key]
            require(record["cusps"] == list(map(list, vertices)) and record["index"] == index,
                    "The certificate refers to a different cusp hull")
            require(record["reflective"] == (reflected is not None), "Reflective test disagrees")
            tiles = record["tiles"]
        else:
            tiles = reflected if reflected is not None else find_triangulation(vertices, faces, edges, index)
            saved[key] = dict(cusps=vertices, index=index, tiles=tiles, reflective=reflected is not None)
        if tiles is not None:
            verify_tiling(vertices, faces, index, tiles)
        elif args.check:
            require(reflected is None and find_triangulation(vertices, faces, edges, index) is None,
                    "Missed a triangulation")
        counts[index, has_quarter, tiles is not None, reflected is not None] += 1
    if args.write:
        data = (json.dumps(saved, sort_keys=True, separators=(",", ":")) + "\n").encode()
        args.write.write_bytes(gzip.compress(data, mtime=0) if args.write.suffix == ".gz" else data)
    for (index, quarter, tiled, reflective), count in sorted(counts.items()):
        angles = "with a pi/4 edge" if quarter else "right-angled"
        outcome = "reflective" if reflective else "face-to-face, nonreflective"
        if not tiled:
            outcome = "no face-to-face triangulation"
        print(f"{index} SW2 chambers, {angles}, {outcome}: {count}")
    covered = sum(n for (_, _, tiled, _), n in counts.items() if tiled)
    print(f"{covered} of {len(shapes)} types triangulated.")
    print(f"{len(coordinate_cuts)} types have an input embedding using only wall types 2 and 3.")


if __name__ == "__main__":
    main()
