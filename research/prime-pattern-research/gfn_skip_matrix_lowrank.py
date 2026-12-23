"""Test two or three shared products in the paired generalized Fermat carry."""

from argparse import ArgumentParser
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
from random import Random
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_skip_counts import CARRIES, TILES, instructions
from gfn_skip_matrix_rank import SHIFTS, binary_rank
from gfn_skip_parity_shift import columns
from gfn_skip_root_lift import CASES, FIELDS, R, root_caps
from gfn_skip_root_stalls import role_paths


# Each point is one possible column after subtracting its first row.
# Dotting with the signed cofactors computes the determinant up to sign.
CHECKER = r"""
#include <cstdint>
#include <cstdio>

using U = unsigned int;
static_assert(sizeof(U) == 4);
struct Point {
    U a, b, c, d;
};

Point operator-(Point x, Point y) {
    return {x.a-y.a, x.b-y.b, x.c-y.c, x.d-y.d};
}

Point normal(Point x, Point y, Point z) {
    const U ab = x.a*y.b-x.b*y.a, ac = x.a*y.c-x.c*y.a, ad = x.a*y.d-x.d*y.a;
    const U bc = x.b*y.c-x.c*y.b, bd = x.b*y.d-x.d*y.b, cd = x.c*y.d-x.d*y.c;
    return {bc*z.d-bd*z.c+cd*z.b, ad*z.c-ac*z.d-cd*z.a,
            ab*z.d-ad*z.b+bd*z.a, ac*z.b-ab*z.c-bc*z.a};
}

U dot(Point x, Point y) {
    return x.a*y.a+x.b*y.b+x.c*y.c+x.d*y.d;
}

int main() {
    int n[5];
    Point p[5][256];
    while (std::scanf("%d", &n[0])==1) {
        for (int i=0; i<5; ++i) {
            if (i && std::scanf("%d", &n[i])!=1) return 2;
            if (n[i]<1 || n[i]>256) return 3;
            for (int j=0; j<n[i]; ++j) {
                auto& x = p[i][j];
                if (std::scanf("%u%u%u%u", &x.a, &x.b, &x.c, &x.d)!=4) return 4;
            }
        }
        uint64_t hits = 0;
        for (int i=0; i<n[0]; ++i) {
            const Point anchor = p[0][i];
            for (int j=0; j<n[1]; ++j) {
                const Point x = p[1][j]-anchor;
                for (int k=0; k<n[2]; ++k) {
                    const Point y = p[2][k]-anchor;
                    for (int l=0; l<n[3]; ++l) {
                        const Point v = normal(x,y,p[3][l]-anchor);
                        const U target = dot(v,anchor);
                        U count = 0;
                        for (int t=0; t<n[4]; ++t) count += dot(v,p[4][t])==target;
                        hits += count;
                    }
                }
            }
        }
        std::printf("%llu\n", (unsigned long long)hits);
    }
}
"""


def minor(matrix, limits):
    """Choose a five-row, five-column minor minimizing the number of lifts."""
    assert min(FIELDS)*5 > R+4
    cells = []
    for q, row in zip(FIELDS, matrix, strict=True):
        choices = []
        for value, bound in zip(row[:11], limits, strict=True):
            assert abs(value) <= min(q//2, bound)
            choices.append([value+k*q for k in SHIFTS if abs(value+k*q) <= bound])
        cells.append(choices)

    def score(rows):
        costs = sorted((prod(len(cells[i][j]) for i in rows), j) for j in range(11))
        return prod(cost for cost, _ in costs[:5]), rows, costs[:5]

    cost, rows, selected = min(map(score, combinations(range(11), 5)))
    points = []
    for count, j in selected:
        reps = product(*(cells[i][j] for i in rows))
        points.append([tuple((v-values[0]) % R for v in values[1:]) for values in reps])
        assert count == len(points[-1])
    print("Rows, (choices, column), configurations", rows, selected, cost)
    return points


def rank(matrix):
    """The imported binary_rank subtracts the first row."""
    return binary_rank([[x-row[0] for x in row[1:11]] for row in matrix])


def oracle(points):
    """Expand all 24 signed permutations using unbounded integers."""
    terms = []
    for perm in permutations(range(4)):
        inversions = sum(perm[i] > perm[j] for i, j in combinations(range(4), 2))
        terms.append(((-1)**inversions, perm))
    total = 0
    for anchor, *rest in product(*points):
        det = sum(sign*prod(row[j]-anchor[j] for row, j in zip(rest, perm, strict=True))
                  for sign, perm in terms)
        total += det % R == 0
    return total


def controls():
    rng = Random(20261221)
    cases = []
    for _ in range(8):
        points = [[tuple(rng.randrange(R) for _ in range(4)) for _ in range(2)] for _ in range(5)]
        # Include a copy of the anchor and a nontrivial affine relation.
        points[4].append(points[0][0])
        points[4].append(tuple((x+y-z) % R for x, y, z in
                               zip(points[1][0], points[2][1], points[3][0], strict=True)))
        cases.append(points)
    for bits in (7, 8):
        # The diagonal simplex has determinant 2^28 or 2^32.
        axes = [[tuple((1 << bits)*int(i == j) for j in range(4))] for i in range(4)]
        cases.append([[(0, 0, 0, 0)], *axes])
    return cases


def assembly(folder):
    header, *blocks = (folder/"assembly.txt").read_text().split("Function : ")
    chosen = [s for s in blocks if s.startswith(("_ZN9skip_ring8pipeline", "_ZN14skip_transform6detail"))]
    return instructions("Function : ".join([header, *chosen]), False)


def tariff(kernels, a, matrix):
    """Match paired constants to actual regular-path wide multiplies."""
    code, = [v for k, v in kernels.items() if f"8pipelineILi{a}E" in k]
    _, routes = role_paths(code)
    path = routes[False][0]
    pairs = {v: row[j ^ 1] for row in matrix for j, v in enumerate(row)}
    assert len(pairs) == 132
    waiting = {}
    seen = set()
    products = 0
    for pc in path:
        line = code[pc]
        add = re.fullmatch(r"IADD3 (R\d+), -?R\d+, (-?0x[a-f0-9]+), RZ", line)
        if add and int(add[2], 16) in pairs:
            v = int(add[2], 16)
            assert add[1] not in waiting and v not in seen
            waiting[add[1]] = v
            seen.add(v)
        wide = re.fullmatch(r"IMAD.WIDE R\d+, (R\d+), (R\d+), .+", line)
        if wide and wide[1] in waiting and wide[2] in waiting:
            assert pairs[waiting.pop(wide[1])] == waiting.pop(wide[2])
            products += 1
    assert not waiting and seen == pairs.keys() and products == 66
    issues = {1: 168112544, 3: 168309152}[a]
    core = products+len(seen)
    print("Carry, adds, wide products", len(path), len(seen), products)
    for dots in (0, 2, 3):
        removed = core-dots*(18+11)
        print("Dots, removed, fraction", dots, removed, removed*CARRIES*TILES/issues)


def scan(cases):
    stream = []
    for case in cases:
        assert len(case) == 5
        for col in case:
            stream.append(str(len(col)))
            stream.extend(" ".join(map(str, vector)) for vector in col)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"minor"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", "-x", "c++",
             "-", "-o", str(exe)], input=CHECKER, text=True, check=True)
        result = run([exe], input="\n".join(stream), text=True, capture_output=True, check=True)
    return list(map(int, result.stdout.split()))


def audit(folder):
    cases = controls()
    expected = list(map(oracle, cases))
    assert all(0 < n < 64 for n in expected[:-2]) and expected[-2:] == [0, 1]
    caps = list(map(max, *root_caps()))
    limits = [R//2+2-caps[j ^ 1] for j in range(10)]+[R//2+2]
    for name, (shift, d, _) in CASES.items():
        if folder:
            kernels = assembly(folder/name)
        for a in (1, 3):
            old, shifted = columns((d << shift)**4, a)
            r = rank(old.matrix)
            assert r == rank(shifted.matrix) > 3
            print("Point, multiplier, binary rank", name, a, r)
            if folder:
                tariff(kernels, a, shifted.matrix)
            cases.append(minor(old.matrix, limits))
    hits = scan(cases)
    print("Control hits", hits[:len(expected)])
    print("Vanishing determinants", hits[len(expected):])
    assert hits == expected+[0]*4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    parser = ArgumentParser()
    parser.add_argument("--assembly", type=Path, help="integrated one and four worker directories")
    audit(parser.parse_args().assembly)
