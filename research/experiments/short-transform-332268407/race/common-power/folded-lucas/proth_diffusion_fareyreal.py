"""Nonsquare strict heights via real quadratic geodesics and Farey triangles."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_farey import children, correction, farey, transfer
from proth_diffusion_walk import divisors


HEIGHTS = (3, 5, 7)
SCALES = range(1, 32, 4)


@cache
def forms(c):
    """An edge uses opposite endpoint signs. A triangle uses one negative vertex."""
    edges = []
    triangles = []
    for r in range(-isqrt(c), isqrt(c)+1):
        for n in range(1, c+1):
            m, rem = divmod(c-r*r, n)
            if rem:
                continue
            if abs(m-n) < 2*abs(r):
                edges.append((m, n, r))
            if m-n+2*r > 0:
                triangles.append((n, m, m-n+2*r))
    return edges, triangles


@cache
def weights(c, scale):
    edges, triangles = forms(c)
    assert sum(scale*n % 32 in (1, 31) for n, m, ell in triangles) % 2 == 0

    def entry(a, b):
        return sum(scale*(m*b*b-n*a*a-2*r*a*b) % 32 in (1, 31)
                   for m, n, r in edges) % 2

    rows = [tuple(tuple(entry(a, b) for b in range(32)) for a in range(32))]
    for stage in range(3):
        w = rows[stage]
        for a in range(32):
            for b in range(32):
                assert w[a][b] == w[b][a] == w[-a][b]
        rows.append(transfer(w))
    assert not any(map(any, rows[-1]))
    return rows


@cache
def marks(c):
    """Resolve all transfer weights by the odd and even squared norms."""
    table = {}
    for scale in SCALES:
        for stage, w in enumerate(weights(c, scale)[:-1], 1):
            for a in range(1, 32, 2):
                for b in range(0, 32, 2):
                    key = stage, scale*a*a % 32, scale*b*b % 64
                    value = w[(a-b) % 32][(a+b) % 32]
                    assert table.setdefault(key, value) == value
    return table


def local(c, x, y, z):
    """Count stage-zero minority vertices with the geodesic on their side."""
    triangles = forms(c)[1]
    hits = 0
    for a, b, d in ((x, y, z), (y, z, x), (z, x, y)):
        for n, m, ell in triangles:
            difference = n*a-m*b-ell*d
            hits += difference > 0 and difference % 32 in (1, 31)
    return hits


def projected(c, stage, x, y, z):
    """Count marked odd vertices at stages one through three."""
    table = marks(c)
    even = y+z
    return sum(table[stage, odd % 32, even % 64]
               for odd in (x+y, x+z) if odd > even)


def triple(triangle, j):
    def norm(vertex):
        q, delta = vertex
        return delta*delta+j*j*q*q

    even, = (norm(v) for v in triangle if not v[0] % 2)
    first, second = (norm(v) for v in triangle if v[0] % 2)
    x = (first+second-even)//2
    return x, first-x, second-x


def geodesics(c, u, j, d):
    """Enumerate integer forms whose geodesic is strictly above the point."""
    count = 0
    for a in range(1, isqrt(c*d*d-1)//j+1, 2):
        if (u*u+j*j)*a % 32 not in (1, 31):
            continue
        radius = isqrt(c*d*d-1-j*j*a*a)
        for b in range(-((a*u+radius)//d), (radius-a*u)//d+1):
            count += (b*b-c) % a == 0
    return count


def check_rays():
    total = 0
    for c in HEIGHTS:
        for d in (128, 256, 512):
            for j in (2, 4, 8, 16, 64, 256):
                direct = 0
                total_marks = 0
                for u in range(1, d, 4):
                    w = weights(c, (u*u+j*j) % 32)[0]
                    hits, triangle = farey(u, j, d, w)
                    nearby = local(c, *triple(triangle, j))
                    ordinary = geodesics(c, u, j, d)
                    assert (ordinary-nearby-hits) % 2 == 0
                    direct += ordinary
                    total_marks += nearby
                    total += 1
                for stage in range(1, 4):
                    for u in range(1, d >> stage, 4):
                        w = weights(c, (u*u+j*j) % 32)[stage-1]
                        _, tri = farey(u, j, d >> stage, w)
                        hits = projected(c, stage, *triple(tri, j))
                        assert hits == correction(j, tri, w)
                        total_marks += hits
                assert (direct-total_marks) % 2 == 0
    print("Individual geodesic parity checks", total)


def boundaries(c):
    rows = []
    for stage in range(4):
        row = []
        for k in range(1, 7-stage):
            d = 1 << k
            j = 1 << (14-stage-k)
            hits = 0
            for u in range(1, d, 4):
                point = j*j-u*(d-u), u*d, (d-u)*d
                hits += projected(c, stage, *point) if stage else local(c, *point)
            row.append(hits)
        rows.append(row)
    assert sum(map(sum, rows)) % 2 == (c == 5)
    print("Omitted counts", c, rows)


def check_combined():
    tables = [marks(c) for c in HEIGHTS]
    for stage, a, e in tables[0]:
        expected = False
        if stage == 2:
            expected = e == 16 or (e % 16 == 4 and a % 16 in (9, 13))
        if stage == 3:
            expected = e % 16 == 4
        assert sum(table[stage, a, e] for table in tables) % 2 == expected


def direct(c, h):
    """Count strict divisors of c times 4^h minus i squared independently."""
    target = c << (2*h)
    count = 0
    for i in range(1, isqrt(target)+1):
        rest = target-i*i
        factors = [(int(p), int(e)) for p, e in fmpz(rest).factor() if p != 2]
        for v in divisors(factors):
            m = rest//v
            count += v > 4*m and (v-4*m) % 32 in (1, 31)
    return count


def check_levels(last):
    level = [(3, 2, 2)]
    rows = {}
    for r in range(2, last+2):
        if r > 2:
            root = ((1 << (2*r-2))-1, 2, 2)
            level = [root]+[child for parent in level for child in children(*parent)]
        if r < 4:
            continue
        h = r-1
        for c in HEIGHTS:
            rows[c, r, 0] = sum(local(c, *point) for point in level)
            for stage in (1, 2, 3):
                rows[c, r, stage] = sum(projected(c, stage, *point) for point in level)
            if h < 6:
                continue
            pieces = [rows[c, r-stage, stage] for stage in range(4)]
            expected = direct(c, h)
            print("c, h, strict count, four marks", c, h, expected, pieces)
            assert (sum(pieces)+(c == 5)-expected) % 2 == 0
            if h == last:
                actual = 0
                for t in range(h-6):
                    j, d = 2 << t, 1 << (h-t)
                    actual += sum(geodesics(c, u, j, d) for u in range(1, d, 4))
                assert expected == actual


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_combined()
    for height in HEIGHTS:
        boundaries(height)
    check_rays()
    check_levels(13)
    print("CPU seconds", round(process_time()-start, 4))
