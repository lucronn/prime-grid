"""Compute the square-height parity by a finite Farey transfer and positive triples."""

from collections import Counter
from functools import cache
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L
from proth_diffusion_walk import divisors


MOD = 32


def transfer(w):
    """Project the weighted edges from both half-size preimages."""
    def weight(a, b):
        result = 0
        if a % 2:
            result ^= w[a][2*b % MOD]
            if not b % 2:
                result ^= w[a][(2*b-a) % MOD] ^ w[a][(2*b+a) % MOD]
        if b % 2:
            result ^= w[2*a % MOD][b]
            if not a % 2:
                result ^= w[(2*a-b) % MOD][b] ^ w[(2*a+b) % MOD][b]
        return result

    return tuple(tuple(weight(a, b) for b in range(MOD)) for a in range(MOD))


@cache
def tables(scale):
    weights = [tuple(tuple(int(scale*a*b % MOD in (1, 31))
                           for b in range(MOD)) for a in range(MOD))]
    for _ in range(4):
        weights.append(transfer(weights[-1]))
    assert not any(map(any, weights[-1]))
    return weights


def marked(stage, odd_norm, even_norm):
    """Local rule for the odd vertex against the unique even one."""
    if stage == 1:
        return (odd_norm-even_norm) % 32 == 1
    if stage == 3:
        return odd_norm % 8 == 5 and (
            even_norm % 64 == 16 or (even_norm % 16 == 4 and odd_norm % 16 == 5))
    if stage == 4:
        return odd_norm % 8 == 1 and even_norm % 16 == 4
    return False


def farey(u, j, d, weights):
    """Vertical ray at (u+i*j)/d. Each vertex stores denominator and signed error."""
    a = b = 1
    c, e = u, d-u
    triangle = ((a, c), (b, -e), (0, d))
    hits = 0
    while c*e > j*j*a*b:
        hits += weights[a % MOD][b % MOD]
        triangle = ((a, c), (b, -e), (a+b, c-e))
        if c < e:
            e -= c
            b += a
        else:
            c -= e
            a += b
    return hits, triangle


def correction(j, triangle, weights):
    def norm(vertex):
        q, delta = vertex
        return delta*delta+j*j*q*q

    even, = (v for v in triangle if v[0] % 2 == 0)
    b = even[0]
    return sum(weights[(a-b) % MOD][(a+b) % MOD]
               for a, delta in triangle if a % 2 and norm((a, delta)) > norm(even))


def check_projection():
    tests = 0
    for j in (2, 4, 8):
        for low in (1, 5, 9, 13):
            rows = tables((low*low+j*j) % MOD)
            for stage, w in enumerate(rows[:-1], 1):
                for a in range(1, 32, 2):
                    for b in range(0, 32, 2):
                        scale = low*low+j*j
                        assert w[(a-b) % 32][(a+b) % 32] == marked(
                            stage, scale*a*a, scale*b*b)
                for k in range(2, 9):
                    d = 1 << k
                    for u in range(1, d, 2):
                        left = farey(u, j, 2*d, w)[0]+farey(u+d, j, 2*d, w)[0]
                        hits, triangle = farey(u, j, d, rows[stage])
                        assert (left-hits-correction(j, triangle, w)) % 2 == 0
                        tests += 1
    print("Projection checks and residue checks", tests, 3*4*4*16*16)


def children(x, y, z):
    """Fold the odd parameter against either distinct even parameter."""
    small = 2*min(x, y)
    yield abs(x-y), small, small+4*z
    if y != z:
        small = 2*min(x, z)
        yield abs(x-z), small, small+4*y


def tree_counts(level):
    """The three tests at a child use only residues modulo 32."""
    first = third = fourth = 0
    for x, y, z in level:
        # (y+z)/4 == -(y/2)(z/2)/x modulo 16.
        n = (x-(y//2)*(z//2)*pow(x, -1, 16)) % 16
        assert n == (x+(y+z)//4) % 16
        first += x % 32 == 1 and y % 4 == 0
        third += n % 8 == 5 and (y % 16 == 8 or (y % 8 == 4 and n == 5))
        fourth += n % 8 == 1 and y % 8 == 4
    return first, third, fourth


def direct(h):
    """Independent count using ordinary factors of 4^h-i^2."""
    count = 0
    for i in range(1, 1 << h):
        rest = (1 << (2*h))-i*i
        factors = [(int(p), int(e)) for p, e in fmpz(rest).factor() if p != 2]
        for v in divisors(factors):
            m = rest//v
            count += v > 4*m and (v-4*m) % 32 in (1, 31)
    return count


def lattice_triples(r):
    """Recover the sorted triples from terminal triangles over the HNF list."""
    triples = []
    p = 1 << r
    for k in range(1, r):
        d, j = 1 << k, p >> k
        for u in range(1, d, 4):
            _, tri = farey(u, j, d, tables(1)[0])
            even, = (v for v in tri if not v[0] % 2)
            first, last = (v for v in tri if v[0] % 2)
            norms = [q*q*j*j+delta*delta for q, delta in (even, first, last)]
            x = (norms[1]+norms[2]-norms[0])//2
            y, z = sorted([norms[1]-x, norms[2]-x])
            assert x*y+x*z+y*z == p*p and min(x, y) > 0
            triples.append((x, y, z))
    return triples


def full_check(h):
    """Compare every layer to its two nonzero corrections at a valid height."""
    original = 0
    profiles = Counter()
    for t in range(h-7):
        d, j = 1 << (h-t+1), 1 << (t+1)
        for u in range(1, d, 4):
            w = tables((u*u+j*j) % 32)[0]
            original += farey(u, j, d, w)[0]
        for stage in (1, 3 if t == 0 else 4):
            reduced = d >> stage
            for u in range(1, reduced, 4):
                w = tables((u*u+j*j) % 32)[stage-1]
                _, tri = farey(u, j, reduced, w)
                profiles[stage] += correction(j, tri, w)
    print("Full Farey count and corrections before adding high-j lattices",
          original, [profiles[k] for k in (1, 3, 4)])
    return original, profiles


def controls(last):
    level = [(3, 2, 2)]
    rows = {}
    for r in range(2, last+3):
        if r > 2:
            fixed = ((1 << (2*r-2))-1, 2, 2)
            level = [fixed] + [child for parent in level for child in children(*parent)]
        assert len(level) == 1 << (r-2)
        if r <= 12:
            assert sorted(level) == sorted(lattice_triples(r))
        if r >= 3:
            rows[r] = tree_counts(level)
        h = r-2
        if h < 5:
            continue
        pieces = [rows[h+2][0], rows[h][1], rows[h-1][2]]
        expected = direct(h)
        assert sum(pieces) % 2 == expected % 2
        print("h, strict count, three tree counts", h, expected, pieces)
        if h == last:
            original, corrections = full_check(h)
            assert original == expected
            assert [(corrections[k]+offset) % 2 for k, offset in ((1, 1), (3, 0), (4, 1))] == [
                v % 2 for v in pieces]


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert (L+1)//2 == 83_048_201
    check_projection()
    controls(16)
    print("CPU seconds", round(process_time()-start, 4))
