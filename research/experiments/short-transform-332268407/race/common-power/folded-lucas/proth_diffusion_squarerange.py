"""Exact valuation tails for the strict divisor cutoff in the unfolded triangle."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L


HEIGHTS = (1, 3, 5, 7)


def prime_table(limit):
    """Return a prime divisor at each odd index above one."""
    table = list(range(limit+1))
    for p in range(3, isqrt(limit)+1, 2):
        if table[p] == p:
            for n in range(p*p, limit+1, 2*p):
                table[n] = p
    return table


def roots(c, n, table):
    """All roots of c modulo odd n, by lifting and the Chinese remainder theorem."""
    if n == 1:
        return (0,)
    p = table[n]
    m = n//p
    if m % p == 0:
        if c == p:
            return ()
        return tuple(x + m * (((c-x*x)//m)*pow(2*x, -1, p) % p)
                     for x in roots(c, m, table))
    if c == p:
        local = (0,)
    else:
        if pow(c, (p-1)//2, p) != 1:
            return ()
        y = int(fmpz(c).sqrtmod(p))
        local = (y, p-y)
    inverse = pow(m, -1, p)
    return tuple(x + m * ((y-x)*inverse % p)
                 for x in roots(c, m, table) for y in local)


def pairs(h, r, c, n, table):
    """One member of each pair +/-a modulo 16n."""
    if n % 8 not in (1, 7):
        return ()
    offset = c*pow(4, h-r, 32)
    e = next(i for i in (1, 3, 5, 7) if (offset-i*i) % 32 in (n % 32, -n % 32))
    inverse = pow(16, -1, n)
    scale = pow(2, h-r, n)
    return tuple(e + 16 * ((x*scale-e)*inverse % n) for x in roots(c, n, table))


def boundaries(h, r, table):
    """Enumerate the nonempty residue tests for nu_2(i)=r."""
    assert 2 <= r <= h//2
    for c in HEIGHTS:
        radius = c << (2*(h-2*r))
        for n in range(1, isqrt((radius-1)//4)+1, 2):
            residues = pairs(h, r, c, n, table)
            if residues:
                yield c, n, radius-4*n*n, residues


def mask(h, r, table, top):
    value = 0
    for c, n, radicand, residues in boundaries(h, r, table):
        end = top(c, n, radicand, r) % (16*n)
        for a in residues:
            if (a <= end) != (16*n-a <= end):
                value ^= 1 << c
    return value


def exact(c, n, radicand, r):
    return (fmpz(radicand) << (2*r)).isqrt()


def tail(h, start, top=exact):
    """Return a mask for each exact valuation, from start to the largest possible."""
    table = prime_table(isqrt(((7 << (2*(h-2*start)))-1)//4))
    return [mask(h, r, table, top) for r in range(start, h//2+1)]


def target():
    """Use the already checked remainders of proth_diffusion_triangularpair.md."""
    h = (L+1)//2
    first = 41_524_099
    assert h == 2*first+3
    remainders = {
        (1, 1): 15, (3, 1): 51, (3, 4): 217, (5, 1): 50, (5, 4): 0,
        (7, 1): 36, (7, 4): 121, (7, 7): 113, (7, 9): 409,
    }

    def reuse(c, n, radicand, r):
        shift = r-first
        t = n << (2*shift)
        assert radicand << (4*shift) == 4*(16*c-t*t)
        return remainders.pop((c, t)) >> shift

    result = tail(h, first, reuse)
    assert not remainders and result == [0x28, 0x88]
    print("Target exact masks from r =", first, bytes(result).hex(' '))


def direct(h):
    """Test the original i,m,v inequalities, only skipping i not divisible by four."""
    result = [0]*(h//2-1)
    for c in HEIGHTS:
        goal = c << (2*h)
        for i in range(4, isqrt(goal-1)+1, 4):
            r = (i & -i).bit_length()-1
            remainder = goal-i*i
            for m in range(1, isqrt((remainder-1)//4)+1):
                v, rem = divmod(remainder, m)
                if not rem and (v-4*m) % 32 in (1, 31):
                    result[r-2] ^= 1 << c
    return result


def controls():
    table = prime_table(127)
    checks = 0
    for h, r in ((15, 2), (21, 5)):
        for c in HEIGHTS:
            base = c << (2*(h-r))
            for n in range(1, 128, 2):
                direct_roots = {w for w in range(1, 16*n, 2)
                                if (base-w*w) % (32*n) in (n, 31*n)}
                selected = pairs(h, r, c, n, table)
                assert direct_roots == set(selected) | {16*n-a for a in selected}
                assert len(direct_roots) == 2*len(selected)
                checks += 1
    levels = 0
    for h in range(4, 10):
        actual = tail(h, 2)
        assert actual == direct(h)
        levels += len(actual)
    print("Residue tests and exact valuation masks", checks, levels)


def squarefree(n):
    value = 1
    for p, exponent in fmpz(n).factor():
        if exponent % 2:
            value *= int(p)
    return value


def growth(k):
    """Check distinct radicals by factoring small inputs in every layer of a tail."""
    h = k+5
    table = prime_table(isqrt(7 << (2*k)))
    counts = Counter()
    first = {c: set() for c in HEIGHTS}
    for r in range(2, h//2+1):
        for c, n, radicand, _ in boundaries(h, r, table):
            u = squarefree(radicand)
            counts[u] += 1
            if r == 2:
                assert u % 8 == 7 and u not in first[c]
                first[c].add(u)
    if (k+2) % 3 == 0:
        lower = (k+2)//3
        if lower >= 4:
            for n in range(1, 1 << lower, 2):
                if n % 8 not in (1, 7):
                    continue
                m = abs(n**3-3*n*(1 << (2*lower-2)))
                assert m % 8 in (1, 7)
                u = squarefree((1 << (2*lower))-n*n)
                assert u == squarefree((1 << (2*k))-m*m)
                assert u in first[1] and counts[u] > 1
    unique = [sum(counts[u] == 1 for u in first[c]) for c in HEIGHTS]
    print("k, admissible, unique across tail", k, list(map(len, first.values())), unique)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    controls()
    target()
    for k in (4, 8, 10, 12, 14, 16):
        growth(k)
    print("CPU seconds", round(process_time()-start_time, 4))
