"""Mixed-pair descent and finite ray states for the fifth bit of the 31-row."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_ray import form, stock
from quadratic_line_radius_strip_singular_hecke import divisor_mark


def square(n):
    return n > 0 and isqrt(n)**2 == n


def binary(B, d, e):
    """Parity of B = d*x^2 + e*y^2 for positive odd x,y."""
    parity = 0
    for y in range(1, isqrt(B//e)+1, 2):
        x2, rem = divmod(B-e*y*y, d)
        if rem == 0 and x2 % 2 and square(x2):
            parity ^= 1
    return parity


def reduced(B, coarse):
    if B % 8 == 1:
        return binary(B, 1, 16) ^ binary(B, 1, 48)
    if B % 8 == 3:
        return binary(B, 3, 8)
    required = 1 if coarse == 9 else 9
    if B % 8 == 5:
        return int((B-4) % 16 == required) * binary(B, 1, 4)
    return int(3*(B-4) % 16 == required) * binary(B, 3, 4)


def mixed_checks():
    counts = Counter()
    for B in range(1, 2048, 6):
        odds = range(1, isqrt(8*B)+1, 2)
        buckets = {r: [v*v for v in odds if v*v % 32 == r] for r in (1, 9, 17, 25)}
        for r in (1, 9):
            direct = 0
            for w2 in buckets[r]:
                for x2 in buckets[r+16]:
                    y2, rem = divmod(8*B-w2-x2, 6)
                    direct ^= int(not rem and y2 % 2 and square(y2))
            assert direct == reduced(B, r)
            counts["comparisons"] += 1
            counts["changed by mixed pairs"] += direct
    assert counts["changed by mixed pairs"]
    print("Mixed-pair checks", dict(counts))


def canonical(t):
    return min(t % 16, -t % 16)


def toggle(states, key):
    if key in states:
        states.remove(key)
    else:
        states.add(key)


def ray_table(factors, forms, cube=False):
    states = {(1, canonical(9))}
    b = 1
    for q in factors:
        u, v = forms[q]
        plus = 9*(u+4*v) % 16
        minus = q*pow(plus, -1, 16) % 16
        power = 3 if cube and q == 7 else 1
        b *= q**power
        more = set()
        for c, t in states:
            for k in range(power+1):
                key = ((c+power-2*k) % 3, canonical(t*plus**(power-k)*minus**k))
                toggle(more, key)
        states = more
    residues = set()
    for c, t in states:
        if c == 0:
            trace = t+2*b*pow(t, -1, 16)
            toggle(residues, trace**2 % 32)
    return b, residues


def correction(b, modulus):
    answer = set()
    for y in range(1, isqrt(8*b//31)+1, 2):
        x2 = 8*b-31*y*y
        if square(x2):
            toggle(answer, x2 % modulus)
    return answer


def products():
    forms = {}
    for u in range(-19, 20, 2):
        for v in range(-9, 10, 2):
            q = form(u, v)
            if q <= 251 and q != 31 and fmpz(q).is_prime():
                value = canonical(9*(u+4*v))
                a, b = forms.setdefault(q, (u, v))
                assert canonical(9*(a+4*b)) == value
    ordinary, cubed = [], []
    for n in (2, 3, 4):
        for factors in combinations(sorted(forms), n):
            b = prod(factors)
            if b % 3 != 1 or b >= 500_000:
                continue
            if b < 50_000:
                assert ray_table(factors, forms) == (b, correction(b, 32))
                ordinary.append((b, factors))
            if n == 4 and 7 in factors:
                before = correction(b, 32)
                after = correction(49*b, 32)
                assert ray_table(factors, forms) == (b, before)
                assert ray_table(factors, forms, True) == (49*b, after)
                assert after == {r ^ 16 for r in before}
                cubed.append((49*b, factors))
    assert cubed
    print("Form primes, ordinary products, cubed controls", len(forms), len(ordinary), len(cubed))
    return sorted(ordinary), min(cubed)


def row(b, factors, j, stats, cubed=False):
    B = b*31**(2*j)
    A = 8*B
    full, diagonal, primitive, finer = set(), set(), set(), set()
    for w in range(1, isqrt(A-1)+1, 2):
        if w % 3 == 0:
            continue
        w2 = w*w
        label = A-w2
        f = divisor_mark(label)
        stats["full visits"] += 1
        if f:
            toggle(full, w2 % 32)
        y2, rem = divmod(4*B-w2, 3)
        if not rem and y2 % 2 and square(y2):
            toggle(diagonal, w2 % 32)
        if not j or w % 31 == 0:
            continue
        stats["primitive visits"] += 1
        if not f:
            continue
        toggle(primitive, w2 % 32)
        toggle(finer, w2 % 64)
        primes = [(int(p), e) for p, e in fmpz(label).factor() if e % 2]
        assert len(primes) == 1 and primes[0][1] % 4 == 1
        p = primes[0][0]
        assert p % 24 == 7 and fmpz(p).is_prime()
        for q in (*factors, 31):
            if cubed and q == 7:
                continue
            assert w % q and pow(q, (p-1)//2, p) == 1
        stats["primes" if label == p else "extras"] += 1
    for r in (1, 9):
        mixed = reduced(B, r)
        for s in (r, r+16):
            assert (s in full) == ((s in diagonal) ^ mixed)
    if j and len(factors) >= 2:
        assert primitive == correction(b, 32)
        stats["mod64 misses"] += finer != correction(b, 64)
    return full, diagonal, primitive


def checks(ordinary, cube):
    first = [x for r in (1, 3, 5, 7) for x in [z for z in ordinary if z[0] % 8 == r][:2]]
    assert len(first) == 8
    print("First, fresh and cubed bases", [b for b, _ in first], [b for b, _ in ordinary[:2]], cube)
    results = {}
    for j, cases in ((0, first), (1, first), (2, ordinary[:2])):
        stats = Counter()
        for b, factors in cases:
            full, diagonal, actual = row(b, factors, j, stats)
            if j:
                assert results[b] == (full, diagonal)
                assert sum(r % 16 == 9 for r in actual) % 2 != sum(r % 16 == 1 for r in actual) % 2
            results[b] = full, diagonal
        print("Height", j, dict(stats))
    stats = Counter()
    row(*cube, 1, stats, cubed=True)
    print("Cubed row", dict(stats))
    _, _, singleton = row(7, (7,), 1, Counter())
    assert singleton != correction(7, 32)
    print("Singleton discrepancy", sorted(singleton), sorted(correction(7, 32)))


def population():
    anchor = next((q, u, v) for q, u, v in stock(64)
                  if q % 8 in (1, 7) and u % 8 in (1, 7))
    assert anchor[0] > 2**25 and fmpz(anchor[0]).is_prime()
    assert 9*(anchor[1]+4*anchor[2]) % 8 in (3, 5)
    mandatory, dim, pool = 2_010_000, 2_063_688, 2_100_000
    x, y = 2**80, 2**25
    disc = 6*(4+(48_574_161+2+3)*F(".694"))
    pi = F("3.14")
    bracket = 12*(F(56, 8*pi)+1/(4*pi)+F(6, 55))+(1/(2*pi)+F(3, 55))*disc
    delta = (2**40*bracket+6*(y+mandatory+1))*56/(x-2)
    assert delta < F(".0023")
    cost = 2_000_000-mandatory+mandatory*F(".0023")/F(".693")
    rank = dim-pool+pool*F(".0023")/F(".693")
    assert cost < -3000 and rank < -29000
    cap = 80*(mandatory+dim+3)
    assert cap < 332_192_807
    expected = ceil((mandatory+pool)*x/2/((1-F(".0023"))*(x-2)/(3*56)))
    print("Fixed anchor, conditional imbalance, union exponents",
          anchor, float(delta), float(cost), float(rank))
    print("Factor bits, odd trials, anchor symbol evaluations, ray state transitions",
          cap, expected, (mandatory+1)*(dim-1), 24*(mandatory+dim)+48)


if __name__ == "__main__":
    population()
    mixed_checks()
    checks(*products())
