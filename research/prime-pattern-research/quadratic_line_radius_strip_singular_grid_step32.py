"""A full-width uncolored relation and removal of every proper trace slice."""

from collections import Counter
from math import gcd

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_fold import small_seeds
from quadratic_line_radius_strip_singular_grid_nineform import residue_rows
from quadratic_line_radius_strip_singular_grid_transfer_pair import L, trace

W = 1 << 29
STEP = W//4
BASES = (61, 73)
GAP = 2*STEP
MODULUS = 8*W


def chi(w):
    assert gcd(w, 6) == 1
    return 1 if w % 12 in (1, 11) else -1


def rho(r):
    return (-1)**(r//4)


def physical(row, k, sign):
    j = int((-1)**((k+1)//2+k+1) != sign)
    x, y, z = row[3*j:3*j+3]
    return x ^ y ^ z


def small(width):
    step = width//4
    begin = 7*width//8+2
    rows = residue_rows(width, width+2)
    mask = (1 << width)-1
    wrong = tests = active = 0
    for k in range(begin, width+3):
        for sign in (1, -1):
            earlier = physical(rows[k-step], k-step, sign)
            later = physical(rows[k], k, sign)
            moved = (earlier >> step) | ((earlier << (width-step)) & mask)
            tests += width
            assert later == earlier ^ moved
            active += later.bit_count()
            wrong += (later ^ earlier).bit_count()
    assert wrong and active
    print("Width, all bits, later ones, omit shift errors", width, tests, active, wrong)


def basis_seeds(d):
    logs = {pow(9, j*STEP, MODULUS): j for j in range(4)}
    counts = Counter((logs[w*w % MODULUS], chi(w)) for w in small_seeds(d, STEP))
    odd = {x for x, value in counts.items() if value % 2}
    print("Base, odd index/sign pairs", d, sorted(odd))
    return odd


def result(bases, q, seeds):
    # The earlier query takes 0 and +STEP in the physical coordinate.
    # Both base maps must have the same inverse multiplier on these bins.
    first, second = bases
    assert first % 4 == second % 4
    answer = set()
    for d in bases:
        for j, sign in seeds[d]:
            if j*q % 4 in (0, 1):
                common = sign*rho(q)*rho(d)
                answer.symmetric_difference_update([common])
    return answer


def window(seeds):
    minimum = max(2*L+4096, 2*(7*W//8+2-STEP)+1)
    start = (minimum-1)//BASES[0]
    found = []
    hits = 0
    for q in range(start+1, start+30_001):
        if q % 2 == 0 or q % 24 == 7 or not fmpz(q).is_prime():
            continue
        if not all(fmpz(d*q+GAP).is_prime() for d in BASES):
            continue
        if BASES[-1]*q+GAP >= 2*W:
            break
        hits += 1
        if not result(BASES, q, seeds):
            continue
        found.append(q)
        if len(found) < 5:
            continue
        qs = found[-5:]
        if BASES[0]*(2*qs[0]-qs[-1])+2 > 2*L:
            print("First integer, tried, prime triples, odd triples, window",
                  start+1, q-start, hits, len(found), qs)
            return qs
    raise AssertionError("No five qualifying triples")


def verify(q, seeds):
    common_signs = result(BASES, q, seeds)
    for d in BASES:
        assert fmpz(d).is_prime() and d % 24 != 7 and q % 24 != 7
        assert (d*q+GAP-1)//2 >= 7*W//8+2
        assert (d*q-1)//2 > W//2
        for n in (d*q, d*q+GAP):
            assert n < 2*W and trace(n, 16, 1, 1)**2 % 16 == 9
        for j in range(4):
            # A signed representative modulo 2^32 of a square with this index.
            w = pow(3, STEP*j, MODULUS)
            lifted = trace(d, MODULUS, w, q)
            assert lifted*lifted % MODULUS == pow(9, STEP*j*d, MODULUS)
            assert trace(q, MODULUS, w, d)**2 % MODULUS == pow(9, STEP*j*q, MODULUS)
        for w in (1, 5, 7, 11):
            assert chi(trace(d, 12, w, q)) == rho(d)*chi(w)
            assert chi(trace(q, 12, w, d)) == rho(q)*chi(w)
    print("q, four heights, sign pairs", q,
          [q*d+h for d in BASES for h in (0, GAP)],
          [[y*rho(d) for d in BASES] for y in sorted(common_signs)])
    return len(common_signs)


def cost(qs):
    # A single near-root exception covers BOTH shifted height ranges.
    merged_margin = 2*(61*qs[0]+GAP)-(73*qs[-1]+GAP)+2-2*L
    assert merged_margin > 0
    print("Joint shifted margin, intact collections", merged_margin, len(qs)-3)
    for d in BASES:
        for gap in (0, GAP):
            low, high = d*qs[0]+gap, d*qs[-1]+gap
            slack = 2*low-high+2-2*L
            assert slack > 0
            k = (high-1)//2
            days = [2*(2*k+20_000)*(.0066899224+t)/86400 for t in (0, .001)]
            print("Base, offset, margin, supply exponent, sparse budget and residual",
                  d, gap, slack, (low+2)//2-35, days, [290-x for x in days])


if __name__ == "__main__":
    for width in (32, 64, 128):
        small(width)
    seeds = {d: basis_seeds(d) for d in (61, 73, 59, 71)}
    for pair in (BASES, (59, 71)):
        print("Bases, q residue and common signs", pair,
              [(q, sorted(result(pair, q, seeds))) for q in range(1, 24, 2)
               if q % 3 and q != 7 and (pair[0]*q+GAP) % 3])
    qs = window(seeds)
    assert len({d*q+gap for d in BASES for q in qs for gap in (0, GAP)}) == 20
    print("Whole odd collections", sum(verify(q, seeds) for q in qs))
    cost(qs)
