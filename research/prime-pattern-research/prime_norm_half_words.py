"""Two fixed binary address words and an optional public check at one position."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import comb, factorial, isqrt, prod
from operator import xor

from prime_norm_half_rounds import EXTRA, HIGH, L, LOSS, LOW, PAIR, U, V, cost, sigma_bound
from prime_norm_half_transcript import log_ceiling
from prime_norm_prefix import K_BITS


SLOTS = 2**22
TINY = F(1, 10**13)


def hit_bounds(bits):
    ratio = F(".03240017180909")*F("1.782")*(bits*HIGH+1/(2*bits*LOW))
    mass = log_ceiling(ratio)
    upper = F(int(mass*10**12)+1, 10**12)
    assert upper < F(".251")
    assert upper**13/factorial(13)+F(1, 2**120) < TINY
    assert 12*bits+32-(K_BITS-32) < -160
    return 1-sigma_bound(2**bits)-TINY, upper


def outside(h, count):
    """Remove sets whose XOR belongs to the set by deleting that unique element."""
    k = count-1
    signed = 0 if k % 2 else (-1)**(k//2)*comb(h//2, k//2)
    zero, residue = divmod(comb(h, k)+(h-1)*signed, h)
    assert not residue
    return comb(h, count)-(h-k)*zero


def subset_check(h):
    by_xor = [[0]*h for _ in range(h+1)]
    by_xor[0][0] = 1
    for i in range(h):
        for k in range(i+1, 0, -1):
            for j in range(h):
                by_xor[k][j] += by_xor[k-1][j ^ i]
    for k in range(1, h+1):
        assert sum(by_xor[k]) == comb(h, k)
        assert outside(h, k) == comb(h, k)-(h-k+1)*by_xor[k-1][0]
    assert outside(h, 2) == comb(h-1, 2)
    if h >= 4:
        assert outside(h, 3) == comb(h, 3)


def budget(h, bits):
    n = SLOTS//h
    p = n*U/L-n*(n-1)*PAIR/L**2
    v = n*V/L
    e = 1-(v+p)/2
    assert 2*(1-v) > (2*h-1)*v
    assert p > V/L and n <= L
    one = h*p*e**(h-1)
    loss = LOSS+4*EXTRA
    base = one*(1+e**h)-V/L-loss
    # Parity control only credits rows with zero or one prime on both sides.
    even = ((e+p)**h+(e-p)**h)/2
    parity = one*((e+p)**h+even)-loss
    if not bits:
        return base, parity
    hit, mass = hit_bounds(bits)
    two = comb(h-1, 2)*p**2*e**(h-3) if h >= 3 else 0
    weak = base+one*two*max(0, hit-v)
    empty_strike = max(0, hit-(n-1)*V/L*mass-TINY)
    joint = base+one*two*empty_strike
    companion = max(0, n*U/L*hit-n*(n-1)*PAIR/L**2-TINY)
    all_pairs = joint+one*(h-1)*(p-V/L)*companion*e**(h-2)
    more = sum(outside(h, k)*p**k*e**(h-k-1) for k in range(3, h))
    full = all_pairs+one*more*empty_strike
    assert base <= weak <= joint <= all_pairs <= full
    return weak, joint, all_pairs, full


def pricing():
    for h in (2, 4, 8, 16, 32):
        subset_check(h)
        base, parity = budget(h, 0)
        print("h, random bytes, no check, parity", h, 2*h*(2*K_BITS-32)//8,
              float(base), float(parity))
        checks = {b: budget(h, b) for b in range(26, 33)}
        print("first depth above .502",
              [next((b for b, row in checks.items() if row[k] > F(".502")), None)
               for k in range(4)])
        for b, row in checks.items():
            if b in (26, 31, 32) or any(x > F(".502") >= y for x, y in zip(row, checks[b-1])):
                print("cut, weak, joint, all pairs, full, prime cap/free", b, *(round(float(x), 10) for x in row),
                      cost(2*h, SLOTS//h, 2**b))
    assert budget(8, 0)[0] > F(".50") and budget(8, 31)[0] > F(".502")


def marked(mask):
    return [i for i in range(8) if mask >> i & 1]


def patterns():
    """Four independent rows per group. Strike any unmarked test slot with probability 1/2."""
    stats = Counter()
    law = (12, 1, 1, 2)
    size = sum(law)
    weights = [prod(law[mask >> j & 3] for j in range(0, 8, 2)) for mask in range(256)]
    a_words = [reduce(xor, marked(m), 0) for m in range(256)]
    assert sum(weights) == size**4
    credited = actual = plain = 0
    for a, b in product(range(256), repeat=2):
        first, second = a_words[a], a_words[b]
        test = a >> first & 1
        backup = b >> second & 1
        total = weights[a]*weights[b]
        plain += total*(test if first else backup)
        actual += total*(2*test if test and first else (1 if first else 2)*backup)
        stats["pairs"] += 1
        stats["zero singleton"] += a == 1
        stats["false triple"] += a.bit_count() == 3 and not test
        if a.bit_count() == 1 and first:
            assert test
            credited += 2*total
        if b.bit_count() != 1:
            continue
        assert backup
        if not a:
            assert first == 0
            credited += 2*total
        if a.bit_count() == 3 and len({i//2 for i in marked(a)}) == 3:
            assert a >> (2*(first//2)) & 3 == 0
            credited += total
            stats["outside triples"] += 1
        if a.bit_count() != 2:
            continue
        x, y = marked(a)
        if x//2 == y//2:
            continue
        if x == 0:
            assert test
            stats["same slot"] += 1
            continue
        assert first and not test
        target = first//2
        row = a >> (2*target) & 3
        assert bool(row) == (x//2 == 0)
        for strike in range(4):
            if strike & row:
                continue
            answer = backup if strike >> (first % 2) & 1 else test
            assert answer == (strike >> (first % 2) & 1)
            stats["strike masks"] += 1
        credited += total
        stats["same row" if row else "third row"] += 1
    e, s = F(law[0], size), F(law[1]+law[2], size)
    one = 4*s*e**3
    expected = one*F(7, 8)+e**4*one+one*(3*s**2*e**2+3*(s/2)*s*e**2+4*s**3*e)/2
    assert F(credited, 2*size**8) == expected
    assert credited <= actual and 2*plain < actual
    assert e != (1-F(law[1]+law[3], size))**2
    print("patterns", dict(stats), "credit, actual, no public check",
          expected, F(actual, 2*size**8), F(plain, size**8))


def coefficients():
    high = 127+480*(15+15*24)
    limit = (high-7)//24
    triangular = sum(1 << (t*(t+1)//2) for t in range(isqrt(2*limit)+1))
    euler = reduce(xor, (triangular << (2*j*(3*j-1))
                         for j in range(-isqrt(limit), isqrt(limit)+1)), 0)
    norms = Counter(4*x*x+3*y*y for x in range(1, isqrt(high//4)+1)
                    for y in range(1, isqrt((high-4*x*x)//3)+1))
    stats = Counter()
    for a in range(16):
        anchor, step = 127+480*a, 480*(9+a)
        assert 0 < anchor < step
        end = (anchor+15*step-7)//24
        total = 0
        for i in range(16):
            n = anchor+i*step
            assert norms[n] % 2 == (euler >> ((n-7)//24)) & 1
            if norms[n] % 2:
                total ^= 16*(a % 8)+i
        for bit in range(7):
            mask = sum(1 << j for j in range(16)
                       if (16*(a % 8)+15-j) >> bit & 1)
            # In reverse order lower bits are complemented. Cancel a geometric denominator.
            denominator = 1+(2**bit if bit < 4 else 0)
            numerator = 1 if bit < 4 else ((a % 8) >> (bit-4)) & 1
            assert reduce(xor, (mask << j for j in range(denominator+1)
                                if comb(denominator, j) % 2), 0) == numerator*(1+2**16)
            direct = reduce(xor, (euler >> (end-j*(step//24)) & 1
                                  for j in range(16) if mask >> j & 1), 0)
            assert direct == (total >> bit) & 1
            stats["coefficients"] += 1
        stats["nonzero words"] += bool(total)
    for width in (2, 4, 8, 16, 32, 64, 128):
        for bit in range(width.bit_length()-1):
            mask = sum(1 << j for j in range(width) if (width-1-j) >> bit & 1)
            shifted = mask ^ (mask << 1)
            assert shifted ^ (shifted << 2**bit) == 1+(1 << width)
            stats["rational masks"] += 1
    print("coefficients", dict(stats))


if __name__ == "__main__":
    pricing()
    patterns()
    coefficients()
