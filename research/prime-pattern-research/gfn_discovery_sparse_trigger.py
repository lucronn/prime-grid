"""Bound clean binary projections and replay exact sparse branch replacement."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb, isqrt
from pathlib import Path
from random import Random
import re

from flint import arb, ctx

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_grid import LOW, N, PRIMES
from gfn_discovery_parity_schedule import WARM, exponent_head, plan, witness
from gfn_discovery_quarter_mask import project, raw_square
from gfn_discovery_trits_price import root_of_order


BINS = 8192
SPLITS = (2, 4, 8)
VISITS = 4096*(641 + 591 + 1286)
BRANCHES = 11*sum(SPLITS)


def roots(q, k):
    omega = root_of_order(q, 2*k)
    return [pow(omega, j, q) for j in range(1, 2*k, 2)]


def field_checks():
    """Each binary fiber is recovered from any one of its branch sums."""
    assert N == 2**21 and len(PRIMES) == 64
    assert all((q-1) % (2*N) for q in PRIMES[:6])
    assert N < LOW and (2*LOW+1+min(PRIMES)-1)*2**29 < (2*LOW+1)*min(PRIMES)
    checked = 0
    for k in SPLITS:
        assert k**(k//2) < min(PRIMES)
        for q in PRIMES:
            assert (q-1) % (2*k) == 0
            for r in roots(q, k):
                assert pow(r, k, q) == q-1
                sums = {0}
                for j in range(k):
                    weight = pow(r, j, q)
                    sums |= {(x+weight) % q for x in sums}
                assert len(sums) == 2**k
                checked += 1
    print("Field-root injections", checked)


def images(radix, n, k, r, q):
    """Fold H v for every binary vector in a short ring."""
    width = n//k
    for v in product((0, 1), repeat=n):
        previous = (-v[-1],) + v[:-1]
        hv = {i: radix*x-previous[i] for i, x in enumerate(v)}
        image = project(hv, width, r, q)
        yield tuple(image.get(i, 0) for i in range(width))


def rank_controls():
    q, n = 12289, 8
    checked = 0
    for k in SPLITS:
        width = n//k
        for r in roots(q, k):
            assert pow(4, width, q) != r
            rows = list(images(4, n, k, r, q))
            for mask in product((0, 1), repeat=width):
                # A free support slot deletes its row from the constraints.
                fixed = [i for i in range(width) if not mask[i]]
                counts = Counter(tuple(row[i] for i in fixed) for row in rows)
                assert max(counts.values()) <= 2**(k*sum(mask))
                checked += len(rows)
    assert pow(2, 4, 17) == 16
    assert list(images(2, 4, 4, 2, 17)) == [(0,)]*16
    print("Short row restrictions, singular collisions", checked, 16)


def energy_controls():
    """Check the distance estimate and midpoint counts with exact fractions."""
    checked = missing_halo = ambiguous = 0
    for radix in (4, 6):
        modulus = radix**4+1
        for y in product(range(radix), repeat=4):
            value = sum(digit*radix**i for i, digit in enumerate(y))
            for i, digit in enumerate(y):
                h = value*radix**(3-i) % modulus
                distance = min(h, modulus-h)
                edge = min(digit, radix-digit)
                assert distance*radix >= (edge-1)*modulus
                missing_halo += distance*radix < edge*modulus
                # Grid (4j+2)/(4 BINS), allowed error 1/(4 BINS).
                target = 4*BINS*(modulus-h)
                zero = -((modulus-target)//(4*modulus))
                one = BINS + (3*modulus-target)//(4*modulus)
                assert 0 <= min(zero, one) <= max(zero, one) <= BINS
                assert BINS <= zero+one <= BINS+1
                assert max(zero, one)*modulus <= BINS*(modulus-distance)+modulus
                ambiguous += zero+one > BINS
                checked += 1
    assert missing_halo and ambiguous
    print("Digit inequalities, missing halo errors, ambiguous", checked, missing_halo, ambiguous)


def energy_bits(p):
    """Consume the archived ceiling. No full power is regenerated here."""
    assert p.d == 484 and int(exponent_head(p)[:1+WARM], 2) == 0x15E064A8
    note = Path(__file__).with_name("gfn_discovery_plane_capacity.md").read_text()
    ceiling, = re.findall(r"^\d{95,105}$", note, re.MULTILINE)
    assert 2**320 < int(ceiling) < 2**340
    lower = isqrt((int(ceiling)-1)**2*N)
    bits = 4*lower//p.radix**2
    slack = int((N*(1+arb(2)/BINS).log()/arb(2).log()).ceil().unique_fmpz())
    assert 8_017*2**15 < 10**9 and slack == 739
    print("Energy bits before and after midpoint slack", bits, bits-slack)
    return bits-slack


def pair_limit(k):
    budget = VISITS//k
    size = (isqrt(1+256*budget)-1)//2
    assert size*(size+1) <= 64*budget < (size+1)*(size+2)
    return size


def price(bits):
    assert BRANCHES == 154 and VISITS == 10_313_728
    print("k, budget, full scan, full and one-warp threshold fractions")
    for k in SPLITS:
        width, budget = N//k, VISITS//k
        print(k, budget, width//32, (width//32)/budget, 1/budget)
    print("k, support, bits for timed input and uniform residue, maximum group valuation")
    for k in SPLITS:
        width = N//k
        for support in (0, 1, pair_limit(k)):
            # Pay all 154 branches even when reporting only one split.
            union = (BRANCHES*comb(width, support)-1).bit_length()
            timed = bits - k*support - union
            uniform = 29*(width-support) - N - 1 - union
            valuation = (uniform-1)//N
            assert timed > 500_000 and uniform > 2*N
            print(k, support, timed, uniform, valuation)


def warmup(p):
    words, bit = witness(p)
    assert words[:5] == [0]*5 and all(words[5:]) and bit == 1
    bits = exponent_head(p)
    sizes = []
    for j in range(WARM):
        exponent = int(bits[:j+1], 2)
        height = (exponent*arb(3).log()-arb(p.d).log())/arb(p.radix).log()
        digits = int(height.ceil().unique_fmpz())
        assert 0 <= digits < N-2
        sizes.append(digits+2 if j else 1)
    guarded = sum(1000*t*p.radix**2 < 995*p.s*p.t for t in sizes)
    assert sizes == sorted(sizes)
    print("Warmup support ceilings", sizes)
    print("Guaranteed guards, prefixes under pair budgets", guarded,
          [sum(t <= pair_limit(k) for t in sizes) for k in SPLITS])
    print("Free prefix share of square count", WARM/(328_310_587+2*N-1))


def sparse_square(row, limit, root, q):
    """Return None on overflow, else a complete result modulo X^L - root."""
    items = []
    for i, word in enumerate(row):
        if word % q:
            if len(items) == limit:
                return None
            items.append((i, word % q))
    result = [0]*len(row)
    for (i, x), (j, y) in combinations_with_replacement(items, 2):
        wrap, at = divmod(i+j, len(row))
        term = x*y if i == j else 2*x*y
        result[at] = (result[at] + (root*term if wrap else term)) % q
    return result


def replay(plans):
    rng = Random(20261223)
    stats = Counter()
    for p in plans:
        for q, _, _, scale in p.fields:
            for k in SPLITS:
                for r in roots(q, k):
                    assert pow(p.radix, N//k, q) != r
                    for n in (16, 32, 64):
                        width = n//k
                        # Include true zeros, cancellation, an end monomial,
                        # a collision after wrapping and a dense fallback.
                        cases = ({}, {0: -r, width: 1}, {n-1: -3*p.s},
                                 {width-1: 1}, {0: 1, width-1: 2, n-1: 3},
                                 {i: rng.randrange(-q, q) for i in range(n)})
                        for words in cases:
                            scaled = {i: x*scale for i, x in words.items()}
                            expected = project(raw_square(scaled, n), width, r, q)
                            row = [0]*width
                            for i, word in scaled.items():
                                row[i % width] += word*pow(r, i//width, q)
                            support = sum(x % q != 0 for x in row)
                            result = sparse_square(row, support, r, q)
                            assert result == [expected.get(i, 0) for i in range(width)]
                            stats["accepted"] += 1
                            if support:
                                assert sparse_square(row, support-1, r, q) is None
                                stats["fallback"] += 1
                            if words == {width-1: 1}:
                                assert sparse_square(row, support, 1, q) != result
                                stats["bad wrap"] += 1
                            if words == {0: -r, width: 1}:
                                assert support == 0
                                stats["cancellation"] += 1
    print("Scaled branch controls", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with ctx.workprec(192):
        first = plan()
        field_checks()
        rank_controls()
        energy_controls()
        price(energy_bits(first))
        warmup(first)
        replay((first, second()))
