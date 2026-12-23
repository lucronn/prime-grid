"""Can two prime pixels forecast an unscreened part of the prize list?"""
from itertools import combinations
from math import isqrt

from flint import arb, ctx, fmpz
import numpy as np

from grid_quadratic_transfer import root
from grid_radial_transfer import COUNT, EXPONENT, STOP, remaining_mask
from grid_record_pixels import LAST, viewer_rows
from grid_companion_powers import viewer_sieve
from grid_strip_holdout import PRIMES, Score

SCALES = tuple(range(1, 12, 2))
PAIR = (7, 11)
MINIMUM = 1024
VISIBLE = ((LAST-1)//2**11-2)//3+1
END = ((2**32-2)//2**11-2)//3+1
MODULI = tuple(p for p in PRIMES if 3 < p <= 4096)


def multiplier(exponents, cutoff):
    """Ratio over complete CRT periods for a uniform t."""
    score = arb(1)
    aligned = []
    for p in MODULI:
        if p <= cutoff:
            continue
        earlier = {pow(2, j, p) for j in exponents}
        score *= arb(p)/(p-1)
        if pow(2, EXPONENT, p) in earlier:
            aligned.append(p)
        else:
            score *= 1-arb(1)/(p-len(earlier))
    return score, aligned


def rank():
    for depth in (1, 2, 3):
        scores = [(multiplier(js, 3)[0], js) for js in combinations(SCALES, depth)]
        scores.sort(reverse=True)
        assert all(a > b for (a, _), (b, _) in zip(scores, scores[1:]))
        print("Top three CRT choices", [(round(float(a), 7), b) for a, b in scores[:3]])
        if depth == 2:
            assert scores[0][1] == PAIR
    for cutoff in (3, 251, 4096):
        print("Pair prediction through 4096, conditioning through", cutoff, multiplier(PAIR, cutoff))


def limit(exponents):
    """Upper bound on any positive log gain beyond the saved sieve."""
    assert 2**34 < STOP < 2**35
    total = arb(0)
    for j in exponents:
        diff = EXPONENT-j
        divs = {v for d in range(1, isqrt(diff)+1) if diff % d == 0 for v in (d, diff//d)}
        charge = arb(0)
        for d in divs:
            h = d if d % 2 == 0 else 2*d
            count = d//34
            if count:
                trivial = arb(count)/STOP
                spread = arb(1)/STOP+(1+arb(h)*count/STOP).log()/h
                charge += min(trivial, spread)
        total += charge
    return total.exp()-1


def projections(high):
    """Read every predicted pair from the viewer before loading target flags."""
    k = 2+3*(high-1)
    js = "".join(f"process.stdout.write(primeProgression({1+(k<<j)},"
                 f"{high-MINIMUM},{3<<j}).reverse());\n" for j in PAIR)
    data = viewer_rows(js) if high == VISIBLE else viewer_sieve(1+(k << 11), js)
    flags = np.frombuffer(data, np.uint8).reshape(2, high-MINIMUM)
    assert (1+(k << 11)) < 2**32
    # Check every projected pixel independently, in increasing label order.
    for j, row in zip(PAIR, flags, strict=True):
        other = np.fromiter((fmpz(1+((2+3*t) << j)).is_prime()
                             for t in range(MINIMUM, high)), dtype=np.uint8)
        assert np.array_equal(row, other)
    return flags.all(axis=0)


def common_screen(mask):
    """Keep all target survivors using just the shared small-prime divisibility rules."""
    allowed = np.ones(COUNT, bool)
    aligned = multiplier(PAIR, 3)[1]
    assert len(aligned) == 33
    for p in aligned:
        t = root(p)
        assert any((1+((2+3*t) << j)) % p == 0 for j in PAIR)
        allowed[t::p] = False
    assert allowed.sum() == 31_128_316
    packed = np.packbits(allowed, bitorder="little")
    assert not (np.frombuffer(mask, np.uint8) & ~packed).any()
    for a, b in ((MINIMUM, VISIBLE), (VISIBLE, END), (0, COUNT)):
        print("Aligned screen", a, b, allowed[a:b].sum(), (b-a)/allowed[a:b].sum())


def test():
    rank()
    assert 1+((2+3*MINIMUM) << 7) > 4096
    assert 1+((2+3*(VISIBLE-1)) << 11) <= LAST < 1+((2+3*VISIBLE) << 11)
    assert 1+((2+3*(END-1)) << 11) < 2**32 <= 1+((2+3*END) << 11)
    picks = projections(END)
    assert np.array_equal(projections(VISIBLE), picks[:VISIBLE-MINIMUM])
    print("Upper relative gains beyond", STOP, "pair, all six, all odd through 27",
          limit(PAIR), limit(SCALES), limit(range(1, 29, 2)))
    mask = remaining_mask()
    common_screen(mask)
    outcome = np.unpackbits(np.frombuffer(mask, np.uint8, count=(END+7)//8),
                            bitorder="little")[MINIMUM:END].astype(bool)
    eligible = np.ones(END-MINIMUM, bool)
    for cutoff in (3, 251, 4096):
        for p in MODULI:
            if p > cutoff:
                break
            eligible[(root(p)-MINIMUM) % p::p] = False
        assert not (outcome & ~eligible).any()
        for name, start, end in (("grid", MINIMUM, VISIBLE), ("extension", VISIBLE, END)):
            group = slice(start-MINIMUM, end-MINIMUM)
            indices = np.arange(0, end-start, 4096)
            score = Score()
            score.add(*(np.add.reduceat(bits[group], indices, dtype=np.int64)
                        for bits in (eligible, eligible & picks, outcome, outcome & picks)))
            score.report((name, start, end, cutoff))
            if cutoff == 3:
                print("Fraction after selection and overall", score.hits/score.picks, score.positives/score.eligible)
    example = int(np.flatnonzero(picks & outcome)[0])+MINIMUM
    print("First survivor", example, [1+((2+3*example) << j) for j in PAIR])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    test()
