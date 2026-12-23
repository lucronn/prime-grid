"""Check adaptive signed shifts of a common power and extend trial division."""
from argparse import ArgumentParser
from time import process_time

import numpy as np
from flint import ctx, fmpz
import gmpy2 as g

from grid_heritage_binary import P, model
from grid_heritage_sanity import (FIRST, LAST_IN_PREFIX, LIMIT, digest, exponent_sum,
                                  mark, matched_screen, small_primes, summary, strikes)
from grid_heritage_selector import charges
from grid_parallel_regroup import shortest

EXTENDED_DIGEST = "ece59e24fdb5a3272cf3731aa2f55ff25ef9bfb5288d6f0f444e34b8fca467de"
END = (LAST_IN_PREFIX - FIRST) // 2 + 1
SHIFTS = range(-16, 16)


def extended(verify=False):
    """Reconstruct the 20-bit screen, with checks of all newly struck classes."""
    live = matched_screen()
    q, j, e = 690_397, 333_790_320, 920_528
    assert fmpz(q).is_prime() and live[(j-FIRST)//2] and j <= LAST_IN_PREFIX
    assert (P*pow(2, j, q)+1) % q == 0
    assert e % 2 == 0 and pow(2, e, q) == 1 and pow(P, e, q) == 1
    assert pow(3, P*e, q) == 434_119 and pow(434_119, 3, q) == 1
    before = live.copy() if verify else None
    start = process_time()
    for p in small_primes(1 << 20):
        if p > LIMIT:
            mark(live, p)
    print("20-bit extension CPU seconds", process_time()-start)
    assert not live[(j-FIRST)//2] and digest(live) == EXTENDED_DIGEST
    assert summary(live) == (11_141_047, 7_334_068, 2_760_328_580_689_024)
    assert exponent_sum(live) + 6*int(live.sum()) == 4_448_645_258_276_288
    print("20-bit packed mask digest", digest(live))
    if verify:
        independent_classes(before, live)
    return live


def independent_classes(before, live):
    """Verify each new exclusion using a direct GMP power and a FLINT-checked prime."""
    primes = tested = 0
    for p in range(LIMIT+2, 1 << 20, 2):
        if not fmpz(p).is_prime():
            continue
        primes += 1
        for start, step in strikes(p):
            part = before[start::step]
            for offset in np.flatnonzero(part):
                j = FIRST + 2*(start + step*int(offset))
                assert P*g.powmod(2, j, p) % p == p-1
                tested += 1
            part[:] = False
    assert np.array_equal(before, live) and tested == 336_382
    print("Additional trial primes, direct GMP checks", primes, tested)


def bounds():
    loss = charges(END-1)
    assert loss == 4_423_101_002_332
    # Every Euler test reaches at least this many shared squarings.
    states = FIRST-1
    # For each common offset d, with |d| <= FIRST <= j, a carry has
    # at most three values. A sign doubles the possibilities.
    choices = 32
    factor_count = 2*3*choices
    guard = FIRST+15
    assert len(SHIFTS) == choices
    for d in (-FIRST, -1, 0, 1, FIRST):
        lo, hi = (-1, 1) if d < 0 else (0, 2)
        assert lo <= d//FIRST <= (2*(FIRST-1)+d)//FIRST <= hi
        assert hi - lo + 1 == 3
    for steps, labels, witness in [(2_843_741_486_203_846, 7_555_680, True),
                                    (2_760_328_580_689_024, 7_334_068, False)]:
        ell = steps + labels - loss
        for count, penalty in [(1, 1), (factor_count, guard)]:
            target = ell//count
            width = target.bit_length()
            bound = (target+1)*(LAST_IN_PREFIX+1)
            exceptions = 0 if witness else (2*(2*states*bound+1)).bit_length()
            windows = states - width + 1 - width*exceptions
            bits = windows * (target - penalty*width) // (width+1)
            years = bits / (8*320_000_000_000*365*86_400)
            assert 1 << width >= target and years > 1.30
            print("Prefix, LCM lower log, factors, width, exceptions, bits, years",
                  labels, ell, count, width, exceptions, bits, years)


def pair(j, shifts):
    """Greedily minimize the common fraction height over one shift at a time."""
    exponents = j, j+2
    labels = [1+(P << k) for k in exponents]
    product = labels[0]*labels[1]
    projectors = [(product//n)*pow(product//n, -1, n) for n in labels]
    offsets = [0, 0]
    signs = [1, 1]
    numerator, denominator = shortest(pow(3, P, product), product)
    heights = moves = 0
    for t in range(1, j):
        squared = pow(numerator*pow(denominator, -1, product), 2, product)
        local = []
        for k, n, project, offset in zip(exponents, labels, projectors, offsets):
            choices = []
            for d in shifts or [0]:
                carry, new = divmod(2*offset+d, k)
                scale = pow(2, d, n) * pow(-P, carry, n) % n
                term = (scale*squared*project) % product
                for sign in ((1, -1) if shifts else [1]):
                    choices.append((sign*term, new, sign))
            local.append(choices)
        selected = [options[0] for options in local]
        for i in range(2):
            best = None
            other = selected[1-i][0]
            for choice in local[i]:
                a, b = shortest((choice[0]+other) % product, product)
                height = max(abs(a), b)
                if best is None or height < best:
                    best = height
                    selected[i] = choice
                    numerator, denominator = a, b
        heights += max(abs(numerator), denominator).bit_length()
        for i, (n, k) in enumerate(zip(labels, exponents)):
            _, offsets[i], signs[i] = selected[i]
            moves += int(offsets[i] != 0)
            reference = signs[i]*pow(2, offsets[i], n)*pow(3, P << t, n)
            assert (numerator-denominator*reference) % n == 0
    hits = 0
    for i, (n, k) in enumerate(zip(labels, exponents)):
        restore = denominator*signs[i]*pow(2, offsets[i], n)
        x = numerator*pow(restore, -1, n) % n
        prime = pow(x, 1 << (k-j), n) == n-1
        assert prime == bool(fmpz(n).is_prime())
        hits += int(prime)
    return heights, moves, hits


def reduced():
    panels = [24, 34, 46, 54, 62, 72, 80, 114]
    for name in ("plain", "short", "wide"):
        start = process_time()
        trials = []
        for j in panels:
            options = {"plain": None, "short": SHIFTS, "wide": [j*d//16 for d in SHIFTS]}
            trials.append(pair(j, options[name]))
        total, moves, hits = map(sum, zip(*trials))
        assert hits == 4
        print("Signed shifts, paired states, total larger component bits, nonzero shifts, hits, CPU s",
              name, sum(j-1 for j in panels), total, moves, hits, process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--grid", action="store_true", help="reconstruct and validate the 20-bit sieve")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 160
    bounds()
    reduced()
    if args.grid:
        live = extended(verify=True)
        model(live, 20)
