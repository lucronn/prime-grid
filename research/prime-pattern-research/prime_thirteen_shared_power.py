"""How long can the lifted boards use one common base-three proof power?"""

from argparse import ArgumentParser
from math import log2
from statistics import median
from time import process_time

import gmpy2 as g
from flint import fmpz

from prime_thirteen_hull_lift import BOUND, EXPONENT, coefficient, directed_slope
from prime_thirteen_hulls import GRID, value

HEAD = 19557905294721607714413136220326050730373608868847064
SITES = sorted(scale*coefficient(point) for point in GRID for scale in (1, 4))
COUNT = 5_000_000
LAST = SITES[0]+6*(COUNT-1)
FIRST_POWER = 212_337_271


def split_value(f, quotient, remainder, u):
    """Recover A mod (1+uF) after one shared divmod(A, F)."""
    part, digit = divmod(quotient, u)
    result = digit*f + remainder - part
    if result < 0:
        result += u*f+1
    return result


def rational_power(f, a, u):
    """Evaluate the F digits of a at -1/u in the target ring."""
    digits = []
    while a:
        a, r = divmod(a, f)
        digits.append(r)
    modulus = f*u+1
    result = 0
    multiplier = -pow(u, -1, modulus)
    for digit in reversed(digits):
        result = (result*multiplier+digit) % modulus
    return result


def check_small():
    borrowed = 0
    count = 0
    for f in range(2, 18):
        for a in range(f*f):
            q, r = divmod(a, f)
            for u in range(1, 16):
                borrowed += int(q % u == 0 and r < q//u)
                expected = a % (1+u*f)
                assert expected == split_value(f, q, r, u)
                assert expected == rational_power(f, a, u)
                count += 1
    print("Reduced two-digit checks, borrows", count, borrowed)
    assert borrowed > 0

    # The full small grid, including both terminal exponents and all side bits.
    f = int(g.primorial(97)//6) << 255
    bits = bin(f//2)[2:]
    prefix = 0
    states = [1]*len(SITES)
    moduli = [1+f*u for u in SITES]
    for t, bit in enumerate(bits, 1):
        multiplier = 3 if bit == "1" else 1
        prefix = 2*prefix + int(bit)
        states = [(x*x*multiplier) % n for x, n in zip(states, moduli, strict=True)]
        if t <= 8:
            assert len(set(states)) == 1
        else:
            assert len({min(x, n-x) for x, n in zip(states, moduli, strict=True)}) == len(states)
        if t <= 14:
            a = 3**prefix
            for x, u in zip(states[::97], SITES[::97], strict=True):
                assert x == rational_power(f, a, u)
    winners = {1: set(), 4: set()}
    for x, u, n in zip(states, SITES, moduli, strict=True):
        assert 10**129 <= n < 10**130 and n % 12 == 5
        final = pow(x, u, n)
        assert final == pow(3, n//2, n)
        assert (final == n-1) == bool(fmpz(n).is_prime())
        if final == n-1:
            scale = 1 if u % 2 else 4
            winners[scale].add(u//scale)
    twins = winners[1] & winners[4]
    seeds = sorted(value(p) for p in GRID if coefficient(p) in twins)
    assert seeds == [4083529379087863, 7161189884577433]
    assert all(not fmpz(n).is_prime() for n in seeds)
    assert all((1 + 2*f*u) % 3 == 0 for u in twins)
    assert (len(winners[1]), len(winners[4])) == (53, 67)
    print("130-digit states, distinct from 9, primes, paired seeds", len(bits), 53, 67, seeds)


def benchmark():
    """Time setup and materialization, giving direct division its moduli for free."""
    for width in (4096, 16384, 65536, 262144):
        f = (g.primorial(97)//6) << (width-119)
        sites = SITES[::19]
        moduli = [u*f+1 for u in sites]
        length = int((width*1.01310643 + 57)/log2(3))
        a = g.mpz(3)**length
        assert a < f*f

        def direct():
            return [a % n for n in moduli]

        def shared():
            q, r = divmod(a, f)
            return [split_value(f, q, r, u) for u in sites]

        reference = direct()
        assert shared() == reference
        timings = {direct: [], shared: []}
        for repeat in range(8):
            for arm in ((direct, shared) if repeat % 2 == 0 else (shared, direct)):
                start = process_time()
                results = arm()
                timings[arm].append((process_time()-start)*1000)
                assert results == reference
                del results
        baseline, trial = timings[direct], timings[shared]
        wins = sum(v < b for b, v in zip(baseline, trial, strict=True))
        print(f"bits {width}, sites {len(sites)}, medians {median(baseline):.6f}, "
              f"{median(trial):.6f} ms, {median(baseline)/median(trial):.4f}x, {wins}/8")


def physical():
    assert len(set(SITES)) == len(SITES) == 4732 and LAST < SITES[-1]//4
    wheel = g.primorial(BOUND)//6
    assert directed_slope(wheel) == HEAD
    assert wheel >> (wheel.bit_length()-28) == FIRST_POWER
    f = wheel << EXPONENT
    del wheel
    a = g.mpz(3)**FIRST_POWER
    start = process_time()
    q, r = divmod(a, f)
    setup = process_time()-start
    print("Widths F, A, common quotient, remainder", *(v.bit_length() for v in (f, a, q, r)))
    assert q < r and a < f*f
    # At fixed low precision, independent powering confirms that the
    # quotient cannot cause a borrow across the shared interval.
    low_bits = 4_353_900
    mask = (g.mpz(1) << low_bits)-1
    assert (r & mask) == g.powmod(3, FIRST_POWER, mask+1)
    assert (r & mask) > q//SITES[0]
    print("Top 64 bits below cut", int((r & mask) >> (low_bits-64)))
    for upper, step in ((SITES[-1], 1), (LAST, 6)):
        lo = q//upper
        hi = q//SITES[0]
        start = (((r & mask)-lo) ^ ((r & mask)-hi)).bit_length()
        # Strictly separated quotient values on any allowed sites.
        assert q*step > upper**2 and hi < mask
        print("Upper u, quotient bits, common interval, length",
              upper, hi.bit_length(), start, EXPONENT, EXPONENT-start)
    direct_time = 0
    shared_time = setup
    for i, u in enumerate((SITES[0], SITES[2365], LAST, SITES[-1])):
        n = 1+f*u
        for arm in ([0, 1] if i%2 == 0 else [1, 0]):
            clock = process_time()
            if arm:
                expanded = split_value(f, q, r, u)
                shared_time += process_time()-clock
            else:
                expected = a % n
                direct_time += process_time()-clock
        assert expanded == expected and q//u == a//n
        print("Checked modulus, quotient parity, bit at e", u, int((q//u)%2),
              int((expected >> EXPONENT) & 1))
        del n, expanded, expected
    print("Four probe CPU seconds, separate, combined, shared setup",
          direct_time, shared_time, setup)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--physical", action="store_true")
    args = parser.parse_args()
    if args.physical:
        physical()
    else:
        check_small()
        benchmark()
