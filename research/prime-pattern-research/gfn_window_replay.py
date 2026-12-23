"""Compact constant powers and bounded replay costs for the fixed GFN certificate."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import product
from math import prod
from random import Random
from time import process_time

import numpy as np
from flint import fmpz

import gfn_clipped_pool as pool
import gfn_class_screen as screen
import gfn_cost_order as aggregate
import gfn_doubled_order as grid
import gfn_packed_schedule as physical
import gfn_prefix_recovery as recovery
from gfn_bases import YEAR
from gfn_bridge import REGULAR
from gfn_dither_replay import MIN_STEPS


WIDTH = 12
ROWS = 1 << WIDTH
COLUMNS = 82
SQUARE, MULTIPLY, WIDEN, EQUALITY = (D(str(v))/1000 for v in grid.RATES)
PRODUCT = MULTIPLY+WIDEN+EQUALITY
JOINT = (D("101059.7517573255"), D("102061.6305901674"))


def compact(radix):
    """Generate balanced digits from the preceding row by a small exact carry."""
    table = np.zeros((ROWS, len(REGULAR), COLUMNS), dtype="<u4")
    assert table.nbytes <= 8 << 20
    digits = [1]+[0]*(COLUMNS-1)
    for i, row in enumerate(table):
        if i:
            carry = 0
            for j, x in enumerate(digits):
                carry, digit = divmod(3*x+carry+radix//2, radix)
                digits[j] = digit-radix//2
            assert carry == 0
        for field, q in zip(row, REGULAR, strict=True):
            field[:] = [x % q for x in digits]
    return table


def validate(row, exponent, radix):
    """Use direct 3^d and repeated division, independent of the table recurrence."""
    value = 3**exponent
    expected = []
    while value:
        value, x = divmod(value, radix)
        if x >= radix//2:
            value += 1
            x -= radix
        expected.append(x)
    if len(expected) > COLUMNS:
        raise ArithmeticError("table entry overflows")
    expected.extend([0]*(COLUMNS-len(expected)))
    return all(field.tolist() == [x % q for x in expected]
               for field, q in zip(row, REGULAR, strict=True))


def table_checks():
    largest = (grid.HIGH << grid.SHIFT)**2
    bound = (grid.L//2)*(largest+(1 << 24))**2
    assert 2*bound < prod(REGULAR)
    for d in (grid.LOW, grid.HIGH):
        radix = (d << grid.SHIFT)**2
        assert 2*3**(ROWS-1) < radix**COLUMNS
        table = compact(radix)
        assert all(validate(row, i, radix) for i, row in enumerate(table))
        assert np.any(table[-1, :, -1])
        print("Endpoint, bytes, SHA-256", d, table.nbytes, sha256(table.tobytes()).hexdigest())
        for i, field, digit in ((0, 5, 81), (128, 4, 1), (4095, 0, 0)):
            table[i, field, digit] ^= 1
            assert not validate(table[i], i, radix)
        del table


def windows(odd):
    """Read the bits after the leading one, with the short window at the end."""
    high = odd.bit_length()-1
    while high:
        size = min(WIDTH, high)
        high -= size
        yield size, (odd >> high) % (1 << size)


def replay(odd, tail, modulus, *, pad=False):
    state = 3
    for size, index in windows(odd):
        for _ in range(WIDTH if pad else size):
            state = state**2 % modulus
        state = state*3**index % modulus
    for _ in range(tail):
        state = state**2 % modulus
    return state


def checks():
    comparisons = padded = zero = 0
    widths = set()
    for odd in [*range(1, 1 << 13, 2), (1 << 25)+1, (1 << 49)-1]:
        for width, index in windows(odd):
            widths.add(width)
            zero += index == 0
        for modulus in (257, 3025, 65537):
            tail = odd % 9
            expected = pow(3, odd << tail, modulus)
            assert replay(odd, tail, modulus) == expected
            padded += replay(odd, tail, modulus, pad=True) != expected
            comparisons += 1
    assert padded and zero and widths == set(range(1, WIDTH+1))
    assert replay(1, 7, 257) == 256
    print("Short powers, zero windows, wrong padding failures", comparisons, zero, padded)
    cases = passed = prime = 0
    for x, y, length in product((1, 5, 7, 11, 25, 35), (1, 2, 5, 7, 10, 11, 13, 14, 25), (4, 8, 16)):
        d = x*y
        powers = tuple(grid.factors(x))
        w = prod(powers)
        n = (32*d)**length+1
        twos = (d & -d).bit_length()-1
        odd, rem = divmod((d >> twos)**length, w)
        tail = (5+twos)*length-1
        assert not rem and (odd << tail)*2*w == n-1
        h = replay(odd, tail, n)
        assert h == pow(3, (n-1)//(2*w), n)
        decision = grid.certificate(h, n, powers)
        exponents = [(n-1)//(2*v) for v in powers]
        direct = pow(3, (n-1)//2, n) == n-1 and all(pow(3, e, n) != n-1 for e in exponents)
        is_prime = bool(fmpz(n).is_prime())
        assert direct == decision and (not decision or is_prime)
        cases += 1
        passed += decision
        prime += is_prime
    assert 0 < passed <= prime < cases
    print("Proof cases, certified primes, accepted", cases, prime, passed)
    rng = Random(20261221988)
    for d in physical.AXES:
        prefix = physical.prefix(d)
        suffix = format(prefix, "b")[1:]
        chunks = list(windows(prefix))
        assert "".join(format(i, f"0{w}b") for w, i in chunks) == suffix
        for alignment in range(WIDTH):
            value = (prefix << alignment) | rng.getrandbits(alignment) | 1
            exponent = 1
            for size, digit in windows(value):
                exponent = (exponent << size)+digit
            assert exponent == value
            assert replay(value, alignment, 1_000_003) == pow(3, value << alignment, 1_000_003)
        print("Physical prefix, windows, tail, first three", d, len(chunks), chunks[-1], chunks[:3])


def shortlist():
    values, primes = screen.order.inventory()
    survivors = screen.census(values, primes)
    assert sha256(survivors.tobytes()).hexdigest() == (
        "9def477f9cda95730357512b7dc213ce93e96e7cca3e7ef4c15ae1d163c40820")
    hist, chance = screen.policy(survivors)
    positions = grid.progression_primes(2*grid.L, 1 << 46)
    assert positions[24:4882] == primes
    positions = positions[4882:]
    assert all(fmpz(q).is_prime() for q in positions)
    start = process_time()
    control = 0
    for q in positions:
        control ^= pow(1 << 40, grid.L, q)
    seconds = process_time()-start
    print("Synthetic base, new q count, XOR, CPU seconds, projected largest class",
          len(positions), control, seconds, seconds*(len(hist)-1))
    for b in (45, 46):
        t = prod(1-grid.L/(q-1) for q in positions if q < 1 << b)
        for density in (1., .99):
            p = screen.panel.RATE*32*density*grid.LIVE/(len(survivors)*t)
            gross = chance(15, t, density)
            print("Depth, density, survival, gross, loss ceiling, slack at 14 and 0, fraction needed",
                  b, density, *(round(x, 12) for x in
                  (t, gross, p, gross-p-screen.GOAL, gross-15*p-screen.GOAL, screen.GOAL/(gross-p))))


def quotes():
    with redirect_stdout(None):
        initial, retry, fixed, _, primary, _, terminal = grid.prices()
    generic = (fixed-3600-100*YEAR-41*3045904)/(82+2*grid.SLOTS)
    squares = grid.MIXED+grid.PLAIN
    assert generic == 4625+D("1.10")*(squares*SQUARE+grid.MIXED*MULTIPLY+3*terminal)
    count = 82+2*recovery.PAIRED.pairs
    assert count == 164

    def units(a):
        return ROWS+(grid.MIXED-grid.L*a+WIDTH-1)//WIDTH

    def window(a, factor=1):
        return 8225+D("1.10")*(squares*SQUARE+units(a)*PRODUCT*factor+3*terminal)

    gain = count*(generic-window(0))/YEAR
    stress = count*(generic-window(0, 2))/YEAR
    margin = (generic-window(0))/(D("1.10")*units(0))
    assert gain >= 14 and stress > 0
    print("Products, old, new, gain, double-fee gain, spare ms",
          units(0), *(round(v, 10) for v in (generic, window(0), gain, stress, 1000*margin)))
    for total in JOINT:
        print("Revised, percent saved and ratio", *(round(v, 10) for v in
              (total-gain, 100*gain/total, total/(total-gain))))
    mixed, plain = D(".005390360982187437"), D(".005554901164078655")
    boundary = 683*D(".019006243")+684*D(".004154600")
    overhead = initial-primary+318*boundary
    retry += D("1.05")*boundary

    def cost(jobs, a, replay_a):
        base = grid.MIXED*mixed+grid.PLAIN*plain+overhead
        return (10800+jobs*(base+a*grid.L*(plain-mixed))+
                pool.retry_limit(jobs)*retry+window(replay_a))

    assert pool.retry_limit(15) == 53
    worst, a = max((cost(15, a, a), a) for a in range(18))
    shortest = (MIN_STEPS-grid.PLAIN)*mixed+grid.PLAIN*plain+overhead
    lower = 10800+16*shortest+pool.retry_limit(16)*retry+8225+D("1.10")*(MIN_STEPS*SQUARE+3*terminal)
    fallback = cost(14, len(aggregate.VAL_COUNTS)-1, 18)
    assert max(fallback, worst) <= YEAR < lower
    penalties = [1000*(YEAR-cost(15, j, j))/(D("1.10")*units(j)) for j in range(18)]
    print("Worst valuation, seconds, years, spare seconds, minimum spare ms, 16 lower, zero fallback",
          a, *(round(v, 10) for v in
               (worst, worst/YEAR, YEAR-worst, min(penalties), lower, fallback)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable replay checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--shortlist", action="store_true", help="rebuild the 40-bit class counts")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        if args.shortlist:
            shortlist()
        else:
            checks()
            quotes()
            table_checks()
