"""Shift-one GFN certificate, packed carry and price controls on small integer data."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod
from random import Random

from flint import fmpz

import gfn_clipped_pool as pool
import gfn_discovery as checks
import gfn_doubled_carry as packed
import gfn_doubled_order as grid
import gfn_window_replay as replay
from gfn_bases import YEAR, carry
from gfn_checks import SPAN, lengths
from gfn_clipped_carry import columns
from gfn_rectangle import HEIGHT, width
from gfn_rectangle_carry import EXTRA
from gfn_retry_pool import seconds
from structure import primes_through


LOW = grid.LOW << grid.SHIFT
HIGH = grid.HIGH << grid.SHIFT
BASES = LOW, LOW+2, 2*416795486393, 2*452669259245, HIGH-2, HIGH
MASK16 = (1 << 16)-1
MASK28 = (1 << 28)-1
MASK64 = (1 << 64)-1
PRIMES = primes_through(5000)[2:]
L = grid.L
MIXED = HEIGHT-L-1
PLAIN = L-1
MIN_STEPS = 332_192_807-2-372
TERMINAL_COUNTS = (1236, 1236, 17, 17)


def bias(radix):
    return (radix+radix**2)//2+EXTRA*radix**2


def bounds():
    low, high = LOW**2, HIGH**2
    assert 1 << 79 < low < high < 1 << 80
    assert (1 << 111)//low < 1 << 32
    loss = Fraction(1 << 76, low)+Fraction(high, 1 << 83)
    peak = high+(1 << 76)+Fraction(high**2, 1 << 83)
    assert loss < Fraction(193499, 10**6)
    assert peak < Fraction(797964, 10**6)*(1 << 80)
    print("Estimate loss, peak remainder fraction", float(loss), float(peak/(1 << 80)))
    for lazy in (False, True):
        fields = carry.LAZY if lazy else carry.REF
        with redirect_stdout(None):
            rows, qwords = packed.bounds(lazy)
        assert packed.STARTS == (0, 16, 44, 72, 100, 128)
        # The old low-column bias was at most 32768. Use all 16 bits now.
        additions = [MASK16]+[MASK28]*4+[bias(high) >> 128]
        scale = 3 if lazy else 1
        lower = upper = largest = 0
        for j, bits in enumerate((16, 28, 28, 28, 28, 28)):
            value = sum((q-1)*row[j] for q, row in zip(fields, rows, strict=True))
            lower -= 6*qwords[j]*scale
            upper += value*scale+additions[j]
            largest = max(largest, -lower, upper)
            lower >>= bits
            upper >>= bits
        limit = high//(2 if lazy else 1)+EXTRA+int(lazy)
        assert largest < 1 << 63
        max_ratio = Fraction(1, 2 if lazy else 1)+Fraction(EXTRA+int(lazy), low)
        assert 3*carry.N*max_ratio**2 < EXTRA
        assert 3*carry.N*limit**2+bias(high) < 1 << 184
        assert high//2 >> 48 < 1 << 31
        print("Lazy, signed column peak", lazy, largest)


def divide28(r, word, radix, reciprocal):
    """Use two limbs even when the provisional remainder crosses a 64-bit boundary."""
    assert 0 <= r < radix and 0 <= word <= MASK28
    divisor, delta = radix >> 16, radix & MASK16
    estimate = ((r >> 48)*reciprocal) >> 35
    low = ((r & MASK16) << 28)+word-estimate*delta
    high = (((r >> 16) << 28)-estimate*divisor+(low >> 16)) & MASK64
    provisional = (high << 16)+(low & MASK16)
    assert -(1 << 44) < low < (1 << 44) and provisional < 2*radix
    fix = int(provisional >= radix)
    digit, remainder = estimate+fix, provisional-fix*radix
    assert (digit, remainder) == divmod((r << 28)+word, radix)
    return digit, remainder, fix, provisional


def split(value, radix):
    """Split two radix digits using four quotient words and one final division."""
    assert 0 <= value < 1 << 184
    reciprocal = (1 << 111)//radix
    r, first, fixes, peak = value >> 112, 0, 0, 0
    for offset in (84, 56, 28, 0):
        digit, r, fix, raw = divide28(r, (value >> offset) & MASK28, radix, reciprocal)
        first = (first << 28)+digit
        fixes += fix
        peak = max(peak, raw)
    assert (first, r) == divmod(value, radix)
    top, second, fix, raw = divide28(first >> 28, first & MASK28, radix, reciprocal)
    return (r, second, top), fixes+fix, max(peak, raw)


def divider_controls():
    rng = Random(20261221997)
    fixes = peak = probes = legacy = 0
    for base in BASES:
        radix = base**2
        tests = [0, radix-1, radix, radix**2-1, radix**2, (1 << 184)-1]
        for value in tests+[rng.getrandbits(184) for _ in range(1018)]:
            (first, second, top), count, raw = split(value, radix)
            assert first+radix*(second+radix*top) == value
            fixes += count
            peak = max(peak, raw)
        for digit in (0, 1, 2, (1 << 27)-1, 1 << 27, MASK28-1, MASK28, MASK28+1):
            for delta in (-1, 0, 1):
                value = radix*digit+delta
                if 0 <= value < radix << 28:
                    divide28(value >> 28, value & MASK28, radix, (1 << 111)//radix)
                    probes += 1
        # Dropping the low radix word in the old 64-bit divider misses this tie.
        truncated = radix >> 16
        wrong = ((radix-1) >> 16)//truncated
        legacy += wrong != (radix-1)//radix
        assert wrong == int(bool(radix & MASK16))
    assert (fixes, probes, legacy) == (1906, 126, 4)
    print("Five-word divisions, fixes, peak fraction, extra edges, stale failures",
          1024*len(BASES), fixes, peak/(1 << 80), probes, legacy)


def previous(row):
    return [-row[-1], *row[:-1]]


def evaluate(row, radix):
    result = 0
    for digit in reversed(row):
        result = result*radix+digit
    return result


def packed_square(row, radix, multiplier, lazy):
    """Square modulo X^n+1 and carry the three parts into adjacent columns."""
    n = len(row)
    coefficients = [0]*n
    for i, x in enumerate(row):
        for j, y in enumerate(row):
            coefficients[(i+j) % n] += x*y if i+j < n else -x*y
    digits = []
    for c in coefficients:
        value = multiplier*c+bias(radix)
        words = columns(value, packed.STARTS)
        assert sum(x << i for x, i in zip(words, packed.STARTS, strict=True)) == value
        (a, b, top), _, _ = split(value, radix)
        low, middle = a-radix//2, b-radix//2
        assert max(abs(low), abs(middle)) <= radix//2
        for residue in (a, b):
            hi = (residue >> 48)-(radix//2 >> 48)
            lo = (residue % (1 << 48))-(radix//2 % (1 << 48))
            assert -(1 << 31) <= hi < 1 << 31 and (hi << 48)+lo == residue-radix//2
        digits.append((low, middle, top-EXTRA))
    low, middle, high = zip(*digits, strict=True)
    direct = [a+b for a, b in zip(low, previous(middle), strict=True)]
    adjust = [(z+radix//2)//radix if lazy else 0 for z in direct]
    out = [a-radix*b+c+d for a, b, c, d in
           zip(direct, adjust, previous(adjust), previous(previous(high)), strict=True)]
    bound = radix//(2 if lazy else 1)+EXTRA+int(lazy)
    assert max(map(abs, out)) <= bound
    return out


def carry_controls():
    rng = Random(20261221998)
    cases = 0
    for base, lazy in product(BASES, (False, True)):
        radix = base**2
        limit = radix//(2 if lazy else 1)+EXTRA+int(lazy)
        for n in (3, 8, 17):
            modulus = radix**n+1
            for pattern in ([limit]*n, [-limit, *([0]*(n-2)), limit],
                            [rng.randint(-limit, limit) for _ in range(n)]):
                state = pattern
                for multiplier in (1, 3, 3, 1):
                    expected = multiplier*evaluate(state, radix)**2 % modulus
                    state = packed_square(state, radix, multiplier, lazy)
                    assert evaluate(state, radix) % modulus == expected
                    cases += 1
    print("Signed powers including both wraps", cases)


def incoming(delta, successor, radix):
    return (4-delta-radix*successor) % 8-4


def equivalent(x, y, radix):
    """Check already decoded wide digits, with a negated wrap on the next lane."""
    if any(abs(a) > radix+EXTRA for a in x+y):
        return False
    delta = [a-b for a, b in zip(x, y, strict=True)]
    adjacent = delta[1:]+[-delta[0]]
    current = [incoming(a, b, radix) for a, b in zip(delta, adjacent, strict=True)]
    following = current[1:]+[-current[0]]
    for a, b, c, d in zip(x, y, current, following, strict=True):
        lo = (a & 0xffffffff)-(b & 0xffffffff)+c-(radix & 0xffffffff)*d
        hi = (a >> 32)-(b >> 32)+(lo >> 32)
        if abs(c) > 2 or lo & 0xffffffff or hi != (radix >> 32)*d:
            return False
    return True


def bridge_controls():
    stale = triples = correct = damaged = wrap_errors = 0
    for base in BASES:
        radix = base**2
        for a, b, c in product(range(-2, 3), repeat=3):
            delta, successor = radix*b-a, radix*c-b
            assert incoming(delta, successor, radix) == a
            stale += incoming(delta, 0, radix) != a
            triples += 1
        for carries in product(range(-2, 3), repeat=4):
            delta = [radix*b-a for a, b in zip(carries, carries[1:]+(-carries[0],), strict=True)]
            x = [v//2 for v in delta]
            y = [a-b for a, b in zip(x, delta, strict=True)]
            assert evaluate(delta, radix) % (radix**4+1) == 0
            assert equivalent(x, y, radix)
            correct += 1
            for i in range(4):
                change = x.copy()
                change[i] += 1 if i % 2 else -1
                assert not equivalent(change, y, radix)
                damaged += 1
            if carries[0]:
                wrapped = delta[-1]+2*radix*carries[0]
                wrong_x = x[:-1]+[wrapped//2]
                wrong_y = y[:-1]+[wrapped//2-wrapped]
                assert max(map(abs, wrong_x+wrong_y)) <= radix+EXTRA
                assert not equivalent(wrong_x, wrong_y, radix)
                wrap_errors += 1
        assert not equivalent([radix+EXTRA+1, 0], [radix+EXTRA+1, 0], radix)
    assert (triples, stale) == (750, 200)
    print("Carry triples, stale failures, equal vectors, damaged, bad wraps",
          triples, stale, correct, damaged, wrap_errors)


def side_tree(h, modulus, powers):
    """Produce every complementary power with one product tree per independent copy."""
    if not 1 <= len(powers) <= 9:
        raise ValueError("expected one through nine odd components")
    leaves = []
    squares = products = calls = 0

    def binary(value, exponent):
        nonlocal squares, products, calls
        squares += exponent.bit_length()-1
        products += exponent.bit_count()-1
        calls += 1
        return pow(value, exponent, modulus)

    def visit(value, parts):
        if len(parts) == 1:
            leaves.append(value)
            return
        cut = len(parts)//2
        left, right = parts[:cut], parts[cut:]
        visit(binary(value, prod(right)), left)
        visit(binary(value, prod(left)), right)

    # Put the two smallest components on the deepest leaves when there are nine.
    ordered = sorted(powers, reverse=True)
    visit(h, ordered)
    full = binary(leaves[-1], ordered[-1])
    return full, leaves, (squares, products, calls, calls)


def check_tree(h, n, parts):
    ordered = sorted(parts, reverse=True)
    w = prod(ordered)
    full, sides, counts = side_tree(h, n, parts)
    assert full == pow(h, w, n)
    assert sides == [pow(h, w//u, n) for u in ordered]
    assert all(a <= b for a, b in zip(counts, TERMINAL_COUNTS, strict=True))
    return full == n-1 and n-1 not in sides, counts


def components(d):
    """Factor an admissible odd xy directly. The old x-only prime table ends at 271."""
    if not LOW <= 2*d <= HIGH or gcd(d, 6) != 1:
        raise ValueError("invalid symmetric-grid product")
    remaining = d
    parts = []
    for p in PRIMES:
        if remaining % p == 0:
            parts.append(grid.component(p, 37))
            while remaining % p == 0:
                remaining //= p
    if remaining != 1:
        raise ValueError("an untested factor exceeds the smoothness limit")
    return tuple(parts)


def certificate_controls():
    assert prod(PRIMES[:9]) < HIGH//2 < prod(PRIMES[:10])
    assert max(grid.component(p, 37).bit_length() for p in PRIMES) <= 50
    assert 5**16 >= 1 << 37 and 9*10**10 < 1 << 37
    peaks = [0]*4
    for size in range(1, 10):
        parts = [grid.component(p, 37) for p in PRIMES[:size]]
        for h in (0, 1, 3, 7, 11, 34, 76):
            _, costs = check_tree(h, 77, parts)
            peaks = list(map(max, peaks, costs))
    print("Tree controls including nonunits, largest observed counts", 9*7, peaks)
    for base in BASES[2:4]:
        d = base//2
        parts = components(d)
        direct = [grid.component(int(p), 37) for p, _ in fmpz(d).factor()]
        assert sorted(parts) == sorted(direct)
        assert pow(d, L, prod(parts)) == 0 and prod(parts).bit_length() <= 372
        _, counts = check_tree(3, 1000003, parts)
        print("Odd product, W bits, tree counts", d, prod(parts).bit_length(), counts)
    axis = [a for a in range(5, 50, 2) if a % 3]
    for length in (4, 8):
        total = prime = inconclusive = passed = 0
        for a, b in combinations(axis, 2):
            d = a*b
            primes = grid.factors(d)
            powers = [grid.component(p, 2) for p in primes]
            index = prod(u//p for p, u in zip(primes, powers, strict=True))
            m = (2*d)**length
            n = m+1
            assert index <= 1 << (2*length) and index**2 < n
            quotient, rem = divmod(m, 2*prod(powers))
            assert not rem
            h = pow(3, quotient, n)
            result, _ = check_tree(h, n, powers)
            sign = pow(3, m//2, n) == m
            assert result == (sign and all(pow(3, m//(2*w), n) != m for w in powers))
            truth = bool(fmpz(n).is_prime())
            assert not result or truth
            assert not truth or sign
            total += 1
            prime += truth
            passed += result
            inconclusive += truth and not result
        assert passed > 0 and inconclusive > 0
        print("Length, inputs, primes, accepted, prime inconclusives",
              length, total, prime, passed, inconclusive)


def span_controls():
    assert width(LOW**2, 10, 0) >= 100_000_000
    assert width(LOW**2, 2, 0) == 332_192_807
    assert width(HIGH**2, 2, 0) == HEIGHT
    assert 316*SPAN+checks.PLAIN < MIN_STEPS < MIXED+PLAIN < 318*SPAN
    assert 309*SPAN < MIXED < 310*SPAN
    totals = {MIN_STEPS, MIXED+PLAIN}
    for gap in range(-2, checks.PLAIN+3):
        totals.add(317*SPAN+gap)
    for total in sorted(totals):
        blocks = list(lengths(total, checks.PLAIN))
        assert len(blocks) <= 318 and blocks[:316] == [SPAN]*316
        assert sum(blocks) == total and min(blocks) > checks.PLAIN
        assert len(blocks)-((total-PLAIN)//SPAN) <= 9
    print("Mixed, plain, lower steps, checked boundaries", MIXED, PLAIN, MIN_STEPS, len(totals))


def window_price(terminal):
    units = replay.ROWS+(MIXED+replay.WIDTH-1)//replay.WIDTH
    return 8225+D("1.10")*((MIXED+PLAIN)*replay.SQUARE+units*replay.PRODUCT+3*terminal)


def prices():
    """Match grid.prices() fields. The legacy screen is a placeholder for a new census."""
    with redirect_stdout(None):
        initial, retry, fixed, screen, old_primary, difference, old_terminal = grid.prices()
        mixed, plain = grid.two_term_rates()
        rates = (checks.interval(checks.MIXED, True)[0], checks.interval(checks.PLAIN, False)[0],
                 checks.cap(checks.PLAIN, 2, 2, False, grid.RATES))
    assert mixed < plain and plain-mixed == difference
    old_checks = pool.envelope("Shift eight", rates, (grid.MIXED+SPAN-1)//SPAN)
    new_checks = pool.envelope("Shift one", rates, (MIXED+SPAN-1)//SPAN)
    assert new_checks.repeat == old_checks.repeat
    terminal = pool.upward(seconds(TERMINAL_COUNTS))
    primary = MIXED*mixed+PLAIN*plain
    initial += primary-old_primary+new_checks.initial-old_checks.initial+3*(terminal-old_terminal)
    retry += D("1.05")*3*(terminal-old_terminal)
    square, multiply = (D(str(x))/1000 for x in grid.RATES[:2])
    old_generic = (fixed-3600-100*YEAR-41*3_045_904)/(82+2*grid.SLOTS)
    generic = 4625+D("1.10")*((MIXED+PLAIN)*square+MIXED*multiply+3*terminal)
    fixed += (82+2*grid.SLOTS)*(generic-old_generic)
    print("Original and revised interval checks", old_checks.initial, new_checks.initial)
    print("Terminal copy, retry, generic power, window power", terminal, retry,
          generic, window_price(terminal))
    return initial, retry, fixed, screen, primary, difference, terminal


def compare():
    with localcontext() as context:
        context.prec = 60
        new_initial, _, _, _, new_primary, _, terminal = prices()
        with redirect_stdout(None):
            initial, _, _, _, primary, _, old_terminal = grid.prices()
        mixed, plain = D(".005390360982187437"), D(".005554901164078655")
        raw = 7*L*(plain-mixed)
        overhead = new_initial-new_primary-(initial-primary)
        print("Protected phase saving, extra checks and sides, net per initial",
              *(round(x, 9) for x in (raw, overhead, raw-overhead)))
        print("Extra per retry including terminal, same check rates", D("1.05")*3*(terminal-old_terminal))
        print("Nominal initial-only savings at 1653886 jobs in T4-years",
              round((raw-overhead)*1_653_886/YEAR, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with arithmetic checks enabled")
    bounds()
    divider_controls()
    carry_controls()
    bridge_controls()
    certificate_controls()
    span_controls()
    compare()
