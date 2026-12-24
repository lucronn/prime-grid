"""Build and independently verify every 100-million-digit affine grid in a fixed interval."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial, gcd, isqrt, prod
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from prime_thirteen_magic_lift import CELLS, CENTER, DIGITS, GRID, SQUARE, divisor, product_tree
from structure import primes_through


Q = 115_000_000
BASE = 100_000_007
POWER = 6_250_000
GAP = 4096
SMALL = 4000
MAX_SHIFT = 10**25_000
DEPTH = 1 << 96
PRECISION = 110_000
SEEDS = sorted(set(GRID + CELLS))


def wheel_parts():
    """Obtain the least multiplier by MPFR brackets and an exact congruence."""
    assert divisor(BASE) is None
    small = g.primorial(SMALL)
    modulus = 10**8 * small
    wheel = g.primorial(Q)
    assert wheel % small == 0
    tail = wheel // small
    print("Primorial bits at 115M and M bits", wheel.bit_length(), modulus.bit_length())
    edges = []
    for mode in (g.RoundDown, g.RoundUp):
        with g.context(precision=PRECISION, round=mode):
            edges.append((g.mpfr(10)**(DIGITS-8), g.mpfr(BASE)**(POWER+GAP) * g.mpfr(tail)))
    with g.context(precision=PRECISION, round=g.RoundDown):
        low = g.floor(edges[0][0]/edges[1][1])
    with g.context(precision=PRECISION, round=g.RoundUp):
        high = g.floor(edges[1][0]/edges[0][1])
    assert low == high
    first = int(low)+1
    coefficient = pow(BASE, POWER+GAP, modulus) * tail % modulus
    inverse = pow(coefficient, -1, modulus)
    v = first + int((inverse-first) % modulus)
    assert first <= v < first+modulus and v*coefficient % modulus == 1
    encoded = v.to_bytes((v.bit_length()+7)//8, "big")
    print("v bit length and big-endian SHA256", v.bit_length(), sha256(encoded).hexdigest())
    return v, tail


def construction():
    return wheel_parts()[0]


def prime_blocks():
    """Stream odd primes independently of the primorial used by construction()."""
    small = primes_through(isqrt(Q))
    assert small[0] == 2
    yield [2]
    for lo in range(3, Q+1, 1 << 20):
        stop = min(lo+(1 << 20), Q+1)
        odd = np.ones((stop-lo+1)//2, dtype=bool)
        for p in small[1:]:
            if p*p >= stop:
                break
            first = max(p*p, lo + (-lo % p))
            if first % 2 == 0:
                first += p
            odd[(first-lo)//2::p] = False
        yield (lo + 2*np.flatnonzero(odd)).tolist()


def block_product(numbers):
    return product_tree(prod(numbers[j:j+64]) for j in range(0, len(numbers), 64))


def enclose(value):
    """Retain leading bits and allow the complete missing low part."""
    skip = max(0, value.bit_length()-ctx.prec)
    return arb(fmpz(int(value >> skip)), int(skip > 0))*arb(2)**skip


def rebuild(modulus):
    """Accumulate the tail as an interval and, separately, as an exact residue."""
    tail, residue = arb(1), 1
    count, at_base = 0, 0
    survival = arb(1)
    for block in prime_blocks():
        count += len(block)
        at_base += int(BASE in block)
        part = block_product(block)
        with ctx.workprec(192):
            survival *= enclose(block_product([p-1 for p in block])) / enclose(part)
        if block[0] <= SMALL:
            beyond = [p for p in block if p > SMALL]
            if not beyond:
                continue
            part = block_product(beyond)
        tail *= enclose(part)
        residue = int(part * residue % modulus)
    assert at_base == 1
    print("Primes, product of (1-1/p)", count, survival.str(20))
    return tail, residue, survival


def verify(v, controls):
    modulus = 10**8 * prod(primes_through(SMALL))
    combined = modulus * prod(controls) * 10**15033 if controls else modulus
    tail, residue, survival = rebuild(combined)
    slope = BASE**GAP
    r = slope % modulus
    power = arb(BASE)**POWER
    unit = arb(10)**(DIGITS-8)
    threshold = unit/(power*tail*slope)
    assert v-modulus < threshold < v
    assert power**2 > arb(10)**DIGITS
    factor = pow(BASE, POWER, modulus)*residue*v % modulus
    assert factor*slope % modulus == 1
    assert max(SEEDS) < SMALL**2 and len(SEEDS) == 175
    marked = set()
    for seed in SEEDS:
        reduced = (1 + factor*(slope*seed-r)) % modulus
        assert reduced == seed
        if gcd(reduced, modulus) == 1:
            assert divisor(seed) is None
            marked.add(seed)
        else:
            assert divisor(seed) == next(p for p in range(2, SMALL+1) if reduced % p == 0)
    square = [*SQUARE, *zip(*SQUARE, strict=True)]
    square.extend([[row[i] for i, row in enumerate(SQUARE)],
                   [row[-i-1] for i, row in enumerate(SQUARE)]])
    assert len(square) == 8 and all(sum(row) == 3*CENTER for row in square)
    assert len(marked) == 41 and set(GRID[6::13]) | set(CELLS) <= marked
    assert len(marked.intersection(GRID)) == 35
    # N/T - seed increases in both the shift and the seed.
    ratio = v/threshold
    excess = 1/unit + (ratio-1)*max(SEEDS) + ratio*(modulus*MAX_SHIFT-r)/slope
    assert ratio > 1 and 0 < excess < arb("1e-6060")
    assert 0 <= r < modulus and MAX_SHIFT*modulus < slope
    print("Verified endpoint excess < 10^-6060, sites, marked, line, square",
          len(SEEDS), len(marked), len(GRID[6::13]), len(CELLS))
    print("log10 proof power and maximal excess", power.log_base(10).str(20),
          excess.log_base(10).str(15))
    if controls:
        table = viewer_data(v, controls, sorted(marked), modulus, residue)
        print("Viewer coefficients", json.dumps(table, separators=(",", ":")))
    return survival


def viewer_data(v, controls, marked, modulus, tail_residue):
    """Derive the browser's 41 independent controls and the internal digit window."""
    sites = [CENTER] + [n for n in marked if n != CENTER]
    slope = BASE**GAP
    r = slope % modulus
    period = prod(controls)
    decimal = 10**15033
    scale = 10**15000
    assert 1+scale*period <= MAX_SHIFT
    assert modulus*period*scale*10**15000 < slope//100
    base_residue = pow(BASE, POWER, decimal)*tail_residue*v % decimal
    change = base_residue*modulus % decimal
    assert change % 10**9 == 0
    window = 10**15009
    suffix = 10**24
    table = {
        "slope": str(base_residue*slope % suffix),
        "constant": str((1+base_residue*(modulus-r)) % suffix),
        "delta": str(change//10**9 % suffix),
        "rows": [],
    }
    masks = [set(), set(marked), set(CELLS), set(GRID[6::13]), *({n} for n in marked)]
    offsets = [0]*len(masks)
    for n, p in zip(sites, controls, strict=True):
        f = pow(BASE, POWER, p)*tail_residue*v % p
        a, b, c = f*slope % p, (1+f*(modulus-r)) % p, f*modulus*scale % p
        assert a and c and p > max(sites)
        middle = (1+base_residue*(slope*n-r+modulus)) % decimal // window
        table["rows"].append([n, p, a, b, c, str(middle)])
        other = period//p
        for i, mask in enumerate(masks):
            target = n if n in mask else 1
            offsets[i] += other*((-a*target-b)*pow(other*c, -1, p) % p)
    control_factor = pow(BASE, POWER, period)*tail_residue*v % period
    for mask, raw in zip(masks, offsets, strict=True):
        j = raw % period
        k = 1 + scale*j
        for n, assigned, _, _, _, middle in table["rows"]:
            term = slope*n-r+modulus*k
            actual = (1+base_residue*term) % decimal
            assert actual % suffix == (int(table["slope"])*n + int(table["constant"])) % suffix
            assert actual//window == (int(middle)+int(table["delta"])*j) % suffix
            rem = (1+control_factor*term) % period
            assert gcd(rem, period) == (assigned if n in mask else 1)
    print("Verified control range, masks, period bits", controls[0], controls[-1], len(masks), period.bit_length())
    return table


def tiny_periods():
    """Exhaust all first-hit records for a small affine family and a bad slope."""
    primes = (7, 11, 13, 17)
    counts = Counter()
    passed = Counter()
    center_total = 0
    period = prod(primes)
    for k in range(period):
        center = 1+5*k
        neighbors = [center + 25*i for i in (-2, -1, 1, 2)]
        record = tuple(next((p for p in primes if n % p == 0), 0) for n in neighbors)
        counts[record] += 1
        safe = gcd(center, period) == 1
        passed[record] += safe
        center_total += safe
    for record, count in counts.items():
        alive, chance = 4, Fraction(1)
        for p in primes:
            if p in record:
                assert record.count(p) == 1
                alive -= 1
            else:
                chance *= Fraction(p-alive-1, p-alive)
        assert chance*count == passed[record]
        assert chance <= Fraction(center_total, period)*Fraction(7, 6)**4
    # Multiplying the slope by a new prime outside the fixed factor
    # creates a simultaneous strike at k = 4.
    assert all((1+5*4 + 25*7*i) % 7 == 0 for i in (-2, -1, 0, 1, 2))
    print("Small complete period, first-hit records", period, len(counts))


def finite_lift():
    """Bound conditional survival uniformly for every possible first-hit transcript."""
    log_q, log_depth = arb(Q).log(), arb(DEPTH).log()
    harmonic = 2*arb(2).log() * ((log_depth/log_q).log() + 1/log_q)
    assert 41*harmonic < 76
    # After t hits, k is fixed modulo a product of t primes.
    length = MAX_SHIFT // DEPTH**40
    h = 720
    boundary = arb(2)*(arb(41)*DEPTH)**h / length
    series = arb(76)**h / factorial(h)
    error = boundary + series
    floor = (-arb(76)*Q/(Q-41)).exp()
    single = (-harmonic*Q/(Q-1)).exp()
    assert error < arb("1e-389") and floor > arb("1e-34") and single > arb(".158")
    peak = (arb(Q+1)/Q)**40
    lift = peak*(1+error/floor)/((1-error/floor)*(1-error/single))
    assert lift < arb("1.000000348")
    print("Harmonic bound, conditioned length digits", harmonic.str(15),
          int(arb(length).log_base(10).floor().unique_fmpz())+1)
    print("CRT rounding and truncation error, joint floor, center floor",
          *(v.str(12) for v in (boundary, series, floor, single)))
    print("Maximal lift ppm", ((lift-1)*10**6).str(15))


def joint_clearance(controls):
    """Lower bounds on full-board survival, including a fixed switch assignment."""
    period = prod(controls)
    stride = 10**15000 * period
    log_q = arb(Q).log()
    modulus = 10**8 * prod(primes_through(SMALL))
    assert modulus*10**31000 < BASE**GAP // 100
    for bits, digits, step, h, target in (
        (96, 25000, 1, 720, 24967),
        (96, 25000, stride, 308, 9636),
        (32, 16000, stride, 56, 663),
    ):
        depth = 1 << bits
        length = (10**digits-1)//step
        harmonic = 2*arb(2).log()*((arb(depth).log()/log_q).log()+1/log_q)
        mass = 41*harmonic
        density = (-mass*Q/(Q-41)).exp()
        boundary = 2*(41*arb(depth))**h/length
        truncation = mass**h/factorial(h)
        lower = length*(density-boundary-truncation)
        assert lower > arb(10)**target
        print("Joint bits, digits of shift allowance, order, log10 count lower bound",
              bits, digits, h, lower.log_base(10).str(15))


def pricing(v, survival):
    """Heuristic comparison. Allow every possible additional prime in v for free."""
    bits = v.bit_length()
    maximum = int((bits*arb(2).log()/arb(Q).log()).floor().unique_fmpz())
    extra = (arb(Q+1)/Q)**maximum
    slow = 1/(survival*DIGITS*arb(10).log())
    fast = extra/(survival*(DIGITS-1)*arb(10).log())
    print("Extra prime cap, possible multiplier", maximum, extra.str(15))
    for p in (slow, fast):
        n = int((-arb(2).log()/(1-p).log()).ceil().unique_fmpz())
        assert (1-p)**(n-1) > arb(".5") > (1-p)**n
        print("Assumed one in, half-odds count, one-year seconds per test",
              (1/p).str(15), n, (arb(31_557_600)/n).str(12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--viewer", action="store_true")
    args = parser.parse_args()
    ctx.threads = 1
    start = process_time()
    multiplier = construction()
    print("Construction CPU", process_time()-start)
    start = process_time()
    controls = [p for p in range(Q+1, Q+2000) if divisor(p) is None][:41]
    assert len(controls) == 41 and all(multiplier % p for p in controls)
    with ctx.workprec(PRECISION):
        density = verify(multiplier, controls if args.viewer else [])
    print("Independent reconstruction CPU", process_time()-start)
    with ctx.workprec(256):
        tiny_periods()
        finite_lift()
        joint_clearance(controls)
        pricing(multiplier, density)
