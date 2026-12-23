"""Cost and arithmetic of a base-two Euler gate before the clipped GFN join."""

from ctypes import POINTER, c_uint8, c_uint32, c_uint64
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import ceil, log, prod, sqrt
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz
from gmpy2 import gcd, mpz, powmod

import gfn_bounded_join as bounded
import gfn_clipped as clipped
import gfn_rectangle as rectangle
from gfn_bases import L, YEAR
from gfn_joint_quota import BAND, Terms
from structure import primes_through


BLOCK = 8192
BANDS = range(73, 83)
SAMPLES = 16
CONFIRM = 2048
POOLED = D("128965.15")
PREVIOUS = D("122943.06")


def h(n):
    return n.bit_length()+n.bit_count()-2


def costs(bits, codes, seeds, nodes, m, n):
    first = list(codes)[bounded.INTERNAL+m:bounded.INTERNAL+m+bounded.TILE]
    whole = sum(word >> 16 == 65535 for word in first)
    assert whole == 44 and bounded.TILE == 128
    internal = 21*676+154
    before = 23+internal+len(first)+20*whole+len(first)-1+2
    batches = ceil(n/bounded.TILE)
    full = 21*seeds+nodes+23+3*(n-batches)+2*batches
    assert before == 15510 and batches == 23
    return before, full, batches, 2*(bits-23)-2


def sieve(start, primes):
    q0 = (start << 23)+1
    flags = bytearray([1])*BLOCK
    for p in primes:
        j = (-q0*pow(2*L, -1, p)) % p
        flags[j::p] = bytes(1+(BLOCK-1-j)//p)
    return flags


def replay(lib, program, k, expect, m, n):
    codes, inputs, seeds, nodes = program
    raw = (c_uint64*(2*(m+n)))()
    stats = (c_uint64*6)()
    hits = (c_uint32*64)()
    old = None
    before, full, batches, _ = costs(k.bit_length()+23, codes, seeds, nodes, m, n)
    for gate in (0, 1):
        rc = lib.gate_join(k, codes, inputs, raw, stats, hits, gate)
        assert rc == expect[gate]
        if rc == 3:
            work = 17+h(k)
        elif rc == 1:
            work = before+h(2*k-1)
        else:
            work = full+batches*h(2*k-1)+23*stats[4]
            if gate == 0:
                old = bytes(raw)
            else:
                assert bytes(raw) == old
        assert stats[1] == work+(h(k) if gate and rc != 3 else 0)
    return k


def band(lib, starts, bits, primes, entries, constant, program, m, n):
    codes, _, seeds, nodes = program
    before, full, batches, _ = costs(bits, codes, seeds, nodes, m, n)
    raw_mask, euler_mask, root_mask = sha256(), sha256(), sha256()
    rows = []
    actual_primes = root_only = euler_only = 0
    for start in starts:
        flags = (c_uint8*BLOCK)()
        lib.gate_block(start, entries, len(primes), flags)
        small = sieve(start, primes)
        assert bytes(small) == bytes(x != 0 for x in flags)
        euler = bytearray(BLOCK)
        first = bytearray(BLOCK)
        kept = passed = original = filtered = 0
        for j, flag in enumerate(flags):
            if not flag:
                continue
            k = start+j
            q = (k << 23)+1
            gate = powmod(2, (q-1)//2, q) == 1
            assert gate == (flag == 2)
            # The first batch checks (2^48 product(y))^(q-1) == 1.
            ok = powmod(constant, q-1, q) == 1
            if gate or ok:
                prime = bool(fmpz(q).is_prime())
                assert not prime or (gate and ok)
                actual_primes += prime
            euler[j], first[j] = gate, ok
            kept += 1
            passed += gate
            root_only += ok and not gate
            euler_only += gate and not ok
            inverse_work = h(2*k-1)
            old = full+batches*inverse_work if ok else before+inverse_work
            original += old
            filtered += h(k)+(old if gate else 17)
        raw_mask.update(small)
        euler_mask.update(euler)
        root_mask.update(first)
        rows.append((kept, passed, original, filtered))
    kept, passed, old, new = map(sum, zip(*rows, strict=True))
    ratio = new/old
    assert ratio < .8
    assert root_only == euler_only == 0 and actual_primes == passed
    # Paired cluster ratio, linearized residuals, t(15) Bonferroni across ten bands.
    residual = sum((b-ratio*a)**2 for _, _, a, b in rows)
    se = sqrt(SAMPLES/(SAMPLES-1)*residual)/old
    radius = 3.28604*se
    print("Band", bits, kept, passed, actual_primes, root_only, euler_only, old, new,
          round(1-ratio, 7), round(radius, 7))
    if bits == 77:
        print("77 masks", raw_mask.hexdigest(), euler_mask.hexdigest(), root_mask.hexdigest())
        assert raw_mask.hexdigest() == "05e2df4a5cce9b5d3ba487b133b92e0a3b62e881c6a0124be1ee56edec8bdd69"
        assert euler_mask.hexdigest() == root_mask.hexdigest() == (
            "afe16214d4ba58506237f0dd15cd6af8ad125c87faf5a2427029cb311bb1073f")
    return D(old)/(bounded.BASE*kept), D(new)/(bounded.BASE*kept), passed/kept


def confirmation(rng, bits, primorial, program, m, n, fraction):
    codes, _, seeds, nodes = program
    _, full, batches, max_power = costs(bits, codes, seeds, nodes, m, n)
    kept = passed = tried = 0
    while kept < CONFIRM:
        k = rng.randrange(1 << (bits-24), 1 << (bits-23))
        q = (k << 23)+1
        tried += 1
        if gcd(primorial, q) != 1:
            continue
        kept += 1
        passed += powmod(2, k << 22, q) == 1
    p = passed/kept
    radius = sqrt(log(2*len(BANDS)/.05)/(2*kept))
    upper = min(1., p+radius)
    # Charge full joins even to Euler pseudoprimes on this upper scenario.
    bound = 17+max_power+upper*(full+batches*(max_power+2)-17)
    print("Independent", bits, tried, passed, round(p, 7), round(upper, 7),
          round(fraction-p, 7), round(bound/bounded.BASE, 7))
    return D(str(bound))/bounded.BASE


def price(ratios):
    fast, fixed = rectangle.prices(clipped.SHIFT)
    unit = D(str(BAND))/(1 << 38)
    for law, scalable, extra in ((Terms(), ".8", ".05"), (Terms(), ".5", ".10"),
                                  (Terms(2, .80, 1.10, 200, .99), ".8", ".05")):
        f, e = D(scalable), D(extra)
        print("Price law", law, f, e)
        choices = [[], [], []]
        for b in range(70, 83):
            jobs, previous, score = rectangle.quota(b, law, clipped.LIVE)
            base = (fast*jobs*D("1.01")+fixed)/YEAR
            early = (1+e)*((1 << (min(72, b)-23))-512)
            for col, offers in enumerate(choices):
                positions = early
                for width in range(73, b+1):
                    rate = 1+e-f+f*ratios[width][col]
                    positions += (1 << (width-24))*rate
                screen = positions*4*unit*clipped.AXES/YEAR
                offers.append((base+screen, b, jobs, screen, previous, score))
        winners = [min(offers) for offers in choices]
        for name, (years, b, n, screen, previous, score) in zip(("First", "Euler", "Upper"), winners):
            print(name, b, n, round(years, 5), round(screen, 5), round(previous, 12), round(score, 12))
        total = winners[1][0]
        print("Savings % vs first, previous, revised pooled, mixed",
              *(round(100*(1-total/c), 7) for c in (winners[0][0], PREVIOUS, POOLED, rectangle.REFERENCE)))
        if law == Terms() and f == D(".8"):
            print("5 percent pooled gate", total <= D(".95")*POOLED)


def main():
    left, right = clipped.axes()
    m, n = len(left), len(right)
    program = bounded.schedule(left, right)
    constant = mpz(prod(right[:bounded.TILE]) << clipped.SHIFT)
    primes = primes_through(BLOCK)[1:]
    assert len(primes) == 1027
    primorial = prod(map(mpz, primes))
    entries = (c_uint32*(2*len(primes)))(*(x for p in primes for x in (p, (-pow(2*L, -1, p)) % p)))
    rng = Random(20261221462)
    confirm_rng = Random(20261221463)
    ratios = {}
    with TemporaryDirectory() as folder, localcontext() as ctx:
        ctx.prec = 55
        lib = bounded.build(folder)
        lib.gate_block.argtypes = [c_uint64, POINTER(c_uint32), c_uint32, POINTER(c_uint8)]
        lib.gate_block.restype = None
        lib.gate_join.argtypes = [*lib.bounded.argtypes, c_uint32]
        lib.gate_join.restype = c_uint32
        for bits in BANDS:
            blocks = rng.sample(range(1 << (bits-37), 1 << (bits-36)), SAMPLES)
            starts = [b*BLOCK for b in blocks]
            old, new, fraction = band(lib, starts, bits, primes, entries, constant, program, m, n)
            upper = confirmation(confirm_rng, bits, primorial, program, m, n, fraction)
            ratios[bits] = old, new, upper
        for bits in (73, 77, 82):
            k = bounded.prime(bits)
            replay(lib, program, k, (0, 0), m, n)
            bounded.check(lib, k, program, left, right)
        bounded.controls(lib, bounded.prime(77))
        for k in (6_755_399_441_055_753, 13_510_798_882_111_525, 1 << 53):
            q = (k << 23)+1
            assert not fmpz(q).is_prime()
            assert powmod(constant, q-1, q) != 1 and powmod(2, (q-1)//2, q) != 1
            replay(lib, program, k, (1, 3), m, n)
            print("Verified first-batch and Euler exits", k)
        price(ratios)


if __name__ == "__main__":
    main()
