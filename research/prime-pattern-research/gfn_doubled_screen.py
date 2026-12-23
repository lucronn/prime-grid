"""Host replay, risk bounds and conditional cost for the shift-eight GFN screen."""

from contextlib import redirect_stdout
from ctypes import POINTER, c_uint8, c_uint32, c_uint64
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from math import ceil, gcd, prod
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz
import gmpy2 as mp

import gfn_bounded_join as bounded
import gfn_clipped_pool as pool
import gfn_confirm_bound as lookup
import gfn_doubled_order as grid
from gfn_bases import FLOOR, YEAR
from gfn_doubled_order import L, LEFT, RIGHT
from gfn_joint_quota import BAND, Terms
from gfn_position_gate import BLOCK, h
from structure import primes_through, progression_primes


BANDS = range(73, 80)
FIRST = 1 << 48
STOP = 1 << 55
SAMPLES = 12_288
SAMPLING_RISK = D("1e-8")
AXES = len(LEFT)+len(RIGHT)
SMALL = primes_through(BLOCK)[1:]
BATCHES = ceil(len(RIGHT)/bounded.TILE)


def schedule():
    program = bounded.schedule(LEFT, RIGHT, doubled=True)
    codes, axes, seeds, nodes = program
    markers = [n for n in codes if n >> 31]
    assert len(markers) == seeds == 2799 and nodes == 5032
    assert sum(n >> 31 for n in codes[:-AXES]) == 770
    assert sum(bool(n & (1 << 16)) for n in markers) == 617
    assert sha256(bytes(codes)).hexdigest() == (
        "226e2088ac44359b070424ca584083bd4249e7b2b3dc87af13f75b1c9f052004")
    assert 2**64 < max(axes)**4 < 2**65 and max(LEFT)*max(RIGHT) < 2**32
    # Encode 2^64 once. Reuse the resulting 2^L as seed 0 and for (2^L)^8.
    full = 18+3+22*(seeds-1)+nodes+3*(len(RIGHT)-BATCHES)+2*BATCHES
    print("Codes, axes bytes, seeds, products, base calls",
          len(bytes(codes)), len(bytes(axes)), seeds, nodes, full)
    return program, full


def replay(lib, program, full):
    lib.indexed_join.argtypes = [*lib.bounded.argtypes, POINTER(c_uint32)]
    lib.indexed_join.restype = c_uint32
    lib.indexed_controls.argtypes = [*lib.controls.argtypes, POINTER(c_uint32)]
    lib.indexed_controls.restype = None
    lib.gate_block.argtypes = [c_uint64, POINTER(c_uint32), c_uint32, POINTER(c_uint8)]
    lib.gate_block.restype = None
    lib.gate_join.argtypes = [*lib.bounded.argtypes, c_uint32]
    lib.gate_join.restype = c_uint32
    rng = Random(20261221476)
    params = (c_uint32*12)(*(rng.randrange(lookup.FIELD) for _ in range(12)))
    ks = [bounded.prime(b, doubled=True) for b in (73, 76, 77, 78, 79, 82)]
    ks.append(bounded.prime(77, True, doubled=True))
    for k in ks:
        calls = bounded.check(lib, k, program, LEFT, RIGHT, doubled=True,
                              params=params, tag=lookup.tag_function(k, params))
        # check() compares each tag collision and its direct charge against full powers.
        base = full+h(k)+BATCHES*h(2*k-1)
        assert calls >= base and (calls-base) % 24 == 0
    bounded.controls(lib, ks[2], params, doubled=True)
    bounded.controls(lib, ks[2], (c_uint32*12)(), doubled=True)
    codes, axes = program[:2]
    raw = (c_uint64*(2*AXES))()
    stats = (c_uint64*6)()
    hits = (c_uint32*64)()
    for k, common in ((ks[-1]+1, 4063), (ks[-1]+7, 1)):
        q = 2*L*k+1
        assert gcd(prod(RIGHT), q) == common and not fmpz(q).is_prime()
        assert lib.gate_join(k, codes, axes, raw, stats, hits, 0) == 1
        before = stats[1]
        assert lib.gate_join(k, codes, axes, raw, stats, hits, 1) == 3
        assert stats[1] == 18+h(k)
        print("Rejected k, gcd, inversion and gate calls", k, common, before, stats[1])


def bounds():
    assert len(SMALL) == 1027 and STOP < lookup.FIELD**2
    assert len(LEFT)*len(RIGHT) == lookup.PAIRS
    low, high = lookup.interval_bounds(SMALL, 54)
    eligible = progression_primes(2*L, 1 << 40)
    assert all(fmpz(q).is_prime() for q in eligible)
    assert min(eligible) > max(SMALL)
    confirm = {}
    budget = Fraction(0)
    for b in BANDS:
        t = b-25
        count = 1 << t
        kept = (count*low[t]+lookup.SCALE-1)//lookup.SCALE
        masked = positions = 0
        for p in eligible:
            if p*p >= 1 << b:
                break
            v = (count//p).bit_length()-1
            assert v >= 0
            masked += count*high[v]//(p*lookup.SCALE)
            positions += 1
        true = Fraction(lookup.PAIRS*((40*L)//(b-1)+masked), kept)
        equal = lookup.false_bound(30, kept, 2_000_000_000)
        visits = true+lookup.false_bound(10, kept, 2_000_000_000)
        multiplier = 500_000_000 if b == 73 else 2_000_000_000
        budget += Fraction(1, multiplier)+Fraction(1, 2_000_000_000)
        false = lookup.false_bound(30, kept, multiplier)
        confirm[b] = ceil(1000*24*(true+false))
        assert confirm[b] < 100_000
        assert (24*(true+equal) > 100) == (b == 73)
        print("Band, kept lower, primes, masked, true, visits, equal calls, revised upper",
              b, kept, positions, masked, round(float(true), 8), round(float(visits), 6),
              round(float(24*(true+equal)), 6), confirm[b]/1000)
    assert budget <= Fraction(pool.LOOKUP_RISK)
    assert positions == 3506
    # The full high interval has length >= 2^54. Use the same mask bound on that interval.
    density = D(high[54])/lookup.SCALE
    reference = D(735_242_979)/(720_896*BLOCK)
    print("Lookup risk, maximum aggregate density, calibration density, ratio",
          float(budget), float(density), float(reference), float(density/reference))
    return confirm, density/reference


def blocks(lib, rng, full):
    entries = (c_uint32*(2*len(SMALL)))(*(x for p in SMALL for x in (p, -pow(2*L, -1, p) % p)))
    rows = {}
    for b in BANDS:
        starts = rng.sample(range(1 << (b-38), 1 << (b-37)), 16)
        digest = sha256()
        kept = passed = pseudoprimes = work = 0
        for block in starts:
            flags = (c_uint8*BLOCK)()
            start = block*BLOCK
            lib.gate_block(start, entries, len(SMALL), flags)
            small = bytearray([1])*BLOCK
            for p in SMALL:
                j = (-(start*2*L+1)*pow(2*L, -1, p)) % p
                small[j::p] = bytes(1+(BLOCK-1-j)//p)
            for j, flag in enumerate(flags):
                assert (flag != 0) == bool(small[j])
                if not flag:
                    continue
                k = start+j
                q = 2*L*k+1
                assert q.bit_length() == b
                gate = mp.powmod(2, (q-1)//2, q) == 1
                assert flag == 1+gate
                kept += 1
                work += h(k)
                if gate:
                    passed += 1
                    pseudoprimes += not fmpz(q).is_prime()
                    work += full+BATCHES*h(2*k-1)
                else:
                    work += 18
            digest.update(bytes(flags))
        rows[b] = (kept, passed, work)
        print("Block band, kept, passes, pseudoprimes, calls, flag digest",
              b, kept, passed, pseudoprimes, work, digest.hexdigest())
    return rows


def uniform(rng):
    primorial = prod(map(mp.mpz, SMALL))
    tried = kept = passed = pseudoprimes = 0
    while kept < SAMPLES:
        k = rng.randrange(FIRST, STOP)
        q = 2*L*k+1
        tried += 1
        if mp.gcd(q, primorial) != 1:
            continue
        kept += 1
        if pow(2, k*L, q) == 1:
            passed += 1
            pseudoprimes += not fmpz(q).is_prime()
    upper = D(passed)/SAMPLES+(-SAMPLING_RISK.ln()/(2*SAMPLES)).sqrt()
    print("Independent tried, kept, pass, pseudoprimes, fraction and upper",
          tried, kept, passed, pseudoprimes, passed/kept, float(upper))
    return min(D(1), upper)


def prices(rows, full, confirm, density_ratio, upper):
    high = STOP-FIRST
    early = D("1.05")*(FIRST-256)
    unit = 4*D(str(BAND))*AXES/(1 << 38)
    estimate = weighted_pass = D(0)
    for b, (kept, passed, calls) in rows.items():
        weight = D(1 << (b-25))/high
        weighted_pass += weight*passed/kept
        estimate += weight*(D(calls)/kept+D(confirm[b])/1000)
    print("Block estimate, pass fraction", float(estimate), float(weighted_pass))

    def screen(calls):
        return unit*(early+high*(D(".25")+D(".8")*calls/bounded.BASE))/YEAR

    def ceiling(fraction):
        # Every high position pays the maximum gate. Every pass gets a full join.
        return 18+108+fraction*(full+110*BATCHES-18)+D(max(confirm.values()))/1000

    designs = {"blocks": screen(estimate),
               "upper": screen(ceiling(upper)),
               "upper density": screen(ceiling(upper)*density_ratio),
               "all": screen(ceiling(1)*density_ratio)}
    for name, price in designs.items():
        print("Screen, T4-years, raw positions/second", name, round(price, 8),
              round((STOP-256)/(price*YEAR), 3))
    with redirect_stdout(None):
        initial, retry, fixed, old, primary, difference, _ = grid.prices()
    for law, reference, prior in ((Terms(), D("112760.60735088"), D("110665.13669546")),
                                  (pool.STRESS, D("113927.50653905"), D("111769.32969792"))):
        jobs, previous, score = grid.rectangle.quota(
            79, law, grid.LIVE, extra_debit=grid.DEBIT+pool.LOOKUP_RISK)
        assert previous < FLOOR <= score-SAMPLING_RISK
        cap = pool.retry_limit(jobs, reserved=7*grid.SLOTS)
        extra = difference*L*(3*jobs+2_557_519)
        base = (jobs*initial+cap*retry+fixed+extra)/YEAR
        assert abs(base+old/YEAR-prior) < D("1e-7")
        limit = reference-base
        print("Jobs, retries, scores, sampling debit score, fixed non-screen, screen limit, min raw/s",
              jobs, cap, round(previous, 13), round(score, 13), round(score-SAMPLING_RISK, 13),
              round(base, 8), round(limit, 8), round((STOP-256)/(limit*YEAR), 3))
        assert designs["upper density"] < limit
        for name, price in designs.items():
            total = base+price
            saved = reference-total
            print("Scenario, total, saved, %, speedup, primary margin %, delta vs assumed",
                  name, *(round(x, 8) for x in (total, saved, 100*saved/reference, reference/total,
                                                100*saved*YEAR/(primary*jobs+extra), total-prior)))


def main():
    rng = Random(20261221475)
    program, full = schedule()
    confirm, density_ratio = bounds()
    with TemporaryDirectory() as folder:
        lib = bounded.build(folder, doubled=True)
        replay(lib, program, full)
        rows = blocks(lib, rng, full)
    prices(rows, full, confirm, density_ratio, uniform(rng))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        main()
