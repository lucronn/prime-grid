"""Transfer the shared-hit selection test to a single finite integer coefficient."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from grid_heritage_supply import H, LIMIT as Y, S, SURVIVORS as N
from grid_record_gfn_density import character_sum
from grid_strip_holdout import small_primes

SHIFT = 27_683_000
HIDDEN = 6_960_000
WIDE = 31_100_000
SAMPLE = 1 << 17
PAIRS = N*(N-1)//2
AUDIT = Path(__file__).with_suffix(".draws")


def population():
    """Use the archived sieve's original code up through its final mask."""
    code = Path(__file__).with_name("grid_heritage_supply.cpp").read_text()
    code = code[:code.index("    std::puts(")] + """
    for (Word j = 1; j < limit/8; ++j)
        if (trial[j]) strike(live, 8*j+1);
    std::vector<Word> positions;
    for (Word i = 0; i < live.size(); ++i)
        if (live[i]) positions.push_back(2*i+1);
    std::fwrite(positions.data(), sizeof(Word), positions.size(), stdout);
}
"""
    with TemporaryDirectory() as directory:
        program = Path(directory) / "positions"
        run(["clang++", "-O3", "-std=c++17", "-x", "c++", "-", "-o", program],
            input=code, text=True, check=True)
        values = np.frombuffer(check_output([program]), dtype=np.uint32)
    assert len(values) == N and values.sum() == 482_497_654_614_514
    assert values[0] == 1 and values[-1] == 134_217_721
    assert np.all(values[1:] > values[:-1])
    return values


def new_sample():
    """Draw ordered pairs with replacement. Within each pair require v != w."""
    from os import urandom
    accepted = []
    while len(accepted) < SAMPLE:
        for word in np.frombuffer(urandom(8*8192), dtype="<u8"):
            number = int(word)
            i = number & ((1 << 23)-1)
            j = (number >> 23) & ((1 << 23)-1)
            if i < N and j < N and i != j:
                accepted.append((i + (j << 23)).to_bytes(6, "little"))
    return b"".join(accepted[:SAMPLE])


def audit(values, data, *, archived):
    assert len(data) == 6*SAMPLE
    digest = sha256(data).hexdigest()
    if archived:
        assert digest == "80287ac65d6c8847e5ede79a36eba560fa234685bfd5093851fae371cbf5c46b"
    # A weight is at most one, by monotonicity of (x^(1/256)-1)/x.
    # Round the fractional power up on each bit interval for the empirical test.
    scale = 1 << 36

    def rate(bits):
        return (arb(2).log()*bits/256).exp()-1

    rounded = {b: int((scale*rate(b)/rate(27)).ceil().unique_fmpz()) for b in range(28, 55)}
    total = 0
    bins = Counter()
    for cursor in range(0, len(data), 6):
        code = int.from_bytes(data[cursor:cursor+6], "little")
        i, j = code % (1 << 23), code >> 23
        assert i < N and j < N and i != j
        v, w = int(values[i]), int(values[j])
        m = (v*v+w*w)//2
        assert 0 < m < Y*Y
        factors = fmpz(m).factor()
        assert prod(int(q)**e for q, e in factors) == m
        for factor, e in factors:
            q = int(factor)
            if q <= Y or q % 8 != 1:
                continue
            assert e == 1 and factor.is_prime()
            bits = q.bit_length()
            bins[bits] += 1
            total += min(scale, (Y*rounded[bits]+q-1)//q)
    print("Sample digest and weight units", digest, total)
    print("Sample mean upper bound, eligible pairs", arb(total)/(scale*SAMPLE), sum(bins.values()))
    print("Histogram", sorted(bins.items()))
    threshold = arb(32)/1000
    assert 1000*total <= 32*scale*SAMPLE
    if archived:
        assert total == 244_291_529_424_940
    limit = arb(2300)*Y/(4*PAIRS*rate(27))
    kl = threshold*(threshold/limit).log() + (1-threshold)*((1-threshold)/(1-limit)).log()
    assert limit > threshold and SAMPLE*kl > 144*arb(2).log()
    assert 2300/rate(27) < 30_400
    print("Null mean lower bound and error bits", limit, SAMPLE*kl/arb(2).log())


def prime_data():
    """Certified log2 sizes and split Euler product from one odd-only sieve."""
    primes = np.ones(Y//2, dtype=bool)
    primes[0] = False
    for q in small_primes(isqrt(Y)):
        if q != 2:
            primes[q*q//2::q] = False
    split = 1+8*np.flatnonzero(primes[::4])
    assert len(split) == 1_900_565
    bucket = 2048
    lo = hi = arb(6).log()/arb(2).log()
    for i, count in enumerate(np.bincount(split//bucket).tolist()):
        lo += count*arb(max(1,i*bucket)).log()/arb(2).log()
        hi += count*arb((i+1)*bucket).log()/arb(2).log()
    small = 1 << 14
    euler = arb(2)
    for p in small_primes(small):
        if p % 8 == 1:
            euler *= (arb(p)/(p-1))**4
        elif p != 2:
            euler *= (arb(p*p)/(p*p-1))**2
    scale = 1 << 48
    tail = int(np.sum((scale-1)//(split[split>small]-1)+1))
    euler *= (arb(4)*tail/scale+arb(2)/small).exp()
    lower_wheel_hi = arb(6).log()/arb(2).log()
    for i, count in enumerate(np.bincount(split[split < Y//2]//bucket).tolist()):
        lower_wheel_hi += count*arb((i+1)*bucket).log()/arb(2).log()
    assert lower_wheel_hi < 24_250_000
    print("Lower wheel log2 upper bound", lower_wheel_hi)
    assert lo > 48_395_967 and hi < 48_397_385 and euler < arb("18.125")
    print("Size bounds and small-prime loss", lo, hi, euler)
    return split


def middle(values, split):
    """Bound v+w=2q strikes separately below Y. Count the actual allowed endpoints."""
    low = Y//2
    qs = split[split>low]
    assert len(qs) == 911_650
    first = np.searchsorted(values, 2*qs-Y)
    prefix = np.empty(len(values)+1, dtype=np.uint32)
    prefix[0] = 0
    np.cumsum(values % 3 == 1, out=prefix[1:])
    ones = prefix[-1] - prefix[first]
    endpoints = np.where(qs % 3 == 1, ones, N-first-ones)
    scale = 1 << 30
    ceiling = int(((4*scale*(endpoints//2) + qs-1)//qs).sum())
    extra = arb(ceiling)/scale
    mass = extra*((arb(2).log()*27/256).exp()-1)
    print("Sum pair upper, weighted upper", extra, mass)
    print("Combined", extra+134_921+113_091, mass+11_221+8578)
    assert extra < 38_021 and mass < 2884
    assert 134_921+113_091+38_021 == 286_033 and 11_221+8578+2884 == 22_683


def bound(cutoff, bits, cap, zbits, mu, moment):
    """Probability that an adaptively selected label is prime under a common shift."""
    ln2 = arb(2).log()
    tail_log = moment/ln2-arb(cap)/256
    tail = (ln2*tail_log).exp()
    logd = (cap+zbits)*ln2
    rounding_log = (3*cap + 2*zbits - bits
                    + (4*mu+12*(1+2*logd).log())/ln2)
    omitted = N-1 + 2*(cap//27)
    loss = arb("18.125")*(arb(4)*omitted/Y).exp()
    effective = (1-tail)*arb("0.543")*zbits*ln2/loss
    error = (ln2*rounding_log).exp()
    one = 1/effective+error
    print("Cutoff, tail and rounding log2", cutoff, tail_log, rounding_log)
    print("Euler loss, effective G, one, 14 (%)", loss, effective, one, 100*(14*one+2*tail))
    print("Necessary for 50%", ((arb("0.5")-2*tail)/one).ceil())
    assert tail_log < -165 and rounding_log < -300
    assert 14*one+2*tail < arb("0.00041")
    minimum = 17_079 if cutoff == Y else 17_193
    assert (minimum-1)*one+2*tail < arb("0.5")


def wheel_product(split):
    """Small runs of word multiplications, followed by a balanced product tree."""
    blocks = []
    for start in range(0, len(split), 128):
        blocks.append(prod(map(int, split[start:start+128]), start=g.mpz(1)))
    while len(blocks) > 1:
        if len(blocks) % 2:
            blocks.append(g.mpz(1))
        blocks = [blocks[i]*blocks[i+1] for i in range(0, len(blocks), 2)]
    return blocks[0]


def construct(split):
    start = process_time()
    half = wheel_product(split[split < Y//2])
    modulus = half*wheel_product(split[split > Y//2])
    width = 6*modulus
    h = SHIFT
    old = ((g.mpz(1) << S)-1) << H
    size = S+H-h
    bottom = (g.mpz(1) << size) - (g.mpz(1) << (size-100))
    residue = (old*g.invert(g.mpz(1) << h, modulus) - bottom) % modulus
    k = bottom + residue
    k += modulus*int((1-k)*g.invert(modulus % 6, 6) % 6)
    assert bottom <= k < bottom+width and k % 6 == 1
    print("CRT setup CPU seconds, wheel bits, k bits", process_time()-start,
          (6*half).bit_length(), width.bit_length(), k.bit_length())
    assert width.bit_length() == 48_396_949
    for base, bits in ((modulus, 0), (modulus, HIDDEN), (half, WIDE)):
        t = (g.mpz(1) << bits)-1
        a = (k+6*base*t) << h
        assert (a-old) % base == 0 and a.bit_length() == size+h
        assert a % 3 and g.bit_scan1(a) == h
        digest = sha256(a.to_bytes((a.bit_length()+7)//8, "big")).hexdigest()
        print("Shift bits, coefficient SHA256", bits, digest)
    print("CRT including endpoint checks CPU seconds", process_time()-start)


def control():
    """Enumerate every hidden coefficient and every available shared divisor."""
    from grid_heritage_split import verify_two

    y, h, count = 64, 19, 4096
    old = (2**17-1)*2**7
    wheel = prod(q for q in small_primes(y) if q % 8 == 1)
    step = 6*wheel
    k = (1 << 31) + ((old*pow(2, -h, wheel)-(1 << 31)) % wheel)
    while k % 6 != 1:
        k += wheel
    all_v = [v for v in range(1, y) if v % 6 in (1, 5)]
    vs = [v for v in all_v if g.gcd(1+(old*v)**4, wheel) == 1]
    moduli = {}
    for i, v in enumerate(vs):
        for j, w in enumerate(vs[:i]):
            for p, _ in fmpz((v*v+w*w)//2).factor():
                if p > y and p % 8 == 1:
                    moduli.setdefault(int(p), []).append((i, j))
    tables = ({}, {}, {})
    fixed_hits = avoid_hits = rated_hits = 0
    deeper_hits = deeper_trials = 0
    extended = prod(q for q in small_primes(y*y) if q > y and q % 8 == 1)
    primes = 0
    contacts = 0
    for t in range(count):
        a = (k+step*t) << h
        assert (a-old) % wheel == 0
        ns = [1+(a*v)**4 for v in vs]
        assert max(ns) < 1 << (12*h)
        reports = set()
        for q, pairs in moduli.items():
            for i, j in pairs:
                if ns[i] % q == 0:
                    assert ns[j] % q == 0
                    reports.add((q, i, j))
        observed = set()
        for i, n in enumerate(ns):
            for j in range(i):
                d = int(g.gcd(n, ns[j]))
                if d > 1:
                    assert d > y and fmpz(d).is_prime()
                    observed.add((d, i, j))
        assert observed == reports
        contacts += bool(reports)
        # Freeze the choices before testing any of the labels for primality.
        excluded = {i for _, i, j in reports} | {j for _, i, j in reports}
        positives = {q for q, _, _ in reports}
        available = [i for i in range(len(vs)) if i not in excluded]
        assert available
        ratings = [1.0]*len(vs)
        for q, pairs in moduli.items():
            if q in positives:
                continue
            for i, j in pairs:
                factor = 1 + 4/(q-4*len(pairs)-4)
                ratings[i] *= factor
                ratings[j] *= factor
        top = max(available, key=ratings.__getitem__)
        deeper = next((i for i, n in enumerate(ns) if g.gcd(n, extended) == 1), None)
        flags = []
        for v, n in zip(vs, ns):
            prime = bool(fmpz(n).is_prime())
            u = (k+step*t)*v
            z = g.powmod(3, u**4, n)
            assert verify_two(h, u, z) == prime
            flags.append(prime)
        fixed_hits += flags[0]
        avoid_hits += flags[available[0]]
        rated_hits += flags[top]
        if deeper is not None:
            deeper_trials += 1
            deeper_hits += flags[deeper]
        primes += sum(flags)
        keys = ((), tuple(sorted(reports)), tuple(sorted((q, t % q) for q, _, _ in reports)))
        for table, key in zip(tables, keys):
            row = table.setdefault(key, np.zeros(len(vs), dtype=int))
            row += flags
    print("Small sample k, step, survivors, primes, rows with reports",
          k, step, vs, primes, contacts)
    print("First, first unstruck, rated, deeper, deeper trials",
          fixed_hits, avoid_hits, rated_hits, deeper_hits, deeper_trials)
    assert (len(vs), primes, contacts) == (14, 2942, 2240)
    assert (fixed_hits, avoid_hits, rated_hits, deeper_hits, deeper_trials) == (227, 258, 258, 429, 4096)
    for table, expected in zip(tables, [(1, 246), (349, 515), (786, 697)], strict=True):
        total = sum(max(row) for row in table.values())
        print("Distinct reports, best first-pick count", len(table), total)
        assert (len(table), total) == expected


def sizes():
    size = S+H-SHIFT
    assert 48_397_385+HIDDEN < size-101
    assert 24_250_000+WIDE < size-101
    assert 4*(S+H+27) < 12*SHIFT
    digits = arb(2).log()/arb(10).log()
    assert (4*(S+H)-1)*digits > 100_000_000
    assert 4*(S+H+27)*digits < 100_000_034


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--construct", action="store_true", help="Build the full-size CRT endpoints")
    parser.add_argument("--fresh-audit", action="store_true", help="Also check an independent random sample")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    sizes()
    character_sum()
    values = population()
    split = prime_data()
    middle(values, split)
    bound(Y//2, WIDE, 8_420_000, 2_090_000, 286_033, 22_683)
    audit(values, AUDIT.read_bytes(), archived=True)
    if args.fresh_audit:
        audit(values, new_sample(), archived=False)
    bound(Y, HIDDEN, 900_000, 2_042_000, 30_400, 2300)
    control()
    if args.construct:
        construct(split)
    print("Python CPU seconds", process_time()-start)
