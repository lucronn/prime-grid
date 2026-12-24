"""Fit a fixed-base early sign table on disjoint fourth-power seeds."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import process_time

import gmpy2 as mp
import numpy as np
from flint import fmpz

from gfn_family_four_lines import random_control, summary
from gfn_family_four_sign_octants import MISSING, jacobi
from gfn_family_four_yield import REFERENCE, SAMPLES, load
from prime_thirteen_four_gaps import half_groups, recover, reduced_panel, select_half
from structure import primes_through


def word(z, n):
    root = (2*mp.mpz(z)**2)**(n//2)
    p = root**4 + 1
    prefix = n*(2+4*mp.bit_scan1(z))-1
    a = -mp.powmod(3, 1 << prefix, p)
    code = 0
    rotation = 1
    for j in range(8):
        sign = mp.jacobi(a-rotation, p)
        if sign == 0:
            return MISSING
        if sign < 0:
            code |= 1 << j
        rotation *= root
        if j == 3:
            rotation = -1
    return code


def reference(z, n):
    p = (4*z**4)**n + 1
    v = ((p-1) & (1-p)).bit_length()-1
    a = -pow(3, 1 << (v-1), p)
    root = (2*z*z)**(n//2)
    assert pow(root, 4, p) == p-1
    signs = [jacobi(a-pow(root, j, p), p) for j in range(8)]
    if 0 in signs:
        return MISSING
    return sum(1 << j for j, sign in enumerate(signs) if sign < 0)


def product_zero(z, n):
    p = (4*mp.mpz(z)**4)**n + 1
    v = mp.bit_scan1(p-1)
    return mp.jacobi(mp.powmod(3, 1 << (v+2), p)-1, p) == 0


def check_zeros(z, n, codes):
    start = process_time()
    zero = np.fromiter((product_zero(x, n) for x in memoryview(z)), dtype=bool, count=len(z))
    assert np.array_equal(zero, codes == MISSING)
    for seed in z[zero].tolist():
        p = (4*seed**4)**n + 1
        v = int(mp.bit_scan1(p-1))
        # At a prime the odd-order element a could only meet the rotation 1.
        assert pow(3, 1 << (v-1), p) != p-1
    causes = {}
    covered = np.zeros_like(zero)
    direct = np.zeros_like(zero)
    low = (z & 127).astype(np.int32)
    v = n*(2 + 4*np.log2(low & -low).astype(np.int32))
    for q in primes_through((1 << 22)-1):
        if q < 1 << 14 or (q-1) % (8*n) or pow(3, 1 << 22, q) != 1:
            continue
        k = next(j for j in range(23) if pow(3, 1 << j, q) == 1)
        values = z % q
        radix = values*values % q
        radix = 4*radix*radix % q
        for _ in range(n.bit_length()-1):
            radix = radix*radix % q
        divisible = radix == q-1
        explains = divisible & (v+2 >= k)
        causes[q] = (k, int(divisible.sum()), int(explains.sum()))
        covered |= explains
        direct |= divisible
    assert not np.any(covered & ~zero)
    unresolved = z[zero & ~covered]
    # Ordinary direct screen on any zeros left after accounting for the product.
    moduli = [(4*int(seed)**4)**n+1 for seed in unresolved]
    if moduli:
        for q in primes_through((1 << 22)-1):
            if q >= 1 << 14 and (q-1) % (8*n) == 0:
                moduli = [p for p in moduli if p % q != 0]
    assert len(moduli) == len(unresolved)
    print("Small prime, log order, all divisible, explained zeros", causes)
    full = n*(2+4*np.log2(z.astype(float)))
    print("All direct rejections by the listed primes", direct.sum())
    print("Fraction of primary weight on zero cases", full[zero].sum()/full.sum())
    print("Zero count, unexplained, still eligible at 22 bits, CPU",
          zero.sum(), len(unresolved), len(moduli), process_time()-start)
    # Follow up only the residual cases from the fixed 22-bit diagnostic.
    assert all(1 < q < 1 << 24 for q in causes)
    for p in moduli:
        for q in range((1 << 22)+1, 1 << 26, 8*n):
            if p % q == 0:
                assert fmpz(q).is_prime()
                v = mp.bit_scan1(p-1)
                assert (1 << 22) < q < (1 << 24) and pow(3, 1 << (v+2), q) == 1
                print("Residual P, v, direct prime through 26 bits", p, v, q)
                break
        else:
            raise AssertionError(("Still eligible through 26 bits", p))


def join(deep, n, z, codes):
    start = process_time()
    primes = recover(deep, n)
    hit = np.isin(z, primes, assume_unique=True)
    elapsed = process_time() - start
    positive = np.flatnonzero(hit)
    present, first = np.unique(codes[positive], return_index=True)
    for i in positive[first]:
        assert reference(int(z[i]), n) == codes[i]
    counts = np.bincount(codes[hit], minlength=MISSING+1)
    other = np.bincount(codes[~hit], minlength=MISSING+1)
    assert np.array_equal(present, np.flatnonzero(counts))
    print("Label recovery CPU, primes, composites", elapsed, hit.sum(), (~hit).sum())
    for name, freq in (("primes", counts), ("composites", other)):
        print(name, "regular words, min, max, zeros", np.count_nonzero(freq[:-1]),
              freq[:-1].min(), freq[:-1].max(), freq[-1])
    return hit


def fit(codes, group, hit):
    size = np.bincount(group)
    rate = np.bincount(group[hit], minlength=len(size)) / size
    observed = np.bincount(codes[hit], minlength=MISSING+1)
    expected = np.bincount(codes, weights=rate[group], minlength=MISSING+1)
    assert np.isclose(observed.sum(), expected.sum())
    return (observed+1) / (expected+1)


def compare(n, z, group, quotas, hit, masks):
    sizes = np.bincount(group)
    hits = np.bincount(group[hit], minlength=len(sizes))
    fraction = (quotas / sizes)[group]
    expected = hit*fraction
    region = np.arange(len(z))//4096
    draws, sample = random_control(sizes, hits, quotas, int(region[-1])+1, 20261224300+n)
    full = n*(2+4*np.log2(z.astype(float)))
    low = (z & 127).astype(np.int32)
    prefix = n*(2+4*np.log2(low & -low))-1
    baseline = (full*fraction).sum()/expected.sum()
    print("Matched mean, mean prefix share", expected.sum(), prefix.sum()/full.sum())
    print("Rule, hits, missed, recall, yield, lift, limits, tail")
    results = {}
    for name, mask in masks.items():
        good = hit & mask
        found = good.sum()
        lift, lo, hi, tail = summary(region, sample, good, expected, draws >= found)
        print(name, found, hit.sum()-found, found/hit.sum(), found/mask.sum(),
              lift, lo, hi, tail)
        results[name] = (found, lift, lo, tail)
    # Charge the prefix only to the sign rule.
    found, lift, lo, tail = results["signs"]
    chosen = masks["signs"]
    work = full[chosen].sum()
    continuation = 1-(work+prefix[~chosen].sum())/(found*baseline)
    restart = 1-(work+prefix.sum())/(found*baseline)
    print("Fraction saved with free continuation, restart", continuation, restart)
    return lift > 1 and lo > 1 and tail < .025 and continuation > 0


def experiment(source):
    table = None
    for n in (2, 4):
        start = process_time()
        deep = reduced_panel(source[::SAMPLES[n]], n)
        if n == 2:
            z = deep[source.searchsorted(deep) % 2 == 1]
            training = z
        else:
            z = deep
            assert np.intersect1d(training, z, assume_unique=True).size == 0
            # Two distinct z with equal odd parts would differ by a factor of at least two.
            assert source[-1] < 2*int(source[0])
        group, parts, quotas = half_groups(z, 20261224200+n)
        print("Power, z, strata, slots, preparation CPU", n, len(z), len(quotas),
              quotas.sum(), process_time()-start)
        start = process_time()
        codes = np.fromiter((word(value, n) for value in memoryview(z)), dtype="<u2", count=len(z))
        print("Feature CPU and digest", process_time()-start, sha256(codes).hexdigest())
        for i in range(0, len(z), 1024):
            assert reference(int(z[i]), n) == codes[i]
        if n == 2:
            hit = join(deep, n, z, codes)
            start = process_time()
            table = fit(codes, group, hit)
            print("Table CPU and digest", process_time()-start, sha256(table).hexdigest())
        start = process_time()
        masks = {"uniform": select_half(parts, quotas, group),
                 "signs": select_half(parts, quotas, group, -table[codes])}
        print("Selection CPU and frozen seed digests", process_time()-start,
              [sha256(z[mask]).hexdigest() for mask in masks.values()], flush=True)
        if n == 4:
            hit = join(deep, n, z, codes)
        passes = compare(n, z, group, quotas, hit, masks)
        check_zeros(z, n, codes)
        if n == 4:
            print("Advance to fresh data", bool(passes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Sorted 40-bit survivor file")
    args = parser.parse_args()
    start = process_time()
    rows = load(args.live, "<u8", REFERENCE[40][2])
    print("Loading CPU", process_time()-start)
    experiment(rows)
