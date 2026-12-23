"""Check the inverse-pair moment method and time its full-size output stage."""

import argparse
from collections import Counter
from hashlib import sha256
from math import comb, factorial, prod
from pathlib import Path
from random import Random
import subprocess
from sys import byteorder
from tempfile import TemporaryDirectory

from flint import arb, fmpz

from proth_eta import COUNT, EXPONENT, HERE
from proth_eta_band import REMAINING, UPPER, refined_mask
from proth_eta_poles import coefficient_records


PRIME = 69_206_017
GENERATOR = 5
LIVE = REMAINING-700
MASK_SHA = "1b89d53d9a403f402947eb37c21437f871b011415ccca6c929e0a74090e57844"


def live_mask():
    mask = refined_mask()
    for t, _, _ in coefficient_records():
        mask[t//8] &= ~(1 << (t%8))
    assert sha256(mask).hexdigest() == MASK_SHA
    assert int.from_bytes(mask, "little").bit_count() == LIVE
    return mask


def generator_check(p, g):
    assert fmpz(p).is_prime()
    assert pow(g, p-1, p) == 1
    assert all(pow(g, (p-1)//int(q), p) != 1 for q, _ in fmpz(p-1).factor())


def band(a, start):
    i = a.bit_length()-1
    return (i//start).bit_length()-1


def graph(m, count, cutoff, start, p, weights):
    """Small inverse graph. Use only the first six bits of a for the upper bound."""
    w = 1 << m
    cap = 3*count*w
    stop = 1 << ((m+(3*count).bit_length()+1)//2)
    edges = []
    for a in range(cutoff+1, stop, 2):
        if a % 3 == 0:
            continue
        b = pow(a, -1, w)
        shift = a.bit_length()-6
        rounded = (a >> shift) << shift
        if b <= cutoff or b*rounded > cap or a*b % 3 != 2:
            continue
        x = a*b % p
        if x:
            edges.append((x, weights[band(a, start)]))
    return edges


def moments(edges, p):
    # Generate every moment directly from individual terms.
    sums = [0]*(p-1)
    for x, weight in edges:
        term = weight
        for j in range(p-1):
            sums[j] += term
            term = term*x % p
    return [s % p for s in sums]


def decode(sums, p, g):
    """An independent, full inverse DFT for the toy families."""
    bins = {}
    for x in (pow(g, i, p) for i in range(p-1)):
        base = pow(x, -1, p)
        v = 0
        for s in reversed(sums):
            v = (v*base+s) % p
        bins[x] = -v % p
    assert len(bins) == p-1
    return bins


def factor_pairs(m, count, cutoff, start, p, weights):
    # Enumerate divisors directly at every possible quotient, including overload labels.
    w = 1 << m
    histogram = Counter()
    clean = {}
    extra = 0
    for t in range(p):
        h = 2+3*t
        n = 1+w*h
        if n % p == 0:
            continue
        factors = [(int(q), int(e)) for q, e in fmpz(n).factor()]
        divisors = [1]
        for q, e in factors:
            divisors = [a*q**j for a in divisors for j in range(e+1)]
        assert prod(q**e for q, e in factors) == n
        first = min(q for q, _ in factors)
        if t < count and first > cutoff:
            clean[t] = bool(fmpz(n).is_prime())
        for a in divisors:
            b = n//a
            if not (cutoff < a and cutoff < b < w):
                continue
            if a.bit_length() > (m+(3*count).bit_length()+1)//2:
                continue
            step = 2**(a.bit_length()-6)
            if a-a%step > (3*count*w)//b:
                continue
            histogram[n % p] += weights[band(a, start)]
            extra += int(t >= count)
    return histogram, clean, extra


def small():
    rng = Random(69206017)
    for m, bits, cutoff, start, p, g in (
        (19, 6, 1024, 10, 67, 2),
        (27, 6, 1024, 10, 67, 2),
        (23, 11, 32768, 15, 2113, 5),
        (23, 5, 96, 6, 67, 2),
    ):
        count = 1 << bits
        assert 33*count <= 32*(p-1)
        generator_check(p, g)
        weights = [rng.randrange(p) for _ in range(8)]
        edges = graph(m, count, cutoff, start, p, weights)
        observed = decode(moments(edges, p), p, g)
        histogram, clean, extra = factor_pairs(m, count, cutoff, start, p, weights)
        assert all(observed[x] == histogram[x] % p for x in observed)
        false_hits = 0
        for t, prime in clean.items():
            n = 1+((2+3*t) << m)
            value = observed[n % p]
            if prime:
                assert value == 0
                assert pow(3, (n-1)//2, n) == n-1
            elif value == 0:
                false_hits += 1
        if cutoff == 96:
            n = 1+((2+3*31) << m)
            assert n == 127**2*49409 and not clean[31]
            assert observed[n % p] == (weights[0]+weights[1]) % p
            hits = sum((u+v) % p == 0 for u in range(p) for v in range(p))
            assert hits == p
            print("Repeated-factor example", n, "aliases", hits, "out of", p*p)
        print("Depth, length, edges, extra edges, primes, composites, false hits",
              m, count, len(edges), extra, sum(clean.values()), len(clean)-sum(clean.values()), false_hits)


def forecast():
    generator_check(PRIME, GENERATOR)
    assert PRIME-1 == 33 << 21 and COUNT == 1 << 26
    assert 32*(PRIME-1) == 33*COUNT
    assert 3*COUNT < 1 << 28 < UPPER
    stop_bits = (EXPONENT+29)//2
    assert (stop_bits-1)//30 < 1 << 23
    assert (EXPONENT+28)//30 < PRIME
    assert pow(2, EXPONENT, PRIME) == 47_164_074
    singular = (-pow(2, -EXPONENT, PRIME)-2)*pow(3, -1, PRIME) % PRIME
    assert singular == 23_646_604
    low, high = arb(160)/10**9, arb(162)/10**9
    mean = high*LIVE
    error = mean**13/factorial(13)
    for j in range(2, 13):
        error += mean**j*comb(j, 2)/(factorial(j)*(UPPER-j-1))
    found = 1-(1-low)**LIVE-error
    risk = arb(LIVE)/PRIME
    chance = found*(1-arb(LIVE-1)/(2*PRIME))
    assert found-risk > arb("0.50248") and chance > arb("0.55822")
    fixed = 1_000+2*2_256_001
    cost = fixed+arb("0.39")*(PRIME-1)
    assert cost < 365*86400
    print("Singular label", singular, "unconditioned seed union bound", float(risk))
    print("Modeled at least one prime, all clear lower bound, uniform selection",
          float(found), float(found-risk), float(chance))
    print("Seconds per moment allowed, hypothetical total", (365*86400-fixed)/(PRIME-1), float(cost))


def full(mask, path):
    if path and byteorder != "little":
        raise ValueError("Use a little-endian host for a saved moments file.")
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"moments"
        subprocess.run(["c++", "-std=c++17", "-Wall", "-Wextra", "-O3",
                        str(HERE/"proth_eta_moments.cpp"), "-o", str(exe)], check=True)
        result = subprocess.run([exe, path or "--demo"], input=mask, capture_output=True)
        print(result.stderr.decode().strip())
        result.check_returncode()
    zeros = sorted(map(int, result.stdout.split()))
    if path:
        from secrets import choice
        print("Zero count", len(zeros), "uniform selection", choice(zeros) if zeros else None)
    else:
        assert zeros == [9, 33_554_444, 67_108_855]
        print("Synthetic zeros", zeros)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--demo", action="store_true", help="Full decoder with synthetic moments")
    action.add_argument("--moments", type=Path, help="Decode a complete file in descending row order")
    args = parser.parse_args()
    small()
    forecast()
    if args.demo or args.moments:
        full(live_mask(), args.moments)
