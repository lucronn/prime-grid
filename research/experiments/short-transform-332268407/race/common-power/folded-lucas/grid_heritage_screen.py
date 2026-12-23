"""Optimize a Proth coefficient over every subset of 23 public inputs."""

from math import prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd, legendre, powmod, primorial

from grid_record_gfn import RECORDS
from grid_strip_holdout import small_primes
from proth_cm58wrapwalsh import walsh

TRAIN = 4096
FINAL = 65_536
SCALE = 1 << 28


def residue(record, p):
    shift, odd = record
    return (1 + odd * pow(2, shift, p)) % p


def choose(records, primes):
    """Minimize the complete-period log loss, certifying the rounding gap."""
    scores = np.zeros(1 << len(records), dtype=np.int32)
    parity = [residue(record, 3) == 2 for record in records]
    total = 0
    for p in primes:
        frequency = 0
        for i, record in enumerate(records):
            sign = legendre(residue(record, p) << parity[i], p)
            assert sign != 0
            frequency |= (sign == -1) << i
        weight = (arb(p) / (p - 2)).log() * SCALE
        rounded = int((weight + arb(1)/2).floor().unique_fmpz())
        total += rounded
        assert 2 * total < 2**31
        scores[frequency] += rounded if p % 4 == 1 else -rounded
    walsh(scores)
    mask = int(scores.argmin())
    minimum = int(scores[mask])
    scores[mask] = np.iinfo(np.int32).max
    gap = int(scores.min()) - minimum
    assert gap > len(primes)
    selected = [r for i, r in enumerate(records) if mask >> i & 1]
    return selected, mask, gap, total + minimum


def record_bits(selected):
    """Bound the product without expanding any of the public primes."""
    log_two = arb(2).log()
    lower = sum(e + arb(k).log()/log_two for e, k in selected)
    assert min(e for e, k in selected) > 200
    floor = int(lower.floor().unique_fmpz())
    assert lower + arb(2)**-180 < floor + 1
    return floor + 1


def small_check():
    """Direct integer survival numerators for all masks of eight public inputs."""
    inputs = RECORDS[:8]
    primes = list(small_primes(TRAIN))[2:]
    _, winner, _, _ = choose(inputs, primes)
    numerators = []
    for mask in range(1 << len(inputs)):
        selected = [r for i, r in enumerate(inputs) if mask >> i & 1]
        parity = prod(residue(r, 3) for r in selected) % 3 == 2
        number = 1
        for p in primes:
            k = prod(residue(r, p) for r in selected)
            number *= p - 2 if pow(-(k << parity), (p-1)//2, p) == 1 else p
        numerators.append(number)
    assert winner == numerators.index(max(numerators))
    print("Exact eight-input winner", hex(winner))


def screen(primes, value, exponent, low, high):
    """Sieve t by the two square roots whenever they exist."""
    live = np.zeros(high - low, dtype=bool)
    for r in (1, 5):
        live[(r-low) % 6::6] = True
    densities = []
    counts = []
    density = arb(1)
    for p in primes:
        if p > TRAIN and not counts:
            counts.append(int(live.sum()))
            densities.append(density)
        coefficient = value(p) * pow(2, exponent, p) % p
        if coefficient == 0 or pow(-coefficient, (p-1)//2, p) != 1:
            continue
        root = int(fmpz(-pow(coefficient, -1, p) % p).sqrtmod(p))
        assert (1 + coefficient * root**2) % p == 0
        for r in (root, -root):
            live[(r-low) % p::p] = False
        density *= arb(p-2)/p
    return live, counts + [int(live.sum())], densities + [density]


def trial(records, name, reduced):
    start = process_time()
    primes = list(small_primes(FINAL))[2:]
    training = [p for p in primes if p <= TRAIN]
    low = 2**12 if reduced else 2**15
    high = 7 * low
    target = 864 if reduced else 332_192_811
    k = 1
    if name in ("prefix", "prefix192"):
        cap = 192 if name == "prefix192" else 403
        for p in training:
            if reduced and (k*p).bit_length() > cap:
                break
            k *= p
    if name == "Walsh":
        selected, mask, gap, loss = choose(records, training)
        if reduced:
            k = prod(1 + (odd << shift) for shift, odd in selected)
    if reduced or name != "Walsh":
        bits = k.bit_length()
        def value(p):
            return k % p
    else:
        bits = record_bits(selected)
        def value(p):
            return prod(residue(r, p) for r in selected) % p
    exponent = target - (bits - 1) - 2*(low.bit_length() - 1)
    exponent += ((value(3) == 2) - exponent) % 2
    assert exponent >= bits + 2*high.bit_length()
    assert (value(3) << (exponent % 2)) % 3 == 1
    setup = process_time() - start
    live, counts, densities = screen(primes, value, exponent, low, high)
    screened = process_time() - start
    if reduced:
        hits = [0, 0]
        for i in np.flatnonzero(live):
            t = low + int(i)
            n = 1 + ((k*t*t) << exponent)
            assert n % 24 == 17 and target < n.bit_length() <= target + 8
            if powmod(3, (n-1)//2, n) == n-1:
                hits[int(t >= 4*low)] += 1
        elapsed = process_time() - start
        # Independent full-screen verification, outside the timed run.
        prim = primorial(FINAL)
        check = [0, 0]
        for t in range(low, high):
            if t % 6 in (1, 5):
                n = 1 + ((k*t*t) << exponent)
                assert bool(live[t-low]) == (gcd(prim, n) == 1)
                if live[t-low] and fmpz(n).is_probable_prime():
                    check[int(t >= 4*low)] += 1
        assert hits == check
        print(name, "two panels: tested, primes, total CPU seconds, primes/s",
              [int(live[:3*low].sum()), int(live[3*low:].sum())],
              hits, round(elapsed, 6), round(sum(hits)/elapsed, 2))
    if name == "Walsh":
        # Direct products and modular powers independently recover the score.
        assert abs(-2*SCALE*densities[0].log() - loss) <= len(training)
        for p in primes:
            direct = prod(1 + odd*powmod(2, e, p) for e, odd in selected)
            assert value(p) == direct % p != 0
        print("Winner mask, number selected, gap", hex(mask), len(selected), gap)
        assert mask == (0x25c995 if reduced else 0x3e90ba)
        assert bits == (192 if reduced else 43_350_037)
    print(name, "bits, exponent, setup and screened CPU seconds",
          bits, exponent, round(setup, 6), round(screened, 6))
    print("Survivors through 4096 and 65536, full-period fractions, extension",
          counts, [float(x) for x in densities], float(densities[1]/densities[0]))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    assert arb(2).log()*332_192_811 > arb(10).log()*100_000_000
    small = [(10, k) for k in range(65, 1024, 2)
             if fmpz(1 + (k << 10)).is_prime()][:23]
    assert len(RECORDS) == len(small) == 23
    assert prod(1 + (k << e) for e, k in small).bit_length() == 403
    small_check()
    for reduced, inputs in ((False, RECORDS), (True, small)):
        for name in ("unit", "Walsh", "prefix"):
            trial(inputs, name, reduced)
    trial(small, "prefix192", True)
