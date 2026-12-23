"""A common odd Euler exponent, direct controls and its size on the saved census."""
from ctypes import CDLL, c_size_t, c_void_p
from fractions import Fraction
from hashlib import sha256
from math import expm1, fsum, gcd, isqrt, lcm, log, prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz

from grid_census import (DATA, GAMMA, YEAR, checked_ms, extended_labels,
                         pm1_model, range_data)
from grid_census_pole import advance, mersenne


def compile_counter(folder):
    source = Path(__file__).with_suffix(".cpp")
    lib = Path(folder)/"cover.so"
    run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", "-fPIC",
         "-shared", str(source), "-o", str(lib)], check=True)
    fn = CDLL(str(lib)).increments
    fn.argtypes = [c_void_p, c_size_t, c_void_p, c_void_p, c_void_p]
    fn.restype = None

    def count(labels):
        p = np.ascontiguousarray(labels, dtype=np.uint32)
        assert p.size and p.min() >= 3 and p.max() < 10**9 and (p % 2).all()
        mass, terms = np.empty_like(p), np.empty_like(p)
        bands = np.empty_like(p)
        fn(p.ctypes.data, len(p), mass.ctypes.data, terms.ctypes.data, bands.ctypes.data)
        return mass.astype(np.int64), terms.astype(np.int64), bands

    return count


def exponent(labels):
    return lcm(*((1 << (int(p)-1))-1 for p in labels))


def exact_controls(count):
    # Independent exact products using division of 4^d-1 at every divisor.
    rng = Random(59513)
    primes = [p for p in range(3, 300, 2) if fmpz(p).is_prime()]
    cyclotomic = {}
    for d in range(1, 150):
        earlier = prod(v for i, v in cyclotomic.items() if d % i == 0)
        value, rem = divmod(4**d-1, earlier)
        assert not rem
        cyclotomic[d] = value
    prefixes = 0
    for _ in range(24):
        rng.shuffle(primes)
        mass, terms, bands = count(primes)
        shared, visible = 1, set()
        for j, p in enumerate(primes):
            divisors = {d for d in cyclotomic if (p//2) % d == 0}
            assert bands[j] == sum({1 << ((d-1).bit_length()-1) for d in divisors if d > 1})
            fresh = divisors - visible
            visible |= fresh
            assert len(fresh) == terms[j]
            assert 2*sum(int(fmpz(d).euler_phi()) for d in fresh) == mass[j]
            shared *= prod(cyclotomic[d] for d in fresh)
            assert shared == exponent(primes[:j+1])
            assert sum(mass[:j+1]-terms[:j+1]) < shared.bit_length()
            assert shared.bit_length() <= sum(mass[:j+1]+terms[:j+1])
            prefixes += 1
    print("Exact prefix LCM, totient cost and overlap checks", prefixes)


def lifted_modulus(m, power):
    modulus = m
    while power % m == 0:
        power //= m
        modulus *= m
    if power.gcd(m) > 1:
        return None
    return modulus


def batch(labels, rng):
    power = fmpz(exponent(labels))
    moduli = {p: lifted_modulus(mersenne(p), power) for p in labels}
    product = prod(m for m in moduli.values() if m is not None)
    if product == 1:
        return 1, 0, []
    while True:
        a = fmpz(rng.randrange(1, int(product)))
        if a.gcd(product) == 1:
            break
    residue = pow(a, power, product)
    hits = [p for p, m in moduli.items() if m is not None and residue % m in (1, m-1)]
    return a, residue, hits


def single(labels):
    return [p for p in labels if advance(fmpz(4), p-2, mersenne(p)) == 0]


def corrected_controls():
    # A short shared prefix followed by exact candidate-dependent powers.
    labels = [p for p in range(89, 128, 2) if fmpz(p).is_prime()]
    product = prod((1 << p)-1 for p in labels)
    e = 1 << (labels[0]-1)
    assert gcd(3, product) == 1
    y = pow(3, e, product)
    hits = []
    for p in labels:
        m = (1 << p)-1
        a = 1 << (p-labels[0])
        assert a*e-1 == (m-1)//2
        assert pow(y, a, m) == 3*pow(3, (m-1)//2, m) % m
        if pow(y, a, m) == m-3:
            hits.append(p)
    assert set(single(labels)) <= set(hits)
    print("Shared prefix length, candidates, base-three passes", labels[0]-1, len(labels), hits)

    # Group all small correction pairs by their common exponent residue.
    # For d>k, every nonempty group must lie on just one rational line.
    groups = 0
    for k in range(1, 5):
        limit = 1 << k
        for d in range(k+1, k+3):
            modulus = 4**d-1
            rows = {}
            for a in range(1, limit+1):
                for e in range(modulus):
                    b = (-a*e) % modulus
                    if 2*b > modulus:
                        b -= modulus
                    if abs(b) > limit:
                        continue
                    first, other = rows.setdefault(e, (a, b))
                    assert first*b == a*other
            groups += len(rows)
    print("Small congruence classes with unique correction ratio", groups)


def chance(m, power):
    probability = Fraction(2)
    for q, e in fmpz(m).factor():
        order = (int(q)-1)*int(q)**(e-1)
        probability *= Fraction(gcd(power, order), order)
    return probability


def trials():
    rng = Random(31415)
    # A prime label with a repeated factor in the exponent, then a partial gcd.
    assert lifted_modulus(fmpz(7), fmpz(exponent([3, 43]))) == 7**3
    assert fmpz(1013).is_prime()
    assert lifted_modulus(fmpz(2047), fmpz(exponent([11, 1013]))) is None
    for group in ([3, 7, 43], [11, 1013], [5, 11, 23, 47], [7, 13, 17, 19]):
        a, residue, hits = batch(group, rng)
        assert set(single(group)) <= set(hits)
        power = exponent(group)
        for p in group:
            m = (1 << p)-1
            modulus = lifted_modulus(fmpz(m), fmpz(power))
            if modulus is None:
                assert p not in hits and not fmpz(m).is_prime()
                continue
            assert pow(int(a), power, int(modulus)) == residue % modulus
            if p <= 47:
                probability = chance(int(modulus), power)
                if fmpz(m).is_prime():
                    assert probability == 1
                else:
                    assert probability <= Fraction(1, 4)
    # An exact count at M_11, including a batch containing the linked exponent 23.
    m = 2047
    units = [a for a in range(m) if gcd(a, m) == 1]
    for group in ([11], [11, 23], [7, 11, 13, 17, 19, 23, 31]):
        power = exponent(group)
        hits = sum(pow(a, power, m) in (1, m-1) for a in units)
        assert chance(m, power) == Fraction(hits, len(units)) <= Fraction(1, 4)
        print("Exponents, M_11 passing units and total", group, hits, len(units))

    labels = [p for p in range(37, 128, 2) if fmpz(p).is_prime()]
    expected = single(labels)
    assert expected == [p for p in labels if mersenne(p).is_prime()]
    assert max(labels) < 4*min(labels)
    shared = exponent(labels)
    for p in labels:
        m = mersenne(p)
        expected_power = 2 if 2*p+1 in labels else 1
        assert lifted_modulus(m, fmpz(shared)) == m**expected_power
    assert fmpz(2713).is_prime()
    example = exponent([29, 43, 2713])
    assert chance((1 << 43)-1, example) == Fraction(1, 4)
    print("Sharp error at M_43 in batch 29, 43, 2713", chance((1 << 43)-1, example))
    survivors = []
    for _ in range(32):
        a, residue, hits = batch(labels, rng)
        assert set(expected) <= set(hits)
        survivors.append(len(hits)-len(expected))
        for p in labels:
            modulus = ((1 << p)-1)**(2 if 2*p+1 in labels else 1)
            assert int(residue % modulus) == pow(int(a), shared, modulus)
    print("Labels, primes, composite passes in 32 random draws", len(labels), expected, sum(survivors))
    print("Common exponent bits, individual bits", shared.bit_length(), sum(p-1 for p in labels))
    for width in (1, 4, 8, len(labels)):
        times = []
        for _ in range(5):
            start = process_time_ns()
            for i in range(0, len(labels), width):
                batch(labels[i:i+width], rng)
            times.append((process_time_ns()-start)/1e6)
        print("Group width, median ms per screen", width, median(times))
    times = []
    for _ in range(5):
        start = process_time_ns()
        assert single(labels) == expected
        times.append((process_time_ns()-start)/1e6)
    print("Lucas median ms", median(times))


def population():
    labels, bits, legacy, pm = range_data()
    labels, bits = extended_labels(labels, bits, legacy)
    assert sha256(labels.astype("<u4").tobytes()).hexdigest() == (
        "2790562c747e6e7b0054112f1de70ab4cefaf7f29b69e273be6886fa96684f11")
    assert labels.max() < 4*labels.min()
    linked = np.intersect1d(labels, labels//2)
    assert list(linked) == [370066589, 405000041]
    tail = labels[labels > 2*labels[0]]
    assert [int(q//2) for q in tail if labels[labels.searchsorted(q//2)] == q//2] == list(linked)
    print("Archive size, pairs with q=2p+1, first linked p", len(labels), len(linked), linked[:5])
    survival = pm1_model(DATA/"pm1prob.c")
    probs = (bits-1)/(GAMMA*labels)
    for p, values in pm.items():
        probs[labels.searchsorted(p)] /= survival(p, *values)
    return labels, -np.log1p(-probs)


def schedule(count):
    labels, hazards = population()
    seconds = checked_ms()["checked_ms"]/1000
    budget = YEAR/seconds
    order = np.argsort(-hazards/labels)
    labels = labels[order]
    hazards = hazards[order]
    size = int(hazards.cumsum().searchsorted(log(2)))+1
    assert fsum(hazards[:size-1]) < log(2) <= fsum(hazards[:size])
    print("Trial count for prefix, direct exponent bits", size, (labels[:size]-1).sum())

    start = process_time()
    mass, terms, bands = count(labels)
    print("Divisor union CPU seconds", process_time()-start)
    for length in (14, 1000, size, len(labels)):
        total = int(mass[:length].sum())
        error = int(terms[:length].sum())
        direct = int((labels[:length]-1).sum())
        print("Prefix count, shared bits midpoint, absolute error, ratio, optimistic T4 years",
              length, total, error, total/direct, total/budget)
        assert total-error > 0 and total <= direct

    # Every subset pays for at least the factors assigned to its members.
    # Allow a free first multiplication per candidate and fractional final work.
    expense = mass-terms-1
    assert expense.min() > 0
    needed = 2_032_615
    assert fsum(np.partition(hazards, -needed+1)[-needed+1:]) < log(2)
    cheapest = int(np.partition(expense, needed)[:needed].sum())
    print("Any sufficient subset, integer lower bound, optimistic T4 years", cheapest, cheapest/budget)
    print("Allow a million bits of image size, lower bound", (cheapest-1_000_000*needed)/budget)
    # A divisibility class forces all its labels to use the same short
    # additive correction within each batch. Charge only its assigned costs.
    omitted = len(labels)-needed
    for j in (3, 9, 12, 13, 14, 15, 16):
        members = (bands & (1 << j)) != 0
        mandatory = int(members.sum())-omitted
        if mandatory > 0:
            low = np.partition(expense[members], mandatory)[:mandatory].sum()
            limit = 1 << j
            print("Bands, population, required, additive years, polynomial years",
                  limit, int(members.sum()), mandatory, int(low)/limit/budget,
                  (int(low)-limit*mandatory)/limit/budget)
    # Independent divisibility check of the smallest band.
    direct_hit = np.logical_or.reduce([(labels//2) % d == 0 for d in range(9, 17)])
    assert np.array_equal(direct_hit, (bands & 8) != 0)
    for i in range(0, len(labels), 10007):
        h = int(labels[i]//2)
        found = {d for d in range(1, isqrt(h)+1) if h%d == 0}
        found.update(h//d for d in list(found))
        assert bands[i] == sum({1 << ((d-1).bit_length()-1) for d in found if d > 1})
    by_cost = np.argsort(-hazards/expense)
    by_risk = hazards[by_cost]
    prices = expense[by_cost]
    cut = int(by_risk.cumsum().searchsorted(log(2)))
    fraction = (log(2)-fsum(by_risk[:cut]))/by_risk[cut]
    assert 0 < fraction <= 1
    print("Lower bound with fractional candidate, T4 years", cut, fraction,
          (int(prices[:cut].sum())+fraction*prices[cut])/budget)
    cut = int(prices.cumsum().searchsorted(budget))
    fraction = (budget-int(prices[:cut].sum()))/prices[cut]
    print("One-year fractional bound, inputs, fraction, probability", cut, fraction,
          -expm1(-fsum(by_risk[:cut])-fraction*by_risk[cut]))
    print("Minimum assigned cost", expense.min(), "whole candidate maximum", int(budget//expense.min()))
    chosen = np.sort(labels[:size])
    print("Pairs inside 50 percent schedule", len(np.intersect1d(chosen, chosen//2)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        counter = compile_counter(folder)
        exact_controls(counter)
        trials()
        corrected_controls()
        schedule(counter)
