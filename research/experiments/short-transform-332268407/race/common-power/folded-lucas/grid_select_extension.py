"""Extend arbitrary rational waves while preserving every sufficiently large prime."""
from collections import defaultdict
from itertools import product
from math import factorial, gcd, log, prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_flat_transfer import mertens
from grid_strip_holdout import small_primes

GRID_BITS = 221_243_944
MAX_BITS = 110_600_000
EXT_BITS = GRID_BITS//2-44


def contrasts(length):
    """Orthogonal columns, starting with the normalized constant."""
    basis = np.zeros((length, length))
    basis[:, 0] = 1/sqrt(length)
    for i in range(1, length):
        basis[:i, i] = 1/sqrt(i*(i+1))
        basis[i, i] = -i/sqrt(i*(i+1))
    assert np.allclose(basis.T@basis, np.eye(length))
    return basis


def local(p, power, step, first):
    """Local frequency coordinates and their labels after restriction to units."""
    nums = [a for a in range(power) if a % p]
    if step % p == 0:
        keys = [((power, a), 1.0) for a in nums]
        return nums, np.eye(len(nums)), keys
    # Shift the forbidden residue in k to zero.
    root = -first*pow(step, -1, p) % p
    if power == p:
        basis = contrasts(p-1)
        keys = [(None, -1/sqrt(p-1))]+[((p, i), 1.0) for i in range(1, p-1)]
    else:
        # One block for each unit numerator modulo power/p.
        modulus = power//p
        lower = [a for a in range(modulus) if a % p]
        nums = [a+j*modulus for a in lower for j in range(p)]
        basis = np.kron(np.eye(len(lower)), contrasts(p))
        keys = [((power, (a, j)), float(j != 0)) for a in lower for j in range(p)]
    phases = np.exp(-2j*np.pi*(root*np.array(nums) % power)/power)
    return nums, phases[:, None]*basis, keys


def dictionary(limit, step, first):
    """Represent the restrictions of all frequencies in the orthogonal coordinates."""
    fractions = []
    rows = defaultdict(list)
    for d in range(1, limit+1):
        factors = [(int(p**e), local(int(p), int(p**e), step, first))
                   for p, e in fmpz(d).factor()]
        block = np.ones((1, 1))
        frequencies = [0]
        for power, (nums, basis, _) in factors:
            frequencies = [(a+r*(d//power)) % d for a in frequencies for r in nums]
            block = np.kron(block, basis)
        assert sorted(frequencies) == [a for a in range(d) if gcd(a, d) == 1]
        start = len(fractions)
        fractions.extend((a, d) for a in frequencies)
        for j, entries in enumerate(product(*(part[2] for _, part in factors))):
            weight = prod(value for _, value in entries)
            if weight:
                key = tuple(label for label, _ in entries if label is not None)
                rows[key].append((d, start, weight*block[:, j].conj()))
    values = np.zeros((len(rows), len(fractions)), dtype=complex)
    for row, parts in zip(values, rows.values(), strict=True):
        for _, offset, vector in parts:
            row[offset:offset+len(vector)] = vector
    return fractions, tuple(rows), values


def exact_sector_ratios(keys, support, limit, step):
    """Use only scalar totient sums, independently of the local basis construction."""
    values = []
    for key in keys:
        h = prod(power for power, _ in key)
        numerator = denominator = 0.0
        for s in range(1, limit//h+1):
            if gcd(s, h*step) != 1 or not fmpz(s).moebius_mu():
                continue
            term = 1/int(fmpz(s).euler_phi())
            denominator += term
            if h*s in support:
                numerator += term
        values.append(numerator/denominator)
    return np.array(values)


def example(step, source, limit, size=8192):
    first = 1+step*((1 << 24)//step+1)
    k = np.arange(size)
    labels = first+step*k
    units = np.ones(size, dtype=bool)
    for p in small_primes(limit):
        units &= labels % p != 0
    primes = np.array([fmpz(int(n)).is_prime() for n in labels], dtype=bool)
    assert units[primes].all()
    fractions, keys, coordinates = dictionary(limit, step, first)
    source_columns = [j for j, (_, d) in enumerate(fractions) if d in source]
    norms = np.sum(abs(coordinates)**2, axis=1)
    assert np.allclose(coordinates@coordinates.conj().T, np.diag(norms), atol=1e-12)
    original = coordinates[:, source_columns]
    extension = coordinates.conj().T@(original/norms[:, None])
    ratios = exact_sector_ratios(keys, source, limit, step)
    assert np.allclose(ratios, np.sum(abs(original)**2, axis=1)/norms)
    assert abs(np.linalg.norm(extension, 2)**2-ratios.max()) < 1e-12

    # Check the extension on every eligible row, then solve the constrained
    # minimum-norm problem again using only the complex exponentials.
    waves = np.column_stack([np.exp(2j*np.pi*((k[units]*a) % d)/d) for a, d in fractions])
    target = waves[:, source_columns]
    error = np.max(abs(waves@extension-target))
    assert error < 1e-11
    plain, _, rank, _ = np.linalg.lstsq(waves, target, rcond=1e-11)
    assert rank == len(keys)
    assert np.max(abs(plain-extension)) < 1e-10
    # Keep only one coordinate per surviving contrast, before redistributing.
    collapsed = np.zeros_like(extension)
    for index, key in enumerate(keys):
        h = prod(power for power, _ in key)
        at_h = [j for j, (_, d) in enumerate(fractions) if d == h]
        collapsed[at_h] += np.outer(coordinates[index, at_h].conj(), original[index])
    assert np.max(abs(waves@collapsed-target)) < 1e-11
    assert np.allclose(collapsed.conj().T@collapsed, original.conj().T@original)
    prime_rate = np.linalg.norm(target[primes[units]], 2)**2/size
    boundary = (1+2*log(limit))*limit**2/size
    assert prime_rate <= ratios.max()*(1+boundary)+1e-12
    print("step, Y, input/output, rank, units, primes, gain bound, prime operator, max error",
          step, limit, len(source_columns), len(fractions), rank, units.sum(), primes.sum(),
          round(float(ratios.max()), 6), round(float(prime_rate), 6), f"{error:.3g}")


def screen_control():
    """Enumerate one complete period and compare the predicted survivor norm."""
    step = 2
    first = 101
    limit = 11
    fractions, keys, coords = dictionary(limit, step, first)
    period = 8*9*5*7*11
    k = np.arange(period)
    weights = np.zeros(period, dtype=float)
    scale = np.array([prod(power/int(fmpz(power).euler_phi()) for power, _ in key
                           if gcd(step, power) == 1) for key in keys])
    eligible = np.gcd(first+step*k, period) == 1
    primes = [p for p in small_primes(limit) if step % p]
    assert abs(eligible.mean()-prod(1-1/p for p in primes)) < 1e-12
    for p in primes:
        weights += ((first+step*k) % p == 0)
    # Include the one-term and three-term odd Bonferroni truncations.
    lower = 1-weights+weights*(weights-1)/2-weights*(weights-1)*(weights-2)/6
    assert np.all(1-weights <= lower) and np.all(lower <= eligible)
    assert np.all(eligible-lower <= weights*(weights-1)*(weights-2)*(weights-3)/24)
    waves = np.column_stack([np.exp(2j*np.pi*((k[eligible]*a) % d)/d) for a, d in fractions])
    actual = waves.conj().T@waves/period
    predicted = eligible.mean()*coords.conj().T@(scale[:, None]*coords)
    error = np.max(abs(actual-predicted))
    assert error < 1e-11
    print("Full-period screen, residues, survivors, operator entry error", period,
          eligible.sum(), f"{error:.3g}")


def harmonic_control():
    """Check the multiplicative expansion used for the uniform tail estimate."""
    t = 1/16
    for h in (1, 3, 45, 385, 3*5*7*11*13):
        end = 4096
        factors = list(small_primes(end))
        values = np.arange(1, end+1, dtype=float)
        expansion = np.ones(end)
        for p in factors:
            if h % p:
                values[p-1::p] /= p
            power = p
            previous = 1.0
            while power <= end:
                current = (power if h % p == 0 else power//p)**t
                expansion[power-1::power] *= current/previous
                previous = current
                power *= p
        assert np.allclose(values**t, expansion)
        # Direct inverse divisor transform and partial sums.
        coeff = expansion.copy()
        for d in range(1, end//2+1):
            coeff[2*d-1::d] -= coeff[d-1]
        assert coeff.min() > -1e-12
        local = [(p**t-1)/(p-p**t) for p in factors]
        upper = prod(1+v/(1 if h % p == 0 else p) for p, v in zip(factors, local, strict=True))
        assert coeff@(1/np.arange(1, end+1)) <= upper+1e-10
        assert (expansion.cumsum()/np.arange(1, end+1)).max() <= upper+1e-10
    print("Multiplicative checks", 5*end)


def production():
    two = arb(2)
    ln2 = two.log()
    z = two**27
    theta_error = arb("0.05")/z.log()**2
    assert z > 122_568_683 and theta_error < arb("0.0002")
    assert z*(1-theta_error) > (MAX_BITS+1)*ln2
    assert mertens(z.log(), 1) < 34
    log_sum = z.log()+arb("1.0002")+ln2+1+MAX_BITS*ln2/(z-1)
    moment_log = (z**(arb(1)/16)*log_sum+two*16/7)/15
    tail = 17*(moment_log-8).exp()
    assert tail < 1 and 66+arb(34).log()/2+arb("0.5") < 69
    print("log moment bound and tail cost", moment_log, tail)
    edge = (1+2*EXT_BITS*ln2)*two**(2*EXT_BITS-GRID_BITS)
    assert edge < two**-60
    assert (1+2*MAX_BITS*ln2)*two**-160 < two**-132

    def upper(bits, count_bits=None):
        # Natural-log errors in the three numerator bounds, expressed in bits.
        via_total = (bits+arb("14.946")/ln2)/(EXT_BITS-bits)
        via_sector = (bits+132/ln2)/EXT_BITS
        rate = min(via_total, via_sector)
        if count_bits is not None:
            rate = min(rate, (count_bits+138/ln2)/(EXT_BITS-bits))
        formal = (1+edge)*rate/(1-two**-492)
        return (formal.sqrt()+two**-52)**2/(1-two**-132)

    def probability(bits, count_bits=None):
        return 1-(1-upper(bits, count_bits))**14

    assert probability(5_343_384) < arb("0.5") < probability(5_343_385)
    print("Maximum b excluded, supremum probability", 5_343_384, probability(5_343_384))
    for b, count_bits in [(64, None), (1024, None), (5_000_000, None),
                          (16_146_276, 128), (MAX_BITS, 128), (MAX_BITS, 30)]:
        rate = upper(b, count_bits)
        tests = int(((-ln2)/(1-rate).log()).ceil().unique_fmpz())
        assert 1-(1-rate)**(tests-1) < arb("0.5") < 1-(1-rate)**tests
        print("b, count bits, per-draw bound, 14 draws, tests needed",
              b, count_bits, float(rate), float(probability(b, count_bits)), tests)


def screened_bounds():
    two = arb(2)
    ln2 = two.log()
    upper_product = mertens(84*ln2, 1)
    survival = 2/upper_product
    assert (upper_product/2).log() < 4
    assert arb(4)**128/factorial(128) < two**-460
    assert (two**-460+two**-1000)/survival < two**-450
    for width, b in [(GRID_BITS, 84), (GRID_BITS, 1024), (GRID_BITS, 84*1024),
                     (GRID_BITS, 16_146_276),
                     (GRID_BITS, MAX_BITS), (32_292_712, 84), (32_292_712, 16_000_000)]:
        y = width//2-44
        edge = (1+2*y*ln2)*two**(2*y-width)
        assert edge < two**-60
        # Product of at most 127 primes, all <= 2^84, in the lower sieve.
        log_r = 84*127
        assert 2*(b+log_r)+log_r+28-width < -1000
        assert (1+2*(b+log_r)*ln2) < two**28
        rate = (1+edge)*upper_product/((1-two**-492)*(1-two**-450)*(y-b)*ln2)
        tests = int(((-ln2)/(1-rate).log()).ceil().unique_fmpz())
        assert 1-(1-rate)**(tests-1) < arb("0.5") < 1-(1-rate)**tests
        print("Screen, width, b, rate, 14 draws, necessary tests", width, b,
              float(rate), float(1-(1-rate)**14), tests)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.prec = 160
    ctx.threads = 1
    for m, source, y in [(2, range(1, 5), 23), (6, range(1, 6), 11), (10, {3, 6, 7, 9}, 17),
                         (30, {1, 2, 6, 7, 12, 14}, 19), (1798, range(1, 14), 23)]:
        example(m, source, y)
    screen_control()
    harmonic_control()
    production()
    screened_bounds()
    print("CPU seconds", round(process_time()-start, 3))
