"""Short inputs, exact witnesses and simultaneous storage bounds for related Proth grids."""
from collections import Counter
from ctypes import CDLL, c_int, c_uint, c_uint64, c_void_p
from hashlib import sha256
from math import gcd, lcm, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_affine_word_paircode import (
    BITS, D, K, P, SEED, Locator, common, make_pairs, multiplier,
)
from grid_affine_word_twist_density import progression
from grid_strip_holdout import small_primes


SHIFT = 185
LOW = 1 << SHIFT
WINDOW = P**3
ODD = WINDOW * 27 * 56_489
FIRST = LOW + ODD
STEP = 2 * ODD
COUNT = (2*LOW - 1 - FIRST)//STEP + 1
POWER = K - SHIFT
LABELS = 1 << BITS
CUTOFF = 1 << 37
TARGET = 3_500_000


def arm_collisions(pairs, primes):
    entries = np.array(pairs, dtype=np.uint64)
    trials = np.array(primes, dtype=np.uint64)
    result = np.empty((len(trials), 2), dtype=np.uint32)
    assert entries.shape == (24, 2)
    source = Path(__file__).with_name("grid_affine_word_paircode.cpp")
    with TemporaryDirectory() as temp:
        path = Path(temp)/"arms.so"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-shared", "-O3", "-fPIC",
             "-Wall", "-Wextra", "-Werror", str(source), "-o", str(path)], check=True)
        calculate = CDLL(str(path)).arm_collisions
        calculate.argtypes = [c_void_p, c_uint64, c_void_p, c_uint, c_void_p]
        calculate.restype = c_int
        status = calculate(entries.ctypes.data, D, trials.ctypes.data, len(trials),
                           result.ctypes.data)
        assert status == 0

    # Reconstruct both histograms without ratios, hash probing or Montgomery products.
    for i in sorted({0, 1, 2, len(primes)-1, *range(0, len(primes), 997)}):
        p = primes[i]
        for arm in (0, 1):
            values = [1]
            for pair in pairs[12*arm:12*(arm+1)]:
                powers = [pow(x, D, p) for x in pair]
                values = [u*v % p for u in values for v in powers]
            exact = sum(c*c for c in Counter(values).values())
            assert result[i, arm] == exact
    print("Ordered arm collisions", result[:3].tolist(), sha256(result).hexdigest())
    return result.tolist()


def supply(primes, collisions):
    mean = arb(0)
    variance = arb(0)
    # Collision probabilities of the two arms, each of size 4096.
    size = 4096**2
    for p, (left, right) in zip(primes, collisions, strict=True):
        order = (p-1)//D
        assert size <= order*min(left, right) and max(left, right) <= size
        # Compare all three upper bounds at denominator order * size^2.
        a = order*left - size
        b = order*right - size
        top = min(order*size*min(left, right), size*size + a*b)
        prob = arb(D)/p
        mean += prob
        variance += prob*(arb(top)/(order*size*size)-prob)
    mass = len(primes)*D
    error = arb(mass)/COUNT
    variance += (mass+1+2*mean)*error
    threshold = arb(LABELS-TARGET+1)/LABELS
    margin = threshold-mean-error
    assert margin > 0
    failure = variance/(variance+margin**2)
    print("Mean, mean error, variance upper, insufficient supply upper",
          *(x.str(13) for x in (mean, error, variance, failure)))
    return failure


def shared_loss():
    # For fixed i, each unequal comparison bit contributes less than 46 bits
    # before the D-th power. Sum Hamming distances over the other labels.
    budget = D*BITS*(LABELS//2)*46
    bits = 65
    log2 = arb(2).log()
    integral = 2/log2*(arb(bits)/(bits-18)+(bits-37)*log2
                       +(18*log2-1)*(arb(bits-18)/19).log())
    per_label = integral*CUTOFF/(CUTOFF-1) + D*budget*(1/arb(1 << bits)+1/arb(COUNT))
    print("Expected shared bits per label below", per_label.str(14))
    assert per_label < 95
    loss = 1 << 40
    failure = LABELS*per_label/loss
    print("Lost bits threshold and failure", loss, failure.str(12))
    return loss, failure


def projected_power(base):
    # Twice E is (base * 2^POWER)^D. The even residue may be halved exactly.
    period = (P-1)*P*P
    exponent = pow(base << POWER, D, 2*period)//2
    return (pow(3, exponent, WINDOW)+1) % WINDOW


def forced_composite(pairs, primes):
    q = CUTOFF + 1
    while not fmpz(q).is_prime():
        q += 2*D
    h = common(pairs)
    assert h % q and gcd(STEP, q) == 1
    generator = 2
    while pow(generator, (q-1)//2, q) != q-1:
        generator += 1
    root = pow(generator, (q-1)//(2*D), q)
    assert pow(root, D, q) == q-1
    length = COUNT//q
    bound = sum(arb(D)/p for p in primes) + arb(D*len(primes))/length
    print("Forced prime divisor, minimum progression size, trial loss upper", q, length,
          bound.str(13))
    assert bound < arb("0.714")
    locator = Locator(P, SEED, pairs, D, K)
    value = projected_power(LOW*h)
    assert value == 20_854_144_612_303_326_844_843

    def survives(base):
        return all(pow(base, D, p) != p-1 for p in primes)

    # An actual surviving original address and a second, proven composite there.
    for index in range(32):
        u = multiplier(pairs, index)
        if survives(u << K) and pow(u << K, D, q) != q-1:
            break
    else:
        raise AssertionError("No example in the prefix")
    wanted = root*pow(u << POWER, -1, q) % q
    offset = (wanted-FIRST)*pow(STEP, -1, q) % q
    for slot in range(offset, COUNT, q):
        c = FIRST+STEP*slot
        if survives((c*u) << POWER):
            break
    else:
        raise AssertionError("Contradicts the sieve bound")
    assert pow((c*u) << POWER, D, q) == q-1
    assert (1+pow((c*u) << POWER, D, WINDOW)) % WINDOW == locator.label(index)
    assert projected_power(c*h) == value
    print("Same address, multiplier, label residue, power plus one",
          index, c, locator.label(index), value)


def costs(pairs, loss):
    small, large = map(prod, zip(*pairs))
    assert large < 1 << 1082 and (2*LOW)*large < 1 << POWER
    assert FIRST < 2*LOW <= FIRST+STEP*COUNT
    assert FIRST + STEP*(COUNT-1) < 2*LOW
    assert STEP % 2 == 0 and FIRST % 2 and FIRST % 3
    assert P-1 == 2*27*11*56_489 and common(pairs) % 11 == 0
    assert (FIRST-LOW) % WINDOW == STEP % WINDOW == 0
    print("Family size", COUNT)
    def digits(x):
        exponent = D*arb(x << POWER).log()/arb(10).log()
        length = int(exponent.floor().unique_fmpz())+1
        assert exponent + arb(2)**-100 < length
        return length

    print("Minimum and maximum decimal digits", digits(small*FIRST),
          digits(large*(FIRST+STEP*(COUNT-1))))
    width = int((D*arb(small << K).log()/arb(2).log()).floor().unique_fmpz())
    squares = int((D*arb(common(pairs) << K).log()/arb(2).log()).floor().unique_fmpz())-1
    assert (width, squares) == (332_203_575, 473_239_351)
    annual_bits = 8*320_000_000_000*31_557_600
    upper = 332_219_325 + D
    assert 3*(upper*LABELS+4) < 2**54
    for n in (3_494_190, TARGET):
        retained = n*width - loss
        print("Labels, LCM TB, fixed and local exponent write years",
              n, retained/8e12, retained*squares/annual_bits,
              retained*(width-1)/annual_bits)
        for span in (54, 55):
            blocks = (POWER*D-1)//span
            charge = retained*blocks/(3*annual_bits)
            print("Span, blocks, lower years times maximum transition degree",
                  span, blocks, charge)


def regroup(labels, live, odd, steps):
    """Check both recurrences with changing groups on a small family member."""
    for divisor in (1, 3):
        states = {i: pow(3, odd//divisor, labels[i]) for i in live}
        for t in range(steps):
            bit = 2*((odd << t) % divisor)//divisor
            # Regroup into different pairs at each step. Their residues agree
            # with one common integer even when labels have shared factors.
            order = live[t % len(live):] + live[:t % len(live)]
            for start in range(0, len(order), 2):
                pair = order[start:start+2]
                modulus = lcm(*(labels[i] for i in pair))
                x = pow(3, (odd << t)//divisor, modulus)
                if 2*x > modulus:
                    x -= modulus
                for i in pair:
                    assert x % labels[i] == states[i]
                    states[i] = (3**bit * x*x) % labels[i]
        for i in live:
            restored = pow(states[i], divisor, labels[i])*3**((odd << steps) % divisor)
            assert restored % labels[i] == pow(3, odd << steps, labels[i])


def reduced():
    """Vary all the small labels while fixing the entire small sieve and both inputs."""
    p, seed, k, shift = 41, 2, 93, 46
    pairs = make_pairs(p, seed, 4, 1, 10*p*p)
    trial = [q for q in range(5, 51, 4) if fmpz(q).is_prime()]
    stride = lcm(3*5*p**3, *trial)
    lower = 1 << shift
    address = Locator(p, seed, pairs, 2, k+shift)
    inputs, unique = set(), set()
    histogram = Counter()
    h = common(pairs)
    values = [multiplier(pairs, j) for j in range(16)]
    assert 2*lower*max(values) < 1 << k
    for c in range(lower+stride, 2*lower, 2*stride):
        labels = [1+((u*c) << k)**2 for u in values]
        live = tuple(i for i, n in enumerate(labels) if all(n % q for q in trial))
        exponent = ((c*h) << k)**2//2
        residues = tuple(n % p**3 for n in labels)
        inputs.add((live, residues, (pow(3, exponent, p**3)+1) % p**3))
        hits = tuple(i for i, n in enumerate(labels) if fmpz(n).is_prime())
        histogram[len(hits)] += 1
        if histogram[len(hits)] == 1:
            regroup(labels, live, (c*h)**2, 2*k-1)
        if len(hits) == 1:
            unique.add(hits[0])
        modulus = fmpz(prod(labels[i] for i in live))
        shared = int(modulus.gcd(pow(fmpz(3), exponent, modulus)+1))
        assert shared == prod(labels[i] for i in hits)
        assert address.decode(address.project(shared)) == hits
    assert len(inputs) == 1 and histogram == {0: 106, 1: 36, 2: 2}
    assert unique == set(live) and len(unique) == 10
    print("Small batch histogram, unique winners", histogram, sorted(unique))


def main():
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    pairs = make_pairs(P, SEED, BITS, 1 << 45, 1 << 41)
    primes = progression(2*D, 1, 37, list(small_primes(1 << 19)))
    assert primes == [p for p in range(2*D+1, CUTOFF, 2*D) if fmpz(p).is_prime()]
    h = common(pairs)
    assert len(primes) == 42_526 and all(STEP % p and h % p for p in primes)
    loss, wide_failure = shared_loss()
    costs(pairs, loss)
    forced_composite(pairs, primes)
    short_failure = supply(primes, arm_collisions(pairs, primes))
    assert 1-wide_failure-short_failure > arb("0.98716")
    print("Joint probability above", (1-wide_failure-short_failure).str(13))
    reduced()
    print("CPU seconds excluding compiler", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
