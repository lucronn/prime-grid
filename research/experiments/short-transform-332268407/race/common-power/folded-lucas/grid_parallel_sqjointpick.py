"""Control square multipliers of raw marks on random, certifiable sphere strips."""
from hashlib import sha256
from itertools import combinations, product
from math import factorial, gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_radial_order_tree import HEIGHT, LEAVES, power_budget, schedule
from grid_strip_holdout import small_primes

EXPONENT = 209_592_651
SCREEN = 4_000_000
POSITIONS = 1 << 27
BITS = 332_196_494
START_BITS = 54_149_000
CUT = 20_000_000
HIGH = 111_000_000


def character(a):
    if gcd(a, 6) != 1:
        return 0
    return 1 if a % 24 in (1, 5, 19, 23) else -1


def local_cap():
    """Upper bound on the no-strike density in the splitting classes."""
    log_z = 200_000*arb(2).log()
    sigma = 1 + 1/log_z
    partial = sum(character(a)*arb(a)**(-sigma) for a in range(1, 121))
    assert all(abs(sum(character(j) for j in range(1, i+1))) <= 2 for i in range(25))
    assert partial - arb(2)/120 > arb("0.9")
    tail = arb("1.25506")*sigma/arb(1).exp()
    assert tail < arb("0.462")
    # The factors at 2 and 3 cost at most two. Each omitted split prime
    # costs (1+u)/(1-u), whose log is at most 2.001u here.
    density = 2*(arb.pi()**2/6)*(arb("2.001")*tail).exp()/(log_z*arb("0.9"))
    omit = (2*arb(LEAVES)/(arb(2)**511 - 2) + 2*arb(6)/(SCREEN - 2)).exp()
    assert omit < arb("1.000004")
    mu = 2*(2 + (1 + log_z).log())
    assert mu < 28
    upper = density*omit + arb(28)**201/factorial(201)
    assert upper < arb("0.000068")
    # Up to 200 distinct trial primes, each with at most two roots.
    assert 200*200_001 + 8 + 2*128 + 27 < START_BITS - 1_000_000
    rough = 4*arb("1.25506")/((SCREEN - 1)*arb(SCREEN).log())
    total = POSITIONS*upper*(rough.exp() - 1) + arb(2)**(-92)
    assert total < arb("0.000737")
    print("Small multiplier sieve density, whole-strip failure ceiling",
          float(upper), float(total))


def size_bounds():
    ln2, ln10 = arb(2).log(), arb(10).log()
    log_t = ln2 + EXPONENT*arb(3).log()
    assert (BITS - 1)*ln2 < log_t < BITS*ln2
    assert BITS < 3*511*LEAVES
    assert (BITS - 1)//2 - 1 - 1_000_000 - 512*LEAVES > START_BITS
    assert POSITIONS.bit_length() + 1_000_000 + 512*LEAVES + 2 < (BITS - 1)//2
    assert log_t < 100_001_109*ln10
    assert log_t + (arb(3)/4).log() - 256*ln2 > 100_001_031*ln10
    # Medium s. Sum tau(s) both with s^-2 and without.
    frac = 2*(2 + 128*ln2)/arb(2)**128
    assert POSITIONS*frac < arb(2)**(-93)
    assert CUT + 26 + 27 < START_BITS - 1_000_000
    # Very large s. First count all eligible signed t on the sphere.
    assert 2*(2 + CUT*ln2) < 2**25 and 1 + HIGH*ln2 < 2**27
    total_bits = 146_098_300
    assert BITS//2 + 1 + 25 - CUT < total_bits - 2
    assert HIGH + 27 < total_bits - 2
    assert BITS - 2*HIGH < total_bits - 2
    assert BITS//511 < 2**20
    entropy = (509 - 16 - 20)*LEAVES + START_BITS
    assert entropy - total_bits - 27 > 10_000_000
    print("Height, start lower bound bits, point probability exponent, margin",
          BITS, START_BITS, entropy, entropy - total_bits - 27)
    budget = sum(schedule(4, 6)[:2])
    budget -= sum(power_budget([HEIGHT - 511*LEAVES], 6))
    budget += sum(power_budget([BITS - 511*LEAVES], 6))
    assert budget == 1_510_887_014
    print("One order certificate product ceiling", budget)
    local_cap()


def join(a, modulus, b, prime):
    return a + modulus*((b - a)*pow(modulus, -1, prime) % prime)


def target_sample():
    """Eight real factors, using the same acceptance rule as the stated strip."""
    rng = Random(EXPONENT)
    factors = []
    a, step = 1, 162
    attempts = 0
    for _ in range(8):
        for _ in range(1 << 16):
            attempts += 1
            p = (1 << 511) + (rng.getrandbits(509) << 2) + 3
            if p in factors or not fmpz(p).is_prime():
                continue
            value = (2*pow(3, EXPONENT, p) - 1) % p
            root = pow(value, (p + 1)//4, p)
            if root and root*root % p == value:
                break
        else:
            raise AssertionError("Capped generator exhausted.")
        factors.append(p)
        a = join(a, step, root, p)
        step *= p
    digest = sha256(b"".join(p.to_bytes(64, "big") for p in factors)).hexdigest()
    assert digest == "37cf5b3ecc6d400eb8c561e1ec2d80a3b78c50494fc3b6563860b8beb8559d20"
    f = prod(factors)
    assert a % 162 == 1 and step == 162*f
    for j in (0, 1, 2**27 - 1):
        t = a + j*step
        assert (6*pow(3, EXPONENT//2, f)**2 - t*t) % f == 1
    print("Target factors, attempts, product bits, SHA256",
          len(factors), attempts, f.bit_length(), digest)


def direct_marks(total):
    cores = set()
    count = false = 0
    for t in range(1 - 6*(isqrt(total)//6 + 1), isqrt(total) + 1, 6):
        n = total - t*t
        if n <= 0:
            continue
        factors = fmpz(n).factor()
        odds = [int(p) for p, a in factors if a % 2]
        marked = prod(a + 1 for p, a in factors) % 4 == 2
        if len(odds) == 1:
            p = odds[0]
            s = isqrt(n//p)
            assert p*s*s == n and p not in cores
            cores.add(p)
        if n <= 1_000_000:
            pairs = sum(isqrt(n - x*x)**2 == n - x*x
                        for x in range(1, isqrt(n) + 1, 2))
            assert pairs % 2 == marked
        if marked:
            assert len(odds) == 1
            count += 1
            false += s > 1
    return count, false


def reduced():
    marks = false = labels = primes = raw = 0
    for e in range(9, 22, 2):
        total = 2*3**e
        count, composites = direct_marks(total)
        marks += count
        false += composites
        cap = isqrt(total)//2
        eligible = {}
        for p in small_primes(251):
            if p <= 3 or p % 4 != 3:
                continue
            root = pow(total - 1, (p + 1)//4, p)
            if root and (root*root - total + 1) % p == 0:
                eligible[p] = (root, p - root)
        for factors in combinations(eligible, 2):
            f = prod(factors)
            if f**3 <= total:
                continue
            for residues in product(*(eligible[p] for p in factors)):
                a, step = 1, 6
                for p, root in zip(factors, residues, strict=True):
                    a = join(a, step, root, p)
                    step *= p
                for t in range((a + cap) % step - cap, cap + 1, step):
                    n = total - t*t
                    assert n % f == 1 and n % 24 == 5
                    prime = bool(fmpz(n).is_prime())
                    if prime:
                        assert any(verify(n, factors, base) for base in range(2, 35))
                    else:
                        assert not verify(n, factors, 2)
                    marked = prod(a + 1 for _, a in fmpz(n).factor()) % 4 == 2
                    assert not prime or marked
                    raw += marked
                    labels += 1
                    primes += prime
    assert (marks, false) == (12047, 1739)
    assert (labels, raw, primes) == (1604, 268, 233)
    print("Full small spheres, raw marks, composite marks", 7, marks, false)
    print("Reduced CRT visits, raw marks, certified prime visits", labels, raw, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    size_bounds()
    reduced()
    target_sample()
    print("CPU seconds", process_time() - start)
