"""Use the spacing of a prime lattice to give the decoded number a short order test."""
from collections import Counter
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_circle_cyclic import GEN, GROUPS, LENGTH, ORDER, buckets, isolation, packed, read
from grid_circle_tracks import Q, RESIDUE, accepts

N = 332_192_810
BITS = 512
K = 221_184
BASE = 38_798_760
ANCHOR = 277_238_417
FACTORS = (2, 3, 5, 7, 11, 13, 17, 19)
SIZE = 11 << 17
COUNT = GROUPS * SIZE


def probability():
    """Check the analytic estimates using Arb enclosures, without building X."""
    log2 = arb(2).log()
    lower = (N - 121)*log2
    upper = (N + 1)*log2
    assert 100_000_000 < N*log2/arb(10).log() < upper/arb(10).log() < 100_000_001
    assert BASE == 4*prod(FACTORS) and gcd(ANCHOR, BASE) == 1
    assert BASE % Q == 0 and ANCHOR % Q == RESIDUE
    phi = 4*prod(p-1 for p in FACTORS)
    assert phi == fmpz(BASE).euler_phi() < 2**23
    assert arb("0.03")*arb(BASE).sqrt()*arb(BASE).log()**3 < lower

    # The prime pool contains more than 2^502 primes by the two theta estimates.
    assert 1-96/(840*(BITS-1)*log2) > arb("0.99")
    assert arb("0.99")*2**9 > BITS*log2
    assert K < 2**18 and (502-18)*100 > 94*BITS
    assert 3*K*(BITS-1) > N+2 and K*BITS*100 < 35*N
    assert 2+(N+2)*log2 < 2**28 and 35*N < 100*2**27
    assert BASE < 120*2**19
    # Four conductor contributions, in units of log_2(X) for the last three.
    assert 94*(BITS-1) > 480*100
    max_scale = arb("0.35")
    exponents = (arb("2.06")*max_scale - arb(5)/6,
                 arb("0.06")*max_scale - arb(1)/24,
                 arb("1.06")*max_scale - arb(1)/2)
    assert all(power*N < -480 for power in exponents)
    assert 23+27+12+19+6*28+2-480 <= -229
    assert 23+28-65*N//100 < -229
    # The primorial through COUNT has at most 2*COUNT+ceil(log2 COUNT) bits.
    assert COUNT < LENGTH and 16*SIZE < ORDER
    step_bits = BASE.bit_length()+K*BITS
    wheel_bits = 2*COUNT+(COUNT-1).bit_length()
    assert step_bits+wheel_bits+1 < N-512
    assert N-step_bits-1 > (N+1)//2+512

    error = arb("3.01")*phi/(160*lower)+arb(2)**-42
    a = (arb(BASE)/phi)*(1-error)/upper
    b = (arb(BASE)/phi)*(1+error)/lower*(1+arb(2)**-490)
    series = arb.pi()**2/6
    for p in FACTORS:
        series *= 1-arb(1)/(p*p)
    f = b*(series-1)+arb(2)**-60+arb(2)**-510
    isolation_bound = (3*COUNT*a-COUNT*(COUNT-1+2*(SIZE-1))*b*(b+f))/4
    result = isolation_bound*(1-arb(2)**-60)*(1-arb(K)/2**(BITS-1))
    print("log10 endpoints", N*log2/arb(10).log(), upper/arb(10).log())
    print("Lengths, old and new", LENGTH, COUNT)
    print("Prime lower and upper, composite mark upper", a, b, f)
    print("Success lower bound conditional on both exact aggregate computations", result)
    assert result > arb("0.50402049")
    depth = (K-1).bit_length()
    shallow = 2**depth-K
    edges = K*depth-shallow
    squarings = N+1-K*(BITS-1) + (edges+1)*BITS
    print("Tree leaves, depth, upper bound on squarings", K, depth, squarings)


def discriminant_allows_prime(k, q):
    """Under the order conditions, reject exactly the remaining composite case."""
    s = 1 + (k-1) % q
    t = (k-s)//q
    delta = s*s-4*t
    return t == 0 or delta < 0 or isqrt(delta)**2 != delta


def order_checks(n, factors, base):
    """Share the complementary powers down the tree. Factors are distinct certified primes."""
    q = prod(factors)
    initial = pow(base, (n-1)//q, n)
    differences = 1
    power = None

    def visit(value, parts):
        nonlocal differences, power
        if len(parts) == 1:
            if power is None:
                power = pow(value, parts[0], n)
            differences = differences*(value-1) % n
            return
        middle = len(parts)//2
        left, right = parts[:middle], parts[middle:]
        visit(pow(value, prod(right), n), left)
        visit(pow(value, prod(left), n), right)

    visit(initial, factors)
    return power == 1 and gcd(differences, n) == 1


def verify(n, factors, base):
    """One-sided certificate. A failed witness can be retried on a prime."""
    if n < 2 or not 1 <= base < n or not factors or len(set(factors)) != len(factors):
        return False
    if not all(p >= 2 and fmpz(p).is_prime() for p in factors):
        return False
    q = prod(factors)
    k, rem = divmod(n-1, q)
    if rem or n >= q**3 or not discriminant_allows_prime(k, q):
        return False
    return order_checks(n, factors, base)


def test_proofs():
    cases = [(5_461, (3, 7), 5), (26_824_547, (7, 151), 5)]
    for n, factors, base in cases:
        assert order_checks(n, factors, base)
        assert not verify(n, factors, base) and not fmpz(n).is_prime()
    assert verify(19, (2, 3), 2) and not verify(19, (2, 3), 1)
    assert not verify(19, (2, 9), 2) and not verify(19, (3, 3), 2)
    assert not verify(19, (2,), 2) and not verify(19, (5, 7), 2)
    assert discriminant_allows_prime(21, 21) and not discriminant_allows_prime(23, 21)
    cases_checked = 0
    for factors in [(3,), (2, 3), (3, 5), (2, 3, 7), (2, 3, 5, 7), (3, 5, 7, 11, 13)]:
        q = prod(factors)
        for k in range(1, min(1200, q*q)):
            n = 1+k*q
            prime = bool(fmpz(n).is_prime())
            for base in range(1, min(n, 8)):
                direct = pow(base, n-1, n) == 1 and all(
                    gcd(pow(base, (n-1)//p, n)-1, n) == 1 for p in factors)
                assert order_checks(n, factors, base) == direct
                assert verify(n, factors, base) == (prime and direct)
                cases_checked += 1
    print("Direct comparisons of the tree and cubic certificate", cases_checked)


def circle_marks(numbers, primes):
    """Apply residue restrictions shared by every radius before testing exact squares."""
    top = isqrt(numbers[-1])
    tests = []
    for p in primes:
        square = np.zeros(p, dtype=bool)
        residues = np.arange(p)**2 % p
        square[residues] = True
        tests.append((p, square[(numbers[0]-residues) % p]))
    retained = []
    for start in range(1, top+1, 2**19):
        x = np.arange(start, min(start+2**19, top+1), 2, dtype=np.int64)
        x = x[x*x % Q == 1]
        for p, allowed in tests:
            x = x[allowed[x % p]]
        retained.extend(x.tolist())
    marks = []
    visits = 0
    for n in numbers:
        weight = 0
        for x in retained:
            rest = n-x*x
            if rest <= 0:
                break
            visits += 1
            if isqrt(rest)**2 == rest:
                weight += x
        marks.append(weight % 2)
        assert weight % 2 == (int(fmpz(n).divisor_sigma(0))//2) % 2
        assert accepts(n, weight) == bool(fmpz(n).is_prime())
    print("Max odd x, retained, exact square tests, marks, primes", (top+1)//2,
          len(retained), visits, sum(marks), sum(fmpz(n).is_prime() for n in numbers))
    return marks


def small_grid(fixed, factors):
    """Replay both reads with the visible spacing and then the larger fixed wheel."""
    q = prod(factors)
    step = fixed*q
    n0 = ANCHOR+fixed*((1-ANCHOR)*pow(fixed, -1, q) % q)
    n0 %= step
    m = 127
    assert n0+step*m < q**3 and all(gcd(i, m) == 1 for i in range(1, 4*GROUPS))
    numbers = [n0+step*i for i in range(m)]
    assert all(n % q == 1 and (n-ANCHOR) % fixed == 0 for n in numbers)
    print("First and last label, spacing", numbers[0], numbers[-1], step)
    shared = tuple(p for p in FACTORS if p > 5 and fixed % p == 0)
    marks = circle_marks(numbers, shared+factors)

    rng = Random(ANCHOR)
    totals = Counter()
    for _ in range(1536):
        start, stride = rng.randrange(m), rng.randrange(m)
        size = rng.choice((1, 1, 1, 2, 3, 4))
        offsets = [(start+i*stride) % m for i in range(GROUPS*size)]
        hits = [i for i, offset in enumerate(offsets) if marks[offset]]
        counts = [0]*GROUPS
        tags = [0]*GROUPS
        for i in hits:
            g, j = divmod(i, size)
            counts[g] += 1
            tags[g] ^= packed(GEN**j)
        s, u, code, index = read(counts, tags, size, rng)
        chosen = buckets(s, u)
        selected = [i for i in hits if i//size+1 in chosen]
        expected = 0
        for i in selected:
            j = chosen.index(i//size+1)*size+i % size+1
            expected ^= packed(GEN**j)
        assert code == expected
        if len(selected) == 1:
            assert index == selected[0]
            totals["isolated"] += 1
        if index is None:
            continue
        n = numbers[offsets[index]]
        prime = bool(fmpz(n).is_prime())
        outcome = verify(n, factors, rng.randrange(1, n))
        assert not outcome or prime
        totals["certified" if outcome else "missed witness" if prime else "composite"] += 1
    assert totals["certified"] and totals["isolated"]
    print("1536 scaled draws, including repeated addresses", totals)


def sample_factors():
    """A reproducible time control only. The probability estimate uses truly uniform draws."""
    rng = Random(ANCHOR)
    start = process_time()
    accepted = set()
    trials = 0
    while len(accepted) < 8:
        p = fmpz(2**(BITS-1)+2*rng.getrandbits(BITS-2)+1)
        trials += 1
        if p.is_probable_prime() and p.is_prime():
            accepted.add(int(p))
    print("512-bit pool control, trials, certified, CPU s", trials, len(accepted), process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    probability()
    isolation()
    test_proofs()
    small_grid(Q, (7, 151))
    small_grid(BASE, (101, 1009))
    sample_factors()
