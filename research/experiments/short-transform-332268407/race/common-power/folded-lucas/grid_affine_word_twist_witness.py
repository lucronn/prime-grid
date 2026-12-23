"""A fixed-norm orientation grid with an elliptic count and singleton locator."""
from hashlib import sha256
from math import ceil, exp, expm1, lcm, log, log1p, prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import powmod
import numpy as np

from grid_affine_word_shifts import RATE, YEAR
from grid_affine_word_twist_density import progression
from grid_affine_word_twist_proof import gaussian_power
from grid_gaussian_shared import start, recurrence
from grid_parallel_sqactual import gaussian
from grid_strip_holdout import small_primes


PRIMES = (6389, 43649, 77261, 78049, 99833, 102241, 109073, 115877,
          121349, 125821, 128113, 131641, 131701, 153641, 157393, 165457,
          167777, 174149, 176089, 179369, 199697, 204913, 210317, 320153)
J, K = 11, 80_900
M = 1 << J
H = K*M
P = prod(PRIMES)
NROWS = 1 << 12
COUNT = NROWS**2
COUNT_MODULI = (8191, 131071)
Q = 31*prod(COUNT_MODULI)
CUTOFF = 26


def product(primes, address):
    x, y = 1, 0
    for t, p in enumerate(primes):
        a, b = gaussian(p)
        if not address & (1 << t):
            b = -b
        x, y = x*a-y*b, x*b+y*a
    return x, y


def repeated(x, y, modulus):
    for _ in range(J):
        x, y = (x*x-y*y) % modulus, 2*x*y % modulus
    return x, y


def label_mod(address, modulus):
    x, y = product(PRIMES, address)
    scale = pow(2, K, modulus)
    x, y = repeated(x*scale % modulus, y*scale % modulus, modulus)
    return (x*x+(1-y)**2) % modulus


def counts():
    """Enumerate the two short periods of the prime count."""
    periods = []
    for q in COUNT_MODULI:
        value = (1+pow(2, 2*H, q)*pow(P, M, q)) % q
        index = {}
        power = 1
        while power not in index:
            index[power] = len(index)
            power = power*value % q
        assert power == 1
        periods.append(index)
        print("Modulus, base, count period", q, value, len(index))
    left, right = periods
    a, b = len(left), len(right)
    period = lcm(a, b)
    assert period > COUNT
    print("Combined period and count modulus bits", period, prod(COUNT_MODULI).bit_length())
    for t in (0, 1, 2, 4095, 26214, COUNT//2, COUNT-1, COUNT):
        value = pow(label_mod(137, prod(COUNT_MODULI)), t, prod(COUNT_MODULI))
        i = left[value % COUNT_MODULI[0]]
        j = right[value % COUNT_MODULI[1]]
        assert [u for u in range(i, COUNT+1, a) if u % b == j] == [t]


def sums(weights, *, ternary):
    values = np.array([0], dtype=np.int64)
    for t in weights:
        parts = (values-t, values, values+t) if ternary else (values-t, values+t)
        values = np.concatenate(parts) % Q
    return values


def locator():
    """Prove injectivity by finding every possible relation on the two halves."""
    assert all(fmpz(q).is_prime() for q in (31, *COUNT_MODULI))
    scale = pow(2, H, Q)
    weights = []
    for p in PRIMES:
        a, b = repeated(*gaussian(p), Q*Q)
        assert b % Q == 0
        scale = scale*a % Q
        weights.append((b//Q)*pow(a, -1, Q) % Q)
    left = sums(weights[:12], ternary=True)
    right = sums(weights[12:], ternary=True)
    assert np.count_nonzero(left == 0) == np.count_nonzero(right == 0) == 1
    assert np.intersect1d(left, right).tolist() == [0]
    print("Ternary half sizes, singleton bits", len(left), len(right), (Q*Q).bit_length())
    table = {int(v): i for i, v in enumerate(sums(weights[:12], ternary=False))}
    high = sums(weights[12:], ternary=False).tolist()
    center = (1+pow(2, 2*H, Q*Q)*pow(P, M, Q*Q)) % (Q*Q)
    inverse = pow(2*scale, -1, Q)
    for address in (0, 1, 2, 4095, 4096, 0xABCDEF, COUNT//2, COUNT-1):
        word = label_mod(address, Q*Q)
        delta = (center-word) % (Q*Q)
        assert delta % Q == 0
        want = delta//Q*inverse % Q
        hits = [table[(want-x) % Q]+NROWS*i for i, x in enumerate(high)
                if (want-x) % Q in table]
        assert hits == [address]
        if address == 0xABCDEF:
            print("Singleton address, residue", hex(address), word)


def powers(primes, root, q):
    values = np.array([1], dtype=np.int64)
    for p in primes:
        a, b = gaussian(p)
        neg, pos = pow(a-b*root, M, q), pow(a+b*root, M, q)
        values = np.concatenate((values*neg, values*pos)) % q
    return values


def coordinates(products, q):
    x, y = (products % q).astype(np.int64)
    return repeated(x, y, q)


def screen():
    """Match 4,096 by 4,096 products, checking every match in Gaussian coordinates."""
    trial = list(small_primes(1 << (CUTOFF//2)))
    split = progression(4*M, 1, CUTOFF, trial)
    inert = progression(2*M, -1, CUTOFF, trial)
    assert all(P % q for q in split)
    for q in inert:
        sign = (-1)**((q+1)//(2*M))
        assert (P*pow(2, 2*K, q)-sign) % q
    for step, sign, qs in ((4*M, 1, split), (2*M, -1, inert)):
        assert qs == [q for q in range(step+sign, 1 << CUTOFF, step) if fmpz(q).is_prime()]
    print("Split, inert, first primes", len(split), len(inert), split[0], inert[0])
    low, high = PRIMES[:12], PRIMES[12:]
    low_xy, high_xy = (np.array([product(part, t) for t in range(NROWS)], dtype=object).T
                       for part in (low, high))
    keep = np.ones(COUNT, dtype=bool)
    matches = 0
    for q in split:
        root = int(fmpz(-1).sqrtmod(q))
        left = powers(low, root, q)
        order = np.argsort(left)
        left = left[order]
        right = powers(high, root, q)
        inverse = right[::-1]*pow(prod(high), -M, q) % q
        common = pow(2, H, q)
        norm = common**2*pow(P, M, q) % q
        target = root*pow(common, -1, q) % q
        lx, ly = coordinates(low_xy, q)
        hx, hy = coordinates(high_xy, q)
        for goal in {target, target*norm % q}:
            keys = inverse*goal % q
            begin = np.searchsorted(left, keys)
            sizes = np.searchsorted(left, keys, side="right")-begin
            hi = np.repeat(np.arange(NROWS), sizes)
            slots = begin[hi]+np.arange(len(hi))-(np.cumsum(sizes)-sizes)[hi]
            lo = order[slots]
            # Recreate (ab)^m without an embedding or any reciprocal.
            for offset in range(0, len(lo), 65536):
                a = lo[offset:offset+65536]
                b = hi[offset:offset+65536]
                x = ((lx[a]*hx[b]-ly[a]*hy[b]) % q)*common % q
                y = ((ly[a]*hx[b]+lx[a]*hy[b]) % q)*common % q
                assert np.all((x*x+(1-y)**2) % q == 0)
                keep[a+NROWS*b] = False
            matches += len(lo)
    digest = sha256(keep).hexdigest()
    assert digest == "977f4ded182c079e55ad486ef941c23703f39209961b118d7911df013fe2d2a1"
    print("Verified strikes, survivors, mask SHA-256", matches, keep.sum(), digest)
    for t in (0, 1, 2, 4095, 4096, 0xABCDEF, COUNT//2, COUNT-1):
        assert keep[t] == all(label_mod(t, q) for q in split)
    return int(keep.sum())


def width():
    assert len(PRIMES) == len(set(PRIMES)) == 24
    assert all(p % 4 == 1 and p > 5 and fmpz(p).is_prime() for p in PRIMES)
    assert P.bit_length()*M+4 < H
    bits = 2*H+M*arb(P).log()/arb(2).log()
    digits = bits*arb(2).log()/arb(10).log()
    for size in (bits, digits):
        start = int(size.floor().unique_fmpz())
        assert start+arb(2)**-90 < size < start+1-arb(2)**-90
    print("Log2, log10", bits, digits)
    print("H, odd scalar bits, steps", H, int(bits.floor().unique_fmpz())+1-2*H, 2*H-4)
    return int(bits.floor().unique_fmpz())


def budgets(survivors, bits):
    p = exp(np.euler_gamma)*CUTOFF/bits
    median = ceil(-log(2)/log1p(-p))
    print("Odds, median, union minimum", -expm1(survivors*log1p(-p)), median, ceil(0.5/p))
    for size in (COUNT, survivors, median, ceil(0.5/p)):
        best = 0
        for f in range(1, 25):
            count = (size+(1 << (24-f))-1) >> (24-f)
            cost = (M//2)*3**(f-1)*prod(PRIMES[:f]).bit_length()
            bound = count*bits//2-cost
            if bound > best:
                best, free = bound, f
        years = (best/8)*(2*H-4)/(RATE*YEAR)
        print("Batch, free bits, LCM lower bits, GB, one-write years", size, free, best, best/8e9, years)


def reduced():
    """Projective elliptic gcd versus direct integer Euler tests and FLINT."""
    ps = (13, 29, 37)
    m = 8
    c = prod(ps)**m
    total = positives = multiple = nonprimitive = 0
    for k in range(15, 56):
        h = m*k
        assert c*16 < 1 << h
        labels, primes = [], []
        for t in range(8):
            x, y = gaussian_power(*product(ps, t), m)
            u, v = 1-(y << h), x << h
            n = u*u+v*v
            assert n % 15 == 2 and n % 8 == 1
            nonprimitive += int(fmpz(u).gcd(v) > 1)
            labels.append(n)
            passed = powmod(3, n//2, n) == n-1
            assert passed == bool(fmpz(n).is_prime())
            if passed:
                primes.append(n)
        modulus = fmpz(prod(labels))
        x, z = start(c, modulus)
        result = recurrence(x, z, h, modulus).gcd(modulus)
        assert result == prod(primes)
        assert len({n % 35 for n in labels}) == 1
        counts = {pow(labels[0], i, 35): i for i in range(9)}
        addresses = {n % 441: i for i, n in enumerate(labels)}
        assert len(counts) == 9 and len(addresses) == 8
        assert counts[int(result % 35)] == len(primes)
        if len(primes) == 1:
            assert labels[addresses[int(result % 441)]] == primes[0]
        if k == 27:
            assert primes == [labels[0], labels[6]]
            print("Two-hit k, count residue, positions", k, result % 35, (0, 6))
        total += len(labels)
        positives += len(primes)
        multiple += int(len(primes) > 1)
    print("Reduced labels, primes, multiple batches, nonprimitive", total, positives, multiple, nonprimitive)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for verified output")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    bits = width()
    counts()
    locator()
    reduced()
    budgets(screen(), bits)
    print("CPU seconds", round(process_time()-started, 3))
