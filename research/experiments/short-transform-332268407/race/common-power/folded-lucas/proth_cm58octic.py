"""A quadratic power test and the local information in the CM octic."""

from collections import Counter
from hashlib import sha256
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from proth_cm58 import advance, lifted_root, principal_depth
from proth_diffusion_fareyboxwalk import FIRST, SIZE, candidate, np, signs, words


def power_test(n, degree):
    ring = fmpz_mod_poly_ctx(n)
    if degree == 2:
        return ring.gen().pow_mod((n-1)//4, ring([-4, -396, 1])) == 1
    assert degree == 8
    f = ring([-4, 0, 0, 0, -396, 0, 0, 0, 1])
    return ring.gen().pow_mod(n, f) == ring.gen()


def local(p):
    """After the supplied -58 square, test 2 and then the octic at a prime."""
    if fmpz(2).jacobi(p) != 1 or fmpz(58).jacobi(p) != 1:
        return False
    assert p % 8 == 1
    d = int(fmpz(58).sqrtmod(p))
    outputs = [pow(198+26*sign*d, (p-1)//4, p) == 1 for sign in (1, -1)]
    assert outputs[0] == outputs[1]
    return outputs[0]


def radical(n, powers):
    """A chosen square root at each level, using supplied prime powers."""
    d = lifted_root(29, n, powers)
    if d is None:
        return -1
    a = 396*pow((5+d)*pow(2, -1, n), 3, n) % n
    b = 2
    for k in range(6):
        assert fmpz(b).jacobi(n) == 1
        root = lifted_root(b, n, powers)
        if root is None:
            return k
        a, b = advance(a, root, n)
    return 6


def prepare(u, offset):
    started = process_time()
    wheel = int(fmpz.primorial_ui(257))
    indices = np.arange(offset, offset+SIZE)
    group = np.array([i for i in indices if gcd(candidate(u, i), wheel) == 1])
    features = signs(u, group)
    keep = (features != 0).all(axis=1)
    eligible = group[keep]
    codes = words(features[keep])
    inputs = [candidate(u, i) for i in eligible]
    print("Exponent, start, sieve, removed zeros, eligible, setup CPU",
          u, offset, len(group), int((~keep).sum()), len(inputs), process_time()-started)
    return eligible, codes, inputs


def run(u, offset):
    indices, codes, inputs = prepare(u, offset)
    start = process_time()
    proven = [pow(fmpz(3), (n-1)//2, n) == n-1 for n in inputs]
    proth = process_time()
    power = [power_test(n, 2) for n in inputs]
    direct = process_time()
    for j, n in enumerate(inputs):
        assert bool(fmpz(n).is_prime()) == proven[j]
        assert not proven[j] or power[j]
        if j % 17 == 0 or power[j]:
            assert power_test(n, 8) == power[j]
            if power[j]:
                assert pow(2, (n-1)//2, n) == 1
    checked = process_time()
    factors = [[(int(p), e) for p, e in fmpz(n).factor()] for n in inputs]
    factored = process_time()
    levels = []
    examples = {}
    for index, n, prime, row in zip(indices, inputs, proven, factors, strict=True):
        s = (FIRST+6*int(index)) << u
        assert prod(p**e for p, e in row) == n and all(fmpz(p).is_prime() for p, _ in row)
        depth = min(principal_depth(p, s) for p, _ in row)
        assert (depth >= 3) == all(local(p) for p, _ in row)
        assert min(depth, 6) == radical(n, row)
        assert prime == (depth >= u)
        if not prime:
            examples.setdefault(depth, (int(index), n, row))
        levels.append(depth)
    done = process_time()
    print("CPU Proth, degree 2, spot and FLINT, factoring, local with CRT",
          proth-start, direct-proth, checked-direct, factored-checked, done-factored)
    positives = Counter(code for code, flag in zip(codes, proven) if flag)
    pairs = sum(positives[code] for code, flag in zip(codes, proven) if not flag)
    print("Bits, primes, degree-2 passes, unlike pairs",
          inputs[0].bit_length(), inputs[-1].bit_length(), sum(proven), sum(power), pairs)
    for k in range(7):
        passes = sum(t >= k for t in levels)
        separated = sum(positives[code] for code, t in zip(codes, levels) if t < k)
        print("Depth, passing, separated, fraction",
              k, passes, separated, round(separated/pairs, 5))
    print("Largest composite depth, example", max(examples), examples[max(examples)])
    print("Levels+1 SHA-256", sha256(bytes(t+1 for t in levels)).hexdigest())


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    for u, offset in [(18, 0), (23, 72_233)]:
        run(u, offset)
    print("Total internal CPU", process_time()-begin)
