"""Short norm-one witnesses and the cost of symbolic odd-power preimages."""
from math import gcd, isqrt, lcm
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from grid_sphere_lucas import candidate, certify, odd_trace
from grid_sphere_orbitsigns import remaining_labels
from grid_translate_family import B, J, R


def inputs(max_r, max_b):
    for r in range(4, max_r+1):
        for b in range(1, min(max_b, (r-2)//2)+1):
            bound = isqrt(2 << (2*b))
            for j in range(-bound, bound+1):
                if j % 2 and (1+(j << r)) % 3:
                    yield r, b, j, candidate(r, b, j)


def reaches_eighth_root(x, r, b, j, n):
    for _ in range(r-2):
        x = (x*x-2) % n
    scaled = (x << b) % n
    root = (((2 << (2*b))-j*j) << r)-j
    return scaled in (root, n-root)


def short_witness(r, b, j):
    n = candidate(r, b, j)
    seed = 2+(((2 << (2*b))-j*j) << r)-2*j
    return reaches_eighth_root(seed, r, b, j, n)


def catalogue():
    for power in range(4):
        for a in range(9):
            for c in range(-8, 9):
                if a == 0 and c <= 0:
                    continue
                if power and a % 2 == c % 2 == 0:
                    continue
                yield a, c, power


def short_controls():
    trials = list(catalogue())
    labels = primes = eligible = tested = 0
    hits = []
    for r, b, j, n in inputs(24, 4):
        labels += 1
        truth = bool(fmpz(n).is_prime())
        assert certify(r, b, j) == truth
        primes += truth
        s = ((((2 << (2*b))-j*j) << r)-j)*pow(1 << b, -1, n) % n
        assert s*s % n == 2
        scales = [pow(1 << k, -1, n) for k in range(4)]
        for a, c, power in trials:
            seed = (a+c*s)*scales[power] % n
            if fmpz(seed-2).jacobi(n) != 1 or fmpz(seed+2).jacobi(n) != -1:
                continue
            eligible += truth
            tested += 1
            if reaches_eighth_root(seed, r, b, j, n):
                assert truth
                hits.append((n, (a, c, power)))
    assert hits == [(1759, (7, 1, 2)), (1759, (1, 5, 3)),
                    (1759, (4, 1, 3)), (377599, (5, 4, 0))]
    print("Catalogue, labels, primes, qualifying pairs, qualifying prime pairs",
          len(trials), labels, primes, tested, eligible)
    print("Successful catalogue entries", hits)


def sparse_controls():
    total = primes = 0
    hits = []
    for r, b, j, n in inputs(128, 6):
        total += 1
        truth = bool(fmpz(n).is_prime())
        primes += truth
        if short_witness(r, b, j):
            assert truth
            hits.append((r, b, j, n))
    assert hits == [(7, 2, -3, 377599)]
    print("Sparse seed inputs, primes, successes", total, primes, hits)
    n = candidate(7, 2, -3)
    seed = 2+pow(2, -7, n)
    assert seed == 2952 and (n+1) >> 8 == 1475
    path = [seed]
    for _ in range(6):
        path.append((path[-1]**2-2) % n)
    assert path == [2952, 29525, 227131, 160581, 21849, 93663, 0]
    assert (4*path[-2]+2947) % n == 0
    # At this prime it is also possible to recover an explicit odd preimage.
    h = (n+1) >> 8
    root = odd_trace(seed, pow(h, -1, 256), n)
    assert odd_trace(root, h, n) == seed
    print("Trace chain, preimage modulo 377599", path, root)


def signed_holdout():
    """Freeze the seed and try the surviving strip at eight smaller powers of two."""
    limit = lcm(*range(1, 256, 2))
    assert limit.bit_length() == 355
    sample = large_qualified = tested = primes = qualified = qualified_primes = 0
    nontrivial = raw_hits = projected_hits = 0
    uniform_mean = 0.0
    for _, labels in remaining_labels():
        # Midpoints of 512 equal-count intervals in each signed residue.
        for i in range(512):
            j = int(labels[(2*i+1)*len(labels)//1024])
            modulus = abs((2 << (2*B))-(j-4)**2)
            assert 0 < modulus < 2**55 and modulus % 2
            sample += 1
            large_qualified += fmpz(pow(2, R+2, modulus)+1).jacobi(modulus) == -1
            for r in range(57, 128, 10):
                n = candidate(r, B, j)
                seed = 2+pow(2, -r, n)
                sign = fmpz(pow(2, r+2, modulus)+1).jacobi(modulus)
                assert fmpz(seed-2).jacobi(n) == 1 and fmpz(seed+2).jacobi(n) == sign
                tested += 1
                prime = bool(fmpz(n).is_prime())
                primes += prime
                if prime:
                    assert certify(r, B, j)
                if sign != -1:
                    continue
                qualified += 1
                qualified_primes += prime
                h = (n+1) >> (r+1)
                d = gcd(h, limit)
                nontrivial += d > 1
                if prime:
                    uniform_mean += d/h
                raw = short_witness(r, B, j)
                projected = reaches_eighth_root(odd_trace(seed, d, n), r, B, j, n)
                assert not raw or projected
                assert not projected or prime
                raw_hits += raw
                projected_hits += projected
    print("Signed positions, qualified at full size", sample, large_qualified)
    print("Reduced labels, primes, qualified labels, qualified primes",
          tested, primes, qualified, qualified_primes)
    print("Nontrivial projections, raw hits, projected hits, uniform projected mean",
          nontrivial, raw_hits, projected_hits, uniform_mean)
    assert (sample, large_qualified, tested, primes) == (2048, 1036, 16384, 443)
    assert (qualified, qualified_primes, nontrivial, raw_hits, projected_hits) == (8227, 203, 4731, 0, 0)


def count_all_seeds():
    for r, b, j in ((4, 1, 1), (6, 2, -5)):
        n = candidate(r, b, j)
        assert fmpz(n).is_prime()
        h = (n+1) >> (r+1)
        qualifying = successes = 0
        for seed in range(n):
            qualifies = (fmpz(seed-2).jacobi(n) == 1 and
                         fmpz(seed+2).jacobi(n) == -1)
            qualifying += qualifies
            if reaches_eighth_root(seed, r, b, j, n):
                assert qualifies
                successes += 1
        assert successes == 1 << (r-1) and qualifying == successes*h
        print("Prime, qualifying traces, successful traces", n, qualifying, successes)


def perfect_powers():
    top = 2 << (2*B)
    assert top == 1 << 55 and 7**21 > top
    tested = 0
    for k in range(3, 21, 2):
        a = 7
        while (power := a**k) < top:
            gap = top-power
            assert isqrt(gap)**2 != gap
            tested += 1
            a += 8
    assert tested == 41_587
    print("Excluded odd power pairs", tested)


def symbolic_controls():
    x = fmpz_poly([0, 1])
    cases = 0
    for j in (-J, -3, -1, 3, J):
        leading = (2 << (2*B))-j*j
        for d in range(1, 13):
            shift = R % d
            f = (leading << (2*shift))*x**(2*d)-(j << (shift+1))*x**d-1
            assert f.factor() == (1, [(f, 1)])
            root = (leading << shift)*x**d-j
            assert root*root-(2 << (2*B)) == leading*f
            cases += 1
    assert (2 << (2*B))-J*J > (1 << 26)+1
    assert 4*R < 1 << 30 and R-103 == 166_096_290
    print("Symbolic degree checks, products or divisions required", cases, R-103)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    short_controls()
    sparse_controls()
    signed_holdout()
    count_all_seeds()
    perfect_powers()
    symbolic_controls()
    print("CPU seconds", round(process_time()-start, 4))
