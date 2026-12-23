"""Complete cyclotomic products, torus signs and the small census in trace_norm.md."""

from collections import Counter
from math import gcd, isqrt, prod

from binary_rank import timed
from character import jacobi
from inverse_block import certify, fibonacci_replay
from overlap_check import factor
from structure import primes_through
from torsion_controls import candidates
from torsion_moment import dickson_polynomial, evaluate
from torsion_reciprocal import local_inverse


def polynomial(q):
    coeffs = [1]+[0]*(q//2)
    for j in range(1, q//2+1):
        for i, value in enumerate(dickson_polynomial(j)):
            coeffs[i] += value
    return coeffs


def linear(x, q, n):
    prev, value = 1, x+1
    for _ in range(1, q//2):
        prev, value = value, (x*value-prev) % n
    return value % n


def binary(x, q, n):
    """Keep consecutive Dirichlet kernels G_m and G_(m+1)."""
    left, right = 1, x+1
    for bit in bin(q//2)[2:]:
        trace = right-left
        odd = (trace*left+1) % n
        following = (trace*right-1) % n
        if bit == "1":
            left, right = odd, following
        else:
            left, right = (x*odd-following) % n, odd
    return left


def torus(m, q):
    return (-1)**((m//2-1)*(q//2))*jacobi(m//2, q)


def controls():
    stats = Counter()
    primes = primes_through(32)
    for q in (5, 7, 11, 13, 17, 23):
        poly = polynomial(q)
        sign = (-1)**(q//2)
        for n in range(3, 512, 2):
            if n % q == 0:
                continue
            parts = factor(n, primes)
            values = [evaluate(poly, x, n) for x in range(n)]
            full = weighted = 1
            masks = {1: 1, -1: 1}
            for x, value in enumerate(values):
                assert value == binary(x, q, n) == linear(x, q, n)
                assert (value*values[-x]-sign*values[(x*x-2) % n]) % n == 0
                full = full*value % n
                delta = jacobi(4-x*x, n)
                if delta:
                    masks[delta] = masks[delta]*value % n
                    term = value if jacobi(-1, n)*delta == 1 else local_inverse(value, n)
                    weighted = weighted*term % n
            masked = masks[1]*masks[-1] % n
            assert masked == weighted
            unit = full*pow(q, -n, n) % n
            assert unit == sign*masked % n and pow(unit, 3, n) == unit
            marked = prod(p**e for p, e in parts if p % q in (1, q-1))
            assert gcd(full, n) == marked
            stats["inputs"] += 1
            stats["residues"] += n
            stats["repeated"] += any(e > 1 for p, e in parts)
            stats["marked"] += marked > 1
            stats["minus mask misses"] += gcd(masks[-1], n) != marked
            available = prod(p**(e-1)*(p-2) for p, e in parts)
            bias = prod(p**(e-1)*(-jacobi(-1, p) if e % 2 else p-2)
                        for p, e in parts)
            assert 4*sum(jacobi(4-x*x, n) == -1 for x in range(1, n//2+1)) == available-bias
            for p, e in parts:
                modulus = p**e
                symbol = jacobi(p*p-1, q)
                assert (unit-symbol) % modulus == 0
                stats["local"] += 1
                if e == 1 and n == p:
                    for delta in (1, -1):
                        assert (masks[delta]-torus(p-delta*jacobi(-1, p), q)) % p == 0
                        stats["prime torus"] += 1
                if symbol:
                    for delta in (1, -1):
                        if e % 2:
                            expected = torus(p-delta*jacobi(-1, p), q)
                        else:
                            expected = sign*symbol if delta == 1 else 1
                        assert (masks[delta]-expected) % modulus == 0
                        stats["unmarked signs"] += 1
            if n % 4 == 3 and n % q == 1 and n % 3:
                criterion = masks[-1] == 0 and gcd(masks[1], n) == 1
                assert criterion == (len(parts) == 1 and parts[0][1] % 2 == 1)
                stats["progression"] += 1
                stats["passes"] += criterion
    print("products", dict(stats))


def screen(n, q, method, stats):
    """Stop on the first nonunit, equivalent to a nontrivial product gcd."""
    direct = method == "direct"
    masked = method in ("mask", "mask linear")
    kernel = linear if method == "mask linear" else binary
    calls = 0
    limit = n if direct else n//2+1
    for x in range(0 if direct else 1, limit):
        if masked and jacobi(4-x*x, n) != -1:
            continue
        calls += 1
        value = x if direct else (x*x-2) % n
        if gcd(kernel(value, q, n), n) > 1:
            stats["kernel calls"] += calls
            stats["positions"] += x+direct
            return True
    stats["kernel calls"] += calls
    stats["positions"] += n if direct else n//2
    return False


def compare():
    times = Counter()
    with timed(times, "setup"):
        blocks = candidates()
    with timed(times, "trial"):
        trial = primes_through(97)
    with timed(times, "factors"):
        primes = primes_through(isqrt(150000))
    truth = {n: factor(n, primes) for q, row in blocks for n in row}
    labels = {n for n, parts in truth.items() if parts == [(n, 1)]}
    positive = sum(bool(labels.intersection(row)) for _, row in blocks)
    assert len(truth) == 40 and len(labels) == 11 and positive == 6
    sizes = Counter()
    for n, parts in truth.items():
        counts = prod(p**(e-1)*(p-2) for p, e in parts)
        bias = prod(p**(e-1)*(-jacobi(-1, p) if e % 2 else p-2) for p, e in parts)
        sizes["direct"] += n
        sizes["paired"] += n//2
        sizes["masked"] += (counts-bias)//4
    print("complete layers", dict(sizes), "setup ms", 1000*times["setup"])
    for method in ("uniform", "TF97", "direct", "paired", "mask", "mask linear", "local"):
        charge = {"TF97": times["trial"], "local": times["factors"]}.get(method, 0)
        stats = Counter()
        for q, row in blocks:
            hit = False
            for n in row:
                with timed(times, method):
                    if method == "uniform":
                        keep = True
                    elif method == "TF97":
                        keep = all(n % p or n == p for p in trial)
                    elif method == "local":
                        keep = any(p % q in (1, q-1) for p, _ in factor(n, primes))
                    else:
                        keep = screen(n, q, method, stats)
                    if keep and not hit:
                        stats["tests"] += 1
                        hit = certify(n)
                        assert hit == (n in labels)
                        if hit:
                            assert fibonacci_replay(n)
                            stats["replays"] += 1
                expected = any(p % q in (1, q-1) for p, _ in truth[n])
                if method in ("direct", "paired", "local"):
                    assert keep == expected
                if method.startswith("mask"):
                    assert not keep or expected
                    stats["lost marked"] += expected and not keep
                stats["false passes"] += keep and n not in labels
                stats["missed primes"] += not keep and n in labels
        assert stats["missed primes"] == 0 and stats["replays"] == positive
        print(method, dict(stats), "ms", 1000*(times["setup"]+times[method]+charge))


if __name__ == "__main__":
    controls()
    compare()
