"""Verify the prime-product selector, the divisor exclusion and the large rectangle."""

from collections import Counter
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from random import Random
import json
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import ctx, fmpz

from product import paired_product, prime_product, recover, trace

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "folded-moments"))
import check as moments

M, K, L = moments.M, moments.K0, moments.WIDTH
SIZE = 8192
BITS = 667


def direct(x, first, n, modulus):
    a, b = 2, x
    value = 1
    for i in range(1, first + 6 * n):
        if i >= first and (i - first) % 6 == 0:
            value = value * b % modulus
        a, b = b, (x*b - a) % modulus
    return value


def small():
    random = Random(141)
    counts = Counter()
    for modulus in (9, 15, 25, 49, 77, 143, 1024):
        for width in (1, 2, 3, 5, 8):
            for rows in (1, 2, 4, 7):
                for x in (0, 2, 4, random.randrange(modulus)):
                    k = random.randrange(1, 32)
                    assert paired_product(x, k, width, rows, modulus) == direct(
                        x, k, 2 * width * rows, modulus)
                    counts["rectangles"] += 1
    for height in (8, 10, 12, 16, 24, 32, 64, 128):
        for width, rows in ((1, 1), (2, 3), (5, 4), (7, 7)):
            length = 2 * width * rows
            for first in (5, 17, 47):
                if first + 6 * (length-1) >= 2**height - 1:
                    continue
                block = [(first + 6*j) * 2**height - 1 for j in range(length)]
                primes = [j for j, n in enumerate(block) if fmpz(n).is_prime()]
                counts["positions"] += length
                counts["prime_occurrences"] += len(primes)
                counts["blocks"] += 1
                for indices in (range(length), random.sample(range(length), length//2), []):
                    selected = [j for j in primes if j in indices]
                    value = prime_product(height, first, width, rows, indices)
                    assert value == prod(block[j] for j in selected)
                    counts["products"] += 1
                    if height == 128 and len(selected) <= 4:
                        assert recover(value, height, first, length) == selected
                        counts["actual_decodes"] += 1
                        counts["actual_hits_decoded"] += len(selected)

    cases = json.loads((HERE.parent / "folded-moments/result.json").read_bytes())["small"]
    for row in cases:
        length = row["length"]
        # Extend to an even number of traces and leave the extra modulus out.
        value = prime_product(row["m"], row["k"], 1, (length+1)//2, range(length))
        assert value**2 % moments.Q == row["products"][0]
        counts["mobius_products"] += 1
    return dict(counts)


def check_suffix():
    counts = Counter()
    for m in range(6, 81, 2):
        for k in range(5, min(1 << (m-1), 1500), 6):
            n = (k << m) - 1
            s = (2 * n.bit_length() + 8) // 7
            if s < 4 or 3*s > m:
                continue
            all_divisors = [1]
            for p, e in fmpz(n).factor():
                all_divisors = [d * int(p)**j for d in all_divisors for j in range(e+1)]
            divisors = [d for d in all_divisors if 1 < d < n]
            masks = sorted(d for d in divisors if d % (1 << s) in (1, (1 << s)-1))
            root = int(fmpz(n+1).root(3))
            allowed = []
            if root**3 == n+1 and root % (1 << s) == 0:
                allowed = [root - 1, root**2 + root + 1]
            assert masks == allowed
            counts["proper_divisors"] += len(divisors)
            counts["cube_splits"] += bool(masks)
            counts["candidates"] += 1
            if divisors:
                continue
            # Evaluate the suffix from the actual trace, including both signs.
            x = 4
            for _ in range(m-s):
                x = (x*x-2) % n
            for seed in (x, -x):
                z = trace(seed, k, n)
                for _ in range(s-2):
                    z = (z*z-2) % n
                assert z == 0
                counts["valid_certificates"] += 1
    n = (125 << 54) - 1
    q = (5 << 18) - 1
    assert n % q == 0 and fmpz(q).is_prime() and q % (1 << 18) == (1 << 18)-1
    # The condition 3*s <= m is essential despite the size inequality.
    assert (131 << 12) - 1 == 65 * 8255 and 65 % (1 << 6) == 1
    return dict(counts, cube_example=[n, q], short_exponent_example=[536575, 65])


def period_controls():
    # Use the same three odd multipliers at every cut. Check the least
    # period modulo each prime by testing constancy on its full field.
    counts = Counter()
    for q in range(5, 400, 2):
        if not fmpz(q).is_prime():
            continue
        states = list(range(q))
        for remaining in range(9):
            found = [direct(x, 5, 3, q) == 0 for x in states]
            size = 1 << (remaining + 2)
            assert not found[2]
            active = q % size in (1, size-1)
            assert any(found) == active
            counts["cases"] += 1
            counts["nonconstant"] += active
            states = [(x*x-2) % q for x in states]
    return dict(counts)


def decode():
    random = Random(12052)
    mod = (1 << BITS) - 1
    assert M % BITS == 128
    assert 2 * SIZE**2 == L
    data = {}
    for size in range(5):
        trials = 0
        for _ in range(128):
            hits = sorted(random.sample(range(L), size))
            value = prod(((K + 6*j) * pow(2, M, mod) - 1) % mod for j in hits) % mod
            assert recover(value, M, K, L) == hits
            trials += 1
        data[str(size)] = trials
    hits = [0, 9, 76_932_989, L-1]
    z = prod(((K+6*j) << 128) - 1 for j in hits)
    assert recover(z, M, K, L) == hits
    assert recover(0, M, K, L) is None
    assert recover(2, M, K, L) is None
    assert recover(((K << 128)-1)**2, M, K, L) is None
    return dict(trials=data, example=hits, residue=z)


def full_tail():
    # These little moduli are divisors of two particular composite inputs.
    # This experiment covers every k but only the indicated moduli.
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "direct"
        subprocess.run(["c++", "-std=c++17", "-O3", HERE / "direct.cpp", "-o", binary], check=True)
        direct_rows = subprocess.check_output([binary], text=True).splitlines()
    data = []
    elapsed = 0.0
    period = 1
    for row in direct_rows:
        q_string, x_string, residue, seconds = row.split()
        q = int(q_string)
        assert all(q % d for d in range(2, isqrt(q) + 1))
        j = (pow(2, -M, q) - K) * pow(6, -1, q) % q
        assert 0 <= j < L and (K+6*j)*pow(2, M, q) % q == 1
        sign = pow(3, (q-1)//2, q)
        assert sign in (1, q-1)
        period = lcm(period, q-1 if sign == 1 else q+1)
        data.append(dict(factor=q, index=j, x=int(x_string), residue=int(residue)))
        elapsed += float(seconds)
    modulus = prod(item["factor"] for item in data)
    x = trace(4, pow(2, M-2, period), modulus)
    start = perf_counter()
    product = paired_product(x, K, SIZE, SIZE, modulus)
    seconds = perf_counter() - start
    for item in data:
        assert x % item["factor"] == item["x"]
        assert product % item["factor"] == item["residue"]
    assert gcd(product, modulus) == 1
    return dict(divisors=data, modulus=modulus, product=product, terms=L, width=SIZE,
                rows=SIZE), dict(separate_direct=elapsed, paired_joint=seconds)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions and pass --record or no arguments")
    ctx.threads = 1
    results = dict(small=small(), suffix=check_suffix(), periods=period_controls(), decoding=decode())
    results["full_tail"], timings = full_tail()
    path = HERE / "result.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(dict(**results, seconds=timings), stream, indent=2)
            stream.write("\n")
    saved = json.loads(path.read_bytes())
    saved.pop("seconds")
    assert saved == results
    print(results["small"], results["suffix"], results["full_tail"], timings)


if __name__ == "__main__":
    main()
