"""Iterate the abscissa map above a nonreal 2-torsion point, then sieve by a CM grid."""
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

from flint import arb, ctx, fmpz

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"cubic-period"))
from period import check

DEPTH = 11
BOUND = 1 << 42
START = 1_200_001
COUNT = 128


def lattice(depth, bound):
    f = 1 << (depth+2)
    primes = []
    # 4q = (2+F(2i-j))² + 3F²j². Use positive j to omit conjugates.
    jmax = isqrt(4*bound//3)//f
    for j in range(1, jmax+1):
        gap = isqrt(4*bound-3*(f*j)**2)
        lower = -((gap+2-f*j)//(2*f))
        upper = (gap-2+f*j)//(2*f)
        for i in range(lower, upper+1):
            a, b = 1+f*i, f*j
            q = a*a-a*b+b*b
            if fmpz(q).is_prime():
                primes.append(q)
    check(len(set(primes)) == len(primes), "duplicate grid entry")
    return sorted(primes)


def candidate(t, depth, modulus=None):
    x, z = t, 1
    for _ in range(depth):
        g = x*(x-2*z)
        b = z*(x+z)
        if modulus is not None:
            g %= modulus
            b %= modulus
        x, z = g*(g+4*b), 4*b*(g+b)
        if modulus is not None:
            x %= modulus
            z %= modulus
    a, b = x*x+2*z*z, 2*z*(x+z)
    if modulus is not None:
        a %= modulus
        b %= modulus
    n = a*a-a*b+b*b
    return n if modulus is None else n % modulus


def digits(t):
    decimal = candidate(arb(t), DEPTH).log()/arb(10).log()
    return int(decimal.floor().unique_fmpz())+1


def pack(values):
    return sha256(b"".join(v.to_bytes(8, "little") for v in values)).hexdigest()


def small():
    rows = []
    for depth in range(4):
        roots = []
        degree = 4**(depth+1)
        limit = 2300
        predicted = lattice(depth, limit)
        for q in range(5, limit+1, 2):
            if not fmpz(q).is_prime():
                continue
            count = sum(candidate(t, depth, q) == 0 for t in range(q))
            if count:
                check(count == degree, f"wrong root count at {q}")
                roots.append(q)
        check(predicted == roots, "incomplete grid")
        factors = set()
        hits = []
        for t in range(1, 145, 6):
            n = candidate(t, depth)
            check(gcd(n, 6) == 1, "bad reduction")
            if depth <= 2 and fmpz(n).is_prime():
                hits.append(t)
            if depth <= 1:
                for prime, _ in fmpz(n).factor():
                    f = 1 << (depth+2)
                    check((prime-1) % f == 0, "Weil pairing")
                    factors.add(int(prime))
        rows.append(dict(depth=depth, degree=degree, primes_with_roots=len(roots),
                         smallest=roots[0] if roots else None, prime_inputs=hits if depth<=2 else None,
                         distinct_factors_checked=len(factors)))
    return rows


def scan():
    ctx.prec = 192
    ctx.threads = 1
    trial = lattice(DEPTH, BOUND)
    check(trial[0] > 3 and trial[-1] < BOUND, "trial range")
    modulus = prod(map(fmpz, trial))
    hits = []
    survivors = []
    sizes = []
    for t in range(START, START+6*COUNT, 6):
        size = digits(t)
        check(size > 100_000_000 and (not sizes or sizes[-1] < size), "size or distinctness")
        sizes.append(size)
        factor = candidate(fmpz(t), DEPTH, modulus).gcd(modulus)
        if factor == 1:
            survivors.append(t)
        else:
            for q in trial:
                if factor % q == 0:
                    check(candidate(t, DEPTH, q) == 0, "bad factor")
                    hits.append([t, q])
                    factor //= q
                    if factor == 1:
                        break
            check(factor == 1, "unreported divisor")
    hits.sort()
    return dict(depth=DEPTH, f=1 << (DEPTH+2), degree=4**(DEPTH+1), bound=BOUND,
                count=COUNT, digits=[sizes[0], sizes[-1]], product_bits=modulus.bit_length(),
                trial_primes=len(trial), least_possible_prime=trial[0], greatest_tested=trial[-1],
                trial_sha256=pack(trial), factor_sha256=pack(z for pair in hits for z in pair),
                rejected=COUNT-len(survivors), survivors=survivors, factors=hits)


if __name__ == "__main__":
    report = dict(small=small(), target=scan())
    path = HERE/"scan.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes()) == report, "grid record changed")
    print(report["small"])
    print({k: v for k,v in report["target"].items() if k not in ("survivors","factors")})
