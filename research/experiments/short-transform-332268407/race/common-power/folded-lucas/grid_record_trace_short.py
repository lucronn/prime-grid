"""Strip Mersenne factors from early norm-one trace collision tests."""
from collections import defaultdict
from gzip import open as gzip_open
from hashlib import sha256
from math import gcd
from pathlib import Path

from flint import ctx, fmpz

from grid_record_linear import RECORD, S


def trace(t, index, modulus):
    """Compute consecutive V_m, V_(m+1) while appending one index bit."""
    left, right = 2, t % modulus
    for bit in bin(index)[2:]:
        middle = (left*right-t) % modulus
        if bit == "0":
            left, right = (left*left-2) % modulus, middle
        else:
            left, right = middle, (right*right-2) % modulus
    return left


def jacobi(value, n):
    return int(fmpz(value).jacobi(n))


def scaled_controls():
    primes = composites = checks = hits = changed = repeated = 0
    for exponent in (13, 17, 19, 31):
        p = (1 << exponent)-1
        assert fmpz(p).is_prime()
        for s in (5, 7, 9):
            for a in range(1, 36, 2):
                b = a*a << s
                if b >= p-1:
                    continue
                y = a*p << ((s-1)//2)
                n = 2*y*y-1
                prime = bool(fmpz(n).is_prime())
                primes += prime
                composites += not prime
                repeated += any(e > 1 for _, e in fmpz(n).factor())
                assert jacobi(2+2*y, n) == jacobi(2-2*y, n) == 1
                for d in range(1, 32, 2):
                    t = d*d + 2
                    if gcd(d, n) != 1 or jacobi(t+2, n) != -1:
                        continue
                    for j in range(s-3):
                        index = 1 << j
                        early = trace(t, index, n)
                        full = trace(t, index*p*p, n)
                        for target in (0, 2, -2, 2*y, -2*y):
                            factor = gcd(early-target, n)
                            assert factor == gcd(full-target, n)
                            assert not prime or factor == 1
                            checks += 1
                            hits += factor > 1
                    index = a*a << (s-3)
                    early = trace(t, index, n)
                    full = trace(t, index*p*p, n)
                    if prime:
                        assert full*full % n == 2
                        changed += early*early % n != 2
                    else:
                        assert gcd(early*early-2, n) == gcd(full*full-2, n)
    print("Prime, composite, repeated-factor labels", primes, composites, repeated)
    print("Early gcd checks, hits, changed terminal prime checks", checks, hits, changed)
    assert primes and repeated and hits and changed


def sign_controls():
    """Exhaust the starts at a small prime and check the character bound."""
    n = 2*112**2-1
    assert fmpz(n).is_prime()
    starts = [v for v in range(n) if jacobi(v-2, n) == 1 and jacobi(v+2, n) == -1]
    assert len(starts) == (n+1)//4
    trials = 0
    for e in (1, 2, 4, 8, 16):
        assert (8*e)**2 < n
        values = [trace(t, e, n) for t in starts]
        for target in (0, 1, -1, 224, -224):
            signs = [jacobi(v-target, n) for v in values]
            assert signs.count(1) and signs.count(-1)
            assert sum(signs)**2 <= e*e*n
            trials += 1
    print("Weil controls, admissible starts per control", trials, len(starts))


def stride(modulus):
    return pow(2, S, modulus)*(pow(2, RECORD, modulus)-1)**2 % modulus


def midpoint_groups():
    path = Path(__file__).with_name("grid_record_midpoints.csv.gz")
    with gzip_open(path, "rb") as stream:
        next(stream)
        labels = [int(line.split(b",", 2)[1]) for line in stream]
    digest = sha256(b"".join(a.to_bytes(4, "little") for a in labels))
    assert len(labels) == 312990
    assert digest.hexdigest() == "c12989251f0b895856daaabb761cc9ef0121e1140eaf9ef54150b77686618a69"
    groups = defaultdict(list)
    for d in range(3, 44, 2):
        modulus = d*d+4
        coeff = stride(modulus)
        small_coeff = stride(d)
        ok = [jacobi((coeff*r*r-1) % modulus, modulus) == -1 for r in range(modulus)]
        pending = []
        for a in labels:
            if ok[a % modulus]:
                assert gcd(small_coeff*a*a-1, d) == 1
                groups[d].append(a)
            else:
                pending.append(a)
        labels = pending
    assert not labels and len(groups) == 19
    return groups


def record_gcd():
    groups = midpoint_groups()
    widths = []
    for d, labels in groups.items():
        v = d*d+2
        for _ in range(9):
            v = v*v-2
        w = v-2
        widths.append(w.bit_length())
        c = fmpz(stride(w))
        modulus = fmpz(w)
        residue = fmpz(1)
        for a in labels:
            residue = residue*(c*(a*a)-1) % modulus
        assert residue.gcd(modulus) == 1
    print("Seed parameters and group sizes", [(d, len(v)) for d, v in groups.items()])
    print("Minimum, maximum, sum of W bit lengths", min(widths), max(widths), sum(widths))
    print("Grouped gcd checks with hits", 0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    scaled_controls()
    sign_controls()
    record_gcd()
