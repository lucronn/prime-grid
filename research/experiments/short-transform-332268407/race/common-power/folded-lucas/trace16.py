"""Exact order-16 trace constructions and small controls for both signs."""

import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

from flint import arb, ctx, fmpz, fmpz_poly

from product import trace


def candidate(t, sign):
    if sign == 1:
        return 1 - 48*t**6 + 49*t**8
    return 17*t**8 + 24*t**7 + 20*t**6 + 8*t**5 - 1


def parameters(u, v, sign, modulus=None):
    """Independent k*2^m + sign expansion, optionally reduced for large u."""
    if sign == 1:
        assert u >= 4 and v > 0 and gcd(v, 6) == 1 and (v*v-1).bit_length() <= u
        m = 6*u + 4
        k = v**6 * (49*v*v*pow(2, 2*u-4, modulus) - 3)
    else:
        assert sign == -1 and u >= 3 and u % 2 and v == 1
        m = 5*u + 3
        k = 17*pow(2, 3*u-3, modulus) + 3*pow(2, 2*u, modulus)
        k += 5*pow(2, u-1, modulus) + 1
    return m, k


def norm_forms(t, sign):
    if sign == 1:
        return 1 + 9*t**4, 3*t**2 + 4*t**4
    return 1 + t**4, t**2 + 2*t**3 + 3*t**4


def identities(sign):
    """Expand P² − (2+r)Q² over Z[T,r]/(r²−2), then take its norm."""
    t = fmpz_poly([0, 1])
    p0 = 1+t**2
    p1, q0, q1 = (2*t**2, t, 0) if sign == 1 else (t**2, t+t**2, -t**2)
    a = p0**2 + 2*p1**2 - 2*q0**2 - 4*q1**2 - 4*q0*q1
    d = 2*p0*p1 - q0**2 - 2*q1**2 - 4*q0*q1
    assert (a, d) == norm_forms(t, sign)
    norm = a*a - 2*d*d
    assert norm == sign*candidate(t, sign)
    resultant = int(a.resultant(d))
    assert resultant == (97**2 if sign == 1 else 4*17)
    return dict(norm=str(norm), resultant=resultant)


def root(t, sign, n):
    a, d = norm_forms(t, sign)
    common = gcd(a, d)
    if sign == 1:
        assert common == (97 if (3+4*t*t) % 97 == 0 else 1)
    else:
        assert common == (17 if t % 17 == 2 else 1)
    if common > 1:
        assert n % common**2 == 0 and n > common**2
        return None
    r = -a * pow(d, -1, n) % n
    if sign == 1:
        x = (1 + (1+2*r)*t*t) * pow(t, -1, n) % n
    else:
        x = (1 + (1+r)*t*t) * pow(t-(r-1)*t*t, -1, n) % n
    assert r*r % n == 2 and (x*x-2) % n == r
    # Direct multiplication by Z modulo Z²−xZ+1.
    a, b = 1, 0
    for j in range(1, 17):
        a, b = -b % n, (a+b*x) % n
        assert ((a, b) == (1, 0)) == (j == 16)
        if j == 8:
            assert (a, b) == (n-1, 0)
    return r, x


def small(sign):
    pairs = [(u, 1) for u in range(3, 50, 2)]
    if sign == 1:
        pairs = [(u, v) for u in range(4, 37) for v in (1, 5, 7, 11, 13, 17)
                 if v*v <= 2**u]
    primes = []
    examples = []
    singular = factored = prime_divisors = 0
    for u, v in pairs:
        t = v << u
        n = candidate(t, sign)
        m, k = parameters(u, v, sign)
        assert n == (k << m) + sign and k % 2 and 0 < k < 2**m-1
        if sign == 1:
            assert k % 8 == 5 and n % 12 == 5
            passed = pow(3, (n-1)//2, n) == n-1
        else:
            assert k % 6 == 5 and n % 24 == 7
            passed = trace(4, (n+1)//4, n) == 0
        assert passed == bool(fmpz(n).is_prime())
        witness = root(t, sign, n)
        singular += witness is None
        if passed:
            assert witness is not None
            primes.append([u, v])
        if n.bit_length() <= 96:
            factors = fmpz(n).factor()
            assert prod(int(q)**e for q, e in factors) == n
            assert all(q.is_prime() and q % 16 in (1, 15) for q, _ in factors)
            factored += 1
            prime_divisors += len(factors)
        if v == 1 and u in ((5, 6) if sign == 1 else (3, 13)):
            examples.append(dict(u=u, n=n, prime=passed, root2=witness[0], trace=witness[1]))
    return dict(cases=len(pairs), primes=primes, singular=singular,
                composite_traces=len(pairs)-singular-len(primes),
                fully_factored=factored, distinct_factors_per_input_sum=prime_divisors,
                examples=examples)


def target(u, v, sign, primes):
    # For t >= 2^32, |n/t^8 - leading coefficient| < 2^-24.
    assert u >= 32
    leading = arb(49 if sign == 1 else 17, 2**-24)
    log_n = 8*u*arb(2).log() + (leading*v**8).log()
    bits, digits = [1 + int((log_n/arb(b).log()).floor().unique_fmpz()) for b in (2, 10)]
    assert digits > 100_000_000
    m, _ = parameters(u, v, sign, 2)
    factors = []
    for q in primes:
        t = v*pow(2, u, q) % q
        if candidate(t, sign) % q:
            continue
        assert q % 16 in (1, 15)
        power = q
        exponent = 0
        while True:
            _, k = parameters(u, v, sign, power)
            residue = (k*pow(2, m, power) + sign) % power
            assert residue == candidate(v*pow(2, u, power), sign) % power
            if residue:
                break
            power *= q
            exponent += 1
        assert exponent > 0
        factors.append([q, exponent])
    return dict(u=u, v=v, bits=bits, digits=digits, m=m, k_bits=bits-m,
                small_factors=factors)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions and use --record only for the first run")
    ctx.threads = 1
    ctx.prec = 128
    limit = 10_000
    primes = [q for q in range(2, limit+1) if all(q % i for i in range(2, isqrt(q)+1))]
    assert len(primes) == 1229
    result = dict(trial_limit=limit)
    for sign, name, cases in (
        (1, "proth", [(41524101, 1), (41524101, 7), (41524101, 17)]),
        (-1, "riesel", [(41524101, 1), (41524105, 1), (41524109, 1)]),
    ):
        controls = small(sign)
        targets = [target(u, v, sign, primes) for u, v in cases]
        assert targets[0]["small_factors"] and targets[1]["small_factors"]
        assert not targets[2]["small_factors"]
        result[name] = dict(identities=identities(sign), controls=controls, targets=targets)
        print(name, controls["cases"], len(controls["primes"]), targets)
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result


if __name__ == "__main__":
    main()
