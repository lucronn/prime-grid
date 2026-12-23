"""Literal shifted Jacobi sums and independent trial-division checks."""

from fractions import Fraction
import json
from math import comb, gcd, isqrt, prod
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def factor(n):
    parts = []
    q = 3
    while q*q <= n:
        if n % q == 0:
            exponent = 0
            while n % q == 0:
                n //= q
                exponent += 1
            parts.append((q, exponent))
        q += 2
    if n > 1:
        parts.append((n, 1))
    return parts


def jacobi(a, n):
    """Binary reciprocity, with zero at nonunits."""
    a %= n
    sign = 1
    while a:
        shift = (a & -a).bit_length() - 1
        a >>= shift
        if shift % 2 and n % 8 in (3, 5):
            sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def literal(n):
    chars = [jacobi(x, n) for x in range(n)]
    ordinary = standard = second = adjacent = nonzero = 0
    for x, value in enumerate(chars):
        pair = value * chars[(x+3) % n]
        middle = value * chars[x-1]**2
        ordinary += pair
        standard += pair * chars[x-1]**2
        second += middle * chars[(x+8) % n]
        adjacent += middle * chars[(x+1) % n]
        nonzero += bool(pair * chars[x-1])
    half = sum(chars[1:(n+1)//2])
    return dict(pair=ordinary, T3=standard, T8=second, T1=adjacent,
                nonzero=nonzero, half=half)


def local(q, e, shift):
    if e % 2 == 0:
        result = q-3
    else:
        residue = pow(1+shift, (q-1)//2, q)
        assert residue in (1, q-1)
        result = -2 if residue == 1 else 0
    return q**(e-1) * result


def check(n):
    assert n > 3 and gcd(n, 6) == 1
    observed = literal(n)
    parts = factor(n)
    assert prod(q**e for q, e in parts) == n and all(prime(q) for q, _ in parts)
    assert observed["pair"] == prod(q**(e-1)*(-1 if e % 2 else q-2) for q, e in parts)
    for shift in (1, 3, 8):
        assert observed[f"T{shift}"] == prod(local(q, e, shift) for q, e in parts)
    assert observed["nonzero"] == prod(q**(e-1)*(q-3) for q, e in parts)
    assert (observed["T3"] == -2) == prime(n)
    q, e = parts[0]
    assert (observed["T3"] % 4 == 2) == (len(parts) == 1 and (e % 2 == 1 or q % 4 == 1))
    phi = prod(q**(e-1)*(q-1) for q, e in parts)
    assert (observed["half"] - phi//2) % 2 == 0
    if n % 4 == 3:
        assert (observed["T3"]//2 - observed["half"]) % 2 == 0
    return dict(n=n, factors=parts, prime=prime(n), **observed)


def blocks():
    results = []
    for m, length in ((4, 2), (6, 10), (8, 16)):
        assert 5 + 6*(length-1) <= (1 << m) - 2
        rows = [check(((5+6*j) << m)-1) for j in range(length)]
        for row in rows:
            assert row["n"] % 24 == 7
            assert all((row[name] % 4 == 2) == row["prime"] for name in ("T3", "T8", "T1"))
            assert (row["half"] % 2 == 1) == row["prime"]
        results.append(dict(m=m, length=length, primes=sum(row["prime"] for row in rows),
                            matching_composite_pairs=[row["n"] for row in rows
                                                      if not row["prime"] and row["pair"] == -1],
                            rows=rows))
    return results


def sampling_examples(rows):
    """Compare exact product-sign count distributions on small inputs."""
    pairs = ((247, 151), (391, 223), (703, 367))
    tests = 0
    for n, p in pairs:
        assert n % 24 == p % 24 == 7 and p*2 >= n and prime(p)
        assert len(factor(n)) >= 2 and all(e == 1 and q > 9 for q, e in factor(n))
        def plus_probability(t):
            r = rows[t]
            return Fraction(r["nonzero"] + r["T3"], 2*r["nonzero"])
        a, b = plus_probability(n), plus_probability(p)
        assert min(a, b) >= Fraction(1, 4) and max(a, b) <= Fraction(3, 4)
        assert abs(a-b) <= Fraction(3**len(factor(n)), n)
        for trials in range(1, 17):
            distance = sum(comb(trials, k) * abs(a**k*(1-a)**(trials-k)
                                                - b**k*(1-b)**(trials-k))
                           for k in range(trials+1)) / 2
            assert distance**2 <= 2*trials*(a-b)**2
            tests += 1
    return dict(input_pairs=pairs, distributions=tests)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions and pass --record or no option")
    rows = {n: check(n) for n in range(5, 1024, 2) if n % 3}
    experiments = blocks()
    target = json.loads((HERE.parent / "folded-lucas/sieve.json").read_bytes())
    m = target["m"]
    assert (m, target["k0"], target["stride"], target["count"]) == (
        332_192_808, 2**30 + 1, 6, 2**27)
    assert target["trial_limit"] == 2**27
    assert 3**5 < 2**8
    height = m+30
    result = dict(moduli=len(rows), repeated_factors=sum(
                      any(e > 1 for q, e in r["factors"]) for r in rows.values()),
                  examples=[rows[n] for n in (7, 25, 35, 49, 125, 343, 385)],
                  sampling=sampling_examples(rows), blocks=experiments,
                  positions=sum(r["length"] for r in experiments),
                  primes=sum(r["primes"] for r in experiments),
                  target=dict(survivors=target["survivors"], height=height,
                              sign_sample_exponent=height*254//135 - 3))
    path = HERE / "result.json"
    payload = json.dumps(result, indent=2) + "\n"
    if sys.argv[1:]:
        with path.open("x") as stream:
            stream.write(payload)
    assert path.read_text() == payload
    print(result["moduli"], result["repeated_factors"], result["positions"],
          result["primes"], result["sampling"], result["target"])


if __name__ == "__main__":
    main()
