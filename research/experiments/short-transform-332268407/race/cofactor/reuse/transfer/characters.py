"""Match joint quadratic and octic signs of composite Mersennes to ordinary primes."""

import json
from math import prod
from pathlib import Path
import sys

from flint import fmpz


def multiply(a, b, q):
    return ((a[0]*b[0] - a[1]*b[1]) % q, (a[0]*b[1] + a[1]*b[0]) % q)


def power(x, n, q):
    result = (1, 0)
    while n:
        if n & 1:
            result = multiply(result, x, q)
        n //= 2
        x = multiply(x, x, q)
    return result


def quadratic(r):
    return (r, 2+r, 2-r, 3+r, 1+2*r, 3+2*r)


def octic(z):
    return ((1-z, -z), (1+2*z, 2*z), (2, 1))


def direct(q, r):
    """Quadratic signs and product of octic symbols, as exponents modulo 8."""
    assert q % 8 in (1, 7) and (r*r - 2) % q == 0
    signs = [pow(x, (q-1)//2, q) for x in quadratic(r)]
    assert set(signs) <= {1, q-1}
    output = [0 if x == 1 else 4 for x in signs]
    z = r * pow(2, -1, q) % q
    # z(1+i) is the chosen primitive eighth root.
    if q % 8 == 7:
        logs = {power((z,z), j, q): j for j in range(8)}
        for x in octic(z):
            output.append(logs[power(x, (q*q-1)//8, q)])
    else:
        # The two prime ideals send i to opposite roots. Decode each symbol
        # using its own image of zeta before taking their product.
        root = int(fmpz(q-1).sqrtmod(q))
        sums = [0] * len(octic(z))
        for i in (root, -root):
            logs = {pow(z*(1+i), j, q): j for j in range(8)}
            for index, (a,b) in enumerate(octic(z)):
                sums[index] += logs[pow(a+b*i, (q-1)//8, q)]
        output.extend(v % 8 for v in sums)
    return output


def ratio_version(q, r):
    """Recover all three octic answers by exponentiating in the quotient ring."""
    z = r * pow(2, -1, q) % q
    sign = 1 if q % 8 == 1 else -1
    logs = {power((z,z), j, q): j for j in range(8)}
    out = []
    for a,b in octic(z):
        scale = pow(a*a + b*b, -1, q)
        ratio = ((a*a - b*b)*scale % q, sign*2*a*b*scale % q)
        out.append(logs[power(ratio, (q-sign)//8, q)])
    return out


def joint_signature(p, factors):
    n = (1 << p)-1
    r = 1 << ((p+1)//2)
    assert prod(q**e for q,e in factors) == n
    vector = [0]*9
    for q,e in factors:
        assert fmpz(q).is_prime() and pow(2, p, q) == 1
        obs = direct(q, r % q)
        assert obs[-3:] == ratio_version(q, r % q)
        vector = [(a + e*b) % 8 for a,b in zip(vector, obs)]
    direct_jacobi = [int(fmpz(x).jacobi(n)) for x in quadratic(r)]
    assert direct_jacobi == [(-1)**(j//4) for j in vector[:6]]
    assert vector[:3] == [0, 0, 0]
    return vector


def match(p, vector):
    # q' = -1 mod 64, q' = 1 mod p. Take the square root of 2 that is a square.
    start = 64 * (2*pow(64, -1, p) % p) - 1
    tested = 0
    for j in range(300_000):
        q = start + 64*p*j
        if q == (1 << p)-1 or not fmpz(q).is_prime():
            continue
        tested += 1
        r = pow(2, (q+1)//4, q)
        if any(pow(x, (q-1)//2, q) != (1 if e == 0 else q-1)
               for x,e in zip(quadratic(r)[3:5], vector[3:5])):
            continue
        if ratio_version(q, r) == vector[-3:]:
            assert direct(q, r) == vector
            assert q % 64 == 63 and q % p == 1 and pow(2, p, q) != 1
            return q, tested
    raise AssertionError(p)


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    cases = []
    for p in range(11, 121, 2):
        if not fmpz(p).is_prime():
            continue
        factors = [(int(q),int(e)) for q,e in fmpz((1 << p)-1).factor()]
        if len(factors) == 1 and factors[0][1] == 1:
            continue
        vector = joint_signature(p, factors)
        q, count = match(p, vector)
        cases.append(dict(p=p, prime=q, tested=count, vector=vector,
                          factors=[[str(f),e] for f,e in factors]))
    record = dict(cases=cases, distinct_vectors=len({tuple(c["vector"]) for c in cases}),
                  ordinary_primes_tested=sum(c["tested"] for c in cases))
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(record, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == record
    print(len(cases), record["distinct_vectors"], record["ordinary_primes_tested"], cases[:2])


if __name__ == "__main__":
    main()
