"""Cross-check the signed descent, small proofs, failure cases and two large schedules."""

from collections import Counter
from math import isqrt, prod
from pathlib import Path
import json
import sys

from flint import ctx, fmpz

from product import trace
from suffix import schedule, verify

HERE = Path(__file__).resolve().parent


def v2(n):
    return (n & -n).bit_length()-1


def independent_schedule(m, b):
    # Minimize over the number of steps instead of binary searching s.
    best = m//3 + 1
    length = 1
    while True:
        growth = (m + 6 + (2*length+1)*b + 3)//4
        if growth >= best:
            return None if best > m//3 else best
        width = 4*length+3
        numerator = (length+1)*m + length*(1+2*b) + b + 2
        best = min(best, max(growth, (numerator+width-1)//width))
        length += 1


def block(m, largest_k, sign, count):
    b = largest_k.bit_length()
    s, length = schedule(m, b)
    assert independent_schedule(m, b) == s
    h = 4*s-m
    first = h - 6 - b*(2*length+1)
    second = length*(h-1-2*b) - (m-3*s+b+2)
    assert min(first, second, m-3*s) >= 0
    # Exact check with the actual largest multiplier, using only small integers.
    assert 1 << h >= 64*largest_k**(2*length+1)
    right = 4*largest_k*(2*largest_k**2)**length
    assert 1 << (h*length - (m-3*s)) >= right
    updates = s-2 if sign == -1 else s-1
    return dict(m=m, sign=sign, multiplier_bits=b, candidates=count,
                s=s, h=h, descent_limit=length, safety_bits=[first, second],
                prefix=m-s, verifier_updates=updates)


def targets():
    minus = json.loads((HERE/"sieve.json").read_bytes())
    plus = json.loads((HERE.parent/"pool.json").read_bytes())
    design = plus["design"]
    assert minus["m"] % 6 == 0 and minus["stride"] == 6 and minus["k0"] % 6 == 5
    assert minus["surviving_cubes"] == 0
    assert design["a"] == 5**24 and design["m"] % 6 == 4
    riesel = block(minus["m"], minus["k0"]+6*(minus["count"]-1),
                   -1, minus["noncube_survivors"])
    proth = block(design["m"], design["a"]*(6*design["count"]-5),
                  1, plus["native"]["kept"])
    riesel["previous_updates"] = (2*(minus["m"]+31)+8)//7 - 2
    riesel["saved_updates"] = riesel["previous_updates"] - riesel["verifier_updates"]
    return dict(riesel=riesel, proth=proth)


def divisors():
    stats = Counter()
    for m in range(36, 109):
        for k in range(1, 16, 2):
            s = independent_schedule(m, k.bit_length())
            if s is None:
                continue
            assert schedule(m, k.bit_length()).order_bits == s
            base = 1 << s
            core = k << m
            cube_root = int(fmpz(core).root(3))
            for sign in (-1, 1):
                if sign == -1 and isqrt(core)**2 == core:
                    continue
                n = core+sign
                factors = fmpz(n).factor()
                assert prod(int(q)**e for q, e in factors) == n
                assert all(q.is_prime() for q, _ in factors)
                values = [1]
                for q, e in factors:
                    values = [d*int(q)**i for d in values for i in range(e+1)]
                found = sorted(d for d in values if 1 < d < n and d % base in (1, base-1))
                expected = []
                if cube_root**3 == core:
                    a = cube_root+sign
                    expected = [a, n//a]
                assert found == expected, (m, k, sign, found)
                stats["numbers"] += 1
                stats["proper_divisors"] += len(values)-2
                stats["cube_splits"] += bool(found)
    return dict(stats)


def replay():
    # Use the standard Lucas ladder and ordinary modular exponentiation for
    # the prefixes. The suffix verifier uses only scalar FLINT arithmetic.
    stats = Counter()
    for m in range(96, 513, 8):
        for sign, first in ((-1, 5), (1, 1)):
            for k in range(first, 128, 6):
                n = (k << m) + sign
                s, steps = schedule(m, k.bit_length())
                expected = bool(fmpz(n).is_prime())
                if sign == -1:
                    seed = trace(4, k << (m-s), n)
                else:
                    seed = pow(3, k << (m-s), n)
                assert verify(k, m, sign, seed, s) == expected
                assert verify(k, m, sign, (-seed) % n, s) == expected
                assert not verify(k, m, sign, 2 if sign == -1 else 1, s)
                stats["tested"] += 1
                stats["riesel_primes" if sign == -1 else "proth_primes"] += expected
                stats["max_descent"] = max(stats["max_descent"], steps)
                stats["max_bits"] = max(stats["max_bits"], n.bit_length())
                if expected:
                    try:
                        verify(k, m, sign, seed, s-1)
                    except ValueError:
                        stats["short_rejections"] += 1
                    else:
                        raise AssertionError("accepted an insufficient proof length")
    return dict(stats)


def synthetic():
    # Reverse the descent with B unconstrained. The late exits are realizable
    # before enforcing that B is a power of two.
    stats = Counter()
    for k in (1, 3, 5, 17):
        for sigma in (-1, 1):
            for depth in (1, 2, 3, 4, 7, 10):
                H = 1 << (6 + (2*depth+3)*k.bit_length())
                for endpoint in ("y", "z"):
                    if endpoint == "y":
                        t, x, y, epsilon = k*k, k, 0, -sigma
                    else:
                        t, x, y, epsilon = H*k, H*H*k, k, 1
                    for _ in range(depth):
                        y = t*x + sigma*y
                        x = (H*t//k)*y + sigma*x
                    B, rem = divmod(H*(t*x+sigma*y), k)
                    assert rem == 0 and B & (B-1)
                    v = sigma*x+B*t
                    assert (B*x+epsilon)*(B*v-sigma*epsilon) == k*B**4//H-sigma
                    prev = B//H
                    assert B % H == 0
                    T = H*t*t+2*sigma*k
                    u, unext = 0, 1
                    for i in range(depth+1):
                        A = k**(2*i+1)
                        assert k*x*x-H*t*x*y-sigma*H*y*y == -sigma*epsilon*A*t
                        if not y:
                            assert i == depth and endpoint == "y"
                            break
                        assert 5*y <= 3*t*x
                        z = sigma*(k*x-H*t*y)
                        w = sigma*(k*y-t*z)
                        assert x*z == H*y*y-epsilon*A*t
                        assert H*y*w == z*z+sigma*epsilon*k*A*t
                        assert k*k*prev == T*y-w
                        u, unext = unext, T*unext-k*k*u
                        assert k**(2*i+2)*(B//H) == y*unext-w*u
                        assert v2(unext) == v2(i+2)
                        stats["transitions"] += 1
                        if not z:
                            assert i == depth and endpoint == "z"
                            break
                        assert 0 < H*z < 2*k*k*x and 0 <= 5*w <= 3*t*z
                        prev, x, y = y, z, w
                    stats["reverse_paths"] += 1
    return dict(stats)


def local_root(q, s):
    # Certify exact order 2^s in the multiplicative group modulo a known prime.
    assert fmpz(q).is_prime() and v2(q-1) >= s
    base = 2
    while pow(base, (q-1)//2, q) != q-1:
        base += 1
    return pow(base, (q-1) >> s, q)


def exceptions():
    # These two composites reach the prime terminal value if a guard is dropped.
    results = []
    for sign in (-1, 1):
        if sign == -1:
            m, k = 480, 59**3
            a = 59 << 160
            q, r = a-1, a*a+a+1
            s = schedule(m, k.bit_length()).order_bits
            left = trace(4, 59 << (160-s), q)
            unit = local_root(r, s)
            right = (unit + pow(unit, -1, r)) % r
        else:
            m, k, s = 394, 65**4, 99
            a = 65 << 98
            q, r = 2*a*a-2*a+1, 2*a*a+2*a+1
            left, right = local_root(q, s), local_root(r, s)
        n = (k << m)+sign
        assert q*r == n and fmpz(q).is_prime() and fmpz(r).is_prime()
        seed = left + q*((right-left)*pow(q, -1, r) % r)
        if sign == -1:
            assert trace(seed, 1 << (s-2), n) == 0
            assert not verify(k, m, sign, seed, s)
        else:
            assert pow(seed, 1 << (s-1), n) == n-1
            try:
                verify(k, m, sign, seed, s)
            except ValueError:
                pass
            else:
                raise AssertionError("short certificate escaped guard")
        results.append(dict(k=k, m=m, sign=sign, s=s, seed=seed, factors=[q, r]))
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions and reserve --record for the first run")
    ctx.threads = 1
    report = dict(targets=targets(), exceptional=exceptions(), synthetic=synthetic(),
                  proofs=replay(), factorizations=divisors())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(report, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == report
    print({name: entry for name, entry in report.items() if name != "exceptional"})
