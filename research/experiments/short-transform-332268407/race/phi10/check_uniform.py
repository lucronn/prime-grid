"""Independent controls for the uniform obstruction proof and order verifier."""

from array import array
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

from flint import arb, ctx, fmpz

from descent import lucas, prime_factors, recurrence
from uniform import M, full_order, order_product, prime_support, verify_tenth

HERE = Path(__file__).resolve().parent


def valuation(x, p):
    assert x
    count = 0
    while x % p == 0:
        count += 1
        x //= p
    return count


def derivatives():
    # Dual numbers for W_j at each of the two specializations.
    count = 0
    for t in (0, -1):
        left, right = 0, -t
        a, b = 0, -1
        for j in range(2, 253):
            left, right, a, b = right, 1-right-left, b, -(2*t+1)*right-b-a
            if j % 3 == 0:
                assert right == 0 and b == -(j//3)
            elif j % 3 == (1 if t == 0 else 2):
                delta = 1 if t == 0 else -1
                assert right == 0 and b == (j-delta)//3 - delta
            else:
                assert right == 1
            count += 1
    return count


def recurrence_checks():
    counts = Counter()
    for t in range(-80, 80):
        if t in (0, -1):
            continue
        k = t*t+t+1
        u = recurrence(t, 168)
        l, _ = lucas(k, 168)
        factors = [p for p in set(prime_factors(k)) if p != 3]
        for j in range(2, 169):
            assert abs(u[j]) >= abs(t)*(k-1)**(j-1)
            if j % 3 == 0:
                assert u[j] % (t*(t+1)) == 0
                if j % 2:
                    expected = valuation(k-1, 2)
                    assert u[j] == (l[j//2+1]-l[j//2])*(u[j//2+1]+u[j//2])
                else:
                    expected = valuation(k*k-1, 2) + valuation(j//6, 2)
                    assert u[j] == l[j//2]*(u[j//2+1]-u[j//2-1])
                assert valuation(u[j], 2) == expected
                counts["triple"] += 1
            if j % 4 == 0:
                assert u[j] % k == 0
                for p in factors:
                    assert p % 3 == 1
                    assert valuation(u[j], p) == valuation(k, p) + valuation(j//4, p)
                    counts["fourth_power_valuations"] += 1
            if j % 3 and j % 4:
                delta = 1 if j % 3 == 1 else -1
                z = t + (1-delta)//2
                c = (j-delta)//3 - delta
                w = (-1)**j*u[j]
                assert w % z == 0 and (w//z-c) % z == 0
                if w % 2 == 0:
                    assert z % 2 == 0
                    assert valuation(w, 2) == valuation(z, 2) + int(j % 2 == 0)
                    counts["linear"] += 1
    exceptional = {t: recurrence(t, 28)[28] % 8
                   for t in range(1, 9) if (t*t+t+1) % 8 == 7}
    assert exceptional == {2: 4, 5: 7}
    return dict(counts, j28_remainders=list(exceptional.values()))


def order_controls():
    # Explicitly enumerate the order at every prime of each small modulus.
    tests = hits = 0
    for x in range(2, 202, 2):
        support = sorted(set(prime_factors(x)))
        n = x**4-x**3+x*x-x+1
        factors = set(prime_factors(n))
        for a in range(2, 18):
            z = pow(a, (n-1)//x, n)
            direct = True
            for q in factors:
                v = 1
                for j in range(1, x+1):
                    v = v*z % q
                    if v == 1:
                        break
                if v != 1 or j != x:
                    direct = False
                    break
            assert full_order(z, fmpz(n), x, support) == direct
            tests += 1
            hits += direct
    # The raw order condition can hold at a composite outside the theorem.
    assert full_order(32, fmpz(205), 4, (2,))
    # An order-four witness modulo 5 can fail the stronger check modulo 25.
    assert pow(2, 2, 5) == 4 and not full_order(2, fmpz(25), 4, (2,))
    assert prime_support(6) == (2, 3)
    for b in (0, 1, 3, 1 << 84):
        try:
            prime_support(b)
        except ValueError:
            continue
        raise AssertionError("invalid base accepted")

    # Exercise the certificate generation and verification on smaller analogues.
    cases = []
    total = primes = 0
    for power in (2, 4, 8, 16):
        for b in range(2, 180, 2):
            if b % 3 == 0:
                continue
            support = prime_support(b)
            x = b**power
            n = x**4-x**3+x*x-x+1
            is_prime = bool(fmpz(n).is_prime())
            total += 1
            found = False
            for a in range(2, 100 if is_prime else 5):
                w = pow(a, (n-1)//x, n)
                if full_order(w, fmpz(n), x, support):
                    assert pow(w, x, n) == 1
                    assert all(gcd(pow(w, x//p, n)-1, n) == 1 for p in support)
                    found = True
                    break
            assert found == is_prime
            if found:
                primes += 1
                if b**2 < 64 * (b//(b & -b))**5:
                    cases.append(dict(base=b, power=power, bits=n.bit_length(), seed=a))
    assert cases and hits
    return dict(direct_checks=tests, direct_order_hits=hits, smaller_powers=total,
                smaller_primes=primes, example=max(cases, key=lambda row: row["bits"]))


def extended_controls():
    # Explicitly check every residue used in the 3|k branch.
    for modulus, g, e, expected in ((8, 3, 1, {1: 3, 6: 4}),
                                     (8, 1, 7, {2: 4, 5: 7}),
                                     (32, 3, 7, {11: 5, 20: 16})):
        roots = {t for t in range(modulus) if ((t*t+t+1)*e-g) % modulus == 0}
        assert roots == set(expected)
        for t in roots:
            w = [(-1)**i * x % modulus for i, x in enumerate(recurrence(t, 28))]
            assert w[4*e] == expected[t]
            if e == 1:
                assert w[:2] == w[6:8] and {w[4], w[8]} == {3, 4}
    assert 7**(16*15) > 272**15 * 2**544
    assert 2**(544+22) < 10**(16*11) and 9**16 > 4*8**16
    assert 62*9 > 544 and 24*23 > 544

    for b, m in ((16, 8), (24, 16), (0, 16), (1 << 34, 16), (1 << 84, M)):
        try:
            verify_tenth(b, 2, power=m)
        except ValueError:
            continue
        raise AssertionError("accepted a case beyond the proof bounds")

    # A product can be nonzero yet a nonunit outside the proved family.
    # Here 19 has order 6 modulo 7 and order 2 modulo 5.
    assert order_product(19, fmpz(35), 6, (2, 3)) == 20
    assert not full_order(19, fmpz(35), 6, (2, 3))
    hits = retries = 0
    for b in (1488, 12624, 31776, 33888, 35328):
        assert b % 48 == 0
        x = fmpz(b)**16
        n = x*(x-1)*(x*x+1)+1
        assert n.is_prime()
        for seed in (11, 23):
            w = pow(fmpz(seed), (n-1)//x, n)
            good = verify_tenth(b, w, power=16)
            assert good == full_order(w, n, x, prime_support(b))
            if good:
                hits += 1
                retries += seed != 11
                break
    assert (hits, retries) == (5, 2)
    print("Reduced prime certificates with 3 dividing B, retries", hits, retries)


def population():
    report = json.loads((HERE / "paired/summary.json").read_bytes())["result"]
    axes = report["axes"]
    assert report["m"] == M and sorted(set(axes)) == axes
    supports = [prime_support(b) for b in axes]
    assert len({p for s in supports for p in s if p != 2}) == len(axes)
    assert all(len(s) == 2 for s in supports)
    first, last = prod(axes[:4]), prod(axes[-4:])
    assert last < 1 << 84 and first > 1 << 79
    entry = report["results"]["10"]
    data = decompress((HERE / "paired/phi10.u32le.gz").read_bytes())
    assert sha256(data).hexdigest() == entry["sha256"]
    ledger = array("I", data)
    assert ledger.itemsize == 4 and len(ledger) == report["per_form"]
    available = ledger.count(0)
    assert available == entry["unresolved"]
    previous = json.loads((HERE / "criteria.json").read_bytes())["counts"]
    # Check the exponent lengths from exact integer log enclosures.
    # log2((X-1)(X^2+1)) differs from 3 log2(X) by less than 4/X.
    schedules = []
    for b in (first, last):
        radical = prod(prime_support(b))
        logx = M*arb(b).log()/arb(2).log()
        margin = arb(0, arb(2)**-100)
        generation = (3*logx+margin).floor().unique_fmpz()
        verification = (logx-arb(radical).log()/arb(2).log()).floor().unique_fmpz()
        digits = (4*logx*arb(2).log()/arb(10).log()+margin).floor().unique_fmpz()
        schedules.append(dict(base=b, digits=int(digits)+1,
                              prefix_squares=int(generation),
                              certificate_squares=int(verification), radical=radical))
    return dict(bases=len(ledger), survivors=available, previous=previous["current_unresolved"],
                added=available-previous["current_unresolved"], endpoints=schedules)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("use assertions, --record for first run only")
    ctx.prec = 200
    ctx.threads = 1
    extended_controls()
    result = dict(derivatives=derivatives(), recurrence=recurrence_checks(),
                  order=order_controls(), coverage=population())
    record = HERE / "uniform.json"
    if sys.argv[1:]:
        with record.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(record.read_bytes()) == result
    print(result)


if __name__ == "__main__":
    main()
