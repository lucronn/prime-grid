"""Replay reverse Lucas depth on full products, partial products and held-out factors."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from time import process_time
from zipfile import ZipFile

from flint import ctx, fmpz
from gmpy2 import powmod

from grid_census_conic import archive as cunningham
from grid_straight_check import primes_through
from orbit_product import archive as prize_pairs
from principal_mersenne import individual


LEVELS = range(4, 17)
OLD = Path(__file__).resolve().parents[2] / "cofactor/reuse/alternate/factors.zip"


def depth(q):
    """Largest h with q = ±1 modulo 2^h, for q odd and greater than one."""
    even = q-1 if q % 4 == 1 else q+1
    return (even & -even).bit_length()-1


def counts(depths):
    return [sum(d >= h for d in depths) for h in LEVELS]


def local_check(p, q):
    """Check the class rule by actually extending the fixed branch at this prime."""
    assert fmpz(p).is_prime() and fmpz(q).is_prime() and q.bit_length() < p
    assert pow(2, p, q) == 1
    x = pow(2, (p+1)//2, q)
    assert x*x % q == 2
    for h in LEVELS:
        argument = fmpz((2+x) % q)
        if argument.jacobi(q) != 1:
            assert pow(int(argument), (q-1)//2, q) == q-1 and h == depth(q)+1
            return h-1
        x = int(argument.sqrtmod(q))
        assert x*x % q == argument
    assert depth(q) >= 16
    return 16


def crt_witness(p, components, top):
    """Construct a full-modulus root at every claimed positive level."""
    m = (1 << p)-1
    assert prod(components) == m
    x = 1 << ((p+1)//2)
    for _ in range(4, top+1):
        residue = 0
        for q in components:
            y = int(fmpz((x+2) % q).sqrtmod(q))
            other = m//q
            residue += other*(pow(other, -1, q)*y % q)
        residue %= m
        assert (residue*residue-2) % m == x
        x = residue
    # A divisor outside both classes certifies failure at the next level.
    assert any(m % q == 0 and q % (2 << top) not in (1, (2 << top)-1)
               for q in components)


def table():
    complete, partial, first = {}, {}, {}
    primes = []
    for p, qs, unresolved in cunningham():
        prime = not unresolved and len(qs) == 1
        m = (1 << p)-1
        if prime:
            primes.append(p)
        else:
            assert qs and all(m % q == 0 for q in qs)
            top = min(map(depth, qs))
            if unresolved:
                partial[p] = top
            else:
                complete[p] = top
                first[p] = depth(min(qs))
                crt_witness(p, qs, top)
        # Prime-only Euler formula, evaluated modulo the whole input.
        x = 1 << ((p+1)//2)
        if p >= 5:
            assert fmpz(x+2).jacobi(m) == 1
        for _ in range(4, min(p, 16)+1):
            y = int(powmod(x+2, 1 << (p-2), m))
            assert ((y*y-2) % m == x) == prime
            if p == 23:
                assert 5334691**2 % m == x+2 and y == 2303473
                assert y*y % m == 996268
            if not prime:
                break
            x = y
    assert individual(primes) == primes and len(primes) == 14
    assert Counter(complete.values()) == {3: 162, 4: 29, 5: 7, 6: 3, 7: 2}
    assert Counter(partial.values()) == {3: 14, 4: 5, 6: 1, 9: 1}
    print("Complete, smallest divisor only, unresolved", len(complete), len(first), len(partial))
    print("Survivors", counts(complete.values()), counts(first.values()), counts(partial.values()))
    print("Full CRT steps", sum(d-3 for d in complete.values()),
          "deepest", [p for p, d in complete.items() if d == 7])
    print("All partial records passing order 16", {p:d for p, d in partial.items() if d >= 4})


def prize_controls():
    pairs = prize_pairs()
    assert sha256(json.dumps(pairs).encode()).hexdigest() == "3f565525b79b34bdc894c49769f0da4fefec517c7b5920b07da7d6dfc4a847e6"
    groups = defaultdict(list)
    checks = 0
    for p, q in pairs:
        top = local_check(p, q)
        checks += top-3
        # Check A^(2^(p-1)-1) = 1 by reducing the exponent modulo q-1.
        a = (2 + pow(2, (p+1)//2, q)) % q
        exponent = (pow(2, p-1, q-1)-1) % (q-1)
        euler = pow(a, exponent, q) == 1
        assert not euler or top >= 4
        groups[p].append((q, top, euler))
    print("Prize pairs, local steps", len(pairs), checks)
    for cutoff in (0, 76, 84):
        alive = {}
        euler_count = 0
        for p, factors in groups.items():
            selected = [(d, ok) for q, d, ok in factors if q.bit_length() > cutoff]
            if selected:
                alive[p] = min(d for d, ok in selected)
                euler_count += all(ok for d, ok in selected)
        print("Bits above, inputs, survivors, Euler unresolved",
              cutoff, len(alive), counts(alive.values()), euler_count)
        if cutoff == 0:
            assert counts(alive.values()) == [1411, 702, 327, 168, 88, 52, 22, 13, 7, 3, 1, 1, 0]
            print("Deepest cases", {p:groups[p] for p, d in alive.items() if d >= 13})
    multiple = [factors for factors in groups.values() if len(factors) > 1]
    print("Multiple published factors, smallest only, all", len(multiple),
          counts([min(fs)[1] for fs in multiple]),
          counts([min(d for q, d, ok in fs) for fs in multiple]))


def old_controls():
    """Decode the historical GIMPS entries strictly between 1499 and 10^6."""
    assert sha256(OLD.read_bytes()).hexdigest() == "6c1f758391026641cb66d30b34cc0b974b08179547cc5b35c8a3e8d0475e9f0f"
    primes = iter(primes_through(1_000_000))
    p = 0
    with ZipFile(OLD) as archive, archive.open("FACTORS.CMP") as stream:
        for raw in stream:
            line = raw.rstrip()
            if b"," in line:
                anchor, field = line.split(b",")
                stop = int(anchor)
                if stop > 1_000_000:
                    return
                assert not p or (stop > p and len(anchor) > 5)
                while p < stop:
                    p = next(primes)
                assert p == stop
            else:
                digit, field = line[:1], line[1:]
                assert not digit.islower()
                for _ in range(1+int(digit or b"0", 36)):
                    p = next(primes, None)
                    if p is None:
                        return
            if p > 1499:
                n = int(field or b"0")
                increment = 2 if n % 2 else (3 if p % 4 == 1 else 1)
                q = 2*p*(2*n+increment)+1
                assert q.bit_length() < p and pow(2, p, q) == 1
                yield p, q


def followup():
    old = dict(old_controls())
    high = {p:q for p, q in old.items() if depth(q) >= 16}
    assert len(old) == 56_291 and len(high) == 6
    assert all(local_check(p, q) == 16 for p, q in high.items())
    print("Historical, divisor survivors", len(old), counts([depth(q) for q in old.values()]))
    print("Historical through order 65536", high)
    # Additional PrimeNet report_factors divisors verified from scratch.
    additional = {48571: 166636221097, 54767: 3074071711, 218453: 3058343,
                  232591: 59116203102161, 741493: 18963935118698627070263}
    assert set(high)-set(additional) == {67631}
    for p, q in additional.items():
        assert q != high[p] and local_check(p, q) < 16
        print("Follow-up, original depth, additional depth", p, depth(high[p]), depth(q))
    assert depth(high[67631]) == 16


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    table()
    prize_controls()
    followup()
    from grid_census import checked_ms
    timing = checked_ms()
    days = (timing["p"]-1)*timing["checked_ms"]/86_400_000
    print("Benchmark p, ms, one checked root in days, 13 in days",
          timing["p"], timing["checked_ms"], days, 13*days)
    print("CPU seconds", process_time()-start)
