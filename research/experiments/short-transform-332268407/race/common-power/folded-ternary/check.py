"""Cross-check the ternary projection, reversal, and primitive test."""
from collections import Counter
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json
import sys

from flint import arb, ctx, fmpz

from project import Projection, project


def paths(word):
    x, y, z = 0, 1, 1
    for sign in word:
        x, y, z = 2*z, x + sign*y, x - 3*sign*y
    return x, y, z


def spheres():
    stats = Counter()
    for p in range(5, 20, 2):
        h = (p-3)//2
        radius = 1 << (p-1)
        seen = set()
        primitive = 0
        grouped = Counter()
        for tail in product((-1, 1), repeat=2*h):
            word = (1,) + tail
            x, y, z = paths(word)
            triple = abs(x), abs(y), abs(z)
            assert triple not in seen
            seen.add(triple)
            assert x*x + 3*y*y + z*z == radius**2
            assert x%4 == 2 and y%2 == 1 and abs(z)%6 == 3
            a, b, c = paths(word[::-1])
            g = gcd(x, y)
            assert c == z and gcd(a, b) == g
            grouped[abs(z), g] ^= 1
            primitive += (g == 1)
            stats["reversal_pairs_checked_per_word"] += 1
        # Independently enumerate points from two coordinates at small heights.
        if p <= 11:
            expected = set()
            for z in range(3, radius, 6):
                n = radius**2 - z*z
                for y in range(1, isqrt(n//3) + 1, 2):
                    x = isqrt(n-3*y*y)
                    if x*x + 3*y*y == n:
                        expected.add((x, y, z))
            assert seen == expected
            stats["direct_points"] += len(expected)
        for word in product((-1, 1), repeat=h):
            x, y, z = paths(word)
            t, w = abs(x+z), x-z
            a, b, c = paths(word + (1,) + word[::-1])
            assert radius+c == t*t and radius-c == w*w+6*y*y
            assert gcd(a, b) == t*gcd(w, y)
            grouped[abs(c), gcd(a, b)] ^= 1
            stats["palindromes"] += 1
        assert not any(grouped.values())
        assert primitive%2 == int(fmpz(2**p-1).is_prime())
        stats["spheres"] += 1
    return dict(stats)


def direct_counts():
    stats = Counter()
    collisions = {}
    for h in range(1, 17):
        p = 2*h + 3
        counts = Counter()
        prim = 0
        for word in product((-1, 1), repeat=h):
            x,y,z = paths(word)
            t = abs(x+z)
            counts[t] += 1
            prim += (t == 1 and gcd(x-z,y) == 1)
        prime = bool(fmpz(2**p-1).is_prime())
        assert prim%2 == prime
        assert (counts[1] % 2 or not prime)
        # Verify the identity by independent factorization of 2^p - t².
        for t in range(1, isqrt(2**p) + 1, 2):
            if t%3 == 0:
                assert counts[t] == 0
                continue
            number = 2**p-t*t
            divisors = 1
            for _, exponent in fmpz(number).factor():
                divisors *= exponent + 1
            assert counts[t]%2 == (divisors//2)%2
            stats["factorizations"] += 1
        for d in (2,4,8,16,32,64):
            tally = [0]*d
            index = {min(pow(5,i,4*d), -pow(5,i,4*d)%(4*d)): i for i in range(d)}
            for t,count in counts.items():
                tally[index[min(t%(4*d),-t%(4*d))]] ^= count%2
            if d <= h:
                assert not any(tally)
            else:
                row = project(h, d)
                assert tally == [(int(row["table"],16) >> (i%row["period"])) & 1
                                 for i in range(d)]
                if h == d-3 and p in (13,29):
                    collisions[p] = dict(prime=prime, parity_at_one=tally[0],
                                         table=row["table"], period=row["period"])
            stats["class_bits"] += d
        stats["half_words"] += 1 << h
    assert collisions[13]["table"] == collisions[29]["table"] == "0xc"
    assert collisions[13]["prime"] and not collisions[29]["prime"]
    return dict(stats), {str(k):v for k,v in collisions.items()}


def independent_cycle(row):
    """Iterate at one extra bit, with explicit character polynomials and no Krylov code."""
    gap = row["gap"]
    r = row["precision_bits"] + 1
    mod = 1 << r
    # Find all reachable states. Test denominators by trial multiplication.
    inverses = {x: pow(x,-1,mod) for x in range(1,mod,2)}
    assert all(x*z%mod == 1 for x,z in inverses.items())
    start = [(2, mod-3), (mod-2, mod-3)]
    states = set(start)
    for _ in range(r):
        for a,b in list(states):
            for s in (-1,1):
                inv = inverses[(1+s*a)%mod]
                states.add((2*s*b*inv%mod, (s*a-3)*inv%mod))
    cap = 256
    bits = cap + gap + r + 2
    order = 1 << (bits-1).bit_length()
    # Tabulate all discrete logs by walking the group.
    logs = {}
    for i in range(order):
        x = pow(5,i,4*order)
        logs[x] = logs[-x%(4*order)] = i
    def shifts(x):
        power = logs[x%(4*order)]
        return [1<<i for i in range(order.bit_length()) if power >> i & 1]
    def weight(value, positions):
        for shift in positions:
            value ^= value << shift
        return value & ((1<<bits)-1)
    edges = {}
    values = {}
    for a,b in states:
        edges[a,b] = []
        values[a,b] = weight(1, shifts(a+b))
        for s in (-1,1):
            inv = inverses[(1+s*a)%mod]
            child = (2*s*b*inv%mod, (s*a-3)*inv%mod)
            edges[a,b].append((child, shifts(1+s*a)))
    def step():
        answer = {}
        for state,branches in edges.items():
            v = 0
            for child,positions in branches:
                v ^= weight(values[child], positions)
            assert v%2 == 0
            answer[state] = v >> 1
        return answer
    # Test all congruence levels on the difference of two full functions.
    def matches(old):
        differences = {s: old[s]^values[s] for s in states}
        if any(x % (1<<gap) for x in differences.values()):
            return False
        for level in range(2,r):
            mask = (1<<level)-1
            prior = {}
            for (a,b),x in differences.items():
                key = a&mask,b&mask
                value = x % (1 << (gap+level-1))
                if prior.setdefault(key,value) != value:
                    return False
        return True
    results = []
    previous = None
    for n in range(cap+1):
        results.append(((values[start[0]]^values[start[1]])>>1) % (1<<gap))
        if n and n & (n-1) == 0:
            if previous and matches(previous):
                period = n//2
                k = period + (row["height"]-1)%period
                assert results[k] == int(row["normalized"],16)
                return dict(p=row["p"], states=len(states), matched_steps=[period,n])
            previous = values
        values = step()
    raise ArithmeticError("no period found")


def main():
    ctx.prec = 160
    ctx.threads = 1
    op = Projection(1)
    assert [op.run(h) for h in (1,2,3)] == [(1,10)]*3
    rows = json.loads(Path(__file__).with_name("project.json").read_bytes())
    cycles = [independent_cycle(row) for row in rows]
    digits = []
    for row in rows:
        p = row["p"]
        assert row["exponent_prime"] == bool(fmpz(p).is_prime())
        log = arb(p)*arb(2).log()/arb(10).log()
        lower = int((log-arb("0.001")).floor().unique_fmpz()) + 1
        upper = int(log.floor().unique_fmpz()) + 1
        assert lower == upper > 100_000_000
        digits.append(upper)
    p, q = 536_870_717, 4_294_965_737
    assert int(rows[-1]["table"],16) & 1 and rows[-1]["p"] == p
    assert pow(2,p,q) == 1 and q.bit_length() < p and fmpz(q).is_prime()
    controls, collisions = direct_counts()
    result = dict(sphere=spheres(), direct=controls, collision=collisions, cycles=cycles,
                  digits=digits, odd_target_class_with_factor=dict(p=p, factor=q))
    path = Path(__file__).with_name("check.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result)


if __name__ == "__main__":
    main()
