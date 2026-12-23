"""Check the slotwise periodic-weight obstruction and its finite margins."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm, prod

from flint import fmpz

from prime_norm_wheel import designs, forbidden
from structure import primes_through


def class_patterns():
    stats = Counter()
    small = [p for p in primes_through(997) if p > 3]
    for period in range(1, 25):
        group = [x for x in range(period) if gcd(x, period) == 1]
        samples = {x: [p for p in small if p % period == x][:2] for x in group}
        assert all(len(v) == 2 for v in samples.values())
        for x, y in product(group, repeat=2):
            z = x*y % period
            assert {x*t % period for t in group} == set(group)
            keys = sorted({x, y, z})
            for bits in product((0, 1), repeat=len(keys)):
                bad = dict(zip(keys, bits))
                all_good = not (bad[x] or bad[y] or bad[z])
                assert all_good >= 1-bad[x]-bad[y]-bad[z]
                stats["patterns"] += 1
        if len(group) > 4:
            continue
        modulus = lcm(96, period)
        cases = []
        for x, y in product(group, repeat=2):
            for factors in ((samples[x][0],), (samples[x][0], samples[y][1])):
                d = prod(factors)
                q = 31*pow(d, -1, modulus) % modulus
                while q <= 997 or not fmpz(q).is_prime():
                    q += modulus
                assert d*q % modulus == 31
                primes = factors+(q,)
                residues = [prod(part) % period for k in range(len(primes)+1)
                            for part in combinations(primes, k)]
                cases.append((x, y, len(primes), residues))
        for values in product(range(4), repeat=len(group)):
            w = dict(zip(group, values))
            g = {x: (w[x]+w[31*pow(x, -1, period) % period]) % 4 for x in group}
            base = 1-g[1 % period]
            for x, y, size, residues in cases:
                direct = base+sum(w[r] for r in residues)
                predicted = 1+g[x]
                if size == 3:
                    predicted += g[y]+g[x*y % period]
                    if g[x] == g[y] == g[x*y % period] == 3:
                        assert direct % 4 == 2
                        stats["forced triples"] += 1
                assert direct % 4 == predicted % 4
                stats["scores"] += 1
    for side in (-1, 1):
        # Eighths of a unit. A fixed tie direction includes just one boundary.
        accepted = set(range(-4, 4)) if side == 1 else set(range(-3, 5))
        for errors in product(accepted, repeat=3):
            raw = -16+sum(errors)
            assert all(raw+shift not in accepted for shift in (-32, 0, 32))
            stats["tie controls"] += 1
    assert round(F(1, 2)) == round(F(-1, 2)) == 0
    assert stats["forced triples"]
    print("unit class controls", dict(stats))


def clipped_pairs():
    small = tuple(p for p in primes_through(59) if p > 11)
    multipliers = small+tuple(a*b for a, b in combinations(small, 2))

    @lru_cache(maxsize=4096)
    def match(n):
        return next((d for d in multipliers if n > 59*d and n % d == 0
                     and fmpz(n//d).is_prime()), 0)

    stats = Counter()
    for wheel, origin, stride, guards, _ in designs():
        if guards != (5, 11) or wheel > 440:
            continue
        m = 96*wheel
        for length, slopes in ((31, 19), (63, 38)):
            raw = Counter()
            pairs = Counter()
            for t in range(slopes):
                step = stride+7*m*t
                restrictions = list(forbidden(origin, step, wheel, guards))
                stats["duplicates"] += sum(r == s for p, r, s in restrictions)
                stats["conflicts"] += sum(r != s for p, r, s in restrictions)
                for a in range(length):
                    anchor = origin+m*a
                    legal = all(a % p not in (r, s) for p, r, s in restrictions)
                    exact = all((anchor+g*step) % (p*p) and (anchor+(step+3-g)*step) % (p*p)
                                for g, p in enumerate(guards, 2))
                    assert legal == exact
                    if not legal:
                        continue
                    hits = [match(anchor+i*step) for i in range(2)]
                    raw["accepted"] += 1
                    raw["single"] += sum(bool(d) for d in hits)
                    raw["pair"] += 2*int(all(hits))
                    if all(hits) and gcd(*hits) > 1:
                        stats["shared prime"] += 1
            for i in (0, 1):
                j = 1-i
                for z in range(length+7*i*(slopes-1)):
                    first = origin+i*stride+m*z
                    if not match(first):
                        continue
                    for t in range(slopes):
                        a = z-7*i*t
                        step = stride+7*m*t
                        second = first+(j-i)*step
                        if not 0 <= a < length:
                            stats["omitted cut"] += bool(match(second))
                            continue
                        anchor = origin+m*a
                        assert first == anchor+i*step and second == anchor+j*step
                        if all((anchor+g*step) % (p*p) and (anchor+(step+3-g)*step) % (p*p)
                               for g, p in enumerate(guards, 2)):
                            pairs["single"] += 1
                            pairs["pair"] += bool(match(second))
            assert pairs["single"] == raw["single"] and pairs["pair"] == raw["pair"]
            stats.update(raw)
            stats["panels"] += 1
    assert all(stats[key] for key in ("duplicates", "conflicts", "omitted cut", "shared prime"))
    print("guarded moments", dict(stats))


def physical():
    # Atanh series lower for log(280/164), then the two endpoints and integral.
    x = F(280-164, 280+164)
    main = 2*(x+x**3/3+x**5/5)
    minimum = main-4*(164*F(".694")+2)/2**18
    s = F(".53")
    assert minimum > s
    assert min(s/3, s*s/2)-F(1, 2**164) > F(".14")
    assert F(".14")+F(1, 2**164) < F(".141")
    h = 332192840
    lower_mu = F((2**21-1)*2084512095583978506, 2**56*h)/F(".693147181")
    upper_mu = F((2**21-1)*2084512095586322913, 2**56*(h-588))/F(".69314718")
    assert lower_mu > F(".26347") and upper_mu < F(".26350")
    lower = F(".78")*F(".14")*F(".26347")-F(1, 2**47)
    pair = (F(".141")**2*F(".26350")**2/2+F(1, 2**13)+F(1, 2**60))/F(".803")
    assert 21+22+310-400 == -47 and 42+310-365 == -13
    assert lower-pair > F(".02775")
    print("harmonic lower, first lower, pair upper, error probability",
          *map(float, (minimum, lower, pair, lower-pair)))


if __name__ == "__main__":
    physical()
    class_patterns()
    clipped_pairs()
