"""Single-sum aggregate alternatives after a public sieve. No physical input."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, factorial, isqrt, prod

from flint import fmpz

from prime_norm_prefix import L, LOSS, rates
from prime_norm_split import H, K_LOG, ROUNDING, Y, log_up, trial
from probe import HI, LO, exp_upper


SIZES = (2_676_000, 1_338_000, 1_338_000)
TOTAL = sum(SIZES)
ALL = F("15.72")
SPLIT = F("7.90")
CHAINS = {61: (2, 3, 6, 12, 15, 30, 60),
          53: (2, 3, 6, 12, 13, 26, 52),
          37: (2, 4, 8, 9, 18, 36)}
CAPS = (L, L//2, L//2)
PAIR = F(".0790194197")


def base_floor():
    union = 1-prod(1-n*F(".2811038975")/L+comb(n, 2)*PAIR/L**2 for n in SIZES)
    return union, union-F(".000020731")-LOSS


def coverage(n, harmonic):
    """Both possible sizes of the smaller product, retaining ties in cardinality."""
    j = n//2
    mass = sum(harmonic**a/factorial(a) for a in (j, n-j))
    return mass/comb(n, j)


def margins():
    assert H == 2*K_LOG and 2*80_000_000+128+100 < K_LOG+400
    log_ratio = log_up(F(K_LOG, 25))
    eta = 1/(2*(25*LO)**2)
    assert log_ratio+2*eta/(1-eta) < ALL
    assert log_ratio/2+F(".11")*(3*25*HI+4)/isqrt(Y) < SPLIT
    union, base = base_floor()
    high = F(1, 2**64)+F(3, 2*Y**2)+ROUNDING
    cube = F(1, 2*Y**2)+ROUNDING
    density = 31*exp_upper((SPLIT+F(1, Y))/16)**16*(1+ROUNDING)/(80_000_000*LO)
    charges = {
        61: (coverage(56, ALL), 0),
        53: (coverage(53, ALL), coverage(36, ALL)/Y),
        37: (coverage(37, SPLIT), density/Y),
    }
    print("prime union, pre-marker net, square and cube tails", float(union), float(base),
          float(TOTAL*high), float(TOTAL*cube))
    for q, (regular, squared) in charges.items():
        assert fmpz(q).is_prime()
        assert next(j for j in range(1, q) if pow(2, j, q) == 1) == q-1
        square_exponent = next(a for a in range(q-1) if 3*pow(2, a, q) % q == 2)
        assert square_exponent == {61: 55, 53: 36, 37: 11}[q]
        visited = {1}
        for power in CHAINS[q]:
            assert any(power-i in visited for i in visited)
            visited.add(power)
        assert q-1 in visited
        extra = TOTAL*(regular+squared+high+ROUNDING)
        net = base-extra
        assert net > F(".502")
        print("q, regular, single square, total extra, net", q, float(TOTAL*regular),
              float(TOTAL*squared), float(extra), float(net))
    print("ternary net", float(base-TOTAL*cube))
    assert base-TOTAL*cube > F(".50394")
    print("slots, min visits exponent, average seconds per raw slot", TOTAL, K_LOG-15,
          *((t-246710)/TOTAL for t in (16_205_116, 17_728_234)))


def indicator(value, q):
    return (1-pow(value-1, q-1, q)) % q


def small_divisors(n):
    for d in range(1, isqrt(n)+1):
        if n % d == 0:
            yield d
            if d*d < n:
                yield n//d


def census():
    stats = Counter()
    for n in range(31, 2**18, 96):
        parts = trial(n)
        prime = bool(fmpz(n).is_prime())
        assert prime == (list(parts.items()) == [(n, 1)])
        divisors = list(small_divisors(n))
        count = len(divisors)//2
        assert count == sum(d % 4 == 1 for d in divisors)
        assert count == sum(d*d < n for d in divisors)
        assert 2*count == prod(e+1 for e in parts.values())
        signed = sum(1 if d % 3 == 1 else -1 for d in divisors)//2
        assert 2*signed == prod(e+1 if p % 3 == 1 else int(e % 2 == 0)
                                for p, e in parts.items())
        for q in CHAINS:
            score = signed if q == 37 else count
            bit = indicator(score, q)
            assert bit == (score % q == 1)
            assert not prime or bit
            stats[f"extras mod {q}"] += bit and not prime
        triples = [(a, b, n//(a*b)) for a in divisors for b in small_divisors(n//a)]
        same = sum(a == b == c for a, b, c in triples)
        orbit = sum((a, b, c) < min((b, c, a), (c, a, b)) for a, b, c in triples)
        assert 3*orbit+same == len(triples) == prod(comb(e+2, 2) for e in parts.values())
        assert same == all(e % 3 == 0 for e in parts.values())
        if max(parts.values()) <= 2:
            assert orbit % 3 == prime
        fourth = prod(comb(e+3, 3) for e in parts.values())//4
        if not any(e >= 2 for e in parts.values()):
            assert fourth % 4 == prime == count**2 % 4
        stats["labels"] += 1
        stats["primes"] += prime
        stats["triples"] += len(triples)
        stats["cubes"] += same
        stats["ternary extras"] += bool(orbit % 3 and not prime)
        stats["fourth extras"] += bool(fourth % 4 and not prime)
        stats["squared extras"] += bool(count**2 % 4 and not prime)
    for q in CHAINS:
        assert indicator(1, q)+indicator(1, q) != indicator(2, q)
        assert not any(indicator(2**(r-1), q) for r in range(2, q))
        assert indicator(2**(q-1), q)
        a = {61: 55, 53: 36, 37: 11}[q]
        assert indicator(3*2**(a-1), q)
        assert not any(indicator(3*2**(r-1), q) for r in range(1, a))
        assert indicator((2*q+2)//2, q)  # A single exponent 2q+1.
    print("census", dict(stats))


def complements():
    stats = Counter()
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    for size in range(2, 10):
        for selected in combinations(primes, size):
            n = prod(selected)
            j = size//2
            first = list(combinations(selected, j))
            second = [tuple(p for p in selected if p not in group) for group in first]
            good = [prod(group)**2 <= n for group in first]
            others = [prod(group)**2 <= n for group in second]
            assert all(a != b for a, b in zip(good, others))
            assert len(first) == comb(size, j)
            if size % 2:
                assert sum(good)+sum(others) == len(first)
                stats["other size needed"] += sum(good) < len(first)
            else:
                assert 2*sum(good) == len(first)
            assert all((41**2*prod(group))**2 <= 41**4*n
                       for group, ok in zip(first, good) if ok)
            stats["partitions"] += len(first)
    assert stats["other size needed"]
    print("complementary coverage", dict(stats))


def descent():
    stats = Counter()
    for size in range(1, 9):
        for word in product(range(3), repeat=size):
            # 0 deleted, 1 empty survivor, 2 true prime.
            total = word.count(2)
            kept = [i for i, t in enumerate(word) if t]
            while len(kept) > 1:
                cut = len(kept)//2
                left = word[kept[0]:kept[cut-1]+1].count(2)
                kept = kept[:cut] if left % 3 else kept[cut:]
            found = bool(kept) and word[kept[0]] == 2
            assert found or total % 3 == 0
            assert int(total % 3 != 0) >= total-comb(total, 2)
            stats["words"] += 1
            stats["nonempty zero"] += total != 0 and total % 3 == 0
            stats["rescued"] += bool(total and total % 3 == 0 and found)
    print("survivor descent", dict(stats))


def hybrid():
    _, base = base_floor()
    base -= TOTAL*(rates()[3]/L+F(1, 2*Y**2)+ROUNDING)
    best = {}
    protected = {}
    for block, fraction in product((512, 1024, 2048), map(F, (".35", ".40", ".45"))):
        mean = block*F(".251")
        threshold = int(block*fraction)+1
        h = threshold-int(mean)
        assert 32*h+100 < K_LOG+400 and 0 < h <= threshold
        tails = sum(ceil(F(n, block)) for n in SIZES)
        tails *= (1+ROUNDING)*mean**h/(factorial(h)*comb(threshold, h))
        costs = {}
        for depth in range(5, 22):
            close = 0
            diameters = []
            for n, cap in zip(SIZES, CAPS):
                width = cap//2**depth
                if width <= 1:
                    diameters.append(0)
                    continue
                largest = int((width+2*fraction*(block-1))/(1-fraction))-1
                assert 0 < largest < n and width*2**depth == cap
                close += n*largest-comb(largest+1, 2)
                diameters.append(largest)
            pair_cost = PAIR*close/L**2
            costs[depth] = pair_cost
            result = base-tails-pair_cost
            if depth <= 10 and (depth not in best or result > best[depth][0]):
                best[depth] = result, block, fraction, h, diameters, tails, pair_cost
        for depth in range(4, 9):
            penalty = sum(costs[j]/2**(j-depth) for j in range(depth+1, 22))
            result = base-tails-penalty
            if depth not in protected or result > protected[depth][0]:
                protected[depth] = result, block, fraction, h, tails, penalty
    for depth, (result, b, fraction, h, diameters, tails, pairs) in best.items():
        print("depth, block, cap, moment, diameters, tail, pair, net", depth, b, float(fraction),
              h, diameters, float(tails), float(pairs), float(result))
    print("first depths", [min(d for d, row in best.items() if row[0] > goal)
                           for goal in (F(".5"), F(".502"))])
    for depth, (result, b, fraction, h, tails, pairs) in protected.items():
        print("oriented", depth, b, float(fraction), h, float(tails), float(pairs), float(result))


def hybrid_checks():
    stats = Counter()
    for size in range(1, 9):
        for word in product(range(3), repeat=size):
            kept = [i for i, t in enumerate(word) if t]
            total = word.count(2)
            groups = [kept]
            for depth in range(4):
                same = sum(comb(sum(word[i] == 2 for i in cell), 2) for cell in groups)
                current = kept
                level = 0
                while len(current) > 1:
                    cut = len(current)//2
                    left = word[current[0]:current[cut-1]+1].count(2)
                    ring = 3 if level < depth else 2
                    current = current[:cut] if left % ring else current[cut:]
                    level += 1
                found = int(bool(current) and word[current[0]] == 2)
                # Last row, or tested row with either endpoint of 0 <= s <= 2/3.
                for tested, suffix in ((False, 0), (True, 0), (True, 2)):
                    win = suffix if tested and total % 3 == 0 else 3*found
                    bound = suffix+(3-suffix)*(total-comb(total, 2))
                    assert win >= bound-3*same
                    stats["cell needed"] += win < bound
                    stats["checks"] += 1
                next_groups = []
                for cell in groups:
                    if len(cell) < 2:
                        next_groups.append(cell)
                        continue
                    stats["holes"] += cell[-1]-cell[0]+1 > len(cell)
                    cut = len(cell)//2
                    next_groups.extend((cell[:cut], cell[cut:]))
                groups = next_groups
    assert stats["cell needed"] and stats["holes"]
    # Two aligned blocks of four, at most one deletion per block.
    for mask in product((0, 1), repeat=8):
        if max(sum(mask[:4]), sum(mask[4:])) > 1:
            continue
        kept = [i for i, deleted in enumerate(mask) if not deleted]
        for a, b in combinations(range(len(kept)), 2):
            assert 3*(kept[b]-kept[a]+1) <= 4*(b-a+1)+6
            stats["distances"] += 1
    print("hybrid controls", dict(stats))


def orientations():
    stats = Counter()
    for n in range(2, 17):
        height = (n-1).bit_length()
        for a, b in combinations(range(n), 2):
            lo, hi, shared = 0, n, 0
            while True:
                middle = (lo+hi)//2
                if a < middle <= b:
                    break
                if b < middle:
                    hi = middle
                else:
                    lo = middle
                shared += 1
            missed = 0
            for choices in product((False, True), repeat=height):
                lo, hi = 0, n
                for right in choices:
                    if hi-lo == 1:
                        break
                    middle = (lo+hi)//2
                    start, end = (middle, hi) if right else (lo, middle)
                    odd = (start <= a < end) != (start <= b < end)
                    if odd == right:
                        lo = middle
                    else:
                        hi = middle
                missed += lo not in (a, b)
                stats["paths"] += 1
            assert missed == 2**height-2**(height-shared)
            stats["pairs"] += 1
            stats["separated"] += shared == 0
    print("oriented parity", dict(stats))


if __name__ == "__main__":
    margins()
    census()
    complements()
    descent()
    hybrid()
    hybrid_checks()
    orientations()

