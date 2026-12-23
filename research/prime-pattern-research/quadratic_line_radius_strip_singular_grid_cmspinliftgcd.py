"""One-norm squarefree counts, inherited child overlaps and finite square dilations."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspindivstrip import chi
from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels, spin
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors
from quadratic_line_radius_strip_singular_grid_cmspinwordlift import cycle


@cache
def free(n):
    return all(e == 1 for p, e in factors(n))


def kernel(n):
    return prod(p for p, e in factors(n) if e % 2)


def toggle(n, p):
    return n//p if n % p == 0 else n*p


def oriented_squarefree(d, pivot):
    side = prod(p for p, e in factors(d))
    return side if side % 8 == 1 else toggle(side, pivot)


@cache
def unrestricted(n, depth):
    if not depth:
        return 1
    total = 0
    a = 1
    while (power := a**(1 << depth)) <= n:
        if n % power == 0:
            total += unrestricted(n//power, depth-1)
        a += 1
    return total


def local(n, depth):
    period = 2 << depth
    return all(e % period < 2 for p, e in factors(n))


@cache
def allocations(exponent, depth):
    if not depth:
        return 1
    return sum(allocations(exponent-used, depth-1)
               for used in range(0, exponent+1, 1 << depth))


def multiplicity(n, depth):
    return prod(allocations(e, depth) for p, e in factors(n))


def tuple_check():
    for n in range(1, 4097):
        for depth in range(5):
            value = unrestricted(n, depth)
            assert value == multiplicity(n, depth) and value % 2 == local(n, depth)
    print("Direct tuple comparisons", 4096*5)


def check(k, stats):
    height = 2*k+3
    power = 1 << height
    signed = defaultdict(list)
    for d, e, w in cycle(2 << k)[1]:
        if w % 4 == 1:
            assert d % 8 == 1 and e % 8 == 7 and d*e+w*w == power
            signed[w].append((d, e))
    target, contents = Counter(), Counter()
    for row in product((-1, 1), repeat=k):
        a, w, b = spin(row, False)
        c = gcd(a, b)
        target[w] += c == 1
        for depth in range(4):
            contents[w, depth] += unrestricted(c*c, depth)
        stats["words"] += 1
    for w, n in raw_labels(2*k+1):
        pairs = signed.pop(w)
        assert len(pairs) == len({d for d, e in pairs}) == len(divisors(n))//2
        selected = n % 5 in (2, 3)
        pivot = next(p for p, exponent in factors(n) if p % 8 == 7 and exponent % 2)
        coprime = {d for d, e in pairs if gcd(d, e) == 1}
        first = {d for d, e in pairs if free(d)}
        second = {e for d, e in pairs if free(e)}
        assert {oriented_squarefree(d, pivot) for d in coprime} == first
        assert {kernel(n//d) for d in first} == second
        assert len(first) == len(second) == len(coprime) == 1 << (len(factors(n))-1)
        truth = target[w] % 2
        assert truth == selected*(len(coprime) % 2)
        stats["labels"] += 1
        stats["dropped five"] += truth != len(first) % 2
        if not selected:
            continue
        assert sum(chi(d) for d in first) == sum(chi(e) for e in second) == target[w]
        stats["integer labels"] += 1
        inherited = signed_inherited = 0
        for d, e in pairs:
            a_branch = e > d+2*w
            assert a_branch == ((d+w)**2 < power)
            assert (not a_branch) == ((e-w)**2 < power)
            if a_branch:
                old = d, (e-d-2*w)//4, (w+d)//2
                inherited += free(d)
                signed_inherited += chi(d)*free(d)
            else:
                old = (d-e+2*w)//4, e, (w-e)//2
                inherited += free(e)
                signed_inherited += chi(e)*free(e)
            a, b, s = old
            assert a % 8 == 1 and b % 8 == 7 and s % 2 and a*b+s*s == power//4
            stats["A" if a_branch else "B"] += 1
        extra = signed_extra = 0
        for d in first:
            e = kernel(n//d)
            q = isqrt(n//(d*e))
            assert d*e*q*q == n
            left = (d+w)**2 < power
            right = (e-w)**2 < power
            assert left or right
            if left and right:
                extra += 1
                signed_extra += chi(d)
                assert q > 1 and chi(d) == chi(e)
        assert inherited == len(first)+extra
        assert signed_inherited == target[w]+signed_extra
        stats["balanced"] += extra
        stats["inherited errors"] += inherited % 2 != truth
        stats["ordinary errors"] += len(pairs) % 2 != truth
        largest = max(p for p, e in factors(n))
        if largest > abs(w) and (largest-abs(w))**2 > power:
            assert not extra
            stats["large prime"] += 1
            stats["corrected false marks"] += len(pairs) % 2 != truth
        for depth in range(4):
            integer = sum(chi(d)*multiplicity(d, depth) for d, e in pairs)
            assert integer == contents[w, depth]
            stats["integer dilations"] += 1
            value = sum(local(d, depth) for d, e in pairs) % 2
            assert value == integer % 2
            stats[f"depth {depth} errors"] += value != truth
            if all(e < 2 << depth for p, e in factors(n)):
                assert value == truth
    assert not signed


def bounds():
    height = 332981295
    assert 7**5 > 1 << 14 and 14*(1 << 27) > 5*height
    for bits, depth, debit in ((2753461, 6, 330), (1180597, 8, 1400)):
        period = 2 << depth
        assert 7**period > 1 << (debit+28)
        assert height//period-bits+26 <= -debit-1
        print("Start bits, depth, period, log2 rounding debit", bits, depth, period,
              height//period-bits+26)


if __name__ == "__main__":
    for low, high in ((3, 7), (8, 11)):
        totals = Counter()
        for k in range(low, high+1):
            check(k, totals)
        print(low, high, dict(totals))
    tuple_check()
    bounds()
