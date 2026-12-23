"""Count proof-size quartets by two sorted pair lists, without a factor search."""
from bisect import bisect_left, insort
from collections import defaultdict
from decimal import Decimal, localcontext
from itertools import combinations
import json
from math import comb, isqrt, prod
from pathlib import Path
import re

PROJECT = Path.home() / "Projects/eff-prime-search"
L = 1 << 22
EXTRA = (1 << 24) + 1
TARGET = 100_000_000


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def digits(b, radix=10):
    # Decimal.log10 is correctly rounded. Enclose both logs. Adding 1 cannot
    # cross a power of two or ten since B^L != -1 mod 4.
    with localcontext() as ctx:
        ctx.prec = 60
        value = Decimal(b).log10()
        unit = Decimal(radix).log10()
        lo = value.next_minus(), unit.next_plus()
        hi = value.next_plus(), unit.next_minus()
        ctx.prec = 75
        size = int(lo[0] * L // lo[1])
        check(size == int(hi[0] * L // hi[1]), "unresolved size")
        return size + 1


def limits():
    with localcontext() as ctx:
        ctx.prec = 60
        lower = int(Decimal(10) ** (Decimal(TARGET - 1) / L)) + 1
    check(digits(lower - 1) < TARGET <= digits(lower), "digit threshold")
    transform = (PROJECT / "quartet_lazy.cuh").read_text()
    fields = list(map(int, re.search(r"primes\[\] = \{([0-9,]+)\}", transform)[1].split(",")))
    q = prod(fields)
    # The quotient estimate drops <1 numerator unit at bit 165, plus the
    # column truncations. Rounding Q down costs <6 more units (sum t_i/q_i < 6).
    carry = (PROJECT / "quartet_lazy_carry.cuh").read_text()
    check(len(fields) == 6 and q >> 165 == 15310, "unexpected transform")
    check([int(x) for x in re.findall(r"weight<(\d+),", carry)] == fields, "CRT fields")
    check([q // p >> 133 for p in fields] == [65875,66716,69681,70306,71590,73263],
          "unexpected high limbs")
    check(1000 * ((7 << 32) + sum(fields)) < (q >> 165) << 32, "quotient error")
    # Nearest lift of prescribed parity tolerates total error strictly below 1.
    upper = 2 * (isqrt((999*q - 1) // (1000*L)) - EXTRA)
    check(1000*L*(upper//2 + EXTRA)**2 < 999*q <= 1000*L*(upper//2 + EXTRA + 1)**2,
          "last safe even base")
    check(upper < 2*lower and 2*(upper//2 + EXTRA) < prod(fields[:3]), "range")
    # Center u,v in a*c = u+Bv+B^2 w. The worst |w| is bounded at B_min.
    check(3*L*(lower + 2*EXTRA)**2 + 2*(lower**2 + lower) < 4*(1 << 24)*lower**2,
          "two-neighbor carry")
    radix = (PROJECT / "quartet_radix.h").read_text()
    d_min, d_max = map(int, re.search(r"D >= (\d+) && D <= (\d+)", radix).groups())
    check("B=D*2^53" in radix and "B=D*2^53" in carry, "radix changed")
    d_min = max(d_min, (lower + (1 << 53) - 1) >> 53) | 1
    d_max = min(d_max, upper >> 53)
    d_max -= 1 - d_max % 2
    check((1 << 58) + 2*d_max*d_min < d_min << 32, "reciprocal")
    check((1 << 58)//d_min < (1 << 32) and d_max < (1 << 27), "driver range")
    b = d_max << 53
    bias = (b*b + b)//2 + (b*b << 24)
    maximum = 3*L*(b//2 + EXTRA)**2 + bias
    check(maximum >> 159 < d_min and maximum < (d_min**2 << (106 + 25)), "division")
    check((b//2 + EXTRA) >> 64 < 65536, "residue packing")
    return dict(L=L, fields=fields, Q=q, B_min=lower, B_max_even=upper,
                fixed_shift=53, D_min=d_min, D_max=d_max)


def odd(x):
    return x // (x & -x)


def pair(a, b, normalized):
    x = a*b
    if normalized:
        shift = ROOT.bit_length() - x.bit_length()
        x <<= shift
        if x < ROOT:
            x *= 2
        check(LOW <= x*x < 4*LOW, "pair normalization")
    return x


def describe(item):
    if item is None:
        return None
    b, axes, h = item
    primes = list(map(odd, axes))
    d = prod(primes)
    check(d == odd(b) and d*d < b and b % 3, "Proth condition")
    return dict(B=b, D=d, shift=(b & -b).bit_length()-1, primes=primes, h=h,
                digits=digits(b), bits=digits(b, 2))


def count(axes, normalized):
    # At right pair (k,l) the left table holds exactly i<j<k. Each hit
    # is in a product window [2^h LOW, 2^h HIGH]. Windows are disjoint.
    all_left = []
    by_shift = defaultdict(list)
    counts = [0, 0]
    fixed = 0
    smallest = smallest_fixed = None
    for k in range(2, len(axes)-1):
        j = k-1
        for i in range(j):
            x = pair(axes[i], axes[j], normalized)
            row = (x, i, j)
            insort(all_left, row)
            insort(by_shift[(x & -x).bit_length()-1], row)
        for l in range(k+1, len(axes)):
            y = pair(axes[k], axes[l], normalized)
            for h in range(2 if normalized else 1):
                lo = ((LOW << h) + y-1)//y
                hi = (HIGH << h)//y
                start = bisect_left(all_left, (lo,))
                stop = bisect_left(all_left, (hi+1,))
                if stop == start:
                    continue
                counts[h] += stop - start
                x, i, j = all_left[start]
                b = x*y >> h
                if smallest is None or b < smallest[0]:
                    smallest = (b, (axes[i], axes[j], axes[k], axes[l]), h)
                rows = by_shift[53 + h - ((y & -y).bit_length()-1)]
                end = min(hi, (D_MAX << (53+h))//y)
                first = bisect_left(rows, (lo,))
                last = bisect_left(rows, (end+1,))
                if last > first:
                    fixed += last-first
                    x, i, j = rows[first]
                    b = x*y >> h
                    if smallest_fixed is None or b < smallest_fixed[0]:
                        smallest_fixed = (b, (axes[i], axes[j], axes[k], axes[l]), h)
    return dict(axes=len(axes), tuples=comb(len(axes), 4), by_h=counts,
                eligible=sum(counts), smallest=describe(smallest),
                fixed_carry=fixed, smallest_fixed=describe(smallest_fixed))


def controls(axes):
    qs = (167772161, 377487361, 469762049)
    for q in qs:
        check((q-1) % (2*L) == 0 and all(q % n for n in range(3, isqrt(q)+1, 2)),
              "invalid trial prime")
    hits = [0, 0]
    expected = [0, 0]
    fixed = 0
    for i, j, k, l in combinations(axes, 4):
        b = i*j*k*l
        while b < LOW:
            b *= 2
        x, y = pair(i, j, True), pair(k, l, True)
        h = int(x*y >= 2*LOW)
        check(b << h == x*y, "normalization mismatch")
        if b <= HIGH:
            expected[h] += 1
            fixed += int((i*j*k*l << 53) == b and i*j*k*l <= D_MAX)
            for q in qs:
                target = (-pow(2, h*L, q)*pow(y, -L, q)) % q
                match = pow(x, L, q) == target
                check(match == (pow(b, L, q) == q-1), "factor condition")
                hits[h] += match
    sample = count(axes, True)
    check(sample["by_h"] == expected and sample["fixed_carry"] == fixed, "sample count")
    check(all(hits) and fixed, "insufficient controls")
    return dict(axes=axes, moduli=qs, eligible_by_h=expected, fixed_carry=fixed,
                direct_tuples=comb(len(axes), 4), hits_by_h=hits)


if __name__ == "__main__":
    bounds = limits()
    LOW, HIGH, D_MAX = bounds["B_min"], bounds["B_max_even"], bounds["D_max"]
    ROOT = isqrt(LOW-1) + 1
    primes = [p for p in range(5, 1024, 2) if all(p % j for j in range(3, isqrt(p)+1, 2))]
    axes = [p for p in primes if p <= 953]
    largest = prod(axes[-4:])
    check(largest**2 < LOW, "odd part too large for Proth")
    old = []
    for p in primes:
        x = p << 10
        while x < 912987:
            x *= 2
        old.append(x)
    old = sorted(old)[:120]
    result = dict(bounds=bounds, max_odd_part=largest, normalized=count(axes, True),
                  original=count(old, False), overlap=count([x for x in old if odd(x) <= 953], False),
                  controls=controls(axes[:8] + axes[8::9]))
    path = Path(__file__).with_suffix(".json")
    data = json.dumps(result, indent=2) + "\n"
    if path.exists():
        check(path.read_text() == data, "saved counts differ")
    else:
        path.write_text(data)
    print(result["normalized"])
    print(result["original"])
    print(result["overlap"]["eligible"], result["controls"])
