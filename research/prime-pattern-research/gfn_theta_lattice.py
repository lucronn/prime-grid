"""Physical AP census, valuation checks and exact width enclosures."""

from collections import defaultdict, deque
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod

from gfn_theta_row import screened_board
from structure import primes_through, progression_primes


CENTER = 282601092121
NX, NY = 2053, 2970
L = 1 << 21
SHIFT = 80
SCALE = 5 << SHIFT
LIVE = 3974106


def width(value, radix, length=L):
    # Decimal.ln rounds to nearest. The adjacent decimals bracket the true log.
    with localcontext() as ctx:
        ctx.prec = 60
        a, b = D(value).ln(), D(radix).ln()
        low = (a.next_minus()/b.next_plus()).next_minus()
        high = (a.next_plus()/b.next_minus()).next_plus()
        result = int((length*low).next_minus())
        assert result == int((length*high).next_plus())
        return result+1


def axes():
    xs = [CENTER+30*i for i in range(NX)]
    ys = [CENTER+6+30*j for j in range(NY)]
    assert all(gcd(x, 30) == 1 for x in xs+ys)
    assert len(set(xs+ys)) == NX+NY
    assert (xs[-1]-CENTER)*(ys[-1]-CENTER) < CENTER
    small, large = 5*xs[0]*ys[0], 5*xs[-1]*ys[-1]
    assert large < 2**79 and (large-small)*1800000 < small
    # If the reduced ratio is a d-th power then for d=3, a=b mod 30,
    # and for d>=4, a=b mod 2. Compare d*(a-b)/b to the width.
    assert (90*1800000)**3 > large and (8*1800000)**4 > large
    for value in (small, large):
        bits, digits = width(value << SHIFT, 2), width(value << SHIFT, 10)
        assert digits >= 100000000 and bits <= 333192839
        print("D, bits, digits, mixed, plain", value, bits, digits, bits-SHIFT*L-1, SHIFT*L-1)
    return xs, ys


def factor_axes(xs, ys):
    values = xs+ys
    residual = values.copy()
    factors = [dict() for _ in values]
    for p in primes_through(isqrt(max(values)))[3:]:
        inverse = pow(30, -1, p)
        for start, count in ((0, len(xs)), (len(xs), len(ys))):
            first = (-values[start]*inverse) % p
            for i in range(start+first, start+count, p):
                exponent = 0
                while residual[i] % p == 0:
                    residual[i] //= p
                    exponent += 1
                assert exponent > 0
                factors[i][p] = exponent
    for i, p in enumerate(residual):
        if p != 1:
            factors[i][p] = 1
        assert prod(q**e for q, e in factors[i].items()) == values[i]
    return factors


def peel(factors):
    # A pivot of valuation one is invertible modulo every k.
    support = defaultdict(set)
    for i, row in enumerate(factors):
        for p in row:
            support[p].add(i)
    todo = deque(p for p, group in support.items() if len(group) == 1)
    active = set(range(len(factors)))
    while todo:
        p = todo.popleft()
        if not support[p]:
            continue
        i, = support[p]
        if factors[i][p] != 1:
            continue
        active.remove(i)
        for q in factors[i]:
            support[q].remove(i)
            if len(support[q]) == 1:
                todo.append(q)
    return sorted(active)


def kernels(factors, active, n):
    # Equality between two product classes needs either an axis collision
    # or a common difference in the two sets of axis pair differences.
    masks = {}
    bits = {}
    for i in active:
        masks[i] = sum(1 << bits.setdefault(p, len(bits)) for p, e in factors[i].items() if e % 2)
    left = [masks[i] for i in active if i < n]
    right = [masks[i] for i in active if i >= n]
    xl = {a ^ b for a, b in combinations(left, 2)}
    yr = {a ^ b for a, b in combinations(right, 2)}
    return len(left), len(right), len(bits), 0 in xl or 0 in yr, len(xl & yr)


def controls():
    # 7*143 and 11*91 agree. A private column of valuation two cannot be peeled.
    bad = [{7:1}, {11:1}, {7:1, 13:1}, {11:1, 13:1}, {17:2}]
    assert kernels(bad, peel(bad), 2)[-1] == 1
    assert 4 in peel(bad)
    # Small deterministic comparisons by literal trial division.
    count = passed = 0
    for x in range(1, 100, 6):
        for y in range(1, 40, 6):
            d = 5*x*y
            if d >= 2**10:
                continue
            n = (d << 10)**2+1
            test = pow(3, (n-1)//2, n) == n-1
            assert test == all(n % p for p in range(3, isqrt(n)+1, 2))
            passed += test
            count += 1
    assert 0 < passed < count
    print("Small Proth controls, primes", count, passed)


def census():
    xs, ys = axes()
    factors = factor_axes(xs, ys)
    active = peel(factors)
    data = kernels(factors, active, NX)
    print("Unpeeled x and y, primes, repeated axis, common pair differences", data)
    assert not active and data == (0, 0, 0, False, 0)
    guards = progression_primes(2*L, 2**40-1)
    assert len(guards) == 19588
    print("Predicted survival", prod(1-L/(q-1) for q in guards))
    cells = screened_board(xs, ys, guards, "--lattice")
    live = cells.count(1)
    digest = sha256(cells).hexdigest()
    print("M, digest", live, digest)
    assert live == LIVE and digest == "f765514ec546dac7115bd50334b2eb6e8cffe35d96c0e5600610c27f134d48d9"
    print("Measured survival", live/len(cells))
    rows = [cells[i:i+NY].count(1) for i in range(0, len(cells), NY)]
    # Literal powers on a subrectangle at full depth.
    for i in range(4):
        for j in range(5):
            base = SCALE*xs[i]*ys[j]
            assert cells[i*NY+j] == all(pow(base, L, q) != q-1 for q in guards)
    assert live >= 3850000 and max(rows) <= 2048
    return cells


if __name__ == "__main__":
    controls()
    census()
