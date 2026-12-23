"""Count rational blocks and test one repeated component of a real odd transform."""

from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import product
from math import gcd, lcm, log2, prod
from random import Random

from flint import fmpz_poly, nmod_mat, nmod_poly

from gfn_discovery_odd_189_cost import B, EARLY_YEARS, optimum, reference
from gfn_discovery_odd_fifteen import power
from gfn_discovery_smooth_square import FIELDS, R, S, generator
from gfn_discovery_smooth_twist import (
    ADOPTED, FACTORS, HALF, K, ODD, arithmetic, compare, late_bill, maps,
)


AXES = ODD[:6]
PLANES = 13
M = R << S
WORDS = M*PLANES
CONTROL = 1 << 21


@cache
def phi(d):
    return sum(gcd(a, d) == 1 for a in range(d))


@cache
def orders_for(group):
    """Count simultaneous Galois orbits by their common root order."""
    current = Counter({1: 1})
    for p in group:
        orders = [1] + [d for d in range(1, p) if (p-1) % d == 0]
        merged = Counter()
        for n, count in current.items():
            for d in orders:
                order = lcm(n, d)
                copies, remainder = divmod(phi(n)*phi(d), phi(order))
                assert remainder == 0
                merged[order] += count*copies
        current = merged
    assert sum(phi(n)*t for n, t in current.items()) == prod(group)
    return current


def orbit_check():
    """Enumerate exponent tuples, with -1 reserved for each extra DC input."""
    orders = [p-1 for p in AXES]
    modulus = lcm(*orders)
    units = [a for a in range(modulus) if gcd(a, modulus) == 1]
    # A distinct extra coordinate is fixed under all units on each axis.
    seen = set()
    sizes = Counter()
    for point in product(*(range(-1, d) for d in orders)):
        if point in seen:
            continue
        images = {tuple(-1 if x == -1 else (a*x) % d for x, d in zip(point, orders))
                  for a in units}
        assert seen.isdisjoint(images)
        seen.update(images)
        sizes[len(images)] += 1
    expected = Counter()
    for order, count in orders_for(AXES).items():
        expected[phi(order)] += count
    assert len(seen) == R and sizes == expected
    print("Degree histogram, components", sorted(sizes.items()), sizes.total())


def partitions(group):
    if not group:
        yield ()
        return
    first, *others = group
    for part in partitions(others):
        yield ((first,), *part)
        for j, block in enumerate(part):
            yield (*part[:j], (first, *block), *part[j+1:])


def nodes_for(n):
    return [0, *(x for j in range(1, n-1) for x in (j, -j)), n-1]


@cache
def return_costs(order, fields):
    """Fold denominators into each fixed kernel. Count independent and paired sums."""
    n = phi(order)
    assert n >= 2
    z = fmpz_poly([0, 1])
    divisor = fmpz_poly.cyclotomic(order)
    nodes = nodes_for(n)
    vanishing = prod(z-x for x in nodes)
    columns = {x: (vanishing//(z-x)) % divisor for x in nodes}
    last = vanishing % divisor
    paired = [columns[0], columns[n-1], last]
    for j in range(1, n-1):
        paired.extend((columns[j]+columns[-j], columns[j]-columns[-j]))

    def additions(matrix, prep):
        rows = [[int(poly[i]) for poly in matrix if poly[i]] for i in range(n)]
        if prep == 0:
            assert all(len(row) >= n for row in rows)
        # All interpolation denominators are units because the nodes are distinct.
        for p in fields:
            assert p > 2*n and all(x % p for row in rows for x in row)
        return prep+sum(len(row)-1 for row in rows)

    ordinary = [*columns.values(), last]
    direct = additions(ordinary, 0)
    shared = additions(paired, 2*(n-2))
    # Take the first n product columns as the output basis and price its rows.
    for p in fields:
        first = nmod_mat([[int(c[i]) % p for c in ordinary[:n]] for i in range(n)], p)
        rest = nmod_mat([[int(c[i]) % p for c in ordinary[n:]] for i in range(n)], p)
        extra = first.inv()*rest
        assert first*extra == rest and all(extra.entries())
    return direct, shared


@dataclass(frozen=True)
class Plan:
    partition: tuple
    naive: int
    fused: int
    straight: int
    paired: int
    floor: int
    direct: int
    shared: int


def schedule(partition):
    """Constants, variable-side evaluation and return sums per direction."""
    naive = fused = straight = paired = 0
    floor = direct = shared = 0
    for group in partition:
        size = prod(group)
        copies = R//size
        orders = orders_for(group)
        free = prod(3 if p == 3 else 2 for p in group)
        naive += copies*maps(group)[1]
        fused += copies*(2*size-orders.total()-free)
        for order, count in orders.items():
            n = phi(order)
            if n >= 2:
                straight += copies*count*(2*n-3)*(n-1)
                paired += copies*count*(n*n-n-1)
                plain, joined = return_costs(order, tuple(FIELDS[:PLANES]))
                floor += copies*count*n*(n-1)
                direct += copies*count*plain
                shared += copies*count*min(plain, joined)
    assert floor <= direct and shared <= direct
    return Plan(partition, naive, fused, straight, paired, floor, direct, shared)


def signs():
    pair = sum(R-R//p for p in AXES)
    walsh = pair-R+1
    direct = 0
    for flags in product((0, 1), repeat=len(AXES)):
        size = prod(p-1 for p, flag in zip(AXES, flags) if flag)
        direct += size*max(sum(flags)-1, 0)
    assert direct == walsh
    print("Pair additions, sign additions, round trip/word", pair, walsh, 2*(pair+walsh)/R)
    # Inverse tripling on the 32 all-free channels carrying just the 3-axis sine.
    return 2*(pair+walsh) + 64


def prices():
    candidates = [schedule(part) for part in partitions(AXES)]
    assert len(candidates) == 203
    whole = next(row for row in candidates if len(row.partition) == 1)
    separate = next(row for row in candidates if len(row.partition) == len(AXES))
    best = min(candidates, key=lambda row: row.naive)
    assert (separate.naive, whole.naive) == maps(AXES)
    assert whole.fused == 490_569
    print("Best naive", best.partition, best.naive, best.naive/R)
    for name, terms in (("best naive", best.naive), ("full", whole.fused)):
        print(name, "constants, historical proxies", terms,
              [compare(R, S, PLANES, terms, wide) for wide in (1, 2)])

    binary = 2*S*WORDS
    odd = (signs()+5*((R-1)//2))*(1 << S)*PLANES
    extra = float(late_bill(4*HALF)-late_bill(HALF))
    work = float(arithmetic())
    carry_old = 6*4 + 2*6 + 5*8 + 6*2
    carry_new = 2*(PLANES//2) + 2*(PLANES+2)*((PLANES+1)//2)
    original = float(ADOPTED)-EARLY_YEARS-float(late_bill(HALF))
    scale = (44+log2(HALF))/B
    old_optimum, old_bits = optimum(original*scale, 1, 21)
    print("Optimized binary sensitivity", old_optimum, old_bits)

    for wide in (1, 2):
        incumbent = reference(wide)-11*CONTROL
        fixed = compare(R, S, PLANES, 0, wide)[0]

        def ratio(row, fee, evaluation, dots=0, paired_carry=False, shifted=False):
            sums = binary+odd+2*evaluation*(1 << S)*PLANES
            old_sums = (36+dots)*11*CONTROL
            if paired_carry:
                sums += carry_new*M
                old_sums += carry_old*CONTROL
            price = fixed + 6*row.fused*(1 << S)*PLANES + fee*sums
            if shifted:
                price -= WORDS
            return price/(incumbent+fee*old_sums)

        def difference(*args, **kwargs):
            return round(work*(ratio(*args, **kwargs)-1)+extra, 3)

        def winner(fee):
            return min(candidates, key=lambda row: 3*row.fused+fee*row.paired)

        print("Wide, control, carry sum inputs", wide, incumbent, carry_old, carry_new)
        for fee in (0, .25, .5, 1):
            row = winner(fee)
            print("Add, best partition, constants, paired evaluations, gap, unfused gap",
                  fee, row.partition, row.fused, row.paired,
                  difference(row, fee, row.paired), difference(row, fee, row.paired, 3.5))
        for label, row in (("single", separate), ("all", whole), ("best", winner(.5))):
            print(label, row, "half fee gaps, free evaluation, direct, paired, paired+carry, both shifted",
                  difference(row, .5, 0), difference(row, .5, row.straight),
                  difference(row, .5, row.paired), difference(row, .5, row.paired, paired_carry=True),
                  difference(row, .5, row.paired, paired_carry=True, shifted=True))
        for fee in (.25, .5, 1):
            for method in ("floor", "direct", "shared"):
                def charge(plan):
                    return plan.paired + getattr(plan, method)

                row = min(candidates, key=lambda plan: 3*plan.fused+fee*charge(plan))
                args = row, fee, charge(row)
                change = work*(ratio(*args, paired_carry=True)-1)
                total, bits = optimum((original+change)*scale, 1, K)
                print("Return", fee, method, row.partition, getattr(row, method),
                      "fixed, shifted, optimized gap, depth", round(change+extra, 3),
                      difference(*args, paired_carry=True, shifted=True),
                      round(total-old_optimum, 3), round(bits, 6))


def rader_kernel(p):
    """Sine channels for lengths 5, 7, 13, reduced to orders 4, 6, 4."""
    factors = []
    for length, base, middle in ((5, 2, 0), (7, 3, -1), (13, 2, 0)):
        z = generator(length, p)
        n = (length-1)//2
        assert len({pow(base, i, length) for i in range(2*n)}) == 2*n
        divisor = nmod_poly([1, middle, 1], p)
        assert nmod_poly([1]+[0]*(n-1)+[1], p) % divisor == 0
        row = [power(z, pow(base, i, length), p)[1] for i in range(n)]
        reduced = nmod_poly(row, p) % divisor
        factors.append([int(reduced[i]) for i in range(2)])
    # The three sine factors contribute theta cubed, or -3 times theta.
    return [-3*prod(row) % p for row in product(*factors)]


MONOMIALS = tuple(product((0, 1), repeat=3))


def tensor_product(a, b, p):
    """Direct multiplication with X²=V²=-1, Y²=Y-1, in that order X,Y,V."""
    values = dict.fromkeys(MONOMIALS, 0)
    for (i, j, k), x in zip(MONOMIALS, a, strict=True):
        for (u, v, w), y in zip(MONOMIALS, b, strict=True):
            term = x*y*(-1)**(i*u+k*w)
            key = (i ^ u, j ^ v, k ^ w)
            if j*v:
                values[i ^ u, 1, k ^ w] += term
                term = -term
            values[key] += term
    return [z % p for z in values.values()]


def project(row, sign, p):
    """X=Z³, Y=Z², V=±X and Z⁴=Z²-1."""
    coeffs = [0]*4
    for (i, j, k), x in zip(MONOMIALS, row, strict=True):
        coeffs[2*(i ^ k)+j] += x*sign**k*(-1)**(i*k)
    a, b, c, d = coeffs
    return nmod_poly([a, -d, b, c+d], p)


def interpolate(a, b, p):
    """Six finite evaluations and the leading coefficient at infinity."""
    z = nmod_poly([0, 1], p)
    nodes = nodes_for(4)
    top = int(a[3])*int(b[3]) % p
    poly = z**6*top
    for x in nodes:
        basis = prod(z-y for y in nodes if y != x)
        value = (int(a(x))*int(b(x))-top*x**6) % p
        scale = value*pow(int(basis(x)), -1, p) % p
        poly += basis*scale
    assert poly == a*b
    return poly % nmod_poly([1, 0, -1, 0, 1], p)


def component_check():
    rng = Random(20261221983)
    basis = [[int(i == j) for i in range(8)] for j in range(8)]
    tests = mutations = 0
    for p in FIELDS[:PLANES]:
        kernel = rader_kernel(p)
        damaged = 0
        for row in [*basis, [rng.randrange(p) for _ in range(8)]]:
            direct = tensor_product(row, kernel, p)
            for sign in (1, -1):
                a, b = project(row, sign, p), project(kernel, sign, p)
                expected = project(direct, sign, p)
                assert interpolate(a, b, p) == expected
                tests += 1
                if sign == -1:
                    damaged += interpolate(project(row, 1, p), b, p) != expected
        assert damaged >= 4
        mutations += damaged
    print("Tested projections, changed after sign mutation", tests, mutations)


def proof_cost():
    powers = []
    for p in FACTORS[1:]:
        w = p
        while w < (1 << 42):
            w *= p
        powers.append(w)
    total = prod(powers)
    u = total//prod(FACTORS[1:])
    assert u < 1 << 210 and total < 1 << 235 and max(powers).bit_length() < 1 << K
    sides = [total]+[total//w for w in powers]
    counts = [x.bit_length()+x.bit_count()-2 for x in sides]
    print("W bits, U bits, binary terminal costs, total", total.bit_length(), u.bit_length(),
          counts, sum(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and orbit checks")
    orbit_check()
    prices()
    component_check()
    proof_cost()
