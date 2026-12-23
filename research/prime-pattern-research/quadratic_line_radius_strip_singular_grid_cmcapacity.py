"""Terminal parity capacity and finite-start wheel comparison. Standard library."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import ceil, comb, exp, factorial, isqrt, log, prod

K = 166096422
H = 2*K+3
UPPER = 3.7003/(99_999_999*log(10))
DENSITIES = (F(115274, 10**6), F(666197, 10**7))
PLANS = ((22, 22, 22, 21, 21, 21), (22, 22, 22, 21, 20, 20),
         (22, 22, 22, 21, 21))


def primes():
    flags = bytearray([1])*65537
    for i in range(2, 257):
        if flags[i]:
            flags[i*i::i] = bytes(len(flags[i*i::i]))
    return [p for p in range(7, 65537) if flags[p] and p % 8 in (1, 7)]


ACTIVE = primes()


def finite_transfer():
    mass = [sum(F(2, p) for p in ACTIVE if p < 1 << t) for t in (5, 8, 16)]
    mass.append(F(277, 100))
    periods = prod(p for p in ACTIVE if p < 32)
    ratio = 1.
    for i, (t, order, first) in enumerate(((8, 14, 41), (16, 22, 257), (45, 34, 65537))):
        mean = 8*(mass[i+1]-mass[i])
        assert mean < (F(2985, 1000), F(5424, 1000), F(9314, 1000))[i]
        value = float(mean)
        err = value**(order+1)/factorial(order+1)*exp(value/(1-16/first))
        ratio *= 1+err
        print("Block endpoint, mass, relative error", t, value, err)
        periods *= sum(comb(1 << (t-2), j)*16**j for j in range(order+1))
    print("Joint transfer, rounding bits", ratio, periods.bit_length()-2037)
    assert ratio < 1.02 and periods < 1 << 1921


def cuts(leaves):
    span = max(leaves)-min(leaves)
    for level in range(1, span.bit_length()+1):
        modulus = 1 << level
        for r, n in Counter(j % modulus for j in leaves).items():
            if len(leaves)-4 <= n <= 4 and 0 < n < len(leaves):
                yield modulus, r


def decode(leaves, marks):
    current = list(leaves)
    calls = 0
    if len(current) > 4:
        stride, residue = next(cuts(current))
        odd = sum(j % stride == residue for j in marks) % 2
        current = [j for j in current if (j % stride == residue) == odd]
        calls += 1
    if len(current) > 2:
        stride, residue = next((s, r) for s, r in cuts(current)
                               if sum(j % s == r for j in current) == len(current)//2)
        odd = sum(j % stride == residue for j in marks) % 2
        current = [j for j in current if (j % stride == residue) == odd]
        calls += 1
    if len(current) == 2:
        # A sufficiently deep residue isolates one original leaf.
        current = [current[int(current[0] not in marks)]]
        calls += 1
    assert len(current) == 1 and current[0] in marks and calls <= 3
    return calls


def checks():
    counts = Counter()
    for s in range(1, 9):
        for leaves in combinations(range(-5, 5), s):
            if s == 8 and not list(cuts(leaves)):
                counts["unbalanced eights"] += 1
                continue
            for m in range(1, s+1, 2):
                for flags in combinations(leaves, m):
                    counts[decode(leaves, flags)] += 1
    assert not list(cuts((0, 2, 4, 1, 5, 9, 3, 7)))
    for a, b in product(range(29), repeat=2):
        retained = max(min(4, a)+min(4, b), min(7, a+b))
        assert 0 <= a+b-retained <= min(comb(a+b, 8), max(0, a-4)+max(0, b-4))
    print("Full-residue odd pattern checks", dict(counts))


@cache
def shapes(lag, depth):
    edge = isqrt(1 << (2*lag+5))
    stride = 1 << depth
    n, extra = divmod(2*edge+1, stride)
    groups = Counter()
    step = pow(2, K-lag-1, 5)
    for start, stop, length in ((-edge, -edge+extra, n+1), (-edge+extra, -edge+stride, n)):
        for phase in range(5):
            count = (stop-1-phase)//5-(start-1-phase)//5
            slots = tuple(i for i in range(length) if step*(phase+stride*i) % 5 in (0, 1, 4))
            if count:
                groups[slots] += count
    assert sum(groups.values()) == stride
    return groups


@cache
def roots(gap):
    delta = 1 << (2*gap+7)
    assert -1 <= gap <= 2
    return [(p, next(i for i in range(p) if (i*i-delta) % p == 0))
            for p in ACTIVE if p <= delta]


@cache
def correction(gap, offsets):
    s = len(offsets)
    ratio = F(1)
    for p, jump in roots(gap):
        union = {j % p for j in offsets} | {(j+jump) % p for j in offsets}
        ratio *= F((p-len(union))*p**(s-1), (p-2)**s)
    return ratio


@cache
def child_sum(gap, slots, order):
    return sum((correction(gap, tuple(i-row[0] for i in row))
                for row in combinations(slots, order)), F(0))


def child_charge(lag, depth, density):
    cap = F(0)
    for slots, freq in shapes(lag, depth).items():
        if len(slots) > 4:
            cap += freq*min(len(slots)-4, child_sum(lag-depth, slots, 2)*density/7,
                            child_sum(lag-depth, slots, 3)*density**2/10)
    return cap


@cache
def overlap(gap, distance):
    value = F(1)
    for p, jump in roots(gap):
        if p > 23:
            hits = 2*(distance % p == 0)+(distance % p == jump)+(-distance % p == jump)
            if hits:
                value *= F(p-16+hits, p-16)
    return value


@cache
def eighth(gap, slots):
    """Bound e8 of the survival flags, divided by single-slot density to power 8."""
    if len(slots) < 8:
        return F(0)
    small = [(p, j) for p, j in roots(gap) if p <= 23]
    masks = [[sum(1 << k for k, x in enumerate(slots) if (x-u) % p not in (0, j))
              for u in range(p)] for p, j in small]
    low = sum(comb((x & y & z).bit_count(), 8) for x, y, z in product(*masks))
    normalized = low*prod(F(p**7, (p-2)**8) for p, _ in small)
    tail = prod(F((p-16)*p**7, (p-2)**8) for p, _ in roots(gap) if p > 23)
    largest = []
    for i in slots:
        incident = sorted((overlap(gap, abs(i-j)) for j in slots if j != i), reverse=True)
        largest.append(prod(incident[:7]))
    squared = prod(sorted(largest, reverse=True)[:8])
    factor = F(1+isqrt((squared.numerator << 80)//squared.denominator), 1 << 40)
    assert factor*factor >= squared
    return normalized*tail*factor


def control():
    count = 0
    for gap in (0, 1, 2):
        for slots in shapes(22, 22-gap):
            if len(slots) >= 8:
                trial = slots[:10]
                exact = sum(correction(gap, row) for row in combinations(trial, 8))
                assert exact <= eighth(gap, trial)
                count += comb(len(trial), 8)
    print("Direct eight-tuples checked in aggregate", count)


@cache
def price(lag, depth, density):
    bins = shapes(lag, depth)
    total = sum(freq*len(slots) for slots, freq in bins.items())
    p = .95*3.6999*total/(H*log(2))-1.05*UPPER**2*(total**2+3*total/.0665848**2)*(1+3e-12)
    gap = lag-depth
    cap = child_charge(lag, depth+1, density)
    if gap <= 2:
        high = sum(freq*eighth(gap, slots) for slots, freq in bins.items())*density**7
        cap = min(cap, high)
    print("Lag, depth, T, p, J, A+J", lag, depth, total, p, float(cap), UPPER*float(cap))
    return p, total, UPPER*float(cap)


def schedule(plan, density):
    scale = fixed = -.002
    prob = 1.
    cost = old = 0.
    for i, lag in enumerate(plan):
        roots_used = min(i+1, len(plan)-1)
        b = 26-roots_used-3
        p, total, loss = price(lag, b, density)
        fixed += prob*(p-.04)
        scale += prob*(p-.04*total/21090281)
        cost += prob*loss
        old += prob*1.05*UPPER*float(child_charge(lag, b+1, DENSITIES[0]))
        prob *= 1-p
    print("Plan, cutoff", plan, float(density))
    print("Fixed, scaled before omissions", fixed, scale)
    print("Old weighted cap, new A+J, allowable multiple", old, cost, (min(fixed, scale)-.5)/cost)
    print("Fixed, scaled after 1.05*1.02", fixed-1.05*1.02*cost, scale-1.05*1.02*cost)


if __name__ == "__main__":
    checks()
    finite_transfer()
    control()
    for density in DENSITIES:
        for plan in PLANS:
            schedule(plan, density)
