"""Integral product tensors, discriminant obstructions and dense trace counts."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

from prime_norm_window_wheel_narrowfold import R, primes_to
from prime_norm_window_wheel_unitfold import N, lucas, unit


def det(row):
    a, b, c, d = row
    return a*d-b*c


def slices(tensor, axis):
    bit = 4 >> axis
    return [tuple(v for i, v in enumerate(tensor) if (i & bit) == value)
            for value in (0, bit)]


def disc(tensor, axis=0):
    p, q = slices(tensor, axis)
    a, c = det(p), det(q)
    b = det(tuple(x+y for x, y in zip(p, q)))-a-c
    return b*b-4*a*c


def ternary():
    stats = Counter()
    witnesses = {}
    for tensor in product((-1, 0, 1), repeat=8):
        d = disc(tensor)
        for axis in range(3):
            p, q = slices(tensor, axis)
            first, second = (sum(v*v for v in row) for row in (p, q))
            gram = first*second-sum(x*y for x, y in zip(p, q))**2
            assert disc(tensor, axis) == d
            assert abs(d) <= gram <= first*second <= 16*max(map(abs, tensor))**4
            if abs(d) == 16:
                witnesses.setdefault("max", tensor)
            if d and abs(d) == max(sum(map(abs, row)) for row in (p, q))**4:
                witnesses.setdefault("row", (axis, tensor))
            stats["slices"] += 1
        stats["tensors"] += 1
        stats["singular"] += d == 0
        a, b, c, f, g, h, i, j = tensor
        if (a == b == i == j == 0 and c == -g and f == -h and (c or f)):
            # The alternating tensor disappears on every diagonal.
            assert d == 0
            stats["invisible"] += 1
    print("exhaustion", dict(stats), witnesses)


def combine(x, y, trace, norm):
    a, b = x
    c, d = y
    return a*c-norm*b*d, a*d+b*c+trace*b*d


def coordinates(vector, basis):
    (a, b), (c, d) = basis
    x, y = vector
    divisor = a*d-b*c
    return (x*d-y*c)/divisor, (y*a-x*b)/divisor


def basis_det(basis):
    (a, b), (c, d) = basis
    return a*d-b*c


def tensor_for(trace, norm, scalar, left, right, output):
    tensor = []
    for x, y in product(left, right):
        z = combine(combine(x, y, trace, norm), scalar, trace, norm)
        for v in coordinates(z, output):
            assert v.denominator == 1
            tensor.append(int(v))
    a, b = scalar
    factor = (a*a+trace*a*b+norm*b*b)*basis_det(left)*basis_det(right)/basis_det(output)
    expected = (trace*trace-4*norm)*factor*factor
    assert all(disc(tensor, axis) == expected for axis in range(3))
    return disc(tensor)


def basis(a, b, c, d, denominator=1):
    return ((F(a, denominator), F(b, denominator)),
            (F(c, denominator), F(d, denominator)))


TRIAL = primes_to(130)


def squarefree(n):
    result = 1
    for p in TRIAL:
        if p*p > n:
            break
        while n % (p*p) == 0:
            n //= p*p
        if n % p == 0:
            result *= p
            n //= p
    return n*result


def field(u):
    # For odd traces the factors are coprime and at most 16,385.
    return squarefree(u-2)*squarefree(u+2)


def orders():
    left, right, out = basis(2, 1, 1, 1), basis(1, 0, -2, 1), basis(1, 0, 3, -1)
    stats = Counter()
    for u in range(3, 256, 2):
        delta = u*u-4
        d = field(u)
        h = isqrt(delta//d)
        assert d*h*h == delta and d % 8 == 5
        assert tensor_for(u, 1, (0, 1), left, right, out) == delta
        assert tensor_for(u, 1, (1, 2), basis(2, 1, 1, 1, 2),
                          basis(1, 0, -2, 1, 3), basis(1, 0, 3, -1, 6)) == delta*(5+2*u)**2
        assert tensor_for(u, 1, (1, 0), left, right, basis(1, 0, 3, -1, 2)) == 16*delta
        generator = ((u-h)//2, h)
        assert tensor_for(1, (1-d)//4, generator, left, right, out) == d
        stats["traces"] += 1
        stats["overorders"] += h > 1
    print("basis trials", dict(stats))


def small_count():
    limit = 1 << 14
    direct = {(field(u), u) for u in range(3, limit, 2) if field(u) <= 1024}
    alternate = set()
    for d in range(5, 1025, 8):
        if any(d % (j*j) == 0 for j in range(2, isqrt(d)+1)):
            continue
        for y in range(1, isqrt((limit*limit-4)//d)+1, 2):
            value = d*y*y+4
            t = isqrt(value)
            if t*t != value or t >= limit:
                continue
            previous, current = 2, t
            while current < limit:
                if current % 2:
                    alternate.add((d, current))
                previous, current = current, t*current-previous
            break
    assert direct == alternate
    panel = [(d, u) for d, u in direct if u % 6 == 3]
    assert all(d % 24 == 5 for d, _ in panel)
    print("small traces, fields, panel", len(direct), len(set(d for d, _ in direct)), len(panel))


def site_sum(n, r):
    a, v = divmod(2*r, n)
    # Use the phase-zero column of the weighted convolution.
    g = gcd(n, r)
    total = (n+v-g) << (a-1) if v else (2*n-g) << (a-2)
    for j in ([0, n//2] if n % 2 == 0 else [0]):
        e = ((j+1)*r+n-1)//n
        total -= 1 << (2*e-2*j*r//n-2)
    shrink = 1-F(1, 1 << (r//n-1))
    return total, total*shrink**2


def energy():
    checks = 0
    for n in range(3, 36):
        for r in range(3*n, 5*n):
            e = [(i*r+n-1)//n for i in range(n+1)]
            half = [1 << (e[i+1]-e[i]-1) for i in range(n)]
            plain = symmetric = 0
            for j in range(1, n):
                k = n-j
                if k == j:
                    continue
                scale = 1 << (e[j]+e[k]-r)
                plain += scale*half[j]*half[k]
                symmetric += scale*(half[j]-1)*(half[k]-1)
            full, lower = site_sum(n, r)
            assert full == plain and lower <= symmetric
            checks += 1
    _, bound = site_sum(N, R)
    budget = F(2*(2**128-1), 1)/bound
    print("site controls, energy fraction, sum budget", checks, float(bound/2**128),
          float(budget))
    assert 6 < budget < 7
    for loss in (1, 2, 4):
        largest = int((budget*loss/2)**4)
        probability_bits = 2048-(1499*((largest-5)//24+1)).bit_length()
        print("loss, max field, probability bits", loss, largest, probability_bits)
    return int(budget)


def slice_catalog(limit):
    # Columns reconstructed from the two signed endpoint images.
    rows = []
    vectors = [(a, b) for a, b in product(range(-limit, limit+1), repeat=2)
               if abs(a)+abs(b) <= limit]
    for (a, b), (c, d) in product(vectors, repeat=2):
        if (a-c) % 2 or (b-d) % 2:
            continue
        p = ((a+c)//2, (a-c)//2, (b+d)//2, (b-d)//2)
        if not det(p):
            continue
        cost = max(abs(a)+abs(b), abs(c)+abs(d))
        assert cost >= 2
        rows.append((cost, p))
    return rows


def pair_budget(limit):
    tensors = Counter()
    examples = {}
    rows = slice_catalog(limit-2)
    tested = 0
    for (a, p), (b, q) in product(rows, repeat=2):
        if a+b > limit:
            continue
        tested += 1
        delta = disc(p+q)
        assert abs(delta) <= (a*b)**2
        if delta <= 0:
            continue
        d = squarefree(delta)
        if d % 24 == 5:
            tensors[d, a+b] += 1
            examples.setdefault(d, (p, q, delta))
    print("slice count, pairs, survivors, examples", len(rows), tested, dict(tensors), examples)


def exceptions():
    largest = 6*(1 << 2075)-3
    previous, current = 2, 3
    m = count = 0
    starts = set()
    while current <= largest:
        m += 1
        assert current == lucas(2*m)
        assert (current % 6 == 3) == (m % 6 in (1, 5))
        if current % 6 == 3:
            count += 1
            i, start = divmod((current-3)//6, 1 << 2048)
            assert 0 <= i < 1 << 27 and current % 5 == 3
            starts.add(start)
            x = pow(2, R, 5)
            assert (x*x+current*x+1) % 5 == 0
        previous, current = current, 3*current-previous
    print("field five exponents m, qualifying traces, starts, r mod 4",
          m, count, len(starts), R % 4)


def joint():
    for size in range(1, 65):
        occurrences = Counter(i*j for i in range(1, size+1) for j in range(1, size+1))
        energy = sum(n*n for n in occurrences.values())
        pairs = sum((size//max(i, j))**2 for i, j in product(range(1, size+1), repeat=2)
                    if gcd(i, j) == 1)
        assert energy == pairs and len(occurrences)*energy >= size**4
        assert energy <= 2*size**2*sum(F(1, i) for i in range(1, size+1))
    assert R//N >= 48 and R//(101 << 15) >= 48
    assert 2**94 > 2**87*2*(1+47)
    assert (2**87)**3 > (2*2**128)**2
    assert 32*(2**94)**8 == 2**757
    assert 1499*((2**757-5)//24+1) < 2**(2048-1285)
    values = sorted({i*j for i in range(1, 6) for j in range(1, 6)})
    # v=1, w=theta, z=theta^2 for theta^2=27 theta-1.
    outputs = {(2*(a-c), 2*(b+27*c)) for a, b, c in product(values, repeat=3)}
    assert len(outputs) == len(values)**3 > 30**2
    seen = {}
    example = None
    for x, y in sorted(outputs):
        key = (x % 30, y % 30)
        if key in seen and example is None:
            example = (key, seen[key], (x, y))
        seen[key] = (x, y)
    assert example
    print("joint energy grids, products, outputs, residues, example", 64, len(values),
          len(outputs), len(seen), example)


def physical():
    u = lucas(2990)
    assert u.bit_length() == 2076 and u % 6 == 3
    assert u*u-4 == 5*unit(2990)[1]**2
    assert lucas(3000) > 1 << 2078
    assert unit(3000)[0] > 1 << 2078
    width = (R+N-1)//N
    assert width == 53
    for amplitude in ((1 << (width-1))-1, 1):
        entry = (2**128-1)//(amplitude*amplitude)
        largest = 16*entry**4
        fields = (largest-5)//24+1
        exceptional = 1499*fields
        power = 2048-exceptional.bit_length()
        assert exceptional < 1 << (2048-power)
        print("amplitude, entry bits, D bits, count bits, P < 2^-b", amplitude,
              entry.bit_length(), largest.bit_length(), exceptional.bit_length(), power)
        if amplitude > 1:
            assert entry == 1 << 24
    print("Lucas example bits, field, index bits", u.bit_length(), 5, unit(2990)[1].bit_length())


if __name__ == "__main__":
    ternary()
    orders()
    small_count()
    physical()
    pair_budget(energy())
    exceptions()
    joint()
