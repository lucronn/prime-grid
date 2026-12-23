"""Independent checks of the overlapping-label and bilinear count probes."""

from collections import Counter
from fractions import Fraction
from math import gcd, prod, log
from time import process_time

from flint import ctx, fmpz

from proth_cm58renew import BITS, MOD, SIZE, decode, weight


def v2(x):
    assert x
    return (x & -x).bit_length()-1


def residue(numerator, denominator, bits):
    shift = v2(denominator)
    assert numerator % (1 << shift) == 0
    modulus = 1 << bits
    return (numerator >> shift)*pow(denominator >> shift, -1, modulus) % modulus


def bilinear_ratio(factors, y):
    """B_A(y) / phi(A) by prime-power counts."""
    ratio = Fraction(1)
    for p, a in factors.items():
        power = 0
        while power < a and y % p == 0:
            y //= p
            power += 1
        if power == a:
            ratio *= a+Fraction(p, p-1)
        else:
            ratio *= power+1
    return ratio


def direct():
    labels = (17, 65, 25)
    A = prod(labels)
    marks = (23, 41, 57)
    total = tangent = exact = units = 0
    for x in range(A):
        local = [int(gcd(x, n) == 1) for n in labels]
        total += prod(z+t for z, t in zip(local, marks))
        tangent += sum(t*prod(local[:i]+local[i+1:]) for i, t in enumerate(marks))
        g = gcd(x, A)
        if g in labels:
            exact += marks[labels.index(g)]
        units += g == 1
    assert units == int(fmpz(A).euler_phi())
    predicted = 0
    for mask in range(1 << len(labels)):
        indices = [j for j in range(len(labels)) if mask >> j & 1]
        marked = prod(labels[j] for j in indices)
        predicted += prod(marks[j] for j in indices)*marked*int(fmpz(A//marked).euler_phi())
    assert total == predicted
    assert tangent == sum(n*t*int(fmpz(A//n).euler_phi()) for n, t in zip(labels, marks))
    assert exact == sum(t*int(fmpz(A//n).euler_phi()) for n, t in zip(labels, marks))
    print("Direct residue count, U, affine, tangent, exact", A, units, total, tangent, exact)

    count = 0
    for A in (45, 105, 225, 233):
        values = Counter(x*z % A for x in range(A) for z in range(A))
        factors = {int(p): int(e) for p, e in fmpz(A).factor()}
        for y in range(A):
            assert values[y] == values[1]*bilinear_ratio(factors, y)
            count += 1
        if A == 233:
            period = [values[(1+232*(1+6*t)**2) % A] for t in range(A)]
            forward = Fraction(sum(v << j for j, v in enumerate(period)), 1-(1 << A))
            reverse = Fraction(sum(period[-j] << (A-j) for j in range(1, A+1)), (1 << A)-1)
            assert forward == -reverse
            assert all(period[-j] == values[1] for j in range(1, 78))
            assert period[-78] != values[1]
    print("Direct bilinear targets and exact forward/reverse period", count, A)


def controls():
    # Two composite labels share 37, exercising the overlap terms.
    rows = [(73, 0), (89, 0), (167, 0), (168, 0), (173, 0),
            (773, 37), (789, 61), (958, 37), (17_819_131, 16_788_067)]
    labels = [1+(29*(3073+6*i)**2 << 295) for i, _ in rows]
    factors = []
    for n, (_, p) in zip(labels, rows):
        ps = [p, n//p] if p else [n]
        assert prod(ps) == n and all(fmpz(x).is_prime() for x in ps)
        factors.append(ps)
    tags = (3, 5, 7, 11, 13, 17, 19, 23, 29)
    full = (1 << len(rows))-1
    sets = [[j for j in range(len(rows)) if m >> j & 1] for m in range(full+1)]
    products, units, marked = [], [], []
    for indices in sets:
        A = prod(labels[j] for j in indices)
        U = A
        for p in {p for j in indices for p in factors[j]}:
            U = U//p*(p-1)
        products.append(A)
        units.append(U)
        marked.append(prod((labels[j]-1)*(2*tags[j]-1) for j in indices))

    for mask, indices in enumerate(sets[1:], 1):
        u = units[mask]
        prime_indices = [j for j in indices if len(factors[j]) == 1]
        prime_labels = [rows[j][0] for j in prime_indices]
        expected = sum(map(weight, prime_labels))
        value = tangent = exact = pairs = 0
        subset = mask
        while True:
            value += marked[subset]*products[subset]*units[mask ^ subset]
            if not subset:
                break
            subset = (subset-1) & mask
        assert v2(value)-v2(u) == len(prime_indices)
        odd = residue(value >> v2(value), u >> v2(u), 124)
        assert odd == prod(tags[j] for j in prime_indices)
        for j in indices:
            n = labels[j]
            scale = (n-1)*weight(rows[j][0])
            reduced_u = units[mask ^ (1 << j)]
            exact += scale*reduced_u
            tangent += scale*n*reduced_u
            local = Counter(p for k in indices for p in factors[k] if p in factors[j])
            population = u*bilinear_ratio(local, n)
            assert population.denominator == 1
            pairs += scale*population.numerator
        for output in (exact, tangent, pairs):
            assert residue(output, u, BITS) == expected % MOD
        amount, decoded = decode(expected % MOD)
        assert amount == len(prime_labels)
        assert decoded == (prime_labels if amount <= 4 else None)
    print("All subset controls", full, "product bits, v2(U)", products[full].bit_length(),
          v2(units[full]))
    local = Counter(p for ps in factors for p in ps)
    score = sum(weight(rows[j][0])*(2/bilinear_ratio(local, n))**173
                for j, n in enumerate(labels))
    assert round(score) == sum(weight(i) for i, p in rows if not p)
    return products[full], units[full], local


def lanes(A, U, local, width=1024, ramification=5):
    """Assemble integer numerator lanes, clearing their common scale only at the end."""
    precision = (width+ramification-1)//ramification
    stop = ramification*(v2(U)+precision)
    sums = [0]*ramification
    weighted = [0]*ramification
    for t in range(stop):
        k = 29*(3073+6*t)**2
        y = 1+(k << 295)
        g = gcd(y, A)
        count = U
        if g > 1:
            pop = U*bilinear_ratio(local, g)
            assert pop.denominator == 1
            count = pop.numerator
        power, lane = divmod(t, ramification)
        sums[lane] += count << power
        weighted[lane] += k*count << power
    decoded = []
    direct = []
    for lane in range(ramification):
        bits = (width-1-lane)//ramification+1
        word = residue(sums[lane] << 295, U, bits)
        integer = residue(weighted[lane] << 295, U, bits)
        for j in range(bits):
            t = lane+j*ramification
            if word >> j & 1:
                decoded.append(t)
                k = 29*(3073+6*t)**2
                word -= pow(k, -1, 1 << bits) << j
            if integer >> j & 1:
                direct.append(t)
        assert word % (1 << bits) == 0
    assert sorted(decoded) == sorted(direct) == [73, 89, 167, 168, 173]
    print("Periodic check, visited, retained bits, lanes, hits", stop, width,
          ramification, sorted(decoded))


def target():
    exponent = 332_192_807
    degree = 1_309
    bound = (exponent+63)*SIZE
    assert bound < 2**55 and degree*bound+SIZE < 2**66
    assert 29*(3073+6*2**66)**2 < 1 << 143
    assert exponent-31-6460*143 > 6461*51_272
    assert degree*51_273 > SIZE and 51_273 < 51_353
    assert 6*2**24 < 2**27
    for n, bits in ((SIZE+1, 31), (13_876_597, 28)):
        assert n*(log(n)+log(log(n))) < 2**bits
    print("Maximum product bit bound, largest lane, gap", bound,
          (SIZE+degree-1)//degree, 51_273)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    direct()
    lanes(*controls())
    target()
    print("Internal CPU", round(process_time()-start, 6))
