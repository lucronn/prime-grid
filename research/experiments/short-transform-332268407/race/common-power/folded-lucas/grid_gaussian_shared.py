"""A single elliptic sequence with the same terminal state at every prime label."""
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_pell_six import prime_pixels


def norm(r):
    k = 3*r+2
    return 901*prod(1+(15 << (k+j))**2 for j in range(r))


def coordinates(r, i):
    """The signed binary digits of i choose the Gaussian factors."""
    a, b = 30, 1
    for j in range(r):
        d = 15 << (3*r+2+j)
        if not (i >> j) & 1:
            d = -d
        a, b = a-d*b, b+d*a
    return a, b


def label(r, i, scale):
    a, b = coordinates(r, i)
    assert a*a+b*b == norm(r)
    n = (1+scale*a)**2+(scale*b)**2
    assert n % 15 == 2
    return n


def moments(word, r):
    """Decode the count and sums of signed positions and their squares."""
    k = 3*r+2
    radix = 1 << k
    count = (word//2)*pow(15, -1, radix//2) % (radix//2)
    assert count <= 1 << r
    word = (word-30*count)//radix
    first = -word*pow(15, -1, radix) % radix
    if first >= radix//2:
        first -= radix
    word = (word+15*first)//radix
    squares = (4**r-1)//3
    second = (count*squares-word*pow(15**3, -1, radix)) % radix
    return count, first, second


def locate(count, first, second, r):
    """For at most two hits the two moments identify the entire index set."""
    span = (1 << r)-1
    if count == 0:
        return []
    if count == 1:
        return [(first+span)//2]
    assert count == 2
    delta = isqrt(2*second-first**2)
    assert delta**2 == 2*second-first**2
    return [(first-delta+2*span)//4, (first+delta+2*span)//4]


def double(p, m):
    x, z = p
    xx = x*x % m
    zz = z*z % m
    return (xx+zz)**2 % m, (4*x*z % m)*(xx-zz) % m


def plus(p, q, m, difference=(4, 1)):
    """Use the projective abscissa of the known difference."""
    x, z = p
    y, w = q
    u, v = difference
    return v*((x*y+z*w) % m)**2 % m, u*((x*w-y*z) % m)**2 % m


def start(d, m, difference=(4, 1)):
    p, q = (fmpz(1), fmpz(0)), tuple(map(fmpz, difference))
    for bit in bin(d)[2:]:
        mid = plus(p, q, m, difference)
        if bit == "0":
            p, q = double(p, m), mid
        else:
            p, q = mid, double(q, m)
    return p


def normalized_start(d, bits):
    """For the low-bit check only, cancel a common four at every addition."""
    digits = bin(d)[2:]
    m = fmpz(1) << (bits+2*len(digits))
    p, q = (fmpz(1), fmpz(0)), (fmpz(4), fmpz(1))
    for bit in digits:
        x, z = plus(p, q, m)
        assert x % 8 == 0 and z % 8 == 4
        mid = x//4, z//4
        m >>= 2
        if bit == "0":
            p, q = double(p, m), mid
        else:
            p, q = mid, double(q, m)
    assert p[0] % 8 == 4 and p[1] % 2 == 1
    return p


def recurrence(x, z, s, m, *, extra_step=False):
    xx, zz = x*x % m, z*z % m
    u, v = (xx-zz) % m, (xx+zz) % m
    for _ in range(2*s-4+int(extra_step)):
        vv = v*v % m
        u, v = vv, (2*(u*u % m)-vv) % m
    return v


def aggregate(r, s, w, m):
    x, z = start(w*norm(r), m)
    return recurrence(x, z, s, m).gcd(m)


def readout(prime_product, r, s, w):
    k = 3*r+2
    modulus = 1 << (3*k)
    assert (prime_product-1) % (1 << (s+1)) == 0
    bits = int((prime_product >> (s+1)) % modulus)
    return moments(bits*pow(int(w % modulus), -1, modulus) % modulus, r)


def check_set(indices, r, decoded):
    signed = [2*i-((1 << r)-1) for i in indices]
    assert decoded == (len(indices), sum(signed), sum(t*t for t in signed))
    if len(indices) <= 2:
        assert locate(*decoded, r) == list(indices)


def width_check(r, s, w):
    assert w > 0 and gcd(int(w % 30), 30) == 1 and s >= 3*(3*r+2)+1
    c = norm(r)
    assert 16*w*w*c < 1 << s
    assert (pow(2, s, 15)*int(w % 15))**2 % 15 == 1


def overlap_bound(r):
    """Bound log2(product / lcm) using signed subproducts of the rotations."""
    k = 3*r+2
    height = 2*3**(r-1)*sum(k+4+j for j in range(r))
    differences = height//2
    conjugates = height+5*3**r
    imaginary_parts = (1 << r)*((norm(r).bit_length()+1)//2)
    return differences+conjugates+imaginary_parts


def collision(r, s, w, labels):
    """Two different subsets have the same raw low words and opposite decisions."""
    assert (r, s) == (4, 209)
    groups = {-1: [], 1: []}
    for i in range(16):
        a, b, c, d = [1 if (i >> j) & 1 else -1 for j in range(4)]
        sign = (a*d-b*c)//2
        if sign:
            groups[sign].append(i)
    left, right = groups[1], groups[-1]
    assert len(left) == len(right) == 4
    assert sum(coordinates(r, i)[0] for i in left) == sum(coordinates(r, i)[0] for i in right)
    m = prod(labels[i] for i in left)
    n = prod(labels[i] for i in right)
    assert (m-n) % (1 << (2*s)) == 0
    assert aggregate(r, s, w, m) == labels[13] and aggregate(r, s, w, n) == 1
    x, z = normalized_start(w*norm(r), 2*s-1)
    assert recurrence(x, z, s, fmpz(1) << (2*s-1)) == 1
    print("Equal low words, opposite decisions", left, right)


def target():
    r, s = 23, 117_691_511
    c = norm(r)
    w = fmpz.primorial_ui(1 << 25)//30
    width_check(r, s, w)
    assert (w.bit_length(), c.bit_length(), (w*c).bit_length()) == (48_402_915, 3962, 48_406_877)
    log_main = 2*s*arb(2).log()+2*arb(w).log()+arb(c).log()
    main = log_main/arb(10).log()
    assert main-arb(2)**-90 > 100_000_001 and main+arb(2)**-90 < 100_000_002
    print("Count, leading log10, odd scalar bits, final recurrence steps",
          1 << r, main, (w*c).bit_length(), 2*s-4)
    assert log_main/arb(2).log() > 332_192_813+arb(2)**-90
    product_bits = 332_192_813 << r
    lost = overlap_bound(r)
    min_bytes = (product_bits-lost)//8
    traffic_years = min_bytes*(2*s-4)/(320e9*365*86400)
    assert lost == 186_702_541_446_389 and min_bytes > 324_990_000_000_000
    print("Product TB, minimum lcm TB, one-write years", product_bits/8e12,
          min_bytes/1e12, traffic_years)
    k = 3*r+2
    span = (1 << r)-1
    test = (0, 1, 2, 23, 128, 271828, 3999999, 1 << 22, span-1, span)
    words = {i: coordinates(r, i)[0] for i in test}
    for i in test:
        a, b = coordinates(r, i)
        assert a*a+b*b == c and a % 15 == 0 and b % 15 == 1
    for subset in [test]+[t for n in range(3) for t in combinations(test, n)]:
        modulus = 1 << (3*k)
        bits = int((w % modulus)*sum(words[i] for i in subset) % modulus)
        word = bits*pow(int(w % modulus), -1, modulus) % modulus
        check_set(subset, r, moments(word, r))
    print("Large readout controls", 57, "word bits", 3*k)


def controls():
    r = 4
    w = prod(p for p in prime_pixels(256) if 5 < p <= 19)
    s0 = (w*w*norm(r)).bit_length()+5
    if (pow(2, s0, 15)*w)**2 % 15 != 1:
        s0 += 1
    totals = [0, 0, 0]
    curve = euler = 0
    verified = []
    for s in [*range(s0, s0+32, 2), 375]:
        width_check(r, s, w)
        scale = w << s
        labels = [fmpz(label(r, i, scale)) for i in range(1 << r)]
        m = prod(labels)
        assert m//lcm(*labels) < 1 << overlap_bound(r)
        t = process_time()
        joint = aggregate(r, s, w, m)
        curve += process_time()-t
        t = process_time()
        live = [i for i, n in enumerate(labels) if pow(fmpz(3), (n-1)//2, n) == n-1]
        euler += process_time()-t
        assert joint == prod(labels[i] for i in live)
        check_set(live, r, readout(joint, r, s, w))
        if s == 209:
            collision(r, s, w, labels)
        totals[min(2, len(live))] += 1
        verified.extend((s, i) for i in live)
    assert totals == [10, 6, 1]
    assert verified == [(209, 13), (211, 1), (215, 15), (225, 8), (227, 13),
                        (229, 11), (375, 6), (375, 7)]
    print("Reduced prime locations", verified)
    print("Empty, singleton, multiple", totals, "joint s, Euler s", curve, euler)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 144
    target()
    controls()
