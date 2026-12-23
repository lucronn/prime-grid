"""Three power-of-two scalar passes, including a cyclic octet in the center."""

from math import isqrt, prod
from random import Random

from prime_norm_window_reciprocal_prune import eight


W = 4096
N = W*W
LIVE = 8_304_821
FIELDS = (3_942_645_761, 4_076_863_489, 4_194_304_001)
R = 1 << 32
MASK = R-1


def primitive(p):
    assert all(p % d for d in range(3, isqrt(p)+1, 2))
    assert (p-1) % N == 0
    for seed in range(2, 100):
        w = pow(seed, (p-1)//N, p)
        if pow(w, N//2, p) == p-1:
            return w
    raise AssertionError("missing root")


def complex_square(a, b):
    return (a+b)*(a-b), 2*(a*b)


def center(x, p, three_squares=False):
    """Return eight times the cyclic square, with no roots or division."""
    a, b, c, d = (x[j]+x[j+4] for j in range(4))
    pos, neg = a+c, a-c
    right, left = b+d, b-d
    total, diff = (pos+right)**2, (pos-right)**2
    even, odd = total+diff, total-diff
    u, v = 2*((neg+left)*(neg-left)), 4*(neg*left)
    cyclic = [even+u, odd+v, even-u, odd-v]

    a, b, c, d = (2*(x[j]-x[j+4]) for j in range(4))
    if three_squares:
        ar, ai = complex_square(a, c)
        br, bi = complex_square(b, d)
        cr, ci = complex_square(a+b, c+d)
        negative = [ar-bi, cr-ar-br, ai+br, ci-ai-bi]
    else:
        ac, bd = a+c, b+d
        ab, cd = a*b, c*d
        negative = [ac*(a-c)-2*b*d, 2*(ab-cd), bd*(b-d)+2*a*c, 2*(ac*bd-ab-cd)]
    return [(s+sign*t) % p for sign in (1, -1) for s, t in zip(cyclic, negative)]


def binary(data, powers, p, direction):
    """The 512-point subpass with the Metal octal permutations."""
    assert len(data) == len(powers) == 512

    def exchange(values, step, inverse):
        out = [0]*512
        for d in range(64):
            column = d-d % step
            base = 8*column + d % step
            if inverse:
                x = [values[base+step*k] for k in range(8)]
                if column:
                    for k in range(1, 8):
                        x[k] = x[k]*powers[-column*k] % p
                out[d::64] = eight(x, powers[-64], p)
            else:
                x = eight(values[d::64], powers[64], p)
                for k, value in enumerate(x):
                    if column and k:
                        value = value*powers[column*k] % p
                    out[base+step*k] = value
        return out

    if direction != "inverse":
        data = exchange(exchange(data, 1, False), 8, False)
    for d in range(64):
        x = data[d::64]
        if direction == "square":
            data[d::64] = center(x, p)
        else:
            data[d::64] = eight(x, powers[64 if direction == "forward" else -64], p)
    if direction != "forward":
        data = exchange(exchange(data, 8, True), 1, True)
    return data


def width(x, roots, p, inverse=False):
    """One fixed b in index 4096a+b. The stored frequency is q+8v."""
    inside = roots[::8]
    out = [0]*W
    if inverse:
        for q in range(8):
            data = binary(x[q::8], inside, p, "inverse")
            for d, value in enumerate(data):
                out[512*q+d] = value*roots[-q*d] % p if q*d else value
        for d in range(512):
            out[d::512] = eight(out[d::512], roots[-512], p)
    else:
        columns = [0]*W
        for d in range(512):
            group = eight(x[d::512], roots[512], p, padded=True)
            for q, value in enumerate(group):
                columns[512*q+d] = value*roots[q*d] % p if q*d else value
        for q in range(8):
            out[q::8] = binary(columns[512*q:512*q+512], inside, p, "forward")
    return out


def height(x, u, low, roots, p):
    """Square one width frequency modulo Z^4096 - omega^(4096*u)."""
    def split(index):
        hi, lo = divmod(index % N, W)
        return low[lo]*roots[hi] % p

    def outer(values, inverse):
        out = [0]*W
        sign = -1 if inverse else 1
        second = [split(sign*1024*(u+W*j)) for j in range(2)]
        third = [split(sign*512*(u+W*j)) for j in range(4)]
        for e in range(512):
            first = [split(sign*u*(e+2048*t)) for t in range(2)]
            a = values[e::512]
            temp = [0]*8
            if inverse:
                a = [v*roots[-k*e] % p if k*e else v for k, v in enumerate(a)]
                for k in range(4):
                    s, t = a[k], a[k+4]
                    a[k], a[k+4] = (s+t) % p, (s-t)*third[k] % p
                for j in range(2):
                    for i in range(2):
                        pos = 4*i+j
                        s, t = a[pos], a[pos+2]
                        temp[2*i+j], temp[2*i+j+4] = (s+t) % p, (s-t)*second[j] % p
                for i in range(4):
                    s, t = temp[2*i], temp[2*i+1]
                    out[e+512*i] = (s+t)*first[0] % p
                    out[e+512*i+2048] = (s-t)*first[1] % p
            else:
                for i in range(4):
                    s, t = a[i]*first[0] % p, a[i+4]*first[1] % p
                    temp[2*i], temp[2*i+1] = (s+t) % p, (s-t) % p
                for j in range(2):
                    for i in range(2):
                        pos = 4*i+j
                        s, t = temp[2*i+j], temp[2*i+j+4]*second[j] % p
                        a[pos], a[pos+2] = (s+t) % p, (s-t) % p
                for k in range(4):
                    s, t = a[k], a[k+4]*third[k] % p
                    out[e+512*k] = (s+t)*roots[k*e] % p if k*e else (s+t) % p
                    out[e+512*k+2048] = (s-t)*roots[(k+4)*e] % p if e else (s-t) % p
        return out

    y = outer(x, False)
    inside = roots[::8]
    for k in range(8):
        y[512*k:512*k+512] = binary(y[512*k:512*k+512], inside, p, "square")
    return outer(y, True)


def verify(p):
    omega = primitive(p)
    low = [pow(omega, j, p) for j in range(W)]
    roots = [pow(omega, W*j, p) for j in range(W)]
    rng = Random(p)
    for _ in range(128):
        x = [rng.randrange(p) for _ in range(8)]
        expected = [8*sum(x[i]*x[k-i] for i in range(8)) % p for k in range(8)]
        assert center(x, p) == center(x, p, three_squares=True) == expected

    # Both sides of the partial last input row, including its last nonzero.
    for b in (0, LIVE % W - 1, LIVE % W, W-1):
        limit = (LIVE-1-b)//W
        active = [0, 1, 63, 511, 512, 1023, 1536, limit]
        x = [0]*W
        for j in active:
            x[j] = rng.randrange(p)
        y = width(x, roots, p)
        assert y == [sum(x[j]*roots[(j*k) % W] for j in active) % p for k in range(W)]
        assert width(y, roots, p, True) == [W*v % p for v in x]

    for u in (0, 1, 7, 8, 2048, W-1):
        active = [0, 1, 63, 255, 511, 512, 1023, 1024, 2048, 3071, 4094, 4095]
        x = [0]*W
        for j in active:
            x[j] = rng.randrange(p)
        expected = [0]*W
        for i in active:
            for j in active:
                carry, k = divmod(i+j, W)
                expected[k] += x[i]*x[j]*(roots[u] if carry else 1)
        assert height(x, u, low, roots, p) == [W*v % p for v in expected]
    print("prime, root, center, widths, heights", p, omega, 128, 4, 6)


def reduce_word(value, p):
    """Montgomery reduction, including a signed input high word."""
    hi, lo = divmod(value, R)
    if hi < 0:
        hi += p
    assert 0 <= hi < p
    correction = ((lo*(2-p)) & MASK)*p >> 32
    return hi-correction + (p if hi < correction else 0)


def canonical(d, p):
    magnitude = abs(d)
    q = magnitude*((1 << 48)//p) >> 48
    rem = magnitude-q*p
    assert 0 <= rem < R
    if rem >= p:
        rem -= p
    return p-rem if d < 0 and rem else rem


def check_encoding():
    """Both input scales through quadratic terms and centered Garner."""
    p, q, r = FIELDS
    modulus = prod(FIELDS)
    assert p < q < r and p*q < r*R
    assert (25_926 << 80) < p*q*(r//2)
    rng = Random(4096)
    digits = [sign*((1 << bits)+offset) for bits in (0, 31, 32, 39, 40, 41)
              for offset in (-1, 0, 1) for sign in (-1, 1)]
    digits.extend([1-(1 << 42), (1 << 42)-1])
    digits.extend(rng.randrange(1-(1 << 42), 1 << 42) for _ in range(1024))
    radius = modulus//2
    endpoints = [0, 1, p-1, p, p*q-1, p*q, radius-1, radius]
    extremes = [sign*x for x in endpoints for sign in (1, -1)]
    for k, encode in ((0, canonical), (-1, reduce_word)):
        scales = [pow(R, k, m) for m in FIELDS]
        factors = [pow(R, 2-2*k, m)*pow(N*prefix, -1, m) % m
                   for m, prefix in zip(FIELDS, (1, p, p*q))]
        subtract_first = R*pow(p, -1, q) % q
        subtract_pair = R**2*pow(p*q, -1, r) % r

        def garner(raw):
            a, partial, last = [reduce_word(x*f, m)
                                for x, f, m in zip(raw, factors, FIELDS)]
            b = (partial-reduce_word(a*subtract_first, q)) % q
            pair = a+p*b
            known = reduce_word(reduce_word(pair, r)*subtract_pair, r)
            c = (last-known) % r
            full = pair+p*q*c
            signed = full-modulus if full > radius else full
            if abs(signed) < (25_926 << 80):
                assert (c > r//2) == (signed < 0)
            return signed

        for d in digits:
            other = rng.choice(digits)
            raw = []
            for m, scale in zip(FIELDS, scales):
                a, b = encode(d, m), encode(other, m)
                assert a == d*scale % m and b == other*scale % m
                raw.append(N*reduce_word(a*b, m) % m)
            assert garner(raw) == d*other
        for exact in extremes:
            raw = [exact*N*pow(R, 2*k-1, m) % m for m in FIELDS]
            assert garner(raw) == exact
        print("input scale exponent, pairs, signed endpoints", k, len(digits), len(extremes))


def counts():
    assert 2*LIVE-1 <= N and LIVE <= N//2
    skips = sum((d-d % step)*k == 0 for step in (1, 8) for d in range(64) for k in range(1, 8))
    assert skips == 63
    binary_products = 64*(3*4+2*7)-skips
    width_products = 8*binary_products + 512*4 + 511*7
    height_products = 8*binary_products + 512*(2+8+8) + 511*7
    setup = 2*6*W
    centers = N//8
    products = 2*W*(width_products+height_products) + N + setup - 5*centers
    adds = 16*centers*26 - centers*(10+2*2+2)
    references = 4*(N//512)*(64*3+64*14-skips) + 2*W*(512*(1+4)+2*511*7)
    references += 2*setup - 2*centers
    traffic = 20*N + 8*LIVE
    assert (products, adds, references) == (367_067_136, 838_860_800, 209_829_888)
    print("products, adds, table references, surface bytes", products, adds, references, traffic)
    old = 450_350_394
    matched = old-5*(18 << 20)//8-9_227_578-2*(7*4608+8*4096)
    print("product savings vs 18M published, matched center, encoder and unity skips",
          f"{1-products/old:.6%}", f"{1-products/matched:.6%}")
    print("three complex squares option: products, adds", products-centers, adds+4*centers)


if __name__ == "__main__":
    for field in FIELDS:
        verify(field)
    check_encoding()
    counts()
