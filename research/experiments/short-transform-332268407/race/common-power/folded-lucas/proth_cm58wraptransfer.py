"""Sublinear weighted product and logarithmic derivative on a quadratic progression."""

from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, nmod_poly

FIRST = 3073
COUNT = 1 << 26
M = 332_192_807
# Independent full streams, in the order (prime, q, H, D, U).
PROJECTIONS = (
    (1_000_000_007, 157626560, 902172309, 303640463, 729689924),
    (998_244_353, 997222412, 700571777, 402711819, 976557140),
    (810_310_997, 258644439, 0, 606094570, 328344750),
)


def stream(first, count, c, q, modulus):
    """Small independent reference and the remaining short block."""
    h, d, u = 1, 0, 0
    for i in range(count):
        s = first+6*i
        n = (1+c*s*s) % modulus
        u = (u*n+h*pow(q, s*s, modulus)) % modulus
        d = (d*n+h) % modulus
        h = h*n % modulus
    return h, d, u


def initial_blocks(first, width, c, modulus):
    """Tabulate 2b+1 blocks including each product with one term omitted."""
    products, derivatives = [], []
    omitted = [[] for _ in range(width)]
    for j in range(2*width+1):
        base = first+6*width*j
        labels = [(1+c*(base+6*i)**2) % modulus for i in range(width)]
        prefix = [1]
        for label in labels:
            prefix.append(prefix[-1]*label % modulus)
        suffix, total = 1, 0
        for i in range(width-1, -1, -1):
            value = prefix[i]*suffix % modulus
            omitted[i].append(value)
            total += value
            suffix = suffix*labels[i] % modulus
        products.append(prefix[-1])
        derivatives.append(total % modulus)
    return products, derivatives, omitted


def weighted_series(poly, omitted, first, q, modulus, count):
    """Sum polynomial times geometric sequences by a tree of rational additions."""
    width = len(omitted)
    length = 2*width+1
    fractions = []
    for i, column in enumerate(omitted):
        ratio = pow(q, 72*width*i, modulus)
        weight = pow(q, 12*first*i+36*i*i, modulus)
        terms = []
        for value in column:
            terms.append(weight*value % modulus)
            weight = weight*ratio % modulus
        den = poly([1, -ratio])**length
        fractions.append((den.mul_low(poly(terms), length), den))
    while len(fractions) > 1:
        merged = []
        for j in range(1, len(fractions), 2):
            a, b = fractions[j-1]
            c, d = fractions[j]
            merged.append((a*d+b*c, b*d))
        if len(fractions) % 2:
            merged.append(fractions[-1])
        fractions = merged
    num, den = fractions[0]
    return num.mul_low(den.inverse_series_trunc(count), count)


def transfer(count, c, q, modulus, first=FIRST, width=None):
    """Return H, D and U mod any integer >= 2. The first multiplier is 'first'."""
    if count < 0 or first < 0 or modulus < 2:
        raise ValueError("require nonnegative count and first, and modulus >= 2")
    if width is None:
        width = 1 << (max(0, count.bit_length()-1)//3)
    if width < 1:
        raise ValueError("width must be positive")
    c %= modulus
    q %= modulus
    blocks, tail = divmod(count, width)
    length = 2*width+1
    if blocks <= length:
        return stream(first, count, c, q, modulus)

    if modulus < 1 << 64:
        def poly(coefficients):
            return nmod_poly(coefficients, modulus)
    else:
        poly = fmpz_mod_poly_ctx(modulus)

    products, derivatives, omitted = initial_blocks(first, width, c, modulus)
    den = poly([1, -1])**length
    inv = den.inverse_series_trunc(blocks)
    h_values = den.mul_low(poly(products), length).mul_low(inv, blocks)
    d_values = den.mul_low(poly(derivatives), length).mul_low(inv, blocks)
    u_values = weighted_series(poly, omitted, first, q, modulus, blocks)

    # The common quadratic phase q^((first+6bj)^2) was left outside the sum.
    weight = pow(q, first*first, modulus)
    ratio = pow(q, 12*first*width+36*width*width, modulus)
    step = pow(q, 72*width*width, modulus)
    h, d, u = 1, 0, 0
    for j in range(blocks):
        product = int(h_values[j])
        u = (u*product+h*weight*int(u_values[j])) % modulus
        d = (d*product+h*int(d_values[j])) % modulus
        h = h*product % modulus
        weight = weight*ratio % modulus
        ratio = ratio*step % modulus
    if tail:
        a, b, v = stream(first+6*blocks*width, tail, c, q, modulus)
        return h*a % modulus, (d*a+h*b) % modulus, (u*a+h*v) % modulus
    return h, d, u


def controls():
    tested = nonunit_q = nonunit_h = nonunit_d = 0
    for modulus in (2**10, 3, 9, 25, 29, 37**2, 37*61, 2**31-1, 2**64-1, (1 << 85)*35):
        for m in (127, 1057):
            c = 29*pow(2, m, modulus)
            for n, width in ((9, 1), (216, 6), (515, 8), (83, 5)):
                for q in (0, 1, 2, 3**29, pow(3, 29 << (m-2), modulus)):
                    first = FIRST+6*(n % 7)
                    result = transfer(n, c, q, modulus, first, width)
                    assert result == stream(first, n, c, q, modulus)
                    nonunit_q += gcd(q, modulus) > 1
                    nonunit_h += gcd(result[0], modulus) > 1
                    nonunit_d += gcd(result[1], modulus) > 1
                    tested += 1
    assert transfer(0, 0, 0, 4) == (1, 0, 0)
    assert transfer(1, 1, 0, 4) == (2, 1, 0)
    assert min(nonunit_q, nonunit_h, nonunit_d) > 0
    print("Blocked controls, nonunit q, H, D", tested, nonunit_q, nonunit_h, nonunit_d)


def projected(m, count, prime):
    assert prime > 3 and fmpz(prime).is_prime()
    c = 29*pow(2, m, prime)
    q = pow(3, 29*pow(2, m-2, prime-1), prime)
    return (q, *transfer(count, c, q, prime))


def collision():
    prime = 2**31-1
    for m in (127, 1057):
        folded = projected(m, 9, prime)
        assert folded == (1570010373, 1625349058, 469126954, 2128072353)
        labels = [1+(29*(FIRST+6*i)**2 << m) for i in range(9)]
        h = prod(labels)
        q = int(pow(fmpz(3), 29 << (m-2), fmpz(h)))
        result, d, u = transfer(9, 29 << m, q, h, width=1)
        assert result == 0 and gcd(d, h) == 1
        ratio = u*pow(d, -1, h) % h
        assert all(ratio % n == pow(3, (n-1)//4, n) for n in labels)
        g = gcd(h, u*u+d*d)
        hits = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
        assert g == prod(labels[i] for i in hits)
        print("M, canonical U and ratio mod prime, GCD mod prime, hits",
              m, u % prime, ratio % prime, g % prime, hits)


def target():
    for p, *expected in PROJECTIONS:
        start = process_time()
        q, h, d, u = projected(M, COUNT, p)
        assert [q, h, d, u] == expected
        ratio = u*pow(d, -1, p) % p
        if h == 0:
            s = FIRST+6*21_505_679
            assert (1+29*s*s*pow(2, M, p)) % p == 0
            assert ratio == pow(q, s*s, p)
        print("Prime, q, H, D, U, U/D, CPU", p, q, h, d, u, ratio,
              process_time()-start, flush=True)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    controls()
    collision()
    print("Control CPU", process_time()-begin, flush=True)
    target()
    print("Total CPU", process_time()-begin)
