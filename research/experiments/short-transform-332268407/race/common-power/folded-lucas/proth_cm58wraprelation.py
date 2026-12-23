"""Check the sparse relation bounds and the two branches of the carry argument."""

from itertools import product
from math import factorial, gcd, prod
from time import process_time

M = 332_192_807
MAX_R = 11_187_444
ORDER = 1_955


def bounds(r, b, k, w, bits_k, bits_w):
    """All logarithmic estimates are in bits. No prize-size integers are built."""
    assert k <= w < r//2 and 3*r < k*2**(bits_k-29)
    assert 3*r < w*2**(bits_w-29)
    m = b+1
    assert m <= 2048
    e = m*bits_k*k+factorial(m).bit_length()+82
    last = e+1+bits_w*w+(b+3).bit_length()
    assert last < M
    return last


def at_scale():
    assert 3073+6*(2**26-1) < 2**29
    assert 29*(MAX_R+10)+24+7_756_645 <= M+28
    assert MAX_R+11 < 2**24
    assert 29*MAX_R+7_750_000+10*53+4 < M
    assert 20*(9_000_000-2**18) > (M+5)//2+84
    assert (ORDER+1)*2**64 < 2**80
    for r, b, k, rate in ((MAX_R, 10, 733_300, 35), (5_169_700, 11, 700_000, 34)):
        w = 2*k
        last = bounds(r, b, k, w, rate, rate-1)
        deficient = (k+2-b)//2
        full = (w+2-b)//4
        print("Max r, quotient degree, bit bound, support by branch",
              r, b, last, deficient, full)
        # For a recurrence the low support lies entirely inside [0,ORDER).
        b += ORDER
        k = ORDER+b+5
        rate = 43 if r == MAX_R else 41
        last = bounds(r, b, k, k, rate, rate)
        assert k > ORDER+b and k > ORDER+2+b+2
        print("Order, quotient degree, window cutoff, bit bound", ORDER, b, k, last)


def multiply(left, right):
    coeffs = [0]*(len(left)+len(right)-1)
    for j, x in enumerate(left):
        for k, y in enumerate(right):
            coeffs[j+k] += x*y
    return coeffs


def fundamental(roots):
    out = [1]
    for s in roots:
        out = multiply(out, [1, -s])
    return out


def at(poly, j):
    return poly[j] if 0 <= j < len(poly) else 0


def normalize(poly, c):
    out, carries = [], []
    j = 0
    while j < len(poly) or any(carries[-2:]):
        value = at(poly, j)-at(carries, j-2)
        digit = (value+c//2) % c-c//2
        out.append(digit)
        carries.append((value-digit)//c)
        j += 1
    while out and out[-1] == 0:
        out.pop()
    return out, carries


def quadratic(poly, c):
    """Independent reduction modulo X^2+C via Horner's rule."""
    x, y = 0, 0
    for coeff in reversed(poly):
        x, y = coeff-c*y, x
    return x, y


def recover(f, p, c):
    x, y = quadratic(f, c)
    u, v = quadratic(p, c)
    norm = u*u+c*v*v
    re, rem = divmod(x*u+c*y*v, norm)
    im, residue = divmod(y*u-x*v, norm)
    assert not rem and not residue
    return re, im


def support(poly, stop):
    return {j for j, coeff in enumerate(poly[:stop+1]) if coeff}


def expanded(poly, stop):
    places = support(poly, stop)
    return places | {j+2 for j in places}


def check_case(roots, p, c, q, k, w, strict=False):
    """Two-column Cramer and nullspace checks, including both signs."""
    r = len(roots)
    raw = multiply(p, q)
    f, carries = normalize(raw, c)
    assert recover(f, p, c) == q
    for s in roots:
        n = 1+c*s*s
        value = 0
        for coeff in f:
            value = (value*s+coeff) % n
        assert value == 0
    for j in range(max(len(raw), len(f), len(carries)+2)):
        assert at(raw, j)-at(f, j) == c*at(carries, j)+at(carries, j-2)
    if strict:
        assert len(f) <= r+3 and prod(map(abs, roots))**2 > 16*c
    if c >= 8:
        doubled = normalize([2*x for x in f], c)[0]
        assert support(doubled, w) <= expanded(f, w)
    zeros = [j for j in range(k+1) if not at(f, j)]
    if zeros:
        j = zeros[0]
        x, y = p[j], at(p, j-1)
        for i in zeros[1:]:
            u, v = p[i], at(p, i-1)
            delta = x*v-y*u
            if delta:
                def cramer(shift):
                    z, t = at(carries, j-shift), at(carries, i-shift)
                    return [z*v-y*t, x*t-z*u]

                high, low = cramer(0), cramer(2)
                assert [delta*a for a in q] == [c*a+b for a, b in zip(high, low)]
                t = low+[-a for a in high]
                pt = multiply(p, t)
                scaled = [delta*a for a in f]
                reduced = normalize(scaled, c)[0]
                assert normalize(pt, c)[0] == reduced
                assert 2*len(support(pt, w)) >= w+1-3
                if strict:
                    assert abs(delta)+1 < c//2
                    assert max(map(abs, pt[:w+1])) < c//2
                    assert all(at(reduced, h) == at(pt, h) for h in range(w+1))
                    assert support(pt, w) <= expanded(f, w)
                return "full"
        null = [y, -x]
    else:
        null = [1, 0]
    assert any(null)
    pr = multiply(p, null)
    assert support(pr, k) <= support(f, k)
    assert 2*len(support(pr, k)) >= k+1-1
    return "deficient"


def select(c, size, multiple=1, start=3073, step=6):
    roots = []
    modulus = 1
    for i in range(10000):
        s = start+step*i
        n = 1+c*s*s
        if s % multiple == 0 and gcd(modulus, n) == 1:
            roots.append(s)
            modulus *= n
            if len(roots) == size:
                return roots
    raise AssertionError("Too few coprime labels")


def examples():
    # Cramer's two low rows have P_1 and P_2 divisible by 29.
    c = 29 << 511
    roots = select(c, 30, 29)
    assert max(roots) < 2**16
    assert 2*44+2+82+1+132+3 < 511
    for mixed in (False, True):
        signed = [(-1 if mixed and j % 3 == 0 else 1)*s for j, s in enumerate(roots)]
        p = fundamental(signed)
        assert p[1]**2 != p[2]
        assert check_case(signed, p, c, (c//29, 0), 2, 6, True) == "full"
        assert check_case(signed, p, c, (1, -p[1]), 2, 6, True) == "deficient"
    print("Strict checks at M=511", 4)
    labels = select(c, 2)
    s, t = labels
    n = 1+c*s*s
    other = 1+c*t*t
    # A mixed sign modulo two coprime odd factors gives a proper factor.
    z = 1-2*n*pow(n, -1, other)
    assert (z*z-1) % (n*other) == 0 and gcd(z-1, n*other) == n
    counts = {"full": 0, "deficient": 0}
    for c in (4, 8, 16):
        roots = select(c, 5, start=1, step=2)
        for signs in product((-1, 1), repeat=len(roots)):
            signed = [sign*s for sign, s in zip(signs, roots)]
            p = fundamental(signed)
            for q in product(range(-c//2, c//2), repeat=2):
                if any(q):
                    counts[check_case(signed, p, c, q, 3, 4)] += 1
    assert sum(counts.values()) == 10_656 and min(counts.values()) > 0
    print("Small-radix identities", counts)


if __name__ == "__main__":
    start = process_time()
    at_scale()
    examples()
    print("CPU", process_time()-start)
