"""Exact half-width trace updates for Prime Grid strip candidates."""
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_record_neighbor import seed
from grid_record_strip import A, J, MASK, P, S, SHA, V, certificate

GOLD = (1 << 64)-(1 << 32)+1
ROOT = (1 << 24)+(1 << 8)-(1 << 40)
RADIX = 1 << 20


def reduced_gcd(p, t, v):
    """Compute gcd(1+v*2^(p+t), 2^p-1) using only short moduli."""
    delta = 444*t-223*p
    e = (v**444 << delta)-1
    g = gcd(pow(2, p, abs(e))-1, e)
    return gcd(1+v*pow(2, p+t, g), g), e, g


def square_root(a, p, t, v):
    """Scaled implementation. All inverse moduli are bounded by max(a, |e|)."""
    common, e, g = reduced_gcd(p, t, v)
    d = 1 << p
    b = 1 << t
    m = d-1
    z = 1+v*b*d
    y = a*b*m
    n = 2*y*y-z*z
    if common > 1 or gcd(a, z) > 1:
        return None
    # z*w = -e modulo m. Divide out g and solve first modulo m/g.
    w = sum((-v)**i << (i*t % p) for i in range(444)) % m
    assert (z*w+e) % m == 0 and w % g == 0
    modulus = abs(e)//g
    c = (w//g)*pow(m//g, -1, modulus) % modulus
    h = (c*m-w)//e
    assert (h*z-1) % (m//g) == 0
    adjust = ((1-h*z)*g//m)*pow(z, -1, g) % g
    h += adjust*(m//g)
    # Lift h from m to a*b*m with the two remaining small corrections.
    u = -v*h % m
    r = (v*d+u*z)//m
    lift = -r*pow(z, -1, a) % a
    k = 1+b*(u+lift*m)
    ell = (r+lift*z)//a
    assert k*z-ell*y == 1
    root = (2*k*y-ell*z) % n
    assert root*root % n == 2 and y*root % n == z % n
    return root


def transform(values, omega):
    """Radix-two transform for the small controls."""
    n = len(values)
    if n == 1:
        return values
    step = omega*omega % GOLD
    left = transform(values[::2], step)
    right = transform(values[1::2], step)
    twiddle = 1
    out = [0]*n
    for i, (x, y) in enumerate(zip(left, right)):
        out[i] = (x+twiddle*y) % GOLD
        out[i+n//2] = (x-twiddle*y) % GOLD
        twiddle = twiddle*omega % GOLD
    return out


def digits(x):
    result = []
    while x:
        x, digit = divmod(x+RADIX//2, RADIX)
        result.append(digit-RADIX//2)
    return result or [0]


def channel_square(x, y):
    left, right = digits(x), digits(y)
    length = max(len(left), len(right))
    size = 1 << (2*length-2).bit_length()
    omega = pow(7, (GOLD-1)//size, GOLD)
    left.extend([0]*(size-len(left)))
    right.extend([0]*(size-len(right)))

    def channel(root):
        packed = [(a+root*b) % GOLD for a, b in zip(left, right)]
        freq = transform(packed, omega)
        return transform([c*c % GOLD for c in freq], pow(omega, -1, GOLD))

    plus, minus = channel(ROOT), channel(-ROOT)

    def reconstruct(sign, multiplier):
        value = 0
        for a, b in zip(reversed(plus), reversed(minus)):
            digit = (a+sign*b)*multiplier % GOLD
            if digit > GOLD//2:
                digit -= GOLD
            value = value*RADIX+digit
        return value

    real = reconstruct(1, pow(2*size, -1, GOLD))
    cross = reconstruct(-1, pow(2*size*ROOT, -1, GOLD))
    assert (real, cross) == (x*x+2*y*y, 2*x*y)
    return real, cross


def replay_chain(a, p, s, v):
    t = (s-1)//2
    j = p+t
    d, b = 1 << p, 1 << t
    z = 1+v*b*d
    y = a*b*(d-1)
    n = 2*y*y-z*z
    root = square_root(a, p, t, v)
    if root is None:
        assert gcd(y, z) > 1 and not fmpz(n).is_prime()
        return 0, 0
    w = b**3
    limit = (abs(v)+2*a+1) << j
    assert 36*limit < w

    def encode(value):
        scaled = value*w
        r = (scaled*z+n//2)//n
        k = (scaled*y+n//2)//n
        return scaled+r*z-2*k*y, k*z-r*y

    def reduce(real, cross):
        # alpha = 1+B*(v*D - a*(D-1)*sqrt(2)).
        for _ in range(3):
            q, low = divmod(real, b)
            r, high = divmod(cross, b)
            real = q-v*d*low+2*a*(d-1)*high
            cross = r-v*d*high+a*(d-1)*low
        return real, cross

    u = seed(n)
    scalar = u
    x, y1 = encode(u)
    c, c1 = encode(2)
    for step in range(1, s+2*p-1):
        x, y1 = reduce(*channel_square(x, y1))
        x, y1 = x-c, y1-c1
        scalar = (scalar*scalar-2) % n
        if step == s-1:
            x, y1, scalar = -x, -y1, -scalar
        assert max(abs(x), abs(y1)) < 6*limit
        r, k = reduce(x, y1)
        assert (r+k*root-scalar) % n == 0
    ok = certificate(n, a, p, s, v, u)
    assert ok == bool(fmpz(n).is_prime())
    return step, int(ok)


def record_bounds():
    t = (S-1)//2
    assert 444*J-667*P == 444*t-223*P == 1513
    residues = sorted(i*t % P for i in range(444))
    assert min(j-i for i, j in zip(residues, residues[1:]+[P])) == 248267
    assert (V**443).bit_length() == 11145
    assert ((V**444 << 1513)-1).bit_length() == 12683
    assert 36*(V+2*A+1) < 1 << min(64, 3*t-J)
    bits = J+(6*(V+2*A+1)).bit_length()
    assert bits == 166096435
    # One extra bit permits the final signed digit carry.
    digits_half = (bits+1+19)//20
    digits_full = (2*J+53+1+19)//20
    assert digits_half == 8_304_822 and digits_full == 16_609_644
    assert 3*digits_half*(1 << 38) < GOLD//2
    assert digits_full*(1 << 38) < GOLD//2
    assert (2*digits_half-2).bit_length() == 24
    assert (2*digits_full-2).bit_length() == 25
    assert fmpz(GOLD).is_prime() and ROOT*ROOT % GOLD == 2
    assert pow(7, (GOLD-1)//2, GOLD) == GOLD-1 and (GOLD-1) % (1 << 25) == 0
    print("Record signed channel bits, digits, transform length", bits, digits_half, 1 << 24)
    packed = MASK.read_bytes()
    assert sha256(packed).hexdigest() == SHA
    samples = []
    for start in (-V, -256, V-511):
        tested = 0
        for v in range(start, start+512):
            byte, bit = divmod(v+V, 8)
            if (packed[byte] >> bit) & 1:
                common, e, g = reduced_gcd(P, t, v)
                assert gcd(A, 1+v*pow(2, J, A)) == common == g == 1
                assert abs(e).bit_length() <= 12683
                tested += 1
        samples.append(tested)
    assert samples == [34, 29, 28]
    print("Record survivors checked at left, center and right", samples)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    ctx.threads = 1
    started = process_time()
    record_bounds()
    # When g>1 the correction modulo g is needed despite gcd(z, m)=1.
    assert reduced_gcd(23, 16, -13)[::2] == (1, 47)
    assert square_root(15, 23, 16, -13) is not None
    checked = updates = primes = rejected = 0
    for p, s, a in ((19, 37, 15), (23, 43, 27)):
        bound = isqrt(2*a*a)
        for v in range(-bound, bound+1):
            count, prime = replay_chain(a, p, s, v)
            updates += count
            checked += int(count > 0)
            rejected += int(count == 0)
            primes += prime
    assert (checked, updates, primes, rejected) == (74, 6116, 7, 46)
    print("Complete chains, updates, primes, gcd rejections", checked, updates, primes, rejected)
    print("CPU seconds", round(process_time()-started, 3))
