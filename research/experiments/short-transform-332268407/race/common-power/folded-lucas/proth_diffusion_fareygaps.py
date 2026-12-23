"""Reverse interior slope collisions by squarefree kernel."""

from fractions import Fraction
from math import comb, gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz


U = 166_096_403
MAX_S = 3073+6*(2**26-1)
BOUND = 29*(2*MAX_S)**2
LARGE = 2**43


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def split(residue):
    """The character (-232/.) on odd classes prime to 29."""
    return (residue % 8 in (1, 3)) == (pow(residue, 14, 29) == 1)


def admissible(n, squarefree):
    if valuation(n) % 2:
        return False
    for prime, exponent in fmpz(n).factor():
        p = int(prime)
        if squarefree and exponent > 1:
            return False
        if p not in (2, 29) and exponent % 2 and not split(p):
            return False
    return True


def root(z, bits):
    """Canonical root of z/29 modulo 2**bits, with one extra bit on its square."""
    assert z % 8 == 5
    r, precision = 1, 3
    while precision < bits+1:
        precision = min(2*precision-2, bits+1)
        r = (r*(3-29*z*r*r)//2) % (1 << precision)
    w = z*r % (1 << bits)
    assert w % 4 == 1 and (29*w*w-z) % (2 << bits) == 0
    return w


def large_root(z, bits):
    """Use half-length Newton products and verify the complete congruence."""
    one = fmpz(1)
    levels = [bits+1]
    while levels[-1] > 3:
        levels.append((levels[-1]+3)//2)
    precision = 3
    r = one
    for next_bits in reversed(levels[:-1]):
        shift = next_bits-precision
        mask = (one << shift)-1
        d = (one-29*z*(r*r)) >> precision
        correction = ((d & mask)*(r & mask)) & mask
        r += correction << (precision-1)
        del correction, d, mask
        precision = next_bits
    w = (z*r) & ((one << bits)-1)
    del r
    assert w % 4 == 1 and ((29*(w*w)-z) & ((one << (bits+1))-1)) == 0
    return w


def ratio(w, bits):
    top = int(w >> (bits-72))
    approx = Fraction(top, 2**72).limit_denominator(2**33-1)
    f = approx.denominator
    return w*f-(fmpz(approx.numerator) << bits), f


def normalize(u, z, y, f):
    """Recover Q0, D0, a from a reduced rational direction."""
    difference = 29*y*y-z*f*f
    if difference <= 0:
        return None
    a = max(0, (2*u-valuation(difference))//2)
    if a > 32 or z*(f << a)**2 > BOUND:
        return None
    d0 = (difference << (2*a)) >> (2*u-1)
    if d0 >= 2**127:
        return None
    return z*(f << a)**2, d0, a


def small_roots():
    rng = Random(580029)
    bits = 356
    trials = 0
    for _ in range(500):
        f = rng.randrange(1, 2**33, 2)
        y = 4*rng.randrange(-(1 << 315), 1 << 315)+(f % 4)
        if gcd(f, y) != 1:
            continue
        modulus = 2 << bits
        z = 29*y*y*pow(f*f, -1, modulus) % modulus
        assert ratio(root(z, bits), bits) == (y, f)
        trials += 1
    print("Synthetic exact rational reconstructions", trials)
    seeds = [z for z in range(5, 2**14, 8) if z != 29 and admissible(z, True)]
    for u in (256, 1024, 4096):
        near = recovered = 0
        for z in seeds:
            y, f = ratio(root(z, u+100), u+100)
            if f % 2 and abs(y) < 2**(u+61):
                near += 1
                recovered += normalize(u, z, y, f) is not None
        print("u, distinct seeds, near, normalized", u, len(seeds), near, recovered)


def direction(q, residue):
    """Shortest vector of x = residue*y mod q in the metric diag(1,232)."""
    def dot(v, w):
        return v[0]*w[0]+232*v[1]*w[1]

    v, w = (q, 0), (residue, 1)
    while True:
        if dot(w, w) < dot(v, v):
            v, w = w, v
        norm = dot(v, v)
        k = (2*dot(v, w)+norm)//(2*norm)
        if not k:
            break
        w = (w[0]-k*v[0], w[1]-k*v[1])
    assert norm == 8*q and v[0] % 8 == 0
    return v[0]//8, v[1]


def examples():
    for u, left, right in (
        (13, (127, -554191, 518918), (97, -5338319, 187142)),
        (19, (16657, -40905469007, -3443006050), (13219, -52339141711, -447748706))
    ):
        s, X, j = left
        t, Z, k = right
        N = 1 << (u-1)
        H, B = (Z-X)//(8*N), (k-j)//N
        Q, E = 8*H*H+29*B*B, B*X-8*H*j
        z = prod(int(p) for p, e in fmpz(Q).factor() if e % 2)
        r = isqrt(Q//z)
        common = gcd(r, E)
        y, f = E//common, r//common
        q0, d0, a = normalize(u, z, y, f)
        m = common >> a
        assert m*m*q0 == Q and gcd(H, B) == common
        D = (29*(s+t)**2-Q)*(Q-29*(s-t)**2)
        assert m*m*d0 == D
        n1, n2 = 1+232*N*N*s*s, 1+232*N*N*t*t
        assert gcd(n1, n2) == 1 and gcd(y, z*f*f) == 1
        v1 = (29*(t*t-s*s)-Q)//m
        v2 = v1+2*q0*m
        M = N >> (a+1)
        q = z*f*f
        residue = 8*M*v1*pow(y, -1, q) % q
        h, b = direction(q, residue)
        if b*y % 4 != 1:
            h, b = -h, -b
        assert (common*h, common*b) == (H, B)
        for (label, x, j0), v in zip((left, right), (v1, v2)):
            assert v*v == 116*q0*label*label-d0
            assert (8*h*M*v+29*b*y, b*M*v-h*y) == (x*q, j0*q)
        print("u, kernel, Q0, D0, a, m, primitive h and b", u, z, q0, d0, a, m, h, b)


def possible_seeds():
    events = []
    for p in range(3, 8000, 2):
        if p != 29 and fmpz(p).is_prime():
            assert split(p) == (pow(-58, (p-1)//2, p) == 1)
            events.append(p*p if split(p) else p)
    moduli = sorted(events)[:460]
    assert len(moduli) == 460 and moduli[-1] == 7237
    coefficients = [arb(1)]+[arb(0)]*6
    for d in moduli:
        for j in range(6, 0, -1):
            coefficients[j] -= coefficients[j-1]/d
    raw = arb(BOUND)/232*(arb(14)/29+sum(arb(1)/(i*i) for i in range(1, 15)))
    bound = raw*sum(coefficients)+28*sum(comb(460, j) for j in range(7))
    assert bound < 35_262_000_000_000_000 < 2**55
    print("Potential root bound", bound)


def sidon_bound():
    assert pow(2, -(2*U-1), 29) == 12
    classes = [i for i in range(1, 232, 2) if i % 29 and split(i)]
    cofactors = [j for j in range(1, 1025) if admissible(j, False)]
    minima = [next(j for j in cofactors if i*j % 29 in (0, 12)
                   and (i*j >> valuation(j)) % 8 == 5) for i in classes]
    assert len(minima) == 56 and max(minima) == 911
    upper = sum(2*arb(BOUND)/(112*h*(arb(BOUND)/(232*h)).log()) for h in minima)
    assert upper < 20_442_000_000_000_000

    T = (BOUND+LARGE-1)//LARGE
    assert T*T <= LARGE
    extra = comb(T, 2)
    graph = 0
    for k in range(isqrt(BOUND).bit_length()):
        first = 1 << k
        last = min(2*first-1, isqrt(BOUND))
        small = (last-first+2)//2
        big = min(BOUND//first, LARGE)
        graph += (big+1)//2+small*(isqrt((big+7)//8)+1)
    assert upper+extra+graph < 20_700_000_000_000_000
    print("Prime classes, maximum h, large prime bound", len(classes), max(minima), upper)
    print("Extra large-prime edges, smooth graph bound, total", extra, graph, upper+extra+graph)


def size_bounds():
    assert BOUND < 2**65
    assert (58*MAX_S**2)**2 < 2**127
    assert BOUND+2*(58*MAX_S**2)**2 < 29*2**124
    assert 2*U-1-64 >= U+101
    assert 332-2*(U-1) < -3*329
    assert 2*(2**33)*(2**61) < 2**100


def first_kernel():
    z = 37
    bits = U+100
    assert [x for x in range(5, z+1, 8) if admissible(x, True)] == [29, z]
    for n in (128, 173, 513, 4099):
        assert large_root(z, n) == root(z, n)
    stamp = process_time()
    w = large_root(z, bits)
    top = int(w >> (bits-72))
    approx = Fraction(top, 2**72).limit_denominator(2**33-1)
    diff = abs(top*approx.denominator-2**72*approx.numerator)
    print("Prize kernel, bits, 72-bit prefix", z, bits, top)
    print("Nearest small fraction, discrepancy", approx, diff)
    y, f = ratio(w, bits)
    print("Reduced numerator bits, upper limit, CPU", int(abs(y).bit_length()), U+61,
          round(process_time()-stamp, 4))
    assert diff >= 2**34 or abs(y).bit_length() > U+61


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    size_bounds()
    possible_seeds()
    sidon_bound()
    examples()
    small_roots()
    first_kernel()
    print("CPU seconds", round(process_time()-start, 4))
