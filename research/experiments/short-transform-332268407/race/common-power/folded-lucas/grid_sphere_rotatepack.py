"""Joint trial division of rotated, scalar-certifiable Prime Grid ribbons."""
from collections import Counter
from math import isqrt, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_sphere_bandrotate import B, J, R, band, candidate, certify, negative_inverse_power
from grid_sphere_orbitsigns import EXCLUSIONS, cross_mask, retained
from grid_strip_holdout import small_primes

Y = 57_500_000
ROWS = 16


class Pack:
    """Choose one concave quadratic per row, all with the same square complement."""

    def __init__(self, r, b, cutoff):
        self.r, self.b = r, b
        self.s = 2*b+6
        self.e = (r+self.s+1)//2
        self.m = r-self.e
        if not r % 2 or cutoff < 5:
            raise ValueError("Require odd height and a cutoff of at least five")
        base, step = band(r, b, cutoff)
        self.p = fmpz(step//2)
        self.free = self.m-self.s-self.p.bit_length()-b-5
        if self.free < 1:
            raise ValueError("Insufficient room for a shared sieve")
        self.center = fmpz(base)+(fmpz(step) << (r-self.s-2-step.bit_length()))
        # Invert 2^m-P modulo 2^s P using each factor separately.
        small = 1 << self.s
        p_low = int(self.p % small)
        residue = -negative_inverse_power(self.p, self.m) % self.p
        adjustment = (pow(-p_low, -1, small)-int(residue % small))*pow(p_low, -1, small)
        self.v = residue+self.p*(adjustment % small)
        assert 0 < self.v < self.p*small

    def project(self, modulus):
        """Geometry and independent constant-shift controls modulo all requested primes."""
        modulus = fmpz(modulus)
        p = self.p % modulus
        u = pow(fmpz(2), self.m, modulus)-p
        a = pow(fmpz(2), self.e, modulus)*u % modulus
        b0 = (pow(fmpz(2), self.m, modulus)*(self.v % modulus)) % modulus
        h = pow(fmpz(2), self.e+self.s, modulus)*p
        scale = pow(fmpz(2), self.r+self.s, modulus)
        height = pow(fmpz(2), 2*self.r+2*self.b+1, modulus)
        base = height+2+scale*(self.center % modulus)
        common = base-1+b0*b0
        return tuple(int(x % modulus) for x in (common, a, b0, h, base, scale*2*p))

    def coefficient(self, j, t):
        """Expanded formula, used only on reduced controls."""
        p, v = self.p, self.v
        m = fmpz(1) << self.m
        u = m-p
        linear = ((1-u*v) >> (self.s-1))-(u*p*t << (self.s+2))
        c = self.center+2*p*(2*m-p)*j*j+linear*j-2*v*p*t-(p*p*t*t << (2*self.s+1))
        assert (c-self.center) % (2*p) == 0
        return int(c)


def roots(w, p):
    w = fmpz(w)
    if not w:
        return (0,)
    if w.jacobi(p) < 0:
        return ()
    root = int(w.sqrtmod(p))
    return root, p-root


def lines(p, w, a, base, stride):
    """Generate (row, j residue) pairs. None denotes a whole-row strike."""
    if not a:
        for i in range(ROWS):
            if (w-(base+i*stride)**2) % p == 0:
                yield i, None
        return
    solutions = roots(w, p)
    if not solutions:
        return
    inverse = pow(a, -1, p)
    increment = (-stride*inverse) % p
    for root in solutions:
        residue = (root-base)*inverse % p
        for i in range(ROWS):
            yield i, residue
            residue += increment
            if residue >= p:
                residue -= p


def individual(p, inverse, base, stride):
    """Same number of constant-shift bands, using a fresh discriminant in each."""
    for i in range(ROWS):
        for root in roots(base, p):
            yield i, (root-1)*inverse % p
        base += stride
        if base >= p:
            base -= p


def projected(geometry, primes, start, delta, r):
    w, a, b0, h, base, increment = geometry
    for p in primes:
        yield (p, w % p, a % p, (b0+h*start) % p, h*delta % p,
               pow(2, -r, p), (base+increment*start) % p, increment*delta % p)


def controls():
    totals = Counter()
    for r, b, cutoff in ((101, 3, 11), (171, 5, 23), (241, 7, 37)):
        pack = Pack(r, b, cutoff)
        radius = isqrt(2 << (2*b))
        geom = pack.project(1 << (2*r+2*b+3))
        w, a, b0, h = geom[:4]
        start, delta = -101, 13
        original = {j: (2 << (2*r+2*b))-(1+(j << r))**2
                    for j in range(-radius | 1, radius+1, 2) if (1+(j << r)) % 3}
        numbers = {}
        for t in [start+i*delta for i in range(ROWS)]+[-(1 << pack.free), (1 << pack.free)-1]:
            for j, n in original.items():
                c = pack.coefficient(j, t)
                moved = w-(a*j+b0+h*t)**2
                assert candidate(r, b, j, c) == moved
                prime = bool(fmpz(moved).is_prime())
                assert certify(r, b, j, c) == prime
                assert all(bool(moved % p) == bool(n % p) for p in small_primes(cutoff))
                totals["prime"] += prime
                totals["checked"] += 1
                if (t-start) % delta == 0 and 0 <= (t-start)//delta < ROWS:
                    numbers[(t-start)//delta, j] = moved
        assert len(numbers) == len(set(numbers.values())) == ROWS*len(original)
        primes = [p for p in small_primes(max(4*radius, 101)) if p > cutoff]
        for p, w0, a0, base, step, inv, old, inc in projected(geom, primes, start, delta, r):
            observed = set(lines(p, w0, a0, base, step))
            ordinary = set(individual(p, inv, old, inc))
            for (i, j), n in numbers.items():
                assert (n % p == 0) == ((i, j % p) in observed or (i, None) in observed)
                assert ((i, j % p) in ordinary) == ((old+i*inc-(1+(j << r))**2) % p == 0)
                totals["sieve pairs"] += 1
    assert set(lines(7, 4, 0, 1, 1)) == {(i, None) for i in range(ROWS)
                                       if (i+1)**2 % 7 == 4}
    print("Reduced controls", dict(totals))


def coverage():
    """Union bounds for a random starting point and step reused across all rows."""
    size = 12_266_645
    low = arb(Y).log()
    for cutoff, count, saving in [(4*J, 16, 6), (4*J, 32, 36), (1 << 32, 32, 14),
                                  (1 << 35, 64, 21), (1 << 40, 256, 22)]:
        high = arb(cutoff).log()
        mass = ((high+1/(5*high))/(low-1/(5*low))).log()
        bits = (cutoff-1).bit_length()
        width = bits*count+32
        assert width+(count-1).bit_length() <= 102_985
        bad_step = (1+arb(2)**(bits-width))*mass
        incomplete = (1+arb(2)**-32)**2*size*(2*mass)**count
        conditional = incomplete/(1-bad_step)
        if count == ROWS:
            assert width == 512 and mass < arb("0.136011")
            assert 1-bad_step-incomplete > arb("0.852")
            assert 1-conditional > arb("0.987")
        assert conditional < arb(2)**(-saving)
        print("Cutoff, rows, width, bad step, conditional failure bound", cutoff, count,
              width, float(bad_step), float(conditional))


def independent_hit(pack, t, j, prime):
    """Reconstruct the shifted N-1 coefficient directly, modulo the prime squared."""
    modulus = prime*prime
    u = pow(2, pack.m, modulus)
    p = int(pack.p % modulus)
    v = int(pack.v % modulus)
    slope = u-p
    moved = v+pow(2, 2*pack.s+1, modulus)*p*t
    c = int(pack.center % modulus)+2*p*(2*u-p)*j*j
    c += (1-slope*moved)*pow(2, 1-pack.s, modulus)*j
    c += (v*v-moved*moved)*pow(2, -2*pack.s-1, modulus)
    tr = pow(2, R, modulus)
    source = ((2 << (2*B))-j*j)*tr*tr-2*tr*j-1
    result = (source+2+(c << pack.s)*tr) % modulus
    assert source % prime and result and result % prime == 0
    return result//prime


def measured():
    first = next(p for p in range(Y+1, Y+200, 2) if fmpz(p).is_prime())
    y, x = divmod(LAST-first, WIDTH)
    flags = pixels(first+(WIDTH+1)*i for i in range(min(x, y)+1))
    primes = [p for p, flag in flags.items() if flag]
    assert all(bool(flag) == bool(fmpz(p).is_prime()) for p, flag in flags.items())
    print("First pixel, coordinates, diagonal length, primes", first, (x, y), len(flags), len(primes))
    rng = Random(57_500_017)
    start, delta = rng.getrandbits(512), rng.getrandbits(512)
    begin = process_time()
    pack = Pack(R, B, Y)
    assert pack.free == 102_985 and start+(ROWS-1)*delta < 1 << pack.free
    print("Odd primorial bits and log2 of ribbon count", pack.p.bit_length(), pack.free+1)
    print("Coefficient setup CPU seconds", round(process_time()-begin, 3))
    begin = process_time()
    geom = pack.project(prod(primes))
    data = list(projected(geom, primes, start, delta, R))
    print("Joint projection and residue setup CPU seconds", round(process_time()-begin, 3))

    def generate(shared):
        entries = []
        for p, w, a, base, stride, inverse, old, step in data:
            stream = lines(p, w, a, base, stride) if shared else individual(p, inverse, old, step)
            entries.extend((p, i, x) for i, x in stream)
        return entries

    times = [[], []]
    for repetition in range(9):
        for shared in (bool(repetition % 2), not bool(repetition % 2)):
            begin = process_time()
            entries = generate(shared)
            times[shared].append(1000*(process_time()-begin))
            if not repetition:
                print("Shared, strike residues", shared, len(entries))
    old, new = map(median, times)
    print("Median separate, shared CPU ms and ratio", round(old, 3), round(new, 3),
          round(old/new, 2))

    rows = cross_mask()
    removed = {j for _, _, j, _ in EXCLUSIONS}
    hits = []
    setup = {p: rest for p, *rest in data}
    for p, i, value in generate(True):
        assert value is not None
        initial = -J+(value+J) % p
        for j in range(initial, J+1, p):
            if j % 12 not in (3, 5, 9, 11) or j in removed or not retained(rows, j):
                continue
            w, a, base, step = setup[p][:4]
            assert (w-(a*j+base+step*i)**2) % p == 0
            hits.append((p, i, j))
    print("Strikes on actual survivors, distinct labels, example", len(hits),
          len({j for _, _, j in hits}), min(hits))
    assert len(hits) == len({j for _, _, j in hits}) == 1388
    p, i, j = min(hits)
    print("Independent residue modulo the prime squared divided by p",
          independent_hit(pack, start+i*delta, j, p))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 120
    begin = process_time()
    controls()
    coverage()
    measured()
    print("CPU seconds excluding Node", round(process_time()-begin, 3))
