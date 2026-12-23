"""Check cyclic products with exact unary cutoffs on small and prize-size lines."""
from collections import Counter
from math import gcd, isqrt, prod
from sys import argv
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import mertens
from grid_order_new_theta36_circle import LENGTH, U, compile_reader, decode
from grid_order_new_theta36_line import K_BITS, N, W, coefficients
from grid_radial_walk import saved_step
from grid_strip_holdout import small_primes


def folded(limit, period, coordinate):
    """Support of parity buckets, using only the final incomplete period."""
    divisor = 24 if coordinate == "x" else 2
    repeat = 24 if coordinate == "x" else 4
    residues = set()
    for v in range(1, limit % (repeat*period)+1, 2):
        if divisor == 2 or v % 3:
            residue = ((v*v-1)//divisor) % period
            residues.symmetric_difference_update((residue,))
    return residues


def rectangular(top, period):
    xs = folded(isqrt(24*top+1), period, "x")
    ys = folded(isqrt(2*top+1), period, "y")
    result = bytearray(period)
    for i in xs:
        for j in ys:
            result[(i+j) % period] ^= 1
    return result


def four_labels():
    """Count the full unshortened lists, then independently check each true norm."""
    labels = [7_890_558_733 + 15_779_617_176*i for i in range(4)]
    assert all(n % 529 == 23 for n in labels)
    indices = [(n-13)//24 for n in labels]
    x_limit = isqrt(labels[-1]-12)
    y_limit = isqrt((labels[-1]-1)//12)
    xs = Counter((x*x-1)//24 % 32 for x in range(1, x_limit+1, 2) if x % 3)
    ys = Counter((y*y-1)//2 % 32 for y in range(1, y_limit+1, 2))
    for m in (4, 8, 16, 32):
        result = [sum(nx*ny for a, nx in xs.items() for b, ny in ys.items()
                      if (a+b-j) % m == 0) % 2 for j in indices]
        assert result == [1, 0, 0, 0]
        assert result == [rectangular(indices[-1], m)[j % m] for j in indices]
    for n in labels:
        for y in range(1, isqrt((n-1)//12)+1, 2):
            rest = n-12*y*y
            assert isqrt(rest)**2 != rest
    print("Four known-zero labels, exact full lists", sum(xs.values()), sum(ys.values()))


def reduced():
    q, width, k = 127, 4, 44
    _, marks = coefficients(1 << 16)
    for m in (1, 2, 3, 4, 7, 8, 16, 31, 64):
        for top in (0, 1, 4, 190, 1000, 60000):
            direct = bytearray(m)
            for x in range(1, isqrt(24*top+1)+1, 2):
                if x % 3:
                    for y in range(1, isqrt(2*top+1)+1, 2):
                        direct[((x*x-1)//24+(y*y-1)//2) % m] ^= 1
            assert direct == rectangular(top, m)
    results = Counter()
    for b in range(2*k, 3*k):
        for a in range(k, 2*k):
            indices = [(q-1)//2 + q*(a+b*i) for i in range(width)]
            truth = sum(marks[j] << i for i, j in enumerate(indices))
            results["total"] += 1
            results["zero"] += not truth
            for m in (4, 8, 16, 32, 64, 128):
                buckets = rectangular(indices[-1], m)
                prediction = sum(buckets[j % m] << i for i, j in enumerate(indices))
                results[m] += prediction == truth
    print("Reduced line agreements", dict(results))
    assert [results[key] for key in ("total", "zero", 4, 8, 16, 32, 64, 128)] == [
        1936, 504, 371, 273, 191, 121, 190, 142]


def bound():
    # Expose one exact address on each line, and condition on the remaining B interval.
    two = arb(2)
    y = 2**25
    period_bits = sum(p.bit_length() for p in small_primes(y)) + 25*isqrt(y) + 52
    assert period_bits == 49_468_569
    # Both axes, both lines, all positions. Each clipped root can also report equality.
    assert 4*LENGTH + 1 < 2**27 and LENGTH < 2**25
    assert N+27 < 2*166_096_419
    assert N-K_BITS+period_bits+25 < N
    cells = period_bits + 166_096_420 + 27 + 50
    assert K_BITS-cells-5_678_750 >= 100
    ratio = mertens(28)[1]*(arb(N)/(28*2**28)).exp()
    anchors = 2*arb("2.54e-8") + two**-52
    for probes, maximum in ((0, "0.000258"), (5_000_000, "0.00216")):
        long_bits = 5_678_750-probes
        single = 2*ratio/(long_bits*two.log())
        ceiling = 14*single + two**-100 + anchors
        print("Period bits, probe exponent, long cell bits, 14 proposal ceiling",
              period_bits, probes, long_bits, ceiling.str(12))
        assert ceiling < arb(maximum)


def paired_limits(z, m):
    """Choose floor cutoffs R = 1 mod 24m and V = 1 mod 4m near 7500·2^z."""
    # Consecutive Pell approximants give a rotation mesh finer than 1/(1000 m).
    numerator, denominator = 2, 1
    while denominator < 1000*m:
        numerator, denominator = 2*numerator+3*denominator, numerator+2*denominator
    assert numerator**2 - 3*denominator**2 == 1
    extra = 3*m.bit_length()+64
    root = (fmpz(3) << (2*(z+extra))).isqrt()
    short = int(root >> z)
    correction = (1 - 7500*pow(2, z, 24*m)) % (24*m)
    modulus = (24*m) << extra
    residue = (7500*int(root % modulus)+correction*short) % modulus
    # Aim for V+3/8 at the left end of the x cutoff interval.
    target = 33 << (extra-2)
    index = ((target-residue)*denominator + modulus//2)//modulus
    steps = index*pow(numerator, -1, denominator) % denominator
    delta = correction + 24*m*steps
    r = (fmpz(7500) << z)+delta
    v = ((7500*root+delta*short) >> extra)//6
    assert r % (24*m) == v % (4*m) == 1
    assert 12*v*v+1 < r*r and (r+1)**2+12 < 12*(v+1)**2
    return r, v


def smooth_stride(k, center, width):
    """An odd stride near the middle of the permitted start interval."""
    opt = (center-3*k//2)//(width-1)
    e = int((opt.bit_length()-49)/1.584962500721156)
    power = fmpz(3)**e
    shift = power.bit_length()-100
    c = int(opt >> shift)//int(power >> shift)
    while not fmpz(c).is_prime():
        c += 1
    b = power*c
    assert 2*k < b < 3*k and c > 2*width
    assert 14*k//10 < center-(width-1)*b < 16*k//10
    return b, c


def extend(value, period, residue, modulus):
    return value + period*((residue-value)*pow(period, -1, modulus) % modulus)


def sparse_check(m, x_tails, y_tail, first, stride):
    """Evaluate every folded selection without allocating storage proportional to the period."""
    tested = 0
    for exponent in range(25, 513):
        for odd in (1, 23, 29*31, m >> 512):
            period = odd << exponent
            assert m % period == 0 and period >= LENGTH
            ys = folded(y_tail, period, "y")
            xs = [folded(x, period, "x") for x in x_tails]
            assert ys == {0} and xs == [{0}, set()]
            # There can be at most one match to bucket zero in a line.
            position = -first*pow(stride, -1, period) % period
            assert position == 0
            tested += 1
    with TemporaryDirectory() as folder:
        assert decode(compile_reader(folder), U**position, 2*LENGTH) == [0]
    print("Period count, decoded position", tested, position)


def construction():
    # A whole family of periods. All of its odd primes exceed 19.
    odd_primes = list(p for p in small_primes(997) if p > 19)
    assert len(odd_primes) == 160
    m = 2**512 * prod(odd_primes)
    r, v = paired_limits(N//2, m)
    print("Aligned x and y cutoff bits, common modulus bits", r.bit_length(),
          v.bit_length(), m.bit_length(), flush=True)
    top = r*r
    lower_y = 12*v*v+1
    y_tail = int(v % (4*m))
    del v
    q = saved_step()
    s = 4*W*q
    label_base = 1+s//2
    k = ((fmpz(1) << N)-1)//s+1
    center = (top-label_base)//s
    b, c = smooth_stride(k, center, LENGTH)
    base = center-(LENGTH-1)*b
    print("Product bits, K bits, stride multiplier", q.bit_length(), k.bit_length(), c)
    del q, center

    # The first label passes the full 2^24 screen and has exactly one factor p.
    p = 16_777_679
    assert p > 2**24 and fmpz(p).is_prime() and p % 24 == 23 and c > p
    outside = fmpz.primorial_ui(2**24)//fmpz.primorial_ui(997)
    g = s//24
    z = pow(int(g % (2*m))*int(outside % (2*m)), -1, 2*m)
    slope = int((s//2) % (p*p))*int(outside % (p*p))
    z = extend(z, 2*m, (p-1)*pow(slope, -1, p*p), p*p)
    z = extend(z, 2*m*p*p, 0, c)
    cycle = 2*m*p*p*c
    near = (2*base+1)//outside
    multiplier = near + (z-int(near % cycle)) % cycle + cycle
    a0 = (outside*multiplier-1)//2
    # The second line ends just below r². Keep both first labels 1 modulo c.
    a1_residue = (p-label_base)*pow(int(s % (p*p)), -1, p*p) % (p*p)
    combined = extend(int(a1_residue), p*p, (c-1)//2, c)
    a1 = base-1-int((base-1-combined) % (p*p*c))
    assert k <= a1 < base < a0 < 2*k
    # The companion stride makes p divide every label exactly once.
    shared = outside*(2*m)
    decrement = int(b % (p*p))*pow(int(shared % (p*p)), -1, p*p) % (p*p)
    lowered = b-shared*decrement
    assert 2*k <= lowered < b < 3*k and lowered % (p*p) == 0
    stride_residue = int(g % m)*int(b % m) % m
    assert gcd(stride_residue, m) == 1
    assert (b-lowered) % shared == 0
    assert (LENGTH-1)*(b-lowered) < a0-base-1
    del near, multiplier, k

    x_tails = []
    for line, a in enumerate((a0, a1)):
        n = label_base+s*a
        assert n % (p*p) == p and n % c == 1 and n % 3 == 1
        assert n % 24 == 13 and (n >> N) == 1
        if line == 0:
            assert n % (24*m) == 13 and n % outside == 1
            assert all(n % small for small in small_primes(19))
            first = (int(n % (24*m))-13)//24
        xcut = r-line
        x_tails.append(int(xcut % (24*m)))
        for stride in (b, lowered):
            last = label_base+s*(a+(LENGTH-1)*stride)
            square = top if line == 0 else top - 2*r+1
            assert square+12 <= last < square + 2*xcut+13
            assert lower_y <= last < top + 2*r+13
            assert (last >> N) in (56_249_999, 56_250_000)
            if stride == lowered:
                assert last % (p*p) == p
        print("Line, first bits, last bits, first mod p², mod c, x tail", line,
              n.bit_length(), last.bit_length(), int(n % (p*p)), int(n % c), int(xcut % (24*m)))
    sparse_check(m, x_tails, y_tail, first, stride_residue)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    four_labels()
    reduced()
    bound()
    if "--full" in argv:
        construction()
    print("CPU seconds", round(process_time()-start, 3))
