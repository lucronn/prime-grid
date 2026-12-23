"""Extract theta coefficients along one sparse progression by shared hyperbola blocks."""

from math import gcd, isqrt
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_sqjointgoldeta import WIDTH, chi, coefficient, theta_series
from grid_parallel_sqjointgoldhold import OFFSET, POWER
from rational_roots import convergents


def between(a, b, c, limit, last):
    """Enumerate 0 <= t <= last with 0 <= a*t^2+b*t+c <= limit."""
    assert a
    if a < 0:
        a, b, c = -a, -b, limit-c
    lower = b*b-4*a*c
    upper = lower+4*a*limit
    if upper < 0:
        return
    outer = isqrt(upper)
    if lower > 0:
        inner = isqrt(lower-1)+1
        bands = ((-outer, -inner), (inner, outer))
    else:
        bands = ((-outer, outer),)
    for low, high in bands:
        start = max(0, -((b-low)//(2*a)))
        stop = min(last, (high-b)//(2*a))
        yield from range(start, stop+1)


def block(first, width, stride, d, length, inverse, slope):
    """Emit each pair with smaller divisor d+stride*x, 0 <= x < length."""
    modulus = stride*stride
    # The desired complementary divisor is inverse + stride*slope*x mod modulus.
    # The center is doubled so even-length blocks also use integer arithmetic.
    center = 2*d+stride*(length-1)
    numerator = 4*first+slope*center*center
    denominator = stride*center*center
    for u, w in convergents(numerator, denominator):
        if abs(u*denominator-w*numerator)*2*length <= denominator:
            break
    assert 1 <= w <= 2*length < stride
    drop = stride*u-w*slope
    assert drop
    # All hits have w*z+u*x = floor(w*g(c)+u*c+3/4) at c=(length-1)/2.
    top = 4*w*(2*first-inverse*center)+2*center*stride*drop*(length-1)
    intercept = (top+3*modulus*center)//(4*modulus*center)
    x = intercept*pow(u, -1, w) % w
    if x >= length:
        return
    z = (intercept-u*x)//w
    left = d+stride*x
    right = inverse+stride*slope*x+modulus*z
    # As x advances by w, the two factors change by Hw and -H*drop.
    quadratic = -w*drop
    linear = (w*right-drop*left)//stride
    constant = (left*right-first)//modulus
    for t in between(quadratic, linear, constant, 6*(width-1), (length-1-x)//w):
        offset = (quadratic*t+linear)*t+constant
        if offset % 6:
            continue
        small = left+stride*w*t
        large = right-stride*drop*t
        if small < large:
            yield offset//6, small, large


def hyperbola(first, width, stride):
    """Sum all paired divisors in a strip with label spacing 6*stride^2."""
    gap = 6*stride*stride
    assert first % (stride*stride) == 1 and first % 8 == 5
    maximum = isqrt(first+gap*(width-1))
    cutoff = int(fmpz(first-1).root(3))+1+24*(width-1)
    assert 2*(maximum//cutoff) < stride
    values = [0]*width
    direct = blocks = emitted = 0
    for d in range(1, min(cutoff, maximum+1)):
        if gcd(d, 6) != 1:
            continue
        direct += 1
        index = -first*pow(gap, -1, d) % d
        for i in range(index, width, d):
            e = (first+gap*i)//d
            if d < e:
                values[i] += chi(d)*(e*e-d*d)//24
    for start in range(cutoff, min(cutoff+stride, maximum+1)):
        if gcd(start, 6) != 1:
            continue
        d = start
        inverse = pow(start, -1, stride*stride)
        slope = -inverse*inverse % stride
        while d <= maximum:
            length = min(d//cutoff, (maximum-d)//stride+1)
            blocks += 1
            for i, small, large in block(first, width, stride, d, length, inverse, slope):
                assert small*large == first+gap*i
                values[i] += chi(small)*(large*large-small*small)//24
                emitted += 1
            d += stride*length
            inverse = (inverse+stride*slope*length) % (stride*stride)
    return values, direct, blocks, emitted


def controls():
    for a, width in [(5, 1), (7, 4), (9, 12), (11, 32), (13, 128), (15, 512)]:
        power = 3**a
        stride = 2*3**((a-1)//2)
        first = 1+4*power*((3 << max(1, power.bit_length()-8))+1)
        labels = [first+8*power*i for i in range(width)]
        assert labels[-1] < power**2//8
        start = process_time()
        values, direct, blocks, emitted = hyperbola(first, width, stride)
        elapsed = process_time()-start
        assert values == [coefficient(fmpz(n).factor()) for n in labels]
        if a <= 7:
            series = theta_series(labels[-1]//8+1)
            assert values == [int(series[n//8]) for n in labels]
        mark = 3**(a-1)
        tests = [value % (2*mark) == mark for value in values]
        start = process_time()
        prime = [bool(fmpz(n).is_prime()) for n in labels]
        direct_time = process_time()-start
        assert tests == prime
        print("a, width, primes, initial d, blocks, emitted, shared and FLINT ms",
              a, width, sum(prime), direct, blocks, emitted,
              round(1000*elapsed, 3), round(1000*direct_time, 3))
        if a == 11:
            start = process_time()
            scalar = [hyperbola(n, 1, stride) for n in labels]
            scalar_time = process_time()-start
            assert [result[0][0] for result in scalar] == values
            print("Separate blocks and ms", sum(result[2] for result in scalar),
                  round(1000*scalar_time, 3))


def planted():
    """Force a known pair inside a long block, including either extreme index."""
    rng = Random(303107)
    cases = 0
    longest = 0
    for a in (27, 63, 111, 255):
        power = 3**a
        stride = 2*3**((a-1)//2)
        modulus = stride*stride
        width = 1024
        for j in range(30):
            i = (0, width-1, rng.randrange(width))[j % 3]
            small = 6*rng.randrange(power//48, power//30)+1
            large = pow(small, -1, modulus)+modulus
            if small*large % 8 != 5:
                large += modulus
            first = small*large-6*modulus*i
            cutoff = int(fmpz(first-1).root(3))+1+24*(width-1)
            length = small//(2*cutoff)
            x = (0, length-1, rng.randrange(length))[j % 3]
            d = small-stride*x
            assert length <= d//cutoff
            inverse = pow(d, -1, modulus)
            slope = -inverse*inverse % stride
            hits = list(block(first, width, stride, d, length, inverse, slope))
            assert (i, small, large) in hits
            assert all(s*e == first+6*modulus*t for t, s, e in hits)
            cases += 1
            longest = max(longest, length)
    print("Planted blocks and largest length in bits", cases, longest.bit_length())


def target():
    power = arb(3)**POWER
    stride = 2*arb(3)**((POWER-1)//2)
    first = 1+4*power*(3*arb(2)**OFFSET+1)
    last = first+8*power*(WIDTH-1)
    assert last < power**2/8
    assert (power/9)*(4*power/3-2-power/9) > last
    assert (first.sqrt()-power/9)/stride-1 > arb(2)**83_886_046

    # Common bounds also enclose the block count of every single-position sweep.
    u_min = first.root(3)
    u_max = last.root(3)+1+24*(WIDTH-1)
    j_min = (first.sqrt()-1)/u_max-1
    j_max = last.sqrt()/u_min
    assert 1 < j_min and 2*j_max < stride
    lower = (u_min/3-1)*j_min.log()
    upper = (u_max/3+1+stride)*(1+j_max.log())
    log2 = arb(2).log()
    assert lower.log()/log2 > arb("111848088.4435565")
    assert upper.log()/log2 < arb("111848088.4435566")
    assert 463436*lower/upper > arb("463435.98")
    # Divisor bound for all potentially emitted labels, including intermediate residues.
    assert 6*WIDTH*arb(2)**16*last.root(4) < lower/arb(2)**27_000_000
    print("Target log2 blocks, lower and upper", lower.log()/log2, upper.log()/log2)
    print("Ratio lower bound for 463436 separate sweeps", 463436*lower/upper)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    controls()
    planted()
    target()
    print("CPU seconds", round(process_time()-started, 3))
