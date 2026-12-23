"""Exact inverse rectangles and coarse-filter ranks on the balanced grid."""
from math import comb, factorial, gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat

from grid_parallel_sqjoint import halves
from grid_parallel_sqsplits import v_at


CUTOFF = 70_000_000
EXTRA = 50_000


def rectangles(i, ell):
    """Divide the small-factor coordinate into intervals of ratio at most two."""
    x = 1
    while x < i:
        assert i*i % x == 0
        yield x, min(i, 2*x)
        if ell == 3 and 2*x < i:
            assert i*i % (2*x) == 0
            yield 2*x, min(i, 3*x)
        x *= ell


def check_label(r, v):
    i = 6*(3**r << v)**2
    modulus = i*i
    n = modulus+1
    ell = 2 if 2**(4*v+2) > 3**(4*r+2) else 3
    trials = bins = hits = primitive = 0
    for x, upper in rectangles(i, ell):
        bins += 1
        limit = modulus//x
        for d in range(x+(1-x) % 12, upper, 12):
            if d == 1:
                continue
            trials += 1
            inverse = pow(d, -1, modulus)
            small = pow(d, -1, limit)
            assert (inverse < limit) == (n % d == 0)
            assert (inverse < limit) == (d*small-1 == modulus)
            if inverse < limit:
                hits += 1
                primitive += gcd(d, inverse) == 1
    factors = fmpz(n).factor()
    assert 2*(hits+1) == prod(e+1 for _, e in factors)
    assert primitive+1 == 2**(len(factors)-1)
    assert (primitive+1) % 2 == (hits == 0) == bool(fmpz(n).is_prime())
    return trials, bins, hits, primitive


def controls():
    labels = [(2, 1), (5, 0)]
    for height in (3, 5, 7):
        for side in halves(height).values():
            labels.extend((item.r, item.v) for item in side)
    rows = [check_label(*item) for item in labels]
    print("Labels, tests, rectangles, nontrivial pairs, coprime pairs",
          len(rows), *(sum(values) for values in zip(*rows)))
    print("Repeated-factor control U=243", rows[1])


def trial_indices():
    """An exact sieve on p=12j+1 using about six megabytes."""
    flags = bytearray([1])*((CUTOFF-1)//12+1)
    flags[0] = 0
    for step in range(5, isqrt(CUTOFF)+1):
        if gcd(step, 6) != 1:
            continue
        first = pow(-12, -1, step)
        if 12*first+1 == step:
            first += step
        flags[first::step] = bytes((len(flags)-1-first)//step+1)
    return flags


def coprime_wheel():
    w = lcm(*(d for d in range(1, 257) if gcd(d, 6) == 1))
    phi = w
    for p in range(5, 257):
        if w % p == 0 and fmpz(p).is_prime():
            phi = phi//p*(p-1)
    assert gcd(phi, 31) == 1 and 6*w < (1 << 350)
    return w, phi


def density(flags):
    """Upper bounds on local rejection mass, rounded up to 32 fractional bits."""
    scale = 1 << 32
    small = large = 0
    for i, prime in enumerate(flags):
        if not prime:
            continue
        p = 12*i+1
        small += (12*scale+p-1)//p
        if p > 256:
            roots = 124 if i % 31 == 0 else 4
            large += (roots*scale+p-1)//p
    small += (12*scale*EXTRA+CUTOFF-1)//CUTOFF
    large += (124*scale*EXTRA+CUTOFF-1)//CUTOFF
    count = flags.count(1)
    assert count == 1_029_063 and small < 6*scale and large < 3*scale
    assert (-arb(37)/25*(6-arb(12)/13)).exp()/13 > arb(2)**-15
    assert (-arb(6)).exp() > arb(2)**-9
    assert (6**26 << 21) < factorial(26) and (3**16 << 18) < factorial(16)
    print("Primes, upper masses for powers 3 and 31", count, small/scale, large/scale)
    for power, bits, width, period, density_bits, order, target in (
            (3, 8192, 64, 30, 16, 25, 588),
            (31, 131072, 256, 6*coprime_wheel()[0], 10, 15, 428)):
        degree = 4*power
        error = sum(comb(count+EXTRA, j)*degree**j for j in range(order+1))
        assert error < (1 << (507 if power == 3 else 365))
        # V > 2^(bits/degree)/6 and interval length V/(4*degree*2^width).
        lower = arb(2)**(arb(bits)/degree)/(6*4*degree*period*2**(width+density_bits))
        # The d interval meets at most two of the aligned rectangles.
        assert (lower-error)/2 > arb(2)**target
        print("Power, CRT error bits, lower log2 rank exceeds",
              power, error.bit_length(), target)


def ceil_div(n, d):
    return -(-n//d)


def reduced_matrix():
    """Explicitly build the coarse-filter identity minor on a smaller label."""
    v, r = 449, 12
    a, b = 4*v+2, 4*r+2
    modulus = 2**a*3**b
    coarse = modulus >> 300
    t = 2**ceil_div(a-300-6, 12)*3**ceil_div(b-6, 12)
    j_scale = 36*t**4
    floor_v = int(fmpz(modulus//j_scale**3).root(12))
    low = (floor_v+1)*382//384+1
    high = floor_v*383//384
    pairs = []
    for j in range(low+(1-low) % 30, high, 30):
        x = j_scale*j**4
        d, e = 1+x, 1-x+x*x
        if gcd(d*e, 13*37*61*73*97) != 1:
            continue
        assert 1 << 625 < d < 1 << 626 and e < modulus >> 625
        assert gcd(d, e) == 1 and 0 < 8*(modulus+1-d*e) < modulus
        pairs.append((d, e))
    matrix = nmod_mat(len(pairs), len(pairs), 2)
    for i, (d, _) in enumerate(pairs):
        for j, (_, e) in enumerate(pairs):
            matrix[i, j] = int(d*e % coarse == 1)
    assert matrix.rank() == len(pairs) == 39
    print("Reduced matrix rank", len(pairs))


def sample(r, offset, flags):
    """Construct and verify a coarse-filter entry using short exponents only."""
    v = v_at(r)
    a, b = 4*v+2, 4*r+2
    assert min(a, b) >= 8
    if r == 9:
        remove_a, remove_b = 131_072, 0
    else:
        remove_a = 0
        remove_b = int((arb(131_072)*arb(2).log()/arb(3).log()).ceil().unique_fmpz())
    ta = max(0, ceil_div(a-remove_a-62, 124))
    tb = max(0, ceil_div(b-remove_b-62, 124))
    left = 62+124*ta
    right = 62+124*tb
    assert 0 <= left-(a-remove_a) < 124
    assert 0 <= right-(b-remove_b) < 124
    numerator = 2**max(a-left, 0)*3**max(b-right, 0)
    denominator = 2**max(left-a, 0)*3**max(right-b, 0)
    floor_v = int(fmpz(numerator//denominator).root(124))
    assert floor_v**124*denominator <= numerator < (floor_v+1)**124*denominator
    w, phi = coprime_wheel()
    value = pow(2, v-15, w)*pow(3, r-15, w) % w
    j = pow(value, pow(31, -1, phi), w)*pow(2, -ta, w)*pow(3, -tb, w) % w
    j += (1-j)*pow(w, -1, 6) % 6*w
    scale = 496 << 256
    first = (floor_v+1)*(scale-2)//scale+1
    j += (ceil_div(first-j, 6*w)+offset)*(6*w)
    assert j >= first
    assert j*scale < floor_v*(scale-1)
    assert gcd(j, 6) == 1
    assert (pow(2, left, w)*pow(3, right, w)*pow(j, 124, w)
            - pow(2, a, w)*pow(3, b, w)) % w == 0
    gap = numerator-j**124*denominator
    assert 0 < (gap << 256) < numerator
    for i, prime in enumerate(flags):
        if prime:
            p = 12*i+1
            assert (1+pow(2, left, p)*pow(3, right, p)*pow(j, 124, p)) % p
    print("Trial-clean sample r, offset, j-bit length", r, offset, j.bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    controls()
    reduced_matrix()
    flags = trial_indices()
    density(flags)
    sample(9, 5, flags)
    sample(52_397_571, 11, flags)
    print("CPU seconds", round(process_time()-started, 4))
