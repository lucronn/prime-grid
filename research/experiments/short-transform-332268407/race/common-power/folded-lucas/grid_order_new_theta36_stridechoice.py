"""Choose extra primes in the stride and skip impossible norm coordinates."""
from math import comb, gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx

from grid_order_new_theta36_circle import LENGTH, U, unpack
from grid_order_new_theta36_line import K_BITS, LEAVES, N, W
from grid_order_new_theta36_reuse import seed_masses
from grid_strip_holdout import small_primes


COUNT = 226_000
EXTRA = COUNT-LEAVES
TWO = arb(2)
MODULUS = 0x1421C215087085


def bounds():
    _, masses = seed_masses()
    assert COUNT*masses[512] < TWO**(-arb('0.85')*512)
    assert comb(COUNT, 2)*masses[512] < TWO**-419
    assert COUNT*3/(TWO**511-1) < TWO**-491
    height = N+44
    top = 512*COUNT
    assert 100*(top+61) < 35*N
    assert 4*W*LENGTH < 2**60 and 3*511*LEAVES > height
    power = arb('0.85')
    cut = arb('0.11')
    exponents = (3*(top+61)-power*top+(2*cut-1)*height,
                 -511*power, top+61-power*top-cut*height/2,
                 2*(top+61)-power*top-height/2)
    discrepancy = TWO**(180+27+6+1)*sum(TWO**e for e in exponents)+TWO**(top+88-height)
    assert discrepancy < TWO**-220
    assert K_BITS == 221_243_920 and EXTRA == 9303
    smallest_bin = K_BITS-512*EXTRA-45
    exceptional = 2*N*(1+TWO**-491)/smallest_bin
    assert exceptional < arb('3.07')
    assert LENGTH*2 < 2**26
    pair = (1+TWO**-18)*(1+TWO**-58)**2*(arb('1.01064')+arb('2.07')*arb('1.234')/668)
    assert pair < arb('1.014468')
    density = arb(W)/prod(p-1 for p in small_primes(19))/(N*TWO.log())
    mean = LENGTH*density*(1-TWO**-59)*N/(N+28)
    v = pair*(LENGTH*density)**2/2
    assert TWO.sqrt()*(mean-v) > mean
    false = arb('2.635e-10')*(1+TWO**-20)+TWO**-47+TWO**(166_096_419-K_BITS)
    hit = 2*mean-mean**2-2*v+2*v**2-2*LENGTH*false-TWO**-50
    assert hit > arb('0.52807310')
    assert top+1000 < N//2 and 2*EXTRA*(TWO**-511+TWO**(-K_BITS)) < TWO**-495
    print("Discrepancy log2, pair upper, success lower",
          (discrepancy.log()/TWO.log()).str(12), pair.str(12), hit.str(13))
    print("Prime count, extra stride primes, log2 coordinate bounds",
          COUNT, EXTRA, N//2-COUNT-3, (N+28)//2-COUNT+3)


def classes(primes, n, y_axis):
    # Start with x coprime to six or y odd. Extend directly to the
    # allowed local residues instead of trying all integers up to the top.
    modulus, residues = (2, [1]) if y_axis else (6, [1, 5])
    for p in primes:
        assert n % p
        squares = {i*i % p for i in range(p)}
        if y_axis:
            local = [i for i in range(p) if (n-12*i*i) % p in squares]
        else:
            scale = pow(12, -1, p)
            local = [i for i in range(p) if (n-i*i)*scale % p in squares]
        assert p-1 <= 2*len(local) <= p+3
        inverse = pow(modulus, -1, p)
        residues = [r + modulus*((s-r)*inverse % p) for r in residues for s in local]
        modulus *= p
    return modulus, residues


def positions(primes, n, y_axis, end):
    modulus, residues = classes(primes, n, y_axis)
    return sorted(i for r in residues for i in range(r, end+1, modulus))


def advance(word):
    return (word << 1) ^ (MODULUS if word >> 51 else 0)


def sweep(n, gap, length, primes):
    last = n+gap*(length-1)
    xs = positions(primes, n, False, isqrt(last))
    ys = positions(primes, n, True, isqrt(last//12))
    buckets = {}
    word = index = exponent = 0
    weight = 1
    previous = length-1
    top = (last-13)//24
    step = gap//24
    assert 0 < n < gap and n % 24 == 13 and gap % 24 == 0
    for x in reversed(xs):
        a = (x*x-1)//24
        while index < len(ys) and 12*ys[index]**2 <= last-x*x:
            b = (ys[index]**2-1)//2
            while exponent < b//step:
                weight = advance(weight)
                exponent += 1
            key = b % step
            buckets[key] = buckets.get(key, 0) ^ weight
            index += 1
        while previous > a//step:
            word = advance(word)
            previous -= 1
        value = buckets.get((top-a) % step, 0)
        word ^= advance(value) if a % step > top % step else value
    # A filtered list need not finish in quotient block zero.
    for _ in range(previous):
        word = advance(word)
    return word, len(xs)+len(ys), len(buckets)


def brute(n, gap, length):
    word = 0
    for i in range(length):
        label = n+i*gap
        count = 0
        for y in range(1, isqrt(label//12)+1, 2):
            square = label-12*y*y
            if isqrt(square)**2 == square:
                count += 1
        if count % 2:
            word ^= unpack(U**i)
    return word


def reduced():
    base = (5, 7, 11, 13)
    extra = (17,)
    q = prod(base)
    x, length = 1 << 30, 16
    k = (x+24*q-1)//(24*q)
    stride = (5*k//(2*prod(extra)))*prod(extra)
    gap = 24*q*stride
    assert 2*k <= stride < 3*k and k == 8939
    rows = [1+12*q+24*q*a for a in (k, k+1)]
    assert all(gcd(n, prod(extra)) == 1 and x < n < gap for n in rows)
    assert max(rows)+(length-1)*gap < q**3
    reference = [brute(n, gap, length) for n in rows]
    print("Reduced q, stride, starts, two field words", q, stride, k, k+1, *map(hex, reference))
    for selected in ((), base, base+extra):
        times = []
        for _ in range(3):
            start = process_time()
            results = [sweep(n, gap, length, selected) for n in rows]
            times.append(process_time()-start)
            assert [r[0] for r in results] == reference
        print("Primes, coordinates, peak keys, median CPU ms", selected,
              sum(r[1] for r in results), max(r[2] for r in results),
              round(median(times)*1000, 3))


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    bounds()
    reduced()
