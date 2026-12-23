"""A weighted Lambert coefficient for the prime bitmap and bounded-index evaluation."""
from argparse import ArgumentParser
from math import gcd, lcm
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly, nmod_poly

from grid_parallel_sqcross import thresholds
from grid_parallel_sqjoint import halves
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER, exponents
from grid_strip_holdout import small_primes

STEP = 2**16*3**7
SCALE = 1 << 64
WIDTH = 65536
ERROR = 256*((LAST-1)//WIDTH+1+16+16)
TOLERANCE = 1 << 24
BITS = 332_192_817
PLANT = 9
SHIFT = 602_706


def coefficient(labels, exponent):
    """Direct reference for reduced grids, without forming 5^exponent."""
    mask = (1 << len(labels))-1
    total = 0
    for j, n in enumerate(labels):
        if pow(fmpz(5), exponent, n) == 1:
            total += int(n) << j
    return total & mask


def formal_controls():
    # Verify the logarithmic derivative directly as a polynomial identity
    # truncated to the degree of the product on small synthetic labels.
    checks = 0
    x = fmpz_poly([0, 1])
    for numbers in ((17, 25, 37, 19), (49, 33, 9, 7), (97, 73, 37, 13), (2917,)):
        denominator = fmpz_poly([1])
        for j, n in enumerate(numbers):
            assert (n-1) % (1 << (len(numbers)-j)) == 0
            denominator *= (1-x**n)**(1 << j)
        degree = denominator.degree()
        mask = (1 << len(numbers))-1
        target = [sum(1 << j for j, n in enumerate(numbers) if k % n == 0)
                  for k in range(1, degree+1)]
        remainder = denominator*fmpz_poly([0]+target)+x*denominator.derivative()
        assert all(int(remainder[i]) & mask == 0 for i in range(degree+1))
        checks += degree
    print("Logarithmic derivative coefficients checked", checks)


def reduced():
    total = primes = cancelled = positive = 0
    for height in range(7, 84, 2):
        sides = halves(height)
        row = sides[2]+sides[3]
        s, t = thresholds(row)
        covered = [i for i in row if i.a >= s or i.b >= t]
        big = fmpz(3)**max(i.b for i in covered) << max(i.a for i in covered)
        small = fmpz(3)**(t-1) << (s-1)
        assert big % small == 0
        numbers = [i.n for i in covered]
        lo = coefficient(numbers, small)
        hi = coefficient(numbers, big)
        assert lo & hi == lo
        expected = sum(1 << j for j, i in enumerate(covered) if i.n.is_prime())
        assert hi-lo == expected
        total += len(covered)
        positive += bool(expected)
        primes += expected.bit_count()
        cancelled += lo.bit_count()
    print("Covered labels, prime positions, nonempty groups, cancelled hits",
          total, primes, positive, cancelled)
    # A synthetic composite with both local orders dividing the low exponent.
    numbers = list(map(fmpz, (746497, 13*109, 2917)))
    lo = coefficient(numbers, fmpz(2**5*3**4))
    hi = coefficient(numbers, fmpz(2**10*3**6))
    assert (lo, hi) == (2, 7) and hi-lo == 5
    print("Synthetic cancellation", lo, hi, hi-lo)


def rank_controls():
    """Check the exact ordinary rank and the sampled shift filters on small periods."""
    x = nmod_poly([0, 1], 2)
    for periods in ((13, 39, 65), (9, 15, 21), (5, 7, 9, 11)):
        length = lcm(*periods)
        mask = (1 << len(periods))-1
        columns = [sum(1 << j for j, n in enumerate(periods) if not m % n)
                   for m in range(length)]
        annihilator = fmpz_poly([1])
        for n in periods:
            factor = fmpz_poly([-1]+[0]*(n-1)+[1])
            annihilator *= factor//factor.gcd(annihilator)
        degree = sum(1 for d in range(1, length+1)
                     if any(n % (length//gcd(d, length)) == 0 for n in periods))
        assert annihilator.degree() == degree
        terms = [(i, int(v)) for i, v in enumerate(annihilator.coeffs()) if v]
        assert all(sum(columns[(m+i) % length]*v for i, v in terms) & mask == 0
                   for m in range(length))
    # Two separated smooth periods plus low-valuation nuisance periods.
    d1, d2 = 2**8*3**4, 2**4*3**8
    periods = [d1, d2, 5, 7, 270, 1512]
    factors = []
    for d in (d1, d2):
        shifts = []
        for base, power in ((2, 16), (3, 81)):
            cutoff = base
            while d % (cutoff*power) == 0:
                cutoff *= base
            step = lcm(d//power, *(n for n in periods if n % cutoff))
            assert gcd(d, step) == d//power
            shifts.append(step)
        assert all(n == d or any(step % n == 0 for step in shifts) for n in periods)
        first, second = shifts
        polynomial = (x**(first % d)-1)*(x**(second % d)-1)
        modulus = x**d-1
        factor = modulus//polynomial.gcd(modulus)
        assert factor.degree() == d*25//27
        factors.append(factor)
    assert factors[0].gcd(factors[1]) == 1
    print("Two filtered periods, minimum combined degree", d1, d2,
          sum(f.degree() for f in factors))


def term(r, height):
    """Use interval arithmetic for the original rounded coordinate."""
    alpha = arb(3).log()/arb(2).log()
    v = height-int((alpha*r).floor().unique_fmpz())
    v += (r+v+1) % 2
    return 4*v+2, 4*r+2


def bounds():
    log5 = arb(5).log()/arb(2).log()
    log3 = arb(3).log()/arb(2).log()
    assert LOWER < (log3-1)*SCALE/2 < LOWER+1
    assert BITS < 4*HEIGHT+2+2*log3 < BITS+1
    assert STEP*log5 < BITS+602_710
    assert 2**31 > STEP and 3**21 > STEP
    smooth = sorted(2**i*3**j for i in range(31) for j in range(21) if 2**i*3**j <= STEP)
    assert len(smooth) == 255 and smooth[-1] == STEP
    assert smooth[-2]*log5 < BITS
    assert ERROR < TOLERANCE and BITS > 602_716+64
    assert (STEP*arb(5).log()/arb(10).log()).floor().unique_fmpz() == 100_181_435
    a, b = term(PLANT, HEIGHT)
    assert a == 4*exponents(PLANT)[0]+2
    for p in small_primes(256):
        assert (1+pow(2, a, p)*pow(3, b, p)) % p
    print("Smooth steps, penultimate and first possible", len(smooth), smooth[-2], STEP)


def anchor(r, planted=False):
    a, b = term(r, HEIGHT)
    u, v = term(PLANT, HEIGHT)
    with ctx.workprec(603_000):
        if planted:
            value = (1+(arb(2)**u)*arb(3)**v)*arb(2)**SHIFT
        else:
            value = arb(5)**STEP-1
        scaled = value*arb(2)**(64-a)/arb(3)**b
        exact = scaled.floor().unique_fmpz()
        assert exact is not None
        return int(exact)


def compile_native(folder):
    exe = folder/"reciprocal"
    flags = check_output(["rtk","proxy","pkg-config","--cflags","--libs","gmpxx"],
                         text=True).split()
    run(["rtk","proxy","clang++","-std=c++17","-O3","-mcpu=native","-Wall","-Wextra",
         "-Wno-deprecated-literal-operator", Path(__file__).with_name("grid_parallel_sqcross.cpp"),
         *flags,"-o",exe], check=True)
    return exe


def scan(exe, height, last, first):
    seed = exe.with_name("head")
    seed.write_text(format(first, "x")+"\n")
    lines = check_output(["rtk","proxy",exe,"--reciprocal",str(height),str(last),seed],
                         text=True).splitlines()
    assert lines[-1].startswith("Reciprocal ")
    hits = []
    for line in lines[:-1]:
        kind, r, word = line.split()
        assert kind == "Near" and min(int(word), SCALE-1-int(word)) < TOLERANCE
        hits.append(int(r))
    _, count, low, r_low, high, r_high, cpu, memory = lines[-1].split()
    assert int(count) == last
    return hits, (int(low), int(r_low), int(high), int(r_high)), float(cpu), int(memory)


def window_controls(exe):
    count = positives = 0
    for height in (111, 501, 1023, 5101):
        last = int((height*arb(2).log()/arb(3).log()).floor().unique_fmpz())
        powers = [(3**b << a) for a, b in (term(r,height) for r in range(1,last+1))]
        for index in (0,last//2,last-1):
            m = (powers[index]+1) << (height//2)
            first = m*SCALE//powers[-1]
            near, extrema, _, _ = scan(exe, height, last, first)
            expected = [i for i, t in enumerate(powers, 1) if m % (t+1) == 0]
            assert sorted(i for i in near if m % (powers[i-1]+1) == 0) == expected
            for approx, r in ((extrema[0],extrema[1]), (SCALE-1-extrema[2],extrema[3])):
                precise = (m*SCALE//powers[r-1]) % SCALE
                assert (precise-approx) % SCALE < ERROR
            positives += len(expected)
            count += last
    print("Reduced reciprocal positions, true hits", count, positives)


def full(exe):
    for planted in (False, True):
        start = process_time()
        first = anchor(LAST, planted)
        setup = process_time()-start
        near, extremes, duration, memory = scan(exe, HEIGHT, LAST, first)
        print("Plant, anchor bits, setup CPU, near, extrema, scan CPU, peak bytes on macOS",
              planted, first.bit_length(), round(setup, 5), near, extremes, duration, memory)
        if planted:
            # The smooth part makes the first nine quotients almost integral.
            # A true hit must divide N_9 by oddness. A proper quotient would
            # be below 256, contradicted by the trial check in bounds().
            assert sorted(near) == list(range(1, PLANT+1))
            a, b = term(PLANT, HEIGHT)
            for r in near:
                ar, br = term(r, HEIGHT)
                assert a+SHIFT >= ar and b >= br
            assert PLANT in near
            print("Certified plant coefficient", 1 << (PLANT-1))
            continue
        assert not near
        low, rlow, high, rhigh = extremes
        assert min(low,high) > (1 << 37)+ERROR
        for word, pos in ((low,rlow),(SCALE-1-high,rhigh)):
            exact = anchor(pos) % SCALE
            assert 0 <= exact-word < ERROR
            print("Independent extremum check", pos, exact, exact-word)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser()
    parser.add_argument("--full", action="store_true", help="include two complete grid scans")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 160
    formal_controls()
    reduced()
    rank_controls()
    bounds()
    with TemporaryDirectory() as temp:
        executable = compile_native(Path(temp))
        window_controls(executable)
        if args.full:
            full(executable)
