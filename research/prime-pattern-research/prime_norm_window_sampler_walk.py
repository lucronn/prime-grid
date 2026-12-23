"""Bound the cost of reusing starts across short lines in the stopping sampler."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE, prime_density
from prime_norm_window_sampler_bulk import START_BITS, LEVEL_BITS
from prime_norm_window_sampler_iid import MAXIMUM, floor, stop_law
from prime_norm_window_sampler_log import DEBIT, first_feasible, wheel_density
from prime_norm_window_sampler_periods import BUDGET, SHORT, moments, partitions
from prime_norm_window_sampler_smooth import effective

WORDS = 2*START_BITS//64
MODULUS = 2**64+27
STEP_BUDGET = F(1, 4)


def remainder(value, modulus):
    while value.bit_length() >= modulus.bit_length():
        value ^= modulus << (value.bit_length()-modulus.bit_length())
    return value


def multiply(x, y, modulus=MODULUS):
    bits = 0
    for k in range(y.bit_length()):
        if (y >> k) & 1:
            bits ^= x << k
    return remainder(bits, modulus)


def check_field():
    value = 2
    for degree in range(1, 65):
        value = multiply(value, value)
        if degree == 32:
            a, b = MODULUS, value ^ 2
            while b:
                a, b = b, remainder(a, b)
            assert a == 1
    assert value == 2 and 64*WORDS == 2*START_BITS


def geometric(a, size):
    """Compute a^size and sum of powers 0 through size-1 by binary splitting."""
    if size == 0:
        return 1, 0
    power, total = geometric(a, size//2)
    total ^= multiply(total, power)
    power = multiply(power, power)
    if size % 2:
        return multiply(power, a), total ^ power
    return power, total


def speed():
    check_field()
    source = Path(__file__).with_suffix('.c')
    with TemporaryDirectory() as directory:
        path = str(Path(directory)/'walk')
        run(['rtk', 'proxy', 'clang', '-O3', '-std=c11', '-Wall', '-Wextra',
             '-Werror', str(source), '-o', path], check=True)
        output = check_output(['rtk', 'proxy', path], text=True)
    middle = last = checksum = 0
    lines = output.splitlines()
    assert len(lines) == 2
    for line in lines:
        elapsed, *data = line.split()
        a, b, mid, end, total = map(int, data)
        middle ^= multiply(b, geometric(a, WORDS//2)[0])
        last ^= multiply(b, geometric(a, WORDS-1)[0])
        checksum ^= multiply(b, geometric(a, WORDS)[1])
        assert (mid, end, total) == (middle, last, checksum)
        print('step seconds, bytes, checks', elapsed, 8*WORDS, mid, end, total)


def small_walk():
    # Enumerate all edges on F_4^2, including the four zero steps.
    offsets = Counter(b+4*multiply(a, b, 7) for a, b in product(range(4), repeat=2))
    eigen = [sum(count*(-1)**((mask & x).bit_count()) for x, count in offsets.items())
             for mask in range(1, 16)]
    assert min(eigen) == 0 and max(eigen) == 4
    checks = 0
    worst = F(0)
    # Artificial populations, including sites hit on consecutive repeated starts.
    for sites in ((0,), (1, 2), (1, 5, 9), (0, 1, 5, 6, 10), (0, 7, 10, 15)):
        for wins in range(1, len(sites)+1):
            for attempts in (1, 2, 3):
                mass = Counter({(x, 0): 1 for x in range(16)})
                success = F(0)
                for blocks in range(1, 6):
                    following = Counter()
                    for (x, used), count in mass.items():
                        if x in sites[:wins]:
                            success += F(count, 16**blocks)
                            continue
                        new = used + (x in sites)
                        if new < attempts:
                            for off, mult in offsets.items():
                                following[x ^ off, new] += count*mult
                    mass = following
                    q = F(len(sites), 16)
                    ideal = stop_law(blocks, attempts, q, F(wins, 16))
                    error = abs(success-ideal)
                    # Square after removing the rational part of the bound.
                    const = F((blocks-1)*attempts, 4)
                    assert max(0, error-const*q)**2 <= (const/4)**2*q
                    worst = max(worst, error)
                    checks += 1
    print('exact walk checks, largest deviation from independence', checks, worst)
    assert worst > 0


def decode_check():
    outcomes = Counter()
    for row in product(range(3), repeat=7):
        index = 0
        for j, value in enumerate(row, 1):
            if value:
                index ^= j
        marked = sum(v != 0 for v in row)
        if marked == 0:
            assert index == 0
        elif marked == 1:
            assert index and row[index-1] == max(row)
        if index == 0:
            outcomes['skip'] += 1
        elif row[index-1] == 0:
            outcomes['unmarked'] += 1
        else:
            outcomes['marked'] += 1
    assert outcomes['unmarked'] and sum(outcomes.values()) == 3**7
    print('7-site XOR decisions', dict(outcomes))


def chance(level, width, blocks, density, uniform):
    assert width*blocks <= MAXIMUM and width < 2**17
    if 4*level < LEVEL_BITS:
        return arb(0), arb(0)
    attempts = 4
    two = arb(2)
    mark = (1+two**-122)/(arb('.04049846092781')*effective(level)*two.log())
    q = width*mark
    lam = arb(WORDS-1)/two**64
    error = (blocks-1)*attempts*lam*(q+lam*q.sqrt())
    if uniform:
        iid = floor(level, attempts, width, blocks, density)
    else:
        assert width & (width+1) == 0
        single = 1-(width-1)*(1+two**-20)*mark
        prime = width*prime_density(density)*single
        assert 0 < prime < q < 1
        debit = LOSS+DEBIT
        iid = stop_law(blocks, attempts, q, prime)-arb(debit.numerator)/debit.denominator
    return iid-error, error


def traffic():
    """Grant a free target block and the full year to its preceding lists."""
    rho = F(1086, 10**10)
    prime_upper = 1/(arb('.04')*(H-34)*arb(2).log())+arb(2)**-180
    assert prime_upper < arb(rho.numerator)/rho.denominator
    lam = F(WORDS-1, 2**64)
    assert lam < F(4, 10**13) and rho < F(1, 3000)**2
    rows = {k: moments(SHORT, k)[1] for k in (16, 17, 18)}
    print('orders and moments', rows)
    assert max(b for m, b in rows.values())*2*lam < 1-lam
    for width, blocks in ((65536, 160), (32767, 320), (8192, 1536),
                          (8191, 1536), (65535, 192)):
        ceilings = []
        for degree, bits in ((3, 64), (4, 1), (5, 1)):
            charges = [(ceil(F(BUDGET, m*bits*partitions(k, degree))), b+1)
                       for k, (m, b) in rows.items()]
            overall = arb(blocks)/2**25
            for prior in range(blocks):
                n = width*prior
                cheap = F(1)
                for threshold, relative in charges:
                    if n > threshold:
                        variance = n*relative
                        cheap = min(cheap, F(variance, variance+(n-threshold)**2))
                term = width*(rho*cheap+lam/3000)
                overall += arb(term.numerator)/term.denominator
            assert overall < arb('.5')
            ceilings.append(int((overall*10**6).ceil().unique_fmpz()))
        print('width and triple, quadruple, quintuple ceilings per million', width, *ceilings)


def physical():
    density = wheel_density()
    for width, uniform in ((4095, False), (8191, False), (32767, False),
                           (65535, False), (8192, True), (65536, True)):
        blocks = MAXIMUM//width
        crossing = first_feasible(LEVEL_BITS, lambda l: chance(l, width, blocks, density, uniform)[0])
        print('width, first level, neighbors', width, crossing,
              *(float(chance(l, width, blocks, density, uniform)[0])
                for l in (crossing-1, crossing)))
    for level, width, blocks, uniform in ((30_613_116, 8192, 1536, True),
                                          (30_613_116, 8191, 1536, False),
                                          (32_000_000, 65536, 160, True),
                                          (32_000_000, 65535, 192, False),
                                          (32_000_000, 32767, 320, False),
                                          (30_000_000, 4095, 6144, False)):
        net, error = chance(level, width, blocks, density, uniform)
        assert net > arb('.5') and error < arb(2)**-35
        slots = width*blocks
        packed = 8*WORDS+16*(blocks-1)+16*4*uniform
        seconds = 290*86400-10800-120-F(slots, 1000)-(blocks-1)*STEP_BUDGET
        seconds -= (4*PRIMARY+REPLAY)*SQUARE
        print('level, width, blocks, slots, bytes', level, width, blocks, slots, packed)
        print('net, walk loss, seconds left, per block, per slot',
              *map(float, (net, error, seconds, seconds/blocks, seconds/slots)))


if __name__ == '__main__':
    small_walk()
    decode_check()
    speed()
    with ctx.workprec(180):
        physical()
        traffic()
