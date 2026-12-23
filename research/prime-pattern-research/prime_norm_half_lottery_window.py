"""One consecutive register window for a contiguous ordinary TF25 row."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import comb, floor
from operator import xor
from time import process_time

from flint import fmpz

from prime_moment_row import check_polynomial, evaluate, monomial
from prime_norm_half_fiber import euler7
from prime_norm_half_jump import positive
from prime_norm_half_lottery import K_BITS, L, LOSS, PAIR, TWIN, U, V, up_root
from primitive import divide, multiply
from theta_decode import Field, decode


WIDTH = 7_900_000
FIELD_SIZE = 2**23
EPSILON = F("8.4e-9")


def advance(state, modulus):
    shifted = state << 1
    return shifted ^ modulus if shifted.bit_length() == modulus.bit_length() else shifted


def window(state, modulus, length):
    bit = modulus.bit_length()-2
    result = 0
    for i in range(length):
        result |= (state >> bit) << i
        state = advance(state, modulus)
    return result


def lift(word, modulus, length):
    """Recover a representative with the missing low coefficients set to zero."""
    top = modulus.bit_length()-2
    state = 0
    for j in range(length):
        if word >> j & 1:
            state |= 1 << (top-j)
            word ^= window(1 << (top-j), modulus, length)
    assert not word
    return state


def quotient(state, modulus):
    bits = modulus.bit_length()-1
    denominator = int(bin(modulus)[2:][::-1], 2)
    numerator = multiply(denominator, window(state, modulus, bits)) % 2**bits
    return numerator, denominator


def read(tape, gap, numerator, denominator, limit):
    """Ordinary binary series times the rational filter in q^gap."""
    product = 0
    for j in range(numerator.bit_length()):
        if numerator >> j & 1:
            product ^= tape << (j*gap)
    lags = [i*gap for i in range(1, denominator.bit_length()) if denominator >> i & 1]
    result = bytearray(limit+1)
    for i in range(limit+1):
        bit = (product >> i) & 1
        for lag in lags:
            if lag > i:
                break
            bit ^= result[i-lag]
        result[i] = bit
    return result


def projected_floor(n, bits, guard=True):
    lost = 69-bits
    collision = F(2**lost-1, (FIELD_SIZE-1)**3)
    expected = collision*comb(n, 3)
    low = floor(expected)
    # Interpolate at the two adjacent integer competitor counts.
    triple = (2*(low+1)-expected)/((low+1)*(low+2))
    assert triple >= 1/(1+expected)
    triple = min(F(3, 4), triple)
    a = 1-triple/3
    b = a-F(1, 2)
    for z in range(33):
        value = a*z-b*z*(z-1)
        assert value <= {1: 1, 2: 1, 3: triple}.get(z, 0)
        if z >= 4:
            assert value >= a*(z+1)-b*z*(z+1)
    short = collision*(1+n+comb(n, 2))
    extra = bits-1 if guard else 0
    seed_loss = 1-F((FIELD_SIZE-1)**3, FIELD_SIZE**3)
    credit = a*n*U/L-b*n*(n-1)*PAIR/L**2
    debit = short+LOSS+seed_loss+F(1, 2**57)+extra*V/L+(n+extra)*EPSILON/L
    return credit-debit, expected, triple, short, credit


def budget():
    assert WIDTH+63 <= 2**23 < 2**25
    assert F(1, 2**26) < F(255, 256*2**23)-F(1, 2**400)
    assert F(1, 2**26)+F(255, 256)+F(1, 2**56) < F(511, 512)
    for n in (7_500_000, 7_800_000, WIDTH, 8_000_000, 2**23-64):
        for bits in ((63, 64, 65) if n == WIDTH else (64,)):
            score = projected_floor(n, bits)
            print("length, bits, floor, rivals, triple, shorter, gross", n, bits, *map(float, score))
    assert projected_floor(WIDTH, 64)[0] > F(".50016")
    assert projected_floor(WIDTH, 63)[0] < F(".50")
    assert projected_floor(2**23-64, 64)[0] < F(".50")
    full = (3*(FIELD_SIZE-1)*U/L-(FIELD_SIZE-1)*(FIELD_SIZE-2)*PAIR/L**2)/4
    print("full exact, packed bytes", float(full-LOSS-(FIELD_SIZE-1)*EPSILON/L),
          (2*K_BITS-32+69+64+7)//8)
    base = (365-75)*86400-10800-2*546_863_877*F(".0066899224")
    for terms in (WIDTH, WIDTH+63, 64*WIDTH+comb(64, 2)):
        slow = base-F(terms, 1000)-80-2*761_534_917*F(".001")
        fast = base-F(terms, 1000)-16
        print("terms, seconds", terms, floor(slow), floor(fast))


def scalar_weights():
    field = Field(4)
    # Use only two orbits at degree four, 1 and 3. The third has length two.
    modulus = check_polynomial(field, field.generator(), (1, 3))
    words = [window(monomial(i, modulus), modulus, 8) for i in range(15)]
    weights = Counter()
    for mask in range(1, 256):
        weight = sum((mask & w).bit_count() % 2 for w in words)
        assert 4 <= weight <= 12
        weights[weight] += 1
    print("small scalar weights", dict(weights))
    hi = (FIELD_SIZE+8192)//2
    lo = (FIELD_SIZE-8192)//2-(FIELD_SIZE-1-WIDTH)
    assert lo == 3_701_601 and hi == 4_198_400
    x = hi*U/L
    assert F(1, 2) < x < 1 and PAIR > U**2
    odd = min(n*U/L-n*(n-1)*PAIR/L**2 for n in (lo, hi))
    diagonal = V/L/2**153+TWIN*(1+F(2, 2**820))
    variance = hi*diagonal+hi**2*(PAIR-U**2)/L**2
    excess = (up_root(variance)+hi*(V-U)/L)/2
    debit = hi*EPSILON/L+63*(V+EPSILON)/L+F(1, 2**60)
    error = ((1-x)*odd-excess)/x-debit
    print("weight range, max center, min odd, variance upper, error",
          lo, hi, float(x), float(odd), float(variance), float(error))
    assert error > F(".189")


def small():
    # The two cubic factors together give the seven-slot repetition code.
    modulus = multiply(0b1011, 0b1101)
    assert modulus == 127
    units = [j for j in range(64) if divide(j, 11)[1] and divide(j, 13)[1]]
    assert len(units) == 49
    supports = {divide(mask, modulus)[1]: mask for mask in range(128) if mask.bit_count() <= 3}
    assert len(supports) == 64
    stats = Counter()
    for state in range(64):
        word = window(state, modulus, 4)
        assert lift(word, modulus, 4) == (state & ~3)
        if not state:
            continue
        erased = 0
        for seed in range(64):
            product = divide(multiply(seed, state), modulus)[1]
            if not window(product, modulus, 4):
                stats["uniform collisions"] += 1
                erased += seed in units
                stats["unit collisions"] += seed in units
        assert erased == (3 if state in units else 0)
        stats["differences"] += 1
    for seed in units:
        bins = [[] for _ in range(16)]
        for state, mask in supports.items():
            word = window(divide(multiply(seed, state), modulus)[1], modulus, 4)
            bins[word].append(mask)
        for bucket in bins:
            assert len(bucket) == 4
            shortest = min(mask.bit_count() for mask in bucket)
            ties = sum(mask.bit_count() == shortest for mask in bucket)
            stats["bins"] += 1
            stats["ties"] += ties > 1
            stats["shorter defeats triple"] += shortest < 3 and any(m.bit_count() == 3 for m in bucket)
    assert stats["ties"] and stats["shorter defeats triple"]
    print("two cubics", dict(stats))


def physical():
    field = Field(23)
    beta = field.generator()
    modulus = check_polynomial(field, beta)
    assert modulus.bit_length() == 70
    points = [field.power(beta, i) for i in (1, 3, 5)]
    seed = 0x15A8326CA3182974DB
    assert seed.bit_length() <= 69
    scales = [field.inverse(evaluate(field, seed, x)) for x in points]
    assert all(evaluate(field, j, x) for j in range(1, 32) for x in points)
    numerator, denominator = quotient(seed, modulus)
    tape = read(1, 1, numerator, denominator, 255)
    assert sum(bit << i for i, bit in enumerate(tape)) == window(seed, modulus, 256)
    stats = Counter()
    timings = []
    for slots in ((), (0,), (WIDTH-1,), (7, 1337), (0, WIDTH//2, WIDTH-1)):
        reverse = tuple(sorted(WIDTH-1-i for i in slots))
        raw = reduce(xor, (monomial(i, modulus) for i in reverse), 0)
        scaled = divide(multiply(seed, raw), modulus)[1]
        word = window(scaled, modulus, 64)
        start = process_time()
        short = lift(word, modulus, 64)
        assert not (short ^ scaled) >> 5
        candidates = []
        for i in range(32):
            odd = [field.mul(inv, evaluate(field, short ^ i, x)) for inv, x in zip(scales, points)]
            answer = decode(field, beta, odd)
            stats["lifts"] += 1
            if answer is not None and all(j < WIDTH for j in answer):
                candidates.append(answer)
        timings.append(process_time()-start)
        assert reverse in candidates and len(set(candidates)) == len(candidates)
        stats["panels"] += 1
        stats["valid"] += len(candidates)
        stats["shortest includes truth"] += len(reverse) == min(map(len, candidates))
    print("polynomial, denominator, numerator, taps", hex(modulus), hex(denominator), hex(numerator),
          modulus.bit_count())
    print("physical", dict(stats))
    print("32-lift CPU seconds per panel", [round(t, 6) for t in timings])
    return modulus, seed


def ordinary(modulus, seed):
    numerator, denominator = quotient(seed, modulus)
    stats = Counter()
    for delta in (5, 7, 11):
        gap = 20*delta
        n = 11
        limit = (n+63)*gap-1
        table = positive(24*limit+7)
        tape = sum(bit << i for i, bit in enumerate(euler7(limit)))
        series = read(tape, gap, numerator, denominator, limit)
        for anchor in range(delta):
            origin = 5+20*anchor
            assert origin < gap
            flags = []
            for i in range(n+63):
                degree = origin+i*gap
                label = 24*degree+7
                flag = table[label] % 2
                assert flag == (tape >> degree) & 1
                prime = int(fmpz(label).is_prime())
                assert prime <= flag
                flags.append(flag)
                stats["labels"] += 1
                stats["prime"] += prime
                stats["extra"] += flag-prime
            state = 0
            wrong = 0
            for j, bit in enumerate(flags[:n]):
                state = advance(state, modulus) ^ (seed if bit else 0)
                if bit:
                    wrong ^= divide(multiply(seed, monomial(j, modulus)), modulus)[1]
            packed = window(state, modulus, 64)
            stats["reversal errors"] += packed != window(wrong, modulus, 64)
            for i in range(64):
                got = series[origin+(n-1+i)*gap]
                correction = sum(flags[n+j]*(tape_bit(seed, modulus, i-1-j)) for j in range(i)) % 2
                assert (got ^ correction) == (packed >> i) & 1
                stats["bits"] += 1
                stats["guard errors"] += bool(correction)
    assert stats["guard errors"] and stats["reversal errors"]
    print("ordinary", dict(stats))


def tape_bit(seed, modulus, index):
    return divide(seed << index, modulus)[1] >> (modulus.bit_length()-2)


if __name__ == "__main__":
    budget()
    scalar_weights()
    small()
    ordinary(*physical())

