"""Generate the high digits of all row starts with a single degree-five polynomial."""
from collections import Counter
from math import comb, gcd, prod
from random import Random
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz, nmod_poly

from grid_order_new_theta36_axisrounds import (
    FACTORS, K_BITS, P, Q, SIZE, TWO, W, Z, coefficients, compile_reader,
    constraints, fixed, pack, prove, row_seeds, select, sieve_check, wheel_ratio,
)
from grid_order_new_theta36_axissparse import timed
from grid_strip_holdout import small_primes


def exclusion(count, h, order):
    """Odd Bonferroni sum for the event that the remaining rows are empty."""
    assert order % 2
    return sum(comb(count, j)*(-h)**j for j in range(order+1))


def bound(low, high, rows, cutoff, wheel_bits):
    # Wheel bit lengths were checked against GMP in the two-round replay.
    width = SIZE//rows
    small, large = wheel_ratio(cutoff)
    density = arb(W)/prod(p-1 for p in FACTORS)
    h_low, h_high = density/large-TWO**-1000, density/small+TWO**-1000
    assert K_BITS-34-wheel_bits > 2000
    assert width < cutoff and width*rows == SIZE
    average, h = width*low/h_high, width*high/h_low
    b = K_BITS-wheel_bits-46
    partner = 2*large*(1+TWO**-492)/(b*TWO.log())
    pair = (1+TWO**-18)*h*width*partner
    singleton = average-pair
    first = rows*singleton*exclusion(rows-1, h, 5)
    second = rows*singleton*exclusion(2*rows-1, h, 5)
    third = rows*comb(rows, 2)*singleton**3*exclusion(2*rows-3, h, 3)
    assert first > 0 and second > 0 and third > 0 and singleton > 0
    small_square = 2*density*(1+TWO**-492)/((K_BITS-120)*TWO.log()*cutoff)
    extras = 2*SIZE*(small_square+TWO**-60+TWO**(166_096_419-K_BITS))/h_low

    # A random complete block has variance at most its expected survivor count.
    block = TWO**32
    assert prod(small_primes(2*rows)).bit_length() < 800
    assert 32*512-800 > 2000 and K_BITS-32-800 > 2000
    mean = block*h_low
    distortion = 1/(2*mean.sqrt())+4/mean+(1-h_low/2)**512+TWO**-900
    loss = 2*rows*distortion
    success = first+second+third-extras-loss-TWO**-40
    print("Rows, first, second, third, composite loss, sampling loss, lower",
          rows, *(v.str(14) for v in (first, second, third, extras, loss, success)))
    minimum = "0.50111" if rows == 48 else "0.51498"
    assert success > arb(minimum)


def rough(limit, nodes):
    """Modulus coprime to all nonzero differences between the nodes."""
    product = prod(small_primes(nodes))
    if limit > product:
        return limit-(limit-1) % product
    while gcd(limit, product) > 1:
        limit -= 1
    assert limit > 1
    return limit


def values(coefficients, modulus, count):
    """Newton basis, with simultaneous forward differences in increasing order."""
    state = list(coefficients)
    for _ in range(count):
        yield state[0]
        for j in range(len(state)-1):
            state[j] = (state[j]+state[j+1]) % modulus


def draw(rng, q, power, wheel, rows, block, tries):
    """Reduced W=6. The sole row randomness is six coefficients modulo M times R."""
    k = ((1 << power)+24*q-1)//(24*q)
    b = wheel*rng.randrange((2*k+wheel-1)//wheel, (3*k+wheel-1)//wheel)
    blocks = rough(k//block, 2*rows)
    tapes = rough(block**tries, 2*rows)
    modulus = blocks*tapes
    seed = [rng.randrange(modulus) for _ in range(6)]
    starts = []
    for i, value in enumerate(values(seed, modulus, 2*rows)):
        assert value == sum(comb(i, j)*s for j, s in enumerate(seed)) % modulus
        tape, index = divmod(value, blocks)
        for _ in range(tries):
            tape, offset = divmod(tape, block)
            a = k+block*index+offset
            if gcd(1+12*q+24*q*a, wheel) == 1:
                break
        else:
            return None
        assert k <= a < 2*k
        starts.append((q-1)//2+q*a)
    return (starts[:rows], starts[rows:]), q*b


def reduced(reader):
    q, rows, width = 257, 4, 3
    rng = Random(3_040_195)
    _, marked = coefficients(1 << 16)
    counts = Counter()
    for _ in range(1024):
        sample = draw(rng, q, 17, 5, rows, 2, 24)
        if sample is None:
            counts["exhausted"] += 1
            continue
        groups, d = sample
        pilot, word, index, n = select(reader, groups, d, width, row_seeds(rows, width))
        hits = [[i*width+j for i, c in enumerate(group) for j in range(width)
                 if marked[c+j*d]] for group in groups]
        assert pilot == len(hits[0]) % 2
        chosen = hits[1-pilot]
        expected = sum((Z**s for s in chosen), nmod_poly([], 2)) % (P*Q)
        assert word == pack(expected)
        counts["first" if pilot else "second"] += 1
        if len(chosen) == 1:
            assert index == chosen[0]
            counts["singleton"] += 1
        if n is not None:
            ok = prove(n, [q], 0, 2)
            assert ok == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)
            counts["certified"] += ok
            counts["proposals"] += 1
    assert counts["certified"] and counts["singleton"] and counts["second"]
    print("Reduced cases", dict(counts))


def all_slots(reader):
    """Use all 512 nodes. The smaller q here calls for direct FLINT verification."""
    rows, width = 256, SIZE//256
    groups, d = draw(Random(19_351), 5, 21, 77, rows, 16, 512)
    seeds = row_seeds(rows, width)
    def search():
        pilot, word, index, n = select(reader, groups, d, width, seeds)
        return pilot, word, index, n, bool(n is not None and fmpz(n).is_prime())

    def direct():
        for i in range(width):
            n = 24*(groups[0][0]+i*d)+13
            if fmpz(n).is_prime():
                return i+1, n
        raise AssertionError("Expected a prime")

    (pilot, word, index, n, prime), elapsed = timed(search, 3)
    (attempts, direct_n), control = timed(direct, 101)
    words, _, _ = fixed(reader, groups, d, width, seeds)
    assert word == words[1-pilot]
    sieve_check(reader, groups, d, width, pilot, words)
    print("All slots, d, pilot, word, index, label, prime, reader CPU ms",
          2*SIZE, d, pilot, hex(word), index, n, prime, elapsed)
    print("Direct label checks, prime, CPU ms", attempts, direct_n, control)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    low, high, _, _, loss, _ = constraints()
    assert loss < TWO**-40
    bound(low, high, 48, 2**24, 24_197_120)
    bound(low, high, 256, 2**26, 96_805_547)
    with TemporaryDirectory() as folder:
        kernel = compile_reader(folder)
        reduced(kernel)
        all_slots(kernel)
