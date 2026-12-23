"""Two batches of binary observations, independent affine lines and one proof."""
from collections import Counter
from math import gcd, prod
from random import Random
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz

from grid_affine_depth import FACTORS, N, TWO, W, mertens
from grid_order_new_theta36_axisprefix import MAX_WIDTH, compile_reader, constraints
from grid_order_new_theta36_line import K_BITS, coefficients
from grid_order_new_theta36_screenyield import prove
from grid_strip_holdout import small_primes


def screening(cutoff, width, capacity, rates):
    """Upper bounds for dropping a prime and for surviving composite marks."""
    _, high, second, false, _, moment = rates
    if cutoff == 1:
        assert width <= capacity
        return arb(0), width*false
    assert cutoff <= 2**55
    if cutoff >= 2**28:
        bits = cutoff.bit_length()-1
        assert cutoff == 1 << bits
        v = (arb(W)/prod(p-1 for p in FACTORS))/mertens(bits)[0]
        slope = arb("0.010641")
        harmonic = arb(1)/cutoff
    else:
        primes = tuple(small_primes(cutoff))
        v = prod(1-arb(1)/p for p in primes if p > 19)
        slope = sum(arb(1)/p**2 for p in primes if p > 19)+TWO**-800
        harmonic = arb.pi()**2/6*prod(1-arb(1)/p**2 for p in primes)-1
    z = v*width/capacity
    assert z <= 1
    alternative = moment*z**100*(arb(100)/101)**100/101
    if alternative < slope:
        slope = alternative
    mean, pair = width*high, width**2*second
    trim = mean*slope + ((mean+pair)*(z/capacity+TWO**-700)).sqrt()
    assert (1+TWO**-492)*(1+TWO**-115)*(1+TWO**-20)*N/(N-2000) < 1+TWO**-16
    tail = TWO**-47+TWO**(166_096_419-K_BITS)
    fallback = width*(high*(1+TWO**-16)*harmonic+tail)
    return trim, fallback


def bound(rates, bits, groups, cutoff, width, target):
    low, _, second, false, loss, _ = rates
    assert 0 < width <= MAX_WIDTH
    capacity = 1 << (bits-groups+1)
    trim, fallback = screening(cutoff, width, capacity, rates)
    singleton = width*low-width**2*second
    result = singleton-fallback-trim
    for _ in range(groups-1):
        assert 0 < result < arb("0.5")
        result += (singleton-width*false)*(1-result)-trim
    result -= loss
    print("Bits, lines, cutoff, width, raw total, dropped, fallback extras, success",
          bits, groups, cutoff, width, groups*width,
          *(value.str(13) for value in (trim, fallback, result)))
    assert result > arb(target)


def reduced(reader):
    """Compare native pilots, dense address masks, direct marks and order certificates."""
    rng = Random(4_753_531)
    q, k = 257, 11
    limit = (q-1)//2+q*(2*k+10*3*k)+1
    binary, marks = coefficients(limit)
    for groups, width, cutoff in ((3, 8, 1), (3, 11, 7), (4, 11, 11)):
        counts = Counter()
        wheel = prod(p for p in small_primes(cutoff) if p > 3)
        for _ in range(512):
            lines, pilots = [], []
            for j in range(groups):
                start = (q-1)//2+q*rng.randrange(k, 2*k)
                stride = q*rng.randrange(2*k, 3*k)
                line = [start+i*stride for i in range(width)]
                lines.append(line)
                if j < groups-1:
                    bit = reader.binary_prefix(line[-1], stride)
                    assert bit == sum(marks[m] for m in line) % 2
                    pilots.append(bit)
            chosen = (pilots+[1]).index(1)
            counts["fallback"] += chosen == groups-1
            eligible = [m for m in lines[chosen] if gcd(24*m+13, wheel) == 1]
            if len(eligible) > 8:
                eligible = sorted(rng.sample(eligible, 8))
                counts["thinned"] += 1
            word = 0
            for j in range(3):
                bit = sum(int(binary[m]) for i, m in enumerate(eligible) if i >> j & 1) % 2
                word |= bit << j
            marked = [i for i, m in enumerate(eligible) if marks[m]]
            direct = 0
            for index in marked:
                direct ^= index
            assert word == direct
            counts["singleton"] += len(marked) == 1
            counts["bits"] += groups-1+3
            if word >= len(eligible):
                continue
            n = 24*eligible[word]+13
            passed = prove(n, [q], 0, 2)
            assert passed == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)
            counts["proofs"] += 1
            counts["certified"] += passed
        assert counts["fallback"] and counts["singleton"] and counts["certified"]
        if cutoff > 1:
            assert counts["thinned"]
        print("Reduced lines, width, cutoff and counts", groups, width, cutoff, dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    rates = constraints()
    bound(rates, 26, 3, 1, 11_900_000, "0.50023")
    bound(rates, 26, 3, 1, 1 << 24, "0.55668")
    bound(rates, 25, 3, 107, 12_270_000, "0.50130")
    bound(rates, 25, 3, 191, 11_900_000, "0.50156")
    bound(rates, 24, 3, 16_001, 12_350_000, "0.50150")
    bound(rates, 23, 3, 2**28, 12_350_000, "0.50090")
    bound(rates, 25, 4, 1_009, 8_000_000, "0.50069")
    bound(rates, 25, 5, 65_536, 6_150_000, "0.50091")
    with TemporaryDirectory() as folder:
        reduced(compile_reader(folder))
