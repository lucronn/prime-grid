"""Shared P-th root construction and its cost on two complete scaled label grids."""
from math import gcd
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_seven_record import RECORD
from grid_seven_sieve import bounds, weights
from grid_strip_holdout import small_primes

YEAR = 365*24*60*60


def labels(p, bits):
    assert p % 24 == 17 and p >= 17 and 2*bits+3 <= p
    d = 1 << p
    order = d-1
    for j in range(1-(1 << bits), 1 << bits):
        n = 64*d**3-63*(1+2*j*order)**2
        k, rem = divmod(n-1, order)
        assert rem == 0 and k % order != 0
        assert 32*d**2 < k < 65*d**2
        assert n > 32*d**3 and n % 24 == 17
        yield j, fmpz(n)


def shared(rows, d, base):
    """Three saved residues produce a root and its proposed fixed point at every label."""
    modulus = fmpz(1)
    for _, n in rows:
        modulus = modulus.lcm(n)
    first = pow(base, d, modulus)
    second = pow(first, d, modulus)
    third = pow(second, d, modulus)
    result = []
    for j, n in rows:
        linear = 64-252*j*j
        constant = 64+252*j*(j-1)
        a, b, c = first % n, second % n, third % n
        root = pow(b, 64, n)*pow(a, linear, n)*pow(base, constant, n) % n
        image = pow(c, 64, n)*pow(b, linear, n)*pow(a, constant, n) % n
        result.append((root, image))
    return result


def separate(rows, d, base):
    result = []
    for _, n in rows:
        root = pow(base, (n-1)//(d-1), n)
        result.append((root, pow(root, d, n)))
    return result


def checked(p, bits):
    d = 1 << p
    assert fmpz(d-1).is_prime()
    rows = list(labels(p, bits))
    expected = {j for j, n in rows if n.is_prime()}
    base = fmpz(3)
    # Use small chunks to limit the size of the expanded integer in the replay.
    found = set()
    for start in range(0, len(rows), 16):
        block = rows[start:start+16]
        values = shared(block, d, base)
        assert values == separate(block, d, base)
        for (j, n), (root, image) in zip(block, values, strict=True):
            if root != 1 and root == image:
                assert root.gcd(n) == 1 and pow(int(root), d-1, int(n)) == 1
                found.add(j)
    assert expected == found
    print("p, labels, prime certificates", p, len(rows), len(found))
    return rows, found


def single_shared(rows, primes):
    """The two exceptional labels can actually both be prime."""
    d = 1 << 89
    by_index = dict(rows)
    h = 64*d*d+(64-252*250**2)*d
    assert h.bit_length() <= 2*89+7
    assert 2*10+2*8+7+2*10+20 <= 89
    assert 2*10+8+32+4 <= 89
    both = set()
    for j in primes:
        n = int(by_index[j])
        k = (n-1)//(d-1)
        correction = 64+252*j*(j-1)
        assert correction < 1 << 32
        ratio = k//gcd(k, h+correction)
        if ratio < 1 << 10:
            assert ratio == 1
            both.add(j)
            root = pow(3, h+correction, n)
            assert root != 1 and pow(root, d-1, n) == 1
    assert both == {-250, 250}
    print("One shared power with small corrections on opposite labels", sorted(both))


def timing(rows, p):
    base = fmpz(3)
    # Alternate the methods, time only production of the root and its image.
    for size in (1, 4, 16, 64):
        subset = rows[:size]
        times = {shared: [], separate: []}
        for r in range(6):
            order = (shared, separate) if r % 2 else (separate, shared)
            for method in order:
                start = process_time()
                method(subset, 1 << p, base)
                times[method].append(process_time()-start)
        common, direct = (median(times[m])*1e3 for m in (shared, separate))
        print("Block, common ms, direct ms, ratio", size, round(common, 4),
              round(direct, 4), round(common/direct, 2))


def character(n):
    """Primitive real character (56/n) by quadratic reciprocity."""
    if n % 2 == 0 or n % 7 == 0:
        return 0
    sign = 1 if n % 8 in (1, 3) else -1
    return sign if n % 7 in (1, 2, 4) else -sign


def density(cutoff, budget):
    """Upper bound the local multiplier and evaluate the random-placement model."""
    pi = arb.pi()
    special = -sum(character(i)*(2*(pi*i/56).sin()).log() for i in range(1, 56))
    special /= arb(56).sqrt()
    assert 0.90871078 < special < 0.90871079
    screened = arb(1)
    euler = arb(1)
    for q in small_primes(cutoff):
        chi = character(q)
        if q > 7:
            assert pow(14, q//2, q) == chi % q
        screened *= arb(q)/(q-1)
        euler *= arb(q)/(q-chi)
    upper = screened*euler/special*(arb(3)/(cutoff-1)).exp()
    chance = upper/((3*RECORD+5)*arb(2).log())
    assert upper < 18.55027 and chance*budget < arb("0.00009721")
    assert 1/(2*chance) > 7_638_326
    assert -arb(2).log()/(1-chance).log() > 10_588_968
    print("Local multiplier bound, modeled per label and per budget", float(upper),
          float(chance), float(chance*budget))


def width():
    assert RECORD % 24 == 17
    # Same forbidden-root count as the earlier translated grid, different center.
    size = (1 << 28)-1
    cutoff, survivors, _, _ = next(bounds(size, weights(0), weights(47), (32767,)))
    assert cutoff == 32767 and survivors == 13_336_739
    m = 1 << 28
    # At each prime power at most two progressions can hit. Beyond their first
    # hits, charge at most two copies of the corresponding term in log2(m!).
    small = 2*28*m
    bits = ((3*RECORD+5)*survivors-small)//2
    assert bits == 2_726_285_522_716_828
    # The year estimate charges only writing one full value per step of generation.
    capacity = 8*320_000_000_000*YEAR
    years = bits*(2*RECORD)//capacity
    assert years == 9204
    budget = (capacity//RECORD+small)//(3*RECORD+5)
    assert budget == 1485
    print("Minimum survivors, lower bound on lcm bits, stream years", survivors, bits, years)
    print("Maximum number of labels at one full-width write per square", budget)
    density(cutoff, budget)
    assert 2*27+10 <= 64
    # Allow adaptive signed corrections below 2^128 and a 96-bit error margin.
    risk = 96+2*128+2
    assert 2*risk+2*128+64+2*27+20 <= RECORD
    assert 2*risk+128+128+4 <= RECORD


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 120
    started = process_time()
    checked(17, 7)
    sample, primes = checked(89, 10)
    single_shared(sample, primes)
    timing(sample, 89)
    width()
    print("CPU seconds", round(process_time()-started, 3))
