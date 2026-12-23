"""Check the exact support of projected three-position probes and their correction."""

from collections import Counter
from math import comb, gcd, lcm

from flint import fmpz, fq_default_ctx

from principal_mersenne_run_spectrum import M, P, orbits, root_powers
from principal_mersenne_runs import quarter_bit, rank


def mask_symbols(p):
    """Build all polar symbols as p-bit words, one bit per Frobenius shift."""
    symbols = [0]
    for j in range(2, (p+3)//2):
        component = 0
        for lag in (1, j-1, j):
            component ^= (1 << lag) ^ (1 << (p-lag))
        symbols += [symbol ^ component for symbol in symbols]
    return symbols


def polar_rank(symbol, p):
    rows = []
    for _ in range(p):
        rows.append(symbol)
        symbol = (symbol >> 1) | ((symbol & 1) << (p-1))
    return rank(rows)


def weight_at(p, dimension, constant):
    sign = (2*constant-1)*pow(2, dimension//2, p) % p
    assert sign in (1, p-1)
    bias = 1 << (p-1-dimension//2)
    return (1 << (p-1)) + (bias if sign == 1 else -bias) - 2*constant


def distribution(p):
    order = next(j for j in range(1, p) if pow(2, j, p) == 1)
    block = lcm(2, order)
    groups = (p-1)//block
    field_size = 1 << (block//2)
    observed = Counter()
    weights = []
    symbols = mask_symbols(p)
    assert len(set(symbols)) == 1 << ((p-1)//2)
    for mask, symbol in enumerate(symbols):
        dimension = polar_rank(symbol, p)
        constant = mask.bit_count() & 1
        observed[dimension, constant] += 1
        weight = weight_at(p, dimension, constant)
        assert weight % (2*p) == 0 and (weight//(2*p)) % 2 == constant
        weights.append(weight)
    for active in range(groups+1):
        for constant in (0, 1):
            signed = (field_size-1)**active + (-1)**(active+constant)
            count = comb(groups, active)*signed//2
            assert observed[block*active, constant] == count
    minimum = (1 << (p-1)) - (1 << (p-1-block//2)) - 2*int(order % 2 == 0)
    assert weights[0] == 0 and min(weights[1:]) == minimum
    single = (1 << (p-1)) + (1 if p % 8 in (1, 7) else -1)*(1 << ((p-1)//2)) - 2
    assert all(weights[1 << j] == single for j in range((p-1)//2))
    print("p, order, nonzero masks, minimum support, single support",
          p, order, len(symbols)-1, minimum, single)
    return weights


def cyclic_data(y, p):
    """Pack the actual triples and their polar lag observations on a cyclic word."""
    def shifted(j):
        return ((y << j) & ((1 << p)-1)) | (y >> (p-j))

    adjacent = y & shifted(1)
    base = 1 ^ ((y.bit_count() + adjacent.bit_count()) & 1)
    triples = quadratic = 0
    for j in range(2, (p+3)//2):
        triples |= ((adjacent & shifted(j)).bit_count() & 1) << (j-2)
        lag = (y & shifted(j)).bit_count() + (y & shifted(j-1)).bit_count()
        quadratic |= (base ^ (lag & 1)) << (j-2)
    return triples, quadratic


def cyclic_weights(p, expected):
    """Enumerate the self-dual normal basis form, omitting zero and one."""
    histogram = [0]*len(expected)
    for y in range(1, (1 << p)-1):
        histogram[cyclic_data(y, p)[1]] += 1
    for mask, weight in enumerate(expected):
        actual = sum(count for word, count in enumerate(histogram)
                     if (word & mask).bit_count() & 1)
        assert actual == weight


def field_replay(weights):
    """At p=11, compare literal transforms, Gauss sums, and every unit's full answer."""
    powers = root_powers()
    index = {value: k for k, value in enumerate(powers)}
    trace = [0]*M
    for k in range(M):
        for i in range(P):
            trace[k] ^= powers[(k << i) % M]
        assert trace[k] in (0, 1)
    words = [cyclic_data(y, P)[0] for y in range(M)]
    squares = [x*x % M for x in range(1, M//2+1)]
    gauss = [0]*M
    support = [0]*len(weights)
    by_order = Counter()
    pair_count = 0
    for cycle in orbits():
        k = min(cycle)
        value = 0
        for y in squares:
            value ^= powers[k*y % M]
        assert value in (0, 1)
        for j in cycle:
            gauss[j] = value
        if not k or k > min(M-j for j in cycle):
            continue
        pair_count += 1
        # W=z/(1+z) in the field supplied by the orbit replay.
        w = (k-index[1 ^ powers[k]]) % M
        folded = 0
        for j in range(2, (P+3)//2):
            bit = 1 ^ trace[w] ^ trace[3*w % M]
            bit ^= trace[((1 << j)+1)*w % M] ^ trace[((1 << (j-1))+1)*w % M]
            direct = 0
            for y in range(1, M):
                if (words[y] ^ words[M-y]) & (1 << (j-2)):
                    direct ^= powers[k*y % M]
            assert direct == bit
            folded |= bit << (j-2)
        by_order[M//gcd(k, M)] ^= folded
        for mask in range(len(weights)):
            if (folded & mask).bit_count() & 1:
                support[mask] += 2*P
    assert support == weights and pair_count*2*P == M-1
    full = len(weights)-1
    tested = 0
    for u in range(1, M):
        if gcd(u, M) != 1:
            continue
        predicted = full if fmpz(u).jacobi(M) < 0 else 0
        correction = 0
        for d, folded in by_order.items():
            k = M//d
            assert (gauss[k] ^ gauss[u*k % M]) == int(fmpz(u).jacobi(d) < 0)
            if fmpz(u).jacobi(M//d) < 0:
                correction ^= folded
        direct = 0
        for y in squares:
            direct ^= words[y] ^ words[u*y % M]
        assert predicted ^ correction == direct
        tested += 1
    print("p=11 inverse orbit pairs, all unit checks, XOR by order",
          pair_count, tested, sorted(by_order.items()))


def subgroup_replay():
    """A proper subgroup where the small-lag character bound is nontrivial."""
    p, q, d = 23, 47, 178_481
    assert q*d == (1 << p)-1 and fmpz(d).is_prime()
    generator = fq_default_ctx(2, p).gen()**q
    assert generator != 1 and generator**d == 1
    seen = bytearray(d)
    counts = Counter()
    for k in range(1, d):
        if seen[k]:
            continue
        z = generator**k
        w = z/(1+z)
        for h in (1, 2):
            counts[h] += 1 ^ int((w + w**((1 << h)+1)).trace())
        for _ in range(p):
            seen[k] = seen[d-k] = 1
            k = (2*k) % d
    assert sum(seen) == d-1
    for h, offset in ((1, 12), (2, 2)):
        support = 2*p*counts[h]
        assert counts[h] % 2 == 1 ^ quarter_bit(q, offset)
        assert (d-1-2*support)**2 <= ((2**h+2)**2 << p)
        assert 3*support > d
        print("p=23 order, offset, supporting pairs, total pairs",
              d, offset, counts[h], (d-1)//(2*p))


def prize_bounds():
    lower, upper = 335_544_235, 500_000_000
    assert lower > 1 << 28 and 2*lower+1 > 1 << 29
    # ord_p(2) >= 29, and its least even multiple is at least 30.
    assert 100_000*((1 << 29) - (1 << 14) - 2) > 49_998*(1 << 30)
    pairs = (upper//29+1)//2
    # The 16th partial sum for exp(1), raised to 31, exceeds ((pairs+2)/2)^2.
    factorial = total = 1
    for j in range(1, 17):
        factorial *= j
        total = total*j+1
    assert 4*total**31 > (pairs+2)**2 * factorial**31
    assert 31*10**10 < 116*8*lower


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    for exponent in (5, 7, 11, 13, 17, 23, 31):
        expected = distribution(exponent)
        if exponent <= 17:
            cyclic_weights(exponent, expected)
        if exponent == P:
            field_replay(expected)
    subgroup_replay()
    prize_bounds()
