"""Finite winning masks and a rational bound for shared late fourth-power exclusions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, count, islice, product
from math import ceil, isqrt, prod


def eligible(d):
    for k in count(3):
        q = 2*d*k+1
        if all(q % p for p in range(2, isqrt(q)+1)):
            yield q


def classes(n, q, rows):
    """Group all compatible residues by their power, identifying the actual root class."""
    d = 4*n
    k = (q-1)//(2*d)
    roots = {z for z in range(1, q) if pow(4*z**4, n, q) == q-1}
    assert len(roots) == d
    signs = {pow(z, (q-1)//2, q) for z in roots}
    sign, = signs
    groups = {}
    for z in range(1, q):
        if pow(z, (q-1)//2, q) == sign:
            groups.setdefault(pow(z, d, q), set()).add(z)
    assert len(groups) == k and all(len(values) == d for values in groups.values())
    assert groups[-pow(4, -n, q) % q] == roots
    return [sum(1 << i for i, z in enumerate(rows) if z % q in values)
            for values in groups.values()]


def small(n):
    primes = list(islice(eligible(4*n), 3))
    rows = list(islice((i for i in count(1, 2) if i % 3), 8))
    first = classes(n, primes[0], rows)
    if all(group.bit_count() <= 1 for group in first):
        member = next(i for i in range(7) if any(group >> i & 1 for group in first))
        rows[-1] = rows[member] + primes[0]
    assert len(set(rows)) == len(rows)
    gates = [classes(n, q, rows) for q in primes]
    assert any(group.bit_count() > 1 for group in gates[0])
    bits = [1 << i for i in range(len(rows))]
    masks = range(1 << len(rows))
    # Direct enumeration of shared gates and all 256 independent terminal masks.
    compatible = list(map(sum, gates))
    strikes = Counter(a | b | c for a, b, c in product(*gates))
    law = [0]*len(masks)
    for struck, multiplicity in strikes.items():
        for terminal in masks:
            law[terminal & ~struck] += multiplicity
    size = len(masks)*prod(map(len, gates))
    assert sum(law) == size
    live = {i: sum(law[m] for m in masks if i & m) for i in bits}
    for i in bits:
        expected = F(1, 2)*prod(F(len(g)-1, len(g)) for g, u in zip(gates, compatible, strict=True) if u & i)
        assert F(live[i], size) == expected
    independent = [prod(live[i] if m & i else size-live[i] for i in bits) for m in masks]
    denominator = size**len(rows)
    assert sum(independent) == denominator
    difference = [a*(denominator//size)-b for a, b in zip(law, independent, strict=True)]
    loss, gain = {}, {}
    for i, j in combinations(bits, 2):
        pair = i | j
        shared = F(1)
        distinct = F(0)
        for g, u in zip(gates, compatible, strict=True):
            if u & pair != pair:
                continue
            if any(v & pair == pair for v in g):
                shared *= F(len(g), len(g)-1)
            else:
                distinct += F(1, (len(g)-1)**2)
        weight = F(live[i]*live[j], size*size)
        loss[pair], gain[pair] = weight*(shared-1), weight*shared*distinct

    worst = F(0)
    signs = Counter()
    for subset in masks[1:]:
        projected = Counter()
        for outcome, mass in enumerate(difference):
            projected[outcome & subset] += mass
        change = F(-projected[0], denominator)
        variation = F(sum(map(abs, projected.values())), 2*denominator)
        down = sum(v for pair, v in loss.items() if pair & subset == pair)
        up = sum(v for pair, v in gain.items() if pair & subset == pair)
        assert -down <= change <= up
        assert abs(change) <= variation <= 2*(down+up)
        signs[(change > 0)-(change < 0)] += 1
        worst = max(worst, variation)
    # A repeated input aliases at every eligible prime. A repeated draw
    # breaks independence even on a singleton with no collisions to price.
    z = next(z for z in rows if any(classes(n, primes[0], [z])))
    duplicate = classes(n, primes[0], [z, z])
    assert Counter(duplicate) == {0: len(first)-1, 3: 1}
    reused = sum(not ((a | a) & 1) for a in duplicate)
    fresh = sum(not ((a | b) & 1) for a, b in product(duplicate, repeat=2))
    assert reused*len(first) > fresh == (len(first)-1)**2
    print("N, primes, inputs", n, primes, rows, "loss/tie/gain", [signs[i] for i in (-1, 0, 1)],
          "max TV", float(worst))


def first_k(bits):
    """Solve 1 + 2^24 k > 2^bits with integer powers."""
    low, high = 0, 1 << ceil(bits-24)
    while high-low > 1:
        mid = (low+high)//2
        if (1+(mid << 24))**bits.denominator > (1 << bits.numerator):
            high = mid
        else:
            low = mid
    assert (1+(low << 24))**bits.denominator <= (1 << bits.numerator) < (1+(high << 24))**bits.denominator
    return high


def divisor_cap(bits):
    k = first_k(bits)
    # z1-z2 has no eligible divisor. Each successive sum has fewer than
    # 2^(40*2^j+1) possible values, independently of the grid structure.
    m = min(int((40 << 23)/bits), sum(int(((40 << j)+1)/bits) for j in range(23)))
    return k, m


def prices(k, m, mean):
    excess = F(m, k-1)
    loss = mean**2*excess/2
    gain = mean**2*(1+excess)/(2*(k-2))
    return min(F(1), loss), gain, min(F(1), 2*(loss+gain))


def bounds(bits):
    k, m = divisor_cap(bits)
    for mean in (F(3, 4), F(2)):
        loss, gain, variation = prices(k, m, mean)
        if bits == F(1351, 16):
            assert variation < F(1, 10**9)
        print("bits, K, m, mean", str(bits), k, m, str(mean), "loss, gain, TV",
              *(f"{float(x):.10g}" for x in (loss, gain, variation)))


def crossings():
    caps = [divisor_cap(F(i, 16)) for i in range(40*16, 85*16+1)]
    limit = F(1, 10**9)
    for mean in (F(3, 4), F(2)):
        variation = [prices(k, m, mean)[2] for k, m in caps]
        assert all(a >= b for a, b in zip(variation, variation[1:]))
        first = next(i for i, value in enumerate(variation) if value < limit)
        assert first > 0 and variation[first-1] >= limit
        print("Mean, first depth, adjacent bounds", mean, 40+first/16,
              float(variation[first-1]), float(variation[first]))


def main():
    if not __debug__:
        raise RuntimeError("Enable exact distribution and divisor checks")
    for n in (2, 4):
        small(n)
    # Check the published strict ordering endpoint and the nominal height formula.
    assert 0 < 589_415_146_570 < 640_079_089_663 < 1 << 40
    marginal = F("1.781072417990198")*F(1351, 16)/332_192_639
    assert 1_547_383*marginal < F(3, 4) and 4_093_353*marginal < 2
    print("Upper scenario sums", *(float(j*marginal) for j in (1_547_383, 4_093_353)))
    for bits in (F(40), F(64), F(80), F(1351, 16)):
        bounds(bits)
    crossings()


if __name__ == "__main__":
    main()
