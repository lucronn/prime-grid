"""Exact and approximate spectral limits on selecting prime slots from a random seed."""
from fractions import Fraction
from math import comb, isqrt, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz, fq_default_ctx

from grid_circle_tracks import unpack
from grid_order_new_theta36_axis import N, TWO
from grid_order_new_theta36_axisfive import MAXIMUM, unranker
from grid_order_new_theta36_axisparity import tag
from grid_order_new_theta36_axisstream import PRIMES, WHEEL


RHO = Fraction(29202, 10**12)
RESERVE = Fraction(1, 1 << 39)


def controls():
    wheel = arb(WHEEL) / prod(p-1 for p in PRIMES)
    density = wheel*(1+TWO**-52)/((1-TWO**-800)*N*TWO.log()) + WHEEL*TWO**-96
    assert density < arb(RHO.numerator)/RHO.denominator
    print("Mean prime density upper estimate", density.str(15))
    rate = arb(RHO.numerator)/RHO.denominator
    for g in (1, 731):
        necessary = (Fraction(1, 2)-RESERVE) / RHO
        support = necessary**2/g - necessary
        answer = 1 + support.numerator // support.denominator
        sparse = (g + arb(g*g + 4*g*10**9).sqrt())/2
        chance = rate*sparse + TWO**-39
        tail = (arb("0.5")-chance)/(MAXIMUM*rate).sqrt()
        print("Slots, required exact frequencies, billion-term ceiling, required RMS tail",
              g, answer, chance.str(12), tail.str(12))
        for adaptive in (False, True):
            limit = 256 if adaptive else 512
            crossing = {(1, False): 1128, (731, False): 675,
                        (1, True): 325, (731, True): 312}[g, adaptive]
            assert probes(crossing-1, g, adaptive)[0] < Fraction(1, 2)
            assert probes(crossing, g, adaptive)[0] >= Fraction(1, 2)
            for count in (limit, crossing-1):
                probability, k, bound = probes(count, g, adaptive)
                print("Adaptive, count, k, crossed slots, ceiling",
                      adaptive, count, k, bound, float(probability))


def sidon(dimension):
    """Number of distinct u_j in a binary space of the given dimension."""
    if not dimension:
        return 0
    if dimension >= 51:
        return MAXIMUM
    return (1 + isqrt(1+8*((1 << (dimension-1))-1))) // 2


def probes(count, slots, adaptive):
    results = []
    for k in range(1, 97):
        crossed = sidon(count//k)
        factor = 1 << (k-1)
        total = slots*factor + crossed*(factor if adaptive else 1)
        results.append((RHO*min(MAXIMUM, total)+RESERVE, k, crossed))
    return min(results)


def histogram():
    """Count the complete 25-bit field using the native address generator's product."""
    source = r"""
#include <iostream>
#include "grid_order_new_theta36_axisstream.cpp"
int main() {
    std::array<unsigned,52> counts{};
    for (Field j=1; j<field_size; ++j) {
        const Field cube = multiply(multiply(j,j),j);
        ++counts[1+__builtin_popcount(j)+__builtin_popcount(cube)];
        if (j % 65537 == 1) std::cout << cube << '\n';
    }
    for (auto n:counts) std::cout << n << '\n';
}
"""
    with TemporaryDirectory() as folder:
        program = Path(folder)/"histogram"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-x", "c++", "-",
             "-I", str(Path(__file__).parent), "-o", str(program)],
            input=source, text=True, check=True)
        out = run(["rtk", "proxy", str(program)], capture_output=True, text=True, check=True)
    values = list(map(int, out.stdout.split()))
    assert values[:-52] == [tag(j, 25) >> 25 for j in range(1, MAXIMUM+1, 65537)]
    counts = values[-52:]
    assert sum(counts) == MAXIMUM and sum(i*n for i, n in enumerate(counts)) == MAXIMUM + 25*2**25
    print("Field cross-checks, counts of weights at most 16 and 23",
          len(values)-52, sum(counts[:17]), sum(counts[:24]))
    return counts


def quadrature():
    """Exact interpolation on Hamming layers. Every weight must be nonnegative."""
    pairs = [(), (), (48,), (48,), (43, 53), (43, 52), (40, 48, 56),
             (39, 48, 56), (37, 44, 52, 59), (36, 44, 51, 59), (34, 41, 48, 55, 62)]
    constants = []
    for degree, starts in enumerate(pairs):
        nodes = [0] + [k+i for k in starts for i in (0, 1)] + [96]*(degree % 2)
        assert len(nodes) == degree + 1
        weights = []
        for node in nodes:
            def numerator(k):
                return prod(k-v for v in nodes if v != node)
            total = sum(comb(96, k)*numerator(k) for k in range(97))
            weights.append(Fraction(total, 2**96*numerator(node)))
        assert min(weights) >= 0 and weights[0] > 0
        for i in range(degree+1):
            moment = sum(w*comb(k, i) for k, w in zip(nodes, weights))
            assert moment == Fraction(comb(96, i), 2**i)
        constants.append(1/weights[0])
    print("Concentration constants", [round(float(x), 4) for x in constants])
    return constants


def polynomials():
    counts = histogram()
    constants = quadrature()
    for g in (1, 731):
        limit = 239 if g == 1 else 143
        for degree in (50, 100, limit, limit+1):
            bounds = []
            for order, price in enumerate(constants):
                charge = price*g
                for weight, n in enumerate(counts):
                    if n:
                        level = degree//weight
                        inverse = 1/constants[level] if level < len(constants) else 0
                        charge += n*max(0, 1-price*inverse)
                bounds.append((RHO*charge+RESERVE, order))
            probability, order = min(bounds)
            assert (probability < Fraction(1, 2)) == (degree <= limit)
            print("Slots, degree, price order, ceiling", g, degree, order, float(probability))


def walsh(a):
    """Unnormalized integer transform along the first axis."""
    result = a.astype(np.int64, copy=True)
    width = 1
    while width < len(result):
        chunks = result.reshape(-1, 2, width, result.shape[1])
        old = chunks[:, 0].copy()
        chunks[:, 0] += chunks[:, 1]
        chunks[:, 1] = old - chunks[:, 1]
        width *= 2
    return result


def reduced():
    """Exhaust 2 × 7 seed matrices and check every relevant Walsh coefficient."""
    size, unrank = unranker(253, 14, (2, 3))
    labels = [253+14*unrank(i) for i in range(size)]
    assert labels == [253, 295, 281, 323]
    prime = np.array([int(fmpz(n).is_prime()) for n in labels])
    assert prime.tolist() == [0, 0, 1, 0]
    field = fq_default_ctx(2, 3, "u")
    tags = []
    for j in range(1, 8):
        x = field([(j >> bit) & 1 for bit in range(3)])
        tags.append(1 + 2*j + 16*unpack(x**3))
    seeds = np.arange(1 << 14, dtype=np.uint32)
    rows = np.asarray(tags, dtype=np.uint32)
    low = np.bitwise_count(seeds[:, None] & rows) % 2
    high = np.bitwise_count((seeds[:, None] >> 7) & rows) % 2
    words = low + 2*high
    truth = prime[words]
    assert np.all(truth.sum(axis=0) == len(seeds)//4)
    spectrum = walsh(truth)
    supports = []
    for j, u in enumerate(tags):
        expected = {0, u, u << 7, u + (u << 7)}
        assert set(np.flatnonzero(spectrum[:, j])) == expected
        supports.append(expected-{0})
    assert len(set.union(*supports)) == 21
    exact = truth.any(axis=1)
    print("Reduced seeds, nonempty prime sets, disjoint relevant frequencies",
          len(seeds), int(exact.sum()), 21)

    # A fixed projection, an adaptive projection and the first actual prime.
    # Derive best actions per transcript independently by exhaustive counts.
    rng = Random(37_115)
    for mode in ("fixed", "adaptive", "full"):
        code = np.zeros(len(seeds), dtype=np.int64)
        if mode == "full":
            choices = truth.argmax(axis=1)
        else:
            for _ in range(5):
                masks = [rng.randrange(1, len(seeds)) for _ in range(int(code.max())+1)]
                if mode == "fixed":
                    masks = [masks[0]]*len(masks)
                bits = np.bitwise_count(seeds & np.array(masks, dtype=np.uint32)[code]) % 2
                code = 2*code + bits
            groups = np.zeros((32, len(tags)), dtype=np.int64)
            np.add.at(groups, code, truth)
            choices = groups.argmax(axis=1)[code]
        actions = (choices[:, None] == np.arange(len(tags)))
        score = int((truth*actions).sum())
        coefficients = walsh(actions)
        assert int((coefficients*spectrum).sum()) == score*len(seeds)
        for j, u in enumerate(tags):
            counts = [int(actions[words[:, j] == z, j].sum()) for z in range(4)]
            conditional = walsh(np.array(counts)[:, None])
            for b in range(4):
                index = u * ((b & 1) + ((b >> 1) << 7))
                assert conditional[b, 0] == coefficients[index, j]
        useful = sum(sum(bool(coefficients[i, j]) for i in group)
                     for j, group in enumerate(supports))
        ratio = Fraction(4*score, len(seeds))
        assert ratio**2 <= ratio + useful
        print(mode, "successes and useful frequencies", score, useful)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    controls()
    reduced()
    polynomials()
