"""Exact projection sums of the five-wise sampler's cubic tags."""
from fractions import Fraction
from math import comb, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fq_default_ctx, nmod_mat

from grid_circle_tracks import unpack
from grid_order_new_theta36_axis import D_BITS, N, TWO
from grid_order_new_theta36_axisfive import address_word, unranker
from grid_order_new_theta36_axisparity import FIELDS, decode, series, strip_bound
from grid_order_new_theta36_axisstream import LIMIT, ORIGIN, PRIMES, STEP, WHEEL, pack, population


def determinant(columns, field):
    """Gaussian elimination on the transpose. Signs vanish in characteristic two."""
    rows = [list(column) for column in columns]
    result = field.one()
    for i in range(len(rows)):
        pivot = next((k for k in range(i, len(rows)) if not rows[k][i].is_zero()), None)
        if pivot is None:
            return field.zero()
        rows[i], rows[pivot] = rows[pivot], rows[i]
        result *= rows[i][i]
        for row in rows[i+1:]:
            scale = row[i]/rows[i][i]
            for k in range(i+1, len(rows)):
                row[k] += scale*rows[i][k]
    return result


def trace_rows(field, words):
    """Represent each output bit as c + Tr(a j + b j^3)."""
    n = field.degree()
    h = n//2
    assert n == 2*h+1 and len(words) == 2*n+1
    powers = [int((field.gen()**k).trace()) for k in range(2*n-1)]
    inverse = nmod_mat([powers[i:i+n] for i in range(n)], 2).inv()

    def rows(masks):
        functionals = nmod_mat([[(word >> i) & 1 for i in range(h)] for word in masks], 2)
        coefficients = inverse*functionals
        return [field([int(coefficients[k, i]) for k in range(n)]) for i in range(h)]

    return rows(words[1:n+1]), rows(words[n+1:])


def projected_tag(field, words):
    """Return the common XOR of the tags in any bin of the low h output bits."""
    n = field.degree()
    linear, cubic = trace_rows(field, words)
    pairs = [[b.frobenius(k) for b in cubic] for k in range(n)]
    first = determinant(pairs[1::2], field)
    third = field.zero()
    for single in range(2, n, 2):
        column = [a.frobenius(single) for a in linear]
        third += determinant(pairs[2:single:2]+[column]+pairs[single+1::2], field)
    return unpack(first) | (unpack(third) << n)


def reduced():
    """Compare every bin to direct enumeration in five independent FLINT fields."""
    rng = Random(61_708)
    checks = 0
    for n in (3, 5, 7, 9, 11):
        field = fq_default_ctx(2, n, "u")
        bins = 1 << (n//2)
        tags = []
        for j in range(1, 1 << n):
            x = field([(j >> bit) & 1 for bit in range(n)])
            tags.append(j | (unpack(x**3) << n))
        for trial in range(16):
            words = [rng.getrandbits(96) for _ in range(2*n+1)]
            if trial == 0:
                words[n+1:] = [0]*n
            if trial == 1:
                words[1:n+1] = [0]*n
            if trial == 2:
                words[n+1:] = [word & ~1 for word in words[n+1:]]
            expected = projected_tag(field, words)
            totals = [0]*bins
            for tag in tags:
                totals[address_word(words, tag) % bins] ^= tag
            assert totals == [expected]*bins
            checks += bins
    print("Reduced bins checked", checks)


def small_line():
    """Check whether any function of four rank bits reproduces a real selector."""
    field = fq_default_ctx(2, 9, "u")
    tags = []
    for j in range(1, 512):
        x = field([(j >> bit) & 1 for bit in range(9)])
        tags.append(j | (unpack(x**3) << 9))
    start, step, size = 65_661, 67, 210
    total, unrank = unranker(start, step, (2, 3, 5, 7))
    assert total == 48
    common, exact = series(start, start+step*(size-1))
    rng = Random(6_186)
    outside = [0, 0]
    for _ in range(64):
        words = [rng.getrandbits(96) for _ in range(19)]
        possible = (0, projected_tag(field, words))
        scores = [0, 0]
        for tag in tags:
            label = start+step*unrank(address_word(words, tag))
            for k, series_bits in enumerate((common, exact)):
                if (series_bits >> label) & 1:
                    scores[k] ^= tag
        for k, score in enumerate(scores):
            outside[k] += score not in possible
    assert outside == [64, 64]
    print("Scores outside both four-bit answers, common and exact, out of 64", *outside)


def full_check(words):
    """Stream the fixture once and collect tag XOR by rank and by address."""
    source = r"""
#include <iostream>
#include "grid_order_new_theta36_axisstream.cpp"

int main() {
    Word origin, step;
    std::cin >> origin >> step;
    std::array<Field, 153> parts;
    for (auto &part : parts) std::cin >> part;
    Stream stream(origin, step, parts.data());
    const auto *words = stream.weights.words.data();
    std::array<Word, 4096> ranks{};
    std::array<Word, 4> addresses{};
    for (Field j = 1; j < field_size; ++j) {
        const Field cube = multiply(multiply(j, j), j);
        const Wide z = words[0] ^ selected(words+1, j) ^ selected(words+26, cube);
        const Word rank = stream.allowed.rank(z);
        const Word tag = j | (Word(cube) << 25);
        ranks[rank % 4096] ^= tag;
        addresses[stream.allowed.address(rank) % 4] ^= tag;
    }
    for (Word tag : ranks) std::cout << tag << '\n';
    for (Word tag : addresses) std::cout << tag << '\n';
}
"""
    with TemporaryDirectory() as folder:
        program = Path(folder)/"tags"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-x", "c++", "-",
             "-I", str(Path(__file__).parent), "-o", str(program)],
            input=source, text=True, check=True)
        data = " ".join(map(str, (ORIGIN, STEP, *pack(words))))
        result = run(["rtk", "proxy", str(program)], input=data, text=True,
                     capture_output=True, check=True)
    totals = list(map(int, result.stdout.split()))
    assert len(totals) == 4100
    return totals[:-4], totals[-4:]


def fixture():
    rng = Random(72_525_037)
    words = [rng.getrandbits(96) for _ in range(51)]
    size = population(ORIGIN, STEP)
    assert size % 4096 == 0
    before = process_time()
    predicted = projected_tag(FIELDS[25], words)
    elapsed = process_time()-before
    assert predicted % LIMIT
    ranks, addresses = full_check(words)
    assert ranks == [predicted]*4096
    assert addresses[0] == addresses[2] != 0 and addresses[1] == addresses[3] == 0
    print("Rank XOR, decoded, CPU seconds for determinants", predicted,
          decode(predicted, LIMIT-1, 25), round(elapsed, 6))
    print("CRT address XOR by residue modulo 4", *addresses)
    mass = Fraction(1, size)+Fraction(1, 2**96)
    print("Upper bounds on expected duplicate pairs and probability of a quintuple",
          float(comb(LIMIT-1, 2)*mass), float(comb(LIMIT-1, 5)*mass**4))


def density():
    """Apply the original line estimates to the weight of the 96-bit response."""
    a = 1/(N*TWO.log())
    wheel = arb(WHEEL)/prod(p-1 for p in PRIMES)
    delta = arb.pi()**2/6*prod(1-arb(1)/(p*p) for p in PRIMES)-1
    extra = (1+TWO**-20)*a*delta+TWO**-64+2*TWO**((N+2)//2-D_BITS)+strip_bound(43)
    weight = wheel*((1+TWO**-52)*a+extra)/(1-TWO**-800)+WHEEL*TWO**-96
    assert weight < arb("2.937e-8")
    assert weight*TWO**13 < arb("0.000241")
    assert weight*TWO**24 < arb("0.49262")
    print("Mean mark density, degree 12 approximation and degree 24 exact bounds",
          *(v.str(14) for v in (weight, weight*TWO**13, weight*TWO**24)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    density()
    reduced()
    small_line()
    fixture()
