"""Align two square tests at the full Proth exponent and check all labels."""

import resource
import subprocess
from math import gcd, isqrt, prod
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
from gmpy2 import jacobi, mpz

from proth_diffusion_cm import cm_mask
from proth_diffusion_pascal import PLANS, shift
from proth_diffusion_pascalrays import directions, offsets
from proth_diffusion_pascalstrips import high_labels, probes
from proth_eta import COUNT, EXPONENT
from proth_eta_inverse import small_primes
from proth_eta_strips import ceil_div

K = (EXPONENT - 1) // 2
LAST = 3 * COUNT - 1
RADIUS = isqrt(2 * LAST)
NEAR = 1 << 15
FINE = 1 << 12
PERIOD = 25308
BLOCK = 1 << 17


def aligned(exponent, cap):
    """Small primes for which 2^(exponent) = 1. A subset is sufficient."""
    divisors = [1]
    for p, e in fmpz(exponent).factor():
        divisors = [d * int(p) ** j for d in divisors for j in range(e + 1)]
    primes = set()
    for d in divisors:
        for multiplier in range(1, cap + 1):
            q = multiplier * d + 1
            if q % 2 and pow(2, exponent, q) == 1 and fmpz(q).is_prime():
                primes.add(q)
    return sorted(primes)


def repeated(pattern, period, length):
    while period < length:
        pattern |= pattern << period
        period *= 2
    return pattern & ((mpz(1) << length) - 1)


def pattern(primes, stride, bias):
    """One period of the simultaneous square tests, plus room for a full lookup."""
    length = prod(primes) + BLOCK
    mask = (mpz(1) << length) - 1
    for q in primes:
        inv = pow(stride, -1, q)
        bits = bytearray(ceil_div(q, 8))
        for y in range(q // 2 + 1):
            i = (y * y - bias) * inv % q
            bits[i // 8] |= 1 << (i % 8)
        word = mpz.from_bytes(bits, "little")
        assert all(
            word.bit_test(i) == (jacobi(stride * i + bias, q) >= 0) for i in range(q)
        )
        mask &= repeated(word, q, length)
    return prod(primes), mask


def certify(primes, stride, bias, lower, upper):
    """All surviving integers in the progression must be genuine squares."""
    start = process_time()
    first = ceil_div(lower - bias, stride)
    last = (upper - bias) // stride
    assert primes[0] == 3 and bias % 3 == 1 and stride % 3 == 0
    groups = []
    filtered = 1
    for q in primes[1:]:
        if q > 30000:
            break
        if not groups or prod(groups[-1]) * q > BLOCK:
            groups.append([])
        groups[-1].append(q)
        filtered += 1
    masks = [pattern(g, stride, bias) for g in groups]
    ones = (mpz(1) << BLOCK) - 1
    tested = passed = 0
    for begin in range(first, last + 1, BLOCK):
        hits = ones
        for period, mask in masks:
            hits = hits & (mask >> (begin % period))
            if not hits:
                break
        if begin + BLOCK - 1 > last:
            hits &= (mpz(1) << (last - begin + 1)) - 1
        tested += hits.bit_count()
        bit = hits.bit_scan1()
        while bit is not None:
            n = stride * (begin + bit) + bias
            if all(jacobi(n, q) >= 0 for q in primes[filtered:]):
                assert n >= 0 and isqrt(n) ** 2 == n, n
                passed += 1
            bit = hits.bit_scan1(bit + 1)
    assert passed == sum(
        lower <= n * n and (n * n - bias) % stride == 0 for n in range(isqrt(upper) + 1)
    )
    print(
        "range, stride, bias, entries, filter count, before tail, squares, CPU",
        lower,
        upper,
        stride,
        bias,
        last - first + 1,
        filtered,
        tested,
        passed,
        round(process_time() - start, 4),
    )


def certificates():
    first = aligned(PERIOD, 10000)
    second = aligned(K - 3, 400)
    assert PERIOD * 6563 == K + 1
    assert len(first) == 45 and len(second) == 43
    assert all(pow(2, K + 1, q) == 1 and fmpz(q).is_prime() for q in first)
    assert all(pow(2, K, q) == 8 % q and fmpz(q).is_prime() for q in second)
    assert gcd(prod(first), prod(second)) == 15
    # The shorter list leaves an actual nonsquare, even on the correct progression.
    witness = 1441464931279
    assert witness == (2 * 201024047 + 4) * 4096 - (-452999 - 128) ** 2
    shorter = aligned(PERIOD, 6000)
    assert len(shorter) == 41 and witness % 48 == 31 and isqrt(witness) ** 2 < witness
    assert all(jacobi(witness, q) >= 0 for q in shorter)
    assert jacobi(witness, 73055761) < 0 and 73055761 in first
    print(
        "Aligned primes, sizes of products",
        len(first),
        len(second),
        prod(first).bit_length(),
        prod(second).bit_length(),
    )
    certify(first, 3, 1, 4 - 4 * NEAR * (RADIUS + NEAR), 2 * LAST + 4)
    # Here a/2^t is generally nonintegral, so use RADIUS+1 for its bound.
    assert (4 - 4 * FINE * (RADIUS + 1 + FINE)) * 256 > -(1 << 37)
    assert (4 - 4 * 256 * (RADIUS + 1 + 256)) * 4096 > -(1 << 37)
    certify(first, 24, 7, -(1 << 37), (2 * LAST + 4) * 256)
    certify(first, 48, 31, -(1 << 37), (2 * LAST + 4) * 4096)
    bound = isqrt(2 * LAST + 4)
    lo = 1 - bound * (16 * RADIUS + bound)
    hi = 128 * LAST + 1
    certify(second, 3, 1, ceil_div(lo, 16), hi // 16)
    certify(second, 48, 1, lo, hi)
    local_limit(first, second)


def local_limit(first, second):
    """Construct seeds passing every finite local test deep inside the grid."""
    moduli = sorted(set(first) | set(second) | set(small_primes(313)) - {2})
    product = prod(moduli)
    assert len(moduli) == 132 and product.bit_length() == 1629
    t = 1632
    assert 8 * product < 1 << t
    assert (K - t + 1) // 2 == 83_047_386
    for h in (29, 201024047, LAST):
        a, period = 1, 8
        for q in moduli:
            norm = (1 + h * pow(2, EXPONENT, q)) % q
            x = 0
            while jacobi(norm - x * x, q) < 0:
                x += 1
            residue = (1 - x) * pow(2, t - K, q) % q
            a += ((residue - a) * pow(period, -1, q) % q) * period
            period *= q
        assert 0 < a < 1 << t and a % 8 == 1
        for q in moduli:
            x = 1 - a * pow(2, K - t, q)
            assert jacobi(1 + h * pow(2, EXPONENT, q) - x * x, q) >= 0
        print("Simultaneous local survivor h, t, a bits", h, t, a.bit_length())


def direct_positions():
    """Number of (a,h) cases after the earlier range and 2,3 restrictions."""
    counts = []
    for e in (2, 0, -2, -4, -6):
        scale = 1 << max(0, -e)
        radius = isqrt(2 * LAST * scale * scale) >> max(0, e)
        work = 0
        for a in range(-radius + (radius + 1) % 8, radius + 1, 8):
            if a % 3 == 2:
                continue
            square = (a * a) << (2 * max(0, e))
            lower = ceil_div(square + (a < 0), 2 * scale * scale)
            work += COUNT - lower // 3
        counts.append(work)
    print("Earlier candidate positions by e, sum", counts, sum(counts))
    return sum(counts)


def circle_counts(size):
    """Independently count both point tables by the two-square divisor formula."""

    def count(first, step):
        last = first + step * (size - 1)
        cut = isqrt(last)
        total = 0
        chi = (0, 1, 0, -1)
        for i in range(1, cut + 1):
            if gcd(i, step) > 1:
                continue
            residue = first * pow(i, -1, step) % step
            high = last // i
            low = ceil_div(first, i)
            # First count the divisors at most cut. Then count the large
            # divisors with small cofactor i, summing the character by period.
            begin = low + (residue - low) % step
            total += chi[i % 4] * (1 + (high - begin) // step)
            low = max(low, cut + 1)
            begin = low + (residue - low) % step
            for j in range(begin, min(begin + 4 * step, high + 1), step):
                total += chi[j % 4] * (1 + (high - j) // (4 * step))
        return total

    second = count(257, 384)
    assert second % 2 == 0
    return count(4, 3), second // 2


def join(program, control):
    args = [str(program)]
    if control:
        args.append("--control")
    start = resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime
    result = subprocess.run(args, check=True, text=True, capture_output=True)
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    stats = tuple(map(int, result.stderr.split()))
    triples = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
    print(
        "Circles, merged, survive, child user CPU",
        stats,
        round(usage.ru_utime - start, 4),
    )
    assert len(set(triples)) == len(triples) == stats[-1]
    assert stats[:2] == circle_counts(256 if control else COUNT)
    if not control:
        assert stats[2:] == (41_470_242, 13_425)
    return set(triples)


def compare():
    triples = set()
    for t in range(256):
        h = 2 + 3 * t
        r = 2 * h + 4
        for A in range(-isqrt(r), isqrt(r) + 1):
            if isqrt(r - A * A) ** 2 != r - A * A:
                continue
            for a in range(-isqrt(2 * h), isqrt(2 * h) + 1):
                if (A - a) % 2:
                    continue
                c = (A - a) // 2
                B = 8 * a + c
                if B % 8 != 1 and (B <= 0 or B % 4):
                    continue
                n = 128 * h + 1 - B * B
                if n >= 0 and isqrt(n) ** 2 == n:
                    triples.add((h, a, c))
    return triples


def build_join():
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "join"
        source = Path(__file__).with_name("proth_diffusion_pascaljoin.cpp")
        subprocess.run(
            [
                "clang++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(source),
                "-o",
                str(exe),
            ],
            check=True,
        )
        small = join(exe, True)
        assert small == compare()
        return join(exe, False)


def verify_labels(triples):
    """Classify every survivor without computing a 332-million-bit square."""
    axis = {(2 * u * u, 0, 1) for u in range(1, isqrt(LAST // 2) + 1) if u % 3}
    other = {(h, 2 * isqrt(h // 2), 0) for h, _, _ in axis}
    extra = {
        (s**4 // 2, -s * s, 1) for s in range(2, isqrt(isqrt(2 * LAST)) + 1, 2) if s % 3
    }
    assert triples == axis | other | extra
    assert (len(axis), len(other), len(extra)) == (6689, 6689, 47)
    # Both axis descriptions name the same point. Each extra point has
    # the same label as one of those pairs and removes it from the XOR.
    for h, a, c in extra:
        assert (h, 0, 1) in axis and c == 1 and a * a == 2 * h and isqrt(-a) ** 2 == -a
    labels = {h // 3 for h, _, _ in axis} ^ {h // 3 for h, _, _ in extra}
    prior = high_labels()
    assert labels < prior and len(prior - labels) == 23
    archive = cm_mask()
    t = 67_008_015
    assert 2 + 3 * t == 201024047 and archive[t // 8] >> (t % 8) & 1
    assert not any(archive[(h // 3) // 8] >> (h // 3 % 8) & 1 for h, _, _ in triples)
    print(
        "High labels, new cancellations, remaining valuations",
        len(labels),
        len(prior - labels),
        (K - 6 + 1) // 2 - 2,
    )
    return labels


def probe_words(labels):
    answers = probes(COUNT, labels)
    assert len(answers) == 191
    offset = shift(COUNT)
    for t, bit in answers.items():
        x = (t + offset) % COUNT
        assert sum(s <= t and (t - s) & ~x == 0 for s in labels) % 2 == bit
    words = []
    for p in PLANS[0]:
        x = ((p + 1) << 20) - 1
        word = answers[(x - offset) % COUNT]
        for j in range(26):
            y = x ^ (1 << j)
            if y < x and not (y < offset <= x):
                word |= answers[(y - offset) % COUNT] << (j + 1)
        words.append(word)
    print(
        "Labels, odd probes, words",
        len(labels),
        sum(answers.values()),
        " ".join(f"{word:07x}" for word in words),
    )
    return words


def partial(labels):
    assert probe_words(labels) == [
        0x22B7470,
        0x0CA5073,
        0x187F3D3,
        0x222229F,
        0x122D210,
        0x2880493,
        0x01F690F,
        0x00D61BC,
    ]
    rays = set()
    for p, q in directions(1 << 17):
        for u in offsets(EXPONENT, COUNT, p, q):
            rays.symmetric_difference_update((2 * (u * u - 1) // 3,))
    assert len(rays) == 4198
    assert len(labels ^ rays) == 2504
    assert probe_words(labels ^ rays) == [
        0x2A38243,
        0x18F436C,
        0x10C34AC,
        0x27DD3E0,
        0x15377AF,
        0x09EE25F,
        0x0161E7F,
        0x0000AE3,
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    start = process_time()
    ctx.threads = 1
    assert direct_positions() == 12_755_495_518_279
    certificates()
    partial(verify_labels(build_join()))
    print("Python CPU seconds", round(process_time() - start, 4))
