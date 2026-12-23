"""Find the first mark on a random fixed-stride grid, with an optional full readout."""

import subprocess
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import mpz

from proth_diffusion_filter import PROOF, SETUP, YEAR
from proth_diffusion_pascalwheel import certificate, euler_row
from proth_diffusion_scalar import down, monomials, multiply
from proth_diffusion_slope import direct
from proth_diffusion_weightsections import in_delta
from proth_eta import EXPONENT, pentagonal
from proth_eta_inverse import small_primes
from proth_eta_paths import substitute

S = 110_730_947
SIEVE_BITS = 27_680_000
TRIAL = 4096
LEVELS = 36


def selberg_checks():
    """Exact finite sieve identities, including the excluded primes of each gap."""
    pairs = 0
    for limit in (11, 35, 64):
        for gap in (1, 5, 6, 7, 13, 35, 55):
            support = {}
            for d in range(1, limit + 1):
                if gcd(d, 6 * gap) > 1:
                    continue
                factors = [p for p in small_primes(d) if d % p == 0]
                if prod(factors) != d:
                    continue
                alpha = Fraction(1, prod(p - 1 for p in factors))
                h = Fraction(1, prod(p - 2 for p in factors))
                support[d] = (alpha, h, (-1) ** len(factors))
            total = sum(h for a, h, mu in support.values())
            weights = {}
            for d, (alpha, h, mu) in support.items():
                partial = sum(
                    value
                    for j, (_, value, _) in support.items()
                    if d * j <= limit and gcd(d, j) == 1
                )
                weights[d] = mu * h * partial / (alpha * total)
            assert weights[1] == 1 and max(map(abs, weights.values())) == 1
            result = 0
            for d, wd in weights.items():
                for e, we in weights.items():
                    multiple = lcm(d, e)
                    density = Fraction(
                        1, prod(p - 1 for p in small_primes(limit) if multiple % p == 0)
                    )
                    result += wd * we * density
                    pairs += 1
            assert result * total == 1
            assert total >= sum(
                Fraction(1, i) for i in range(1, limit + 1) if gcd(i, 6 * gap) == 1
            )
    print("Exact Selberg pair checks", pairs)


def probabilities():
    """Use the deep Selberg sieve only in the proof, and trial through 4096."""
    m = EXPONENT + 2
    length_bits = m - S
    assert length_bits == 221_461_862 and S % 2 == 1
    assert m + 29 < 3 * S - 1 and (m + 1) * arb(2).log() > 100_000_000 * arb(10).log()
    radius_bits = (m + 30) // 2
    assert 2 * SIEVE_BITS + S + 2 < radius_bits
    assert length_bits > radius_bits + 2 * SIEVE_BITS + 30 + 2000
    assert S + 2 + 2000 < m // 2
    slack = arb(2) ** -80
    log2 = arb(2).log()
    gap_bound = (
        prod(1 + arb(1) / (p * (p - 1)) for p in small_primes(997) if p > 3)
        * (arb(1) / 997).exp()
    )
    assert gap_bound < arb("1.112")
    print("Average gap product bound", gap_bound)
    for b, draws, first in ((23, 20, True), (25, 11, False), (26, 10, False)):
        count = 1 << b
        lower = (count - 1) * 3 / ((m + 29) * log2) - slack
        pair = (count - 1) * (count - 2) * arb("1.112") * 9 / (
            (m + 1) * SIEVE_BITS * log2**2
        ) + slack
        k = int(float(pair / lower)) + 1
        base = (2 * k * lower - pair) / (k * (k + 1))
        tail = arb.pi() * count / (3 * (1 << LEVELS)) + slack
        short = 3 / ((m - 200) * log2)
        false = count * (short * (arb.pi() ** 2 / 9 - 1) + arb(2) ** -50) + slack
        surviving = count * (short / TRIAL + arb(2) ** -50) + slack
        good = base - tail - (false + short + slack if first else surviving)
        bad = tail + surviving
        returned = good * (1 - (1 - good - bad) ** draws) / (good + bad)
        assert returned > arb(".50")
        print(
            "Width, draws, first only, k, lambda, factorial pair bound, any prime",
            b,
            draws,
            first,
            k,
            lower,
            pair,
            base,
        )
        print(
            "Tail, full false, surviving false, good floor, bad ceiling, total",
            tail,
            false,
            surviving,
            good,
            bad,
            returned,
        )
        print(
            "Budget per projection including all overhead at 3x and 4x",
            [(YEAR - SETUP - 2 * factor * PROOF) // draws for factor in (3, 4)],
        )


def selection(row, first, stride, trial, leading_only):
    """Position zero is reserved. A rejected first mark ends a valuation-only draw."""
    if leading_only:
        row &= -row
    row &= ~1
    for index in monomials(row):
        if all((first + index * stride) % p for p in trial):
            return index
    return None


def sparse_power(series, exponent, size):
    return sum(1 << (exponent * i) for i in monomials(series) if exponent * i < size)


def conjugate(m, s, b, u, height):
    """Rotate both square classes in the projection initially at residue 1."""
    length = 1 << (m - s)
    modulus = 1 << m
    period = 3 * modulus
    limit = period << b
    offset = 2 + 3 * u
    assert 2 * (s - 2) >= m - s
    exponent = (offset - (offset * (2 * offset - 1) << (s - 2))) % length
    unit = pow(1 + (1 << (s - 1)), exponent, modulus)
    scale = unit**2 % modulus
    first = 1 + (offset << s)
    assert scale == first % modulus
    undo = pow(scale, -1, modulus)
    odd = {}
    for x in range(1, isqrt(limit - 1) + 1, 2):
        if x % 3:
            odd.setdefault(x * x * undo % modulus, []).append(x * x)
    row = 0
    least = limit
    for y in range(4, isqrt(limit - 1) + 1, 4):
        if y % 3 and y % (1 << (height + 2)):
            for square in odd.get((1 - y * y * undo) % modulus, ()):
                n = square + y * y
                if n < limit:
                    index, residue = divmod(n - first, period)
                    assert not residue and index >= 0
                    row ^= 1 << index
                    least = min(least, n)
    return row, (least - first) // period if least < limit else 1 << b


def reduced():
    # Precision at the input is deliberately capped. Full-size labels use
    # the same low digits but require a different algorithm to project them.
    started = process_time()
    bits = 0
    batches = 0
    primes = 0
    recoveries = [0, 0]
    disagreements = cancellations = zero = rejects = lost_minima = 0
    cpu = [0.0] * 4
    trials = [p for p in small_primes(31) if p > 3]
    precision = 1 << 15
    euler = sum(1 << i for i, c in enumerate(pentagonal(1, precision)) if c)
    f = in_delta(euler, precision)
    g = multiply(f, sparse_power(f, 2, precision), precision)
    f16 = sparse_power(f, 16, precision)
    f12 = sparse_power(g, 4, precision)
    setup = process_time() - started
    for s, m, b in (
        (5, 7, 4),
        (7, 9, 6),
        (7, 11, 6),
        (7, 13, 3),
        (9, 13, 5),
        (11, 13, 5),
    ):
        length = 1 << (m - s)
        count = 1 << b
        stride = 3 << m
        size = count << (m - 3)
        assert size <= precision
        step = 1 << (s - 3)
        start = 2 * (step - 1) // 3
        for height in (1, 2, 3, LEVELS):
            before = process_time()
            shared = 0
            for a in range(height):
                shift = 2 * (4**a - 1) // 3
                if shift < size:
                    shared ^= f << shift
            shared &= (1 << size) - 1
            for i in range(s - 3):
                shared = down(shared >> ((start >> i) & 1))
            shared = multiply(shared, f16, length * count)
            cpu[0] += process_time() - before
            expected = euler_row(size, height)
            for u in range(length):
                before = process_time()
                branch = shared
                for i in range(m - s):
                    bit = (u >> i) & 1
                    branch = down(branch >> bit)
                    if bit:
                        branch = multiply(branch, f12, (count * length) >> (i + 1))
                row = substitute(branch, count)
                cpu[1] += process_time() - before
                assert branch & -branch == row & -row
                rotated, least = conjugate(m, s, b, u, height)
                assert rotated == row
                first_odd = (branch & -branch).bit_length() - 1 if branch else count
                assert first_odd >= least
                lost_minima += first_odd > least
                first = 1 + ((2 + 3 * u) << s)
                assert (first - 17) // 24 == start + step * u
                numbers = [first + j * stride for j in range(count)]
                before = process_time()
                points = [direct(n) for n in numbers]
                values = [
                    sum(y % (1 << (height + 2)) != 0 for x, y in group)
                    for group in points
                ]
                cpu[2] += process_time() - before
                assert row == sum((v % 2) << j for j, v in enumerate(values))
                assert row == sum(
                    ((expected >> ((n - 17) // 24)) & 1) << j
                    for j, n in enumerate(numbers)
                )
                cancellations += sum(v > 0 and v % 2 == 0 for v in values)
                before = process_time()
                verified = [certificate(n, s) for n in numbers]
                cpu[3] += process_time() - before
                assert verified == [bool(fmpz(n).is_prime()) for n in numbers]
                primes += sum(verified)
                chosen = []
                for mode in (True, False):
                    idx = selection(
                        branch if mode else row, first, stride, trials, mode
                    )
                    candidates = [j for j in range(count) if values[j] % 2]
                    if mode:
                        candidates = candidates[:1]
                    assert idx == next(
                        (
                            j
                            for j in candidates
                            if j and all(numbers[j] % p for p in trials)
                        ),
                        None,
                    )
                    recoveries[int(not mode)] += int(idx is not None and verified[idx])
                    chosen.append(idx)
                disagreements += chosen[0] != chosen[1]
                rejects += row & 1
                zero += not row
                bits += count
                batches += 1
    assert (
        min(disagreements, cancellations, zero, rejects, lost_minima, *recoveries) > 0
    )
    print("Rows losing the first occupied index to cancellation", lost_minima)
    print(
        "Bits, batches, prime occurrences, leading / full successes, differing picks",
        bits,
        batches,
        primes,
        recoveries,
        disagreements,
    )
    print(
        "Even cancellations, empty rows, occupied position zero",
        cancellations,
        zero,
        rejects,
    )
    print(
        "Setup, common section, branches and readout, direct counts, certificates",
        setup,
        *cpu,
    )


def restore(program, row, b):
    data = b.to_bytes(4, "little") + row.to_bytes(1 << (b - 3), "little")
    result = subprocess.run([program], check=True, input=data, capture_output=True)
    assert len(result.stdout) == len(data) - 4
    return mpz.from_bytes(result.stdout, "little"), float(result.stderr)


def rational_check(value, size):
    """Check Y(1+Delta+Delta^2)=1 by separate, tiled square shifts."""
    tile = min(size, 1 << 19)
    mask = (mpz(1) << tile) - 1
    parts = [value[i : i + tile] for i in range(0, size, tile)]
    check = parts.copy()
    for scale in (1, 2):
        for i in range(1, isqrt((size - 1) // scale) + 1, 2):
            offset, bits = divmod(i * i * scale, tile)
            for block in range(len(parts) - offset):
                dest = block + offset
                check[dest] ^= (parts[block] << bits) & mask
                if dest + 1 < len(parts):
                    check[dest + 1] ^= parts[block] >> (tile - bits)
    assert check[0] == 1 and not any(check[1:])


def timed_restore(b):
    with TemporaryDirectory() as tmp:
        program = Path(tmp) / "restore"
        src = Path("proth_diffusion_pascalrestore.cpp")
        subprocess.run(
            [
                "clang++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(src),
                "-o",
                program,
            ],
            check=True,
        )
        rng = Random(171)
        tests = 0
        for small in range(6, 12):
            size = 1 << small
            row = rng.getrandbits(size)
            actual, _ = restore(program, row, small)
            assert actual == substitute(row, size)
            tests += size
        print("Horner bits", tests)
        size = 1 << b
        mask = (mpz(1) << size) - 1
        pattern = ((mpz(1) << (size + (-size) % 3)) - 1) // 7
        row = (3 * pattern) & mask
        transformed, elapsed = restore(program, row, b)
        print(
            "Full readout, input/output weight, seconds",
            size,
            row.bit_count(),
            transformed.bit_count(),
            elapsed,
        )
        start = process_time()
        rational_check(transformed, size)
        print("Independent rational identity CPU", process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    ctx.prec = 140
    ctx.threads = 1
    before = process_time()
    selberg_checks()
    probabilities()
    reduced()
    timed_restore(25)
    print("Total Python CPU", process_time() - before)
