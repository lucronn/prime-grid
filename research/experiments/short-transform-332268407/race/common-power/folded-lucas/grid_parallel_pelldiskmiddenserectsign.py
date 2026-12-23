"""One fixed sign certifies primes in a screened family of sixth cyclotomic values."""

import argparse
from hashlib import sha256
from math import ceil, expm1, gcd, log, log1p, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import powmod

from grid_parallel_pelldiskmiddenserectdesign import eligible, root_count

D = 128 * 3**7
M = 6 * D
SHIFT = 403
ODD = 61487 * 21523
A = ODD << SHIFT
FIRST, END = 6000, 12000
ROWS = [q for q in range(18000, 29000) if fmpz(q).is_prime()]
INITIAL = 6_508_953
MASK = Path(__file__).with_suffix(".bits")


def parameters():
    assert M == 6**8 and fmpz(61487).is_prime() and fmpz(21523).is_prime()
    assert pow(A, 128, 257) == 256 and D % 256 == 128
    assert sum(s % 257 != 0 for s in range(FIRST, END)) * len(ROWS) == INITIAL
    assert len(ROWS) == 1089 and ROWS[0] > END
    assert 2 * (ODD * (END * 29000) ** 6) ** 2 < 1 << SHIFT
    for v, digits in [
        (FIRST * ROWS[0], 100_015_086),
        ((END - 1) * ROWS[-1], 101_719_866),
    ]:
        magnitude = 2 * D * arb(A * v**6).log() / arb(10).log()
        assert magnitude < digits and magnitude - arb("1e-500") > digits - 1
        log_x = magnitude * arb(10).log() / (2 * arb(2).log())
        assert log_x > 166_121_460 and log_x < 168_953_040
        assert (2 * log_x + 1 - arb(6561).log() / arb(2).log()) / 3 < 112_635_356
        print("v, approximate log10, digits", v, magnitude.str(19), digits)


def trial_rows(limit):
    # A primitive third root, after negation, gives a primitive sixth root.
    count = 0
    active = []
    for p, k in eligible(D, limit):
        count += 1
        z = pow(A, D * k, p)
        if (pow(z, 3, p) == 1) != (k % 2 == 0) or (pow(z, 2, p) == 1) != (k % 3 == 0):
            continue
        base = 2
        while (cube := pow(base, (p - 1) // 3, p)) == 1:
            base += 1
        root = p - cube
        assert (root * root - root + 1) % p == 0
        roots = [x for x in (root, p + 1 - root) if pow(x, k, p) == z]
        assert roots and root_count(A, D, p, k) == M * len(roots)
        active.append((p, roots[0], roots[1] if len(roots) == 2 else 0))
    first = active[0][0]
    blocked = list(eligible(D, first - 1))
    assert first == 608_020_993 and len(blocked) == 57
    assert all(root_count(A, D, p, k) == 0 for p, k in blocked)
    if limit == 1 << 40:
        assert len(active) == 20637
    print(
        "Eligible, active, two roots",
        count,
        len(active),
        sum(other != 0 for _, _, other in active),
    )
    model = prod(1 - M * (1 + (other != 0)) / p for p, _, other in active)
    print("Local model, expected open", model, model * INITIAL)
    return active


def native_bytes(source, request):
    with TemporaryDirectory() as path:
        program = Path(path) / "trial"
        run(
            [
                "rtk",
                "proxy",
                "clang++",
                "-std=c++20",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-O3",
                "-mcpu=native",
                source,
                "-o",
                program,
            ],
            check=True,
        )
        result = run(
            ["rtk", "proxy", program],
            input=request.encode(),
            capture_output=True,
            check=False,
        )
        print(result.stderr.decode())
        result.check_returncode()
        return result.stdout


def native(source, request):
    data = native_bytes(source, request)
    print(
        "Mask bytes, population, hash",
        len(data),
        int.from_bytes(data, "little").bit_count(),
        sha256(data).hexdigest(),
    )
    return data


def primary(active):
    request = str(len(ROWS)) + "\n" + " ".join(map(str, ROWS)) + "\n"
    request += "".join(f"{p} {root} {other}\n" for p, root, other in active)
    return native(MASK.with_suffix(".cpp"), request)


def independent(bits):
    return native(MASK.with_name(MASK.stem + "check.cpp"), f"{bits}\n")


def verify(B, degree, witness, twos, checkpoint=None):
    """For X=B^degree and N=X²−X+1, use the full sign or a supplied certificate.

    A full sign is conclusive at a prime if the base is a known nonsquare.
    A failed checkpoint only rejects that certificate.
    """
    if B <= 1 or B % 2 or degree < 2 or degree % 2 or twos < 1:
        return False
    odd_part = degree
    while odd_part % 2 == 0:
        odd_part //= 2
    while odd_part % 3 == 0:
        odd_part //= 3
    if odd_part != 1:
        return False
    X = B**degree
    N = X * X - X + 1
    if twos > X.bit_length() or X % (1 << twos) != 0:
        return False
    U = 1 << twos
    Y = X // U
    binary = 2 * (degree & -degree)
    L = 6 * degree // binary
    if L * (U - Y) <= Y * Y + L * L:
        return False
    if checkpoint is None:
        return pow(witness, (N - 1) // 2, N) == N - 1
    if U < binary or not 0 < checkpoint < N:
        return False
    return pow(checkpoint, U // binary, N) == pow(B, L, N)


def reduced():
    cases = primes = rejects = 0
    for shift in range(6, 25):
        for c in range(1, 512, 2):
            B = c << shift
            if 2 * c * c >= 1 << shift or B * B % 5 != 4:
                continue
            X = B**2
            n = X * X - X + 1
            actual = bool(fmpz(n).is_prime())
            cases += 1
            assert verify(B, 2, 5, 2 * shift) == actual
            if not actual:
                continue
            primes += 1
            # Use a shorter verification exponent when permitted by the bound.
            twos = 2
            while True:
                U = 1 << twos
                Y = X // U
                if 3 * (U - Y) > Y * Y + 9:
                    break
                twos += 1
            assert twos <= 2 * shift
            z = pow(5, (n - 1) // U, n)
            root = pow(B, 3, n)
            witness = z if pow(z, U // 4, n) == root else pow(z, 3, n)
            assert verify(B, 2, 5, twos, witness)
            assert not verify(B, 2, 5, twos, 1)
            rejects += 1
    assert (cases, primes, rejects) == (857, 58, 58)
    print(
        "Reduced cases, primes, rejected incorrect checkpoints", cases, primes, rejects
    )


def full_witness_control():
    """Keep the actual base 257 and the 256th root in a smaller calculation."""
    B = 7 << 15
    X = B**128
    n = X * X - X + 1
    assert n.bit_length() == 4559 and X % 257 == 256
    assert verify(B, 128, 257, 1920)
    U = 1 << 1520
    z = powmod(257, (n - 1) // U, n)
    checkpoint = int(powmod(z, 111, n))
    assert verify(B, 128, 257, 1520, checkpoint)
    # Independent Pocklington proof with X = 2^1920 * 7^128.
    assert X == (7**128) << 1920 and X * X > n
    assert powmod(11, (n - 1) // 2, n) == n - 1
    assert gcd(int(powmod(11, (n - 1) // 7, n)) - 1, n) == 1
    print("Independent 4,559-bit Pocklington proof, base 11 passed")


def survivors(rebuild=False):
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    data = MASK.read_bytes()
    assert (
        len(data) == 816750
        and sha256(data).hexdigest()
        == "b91904402307ce3e250b42dfc2973064056744caf1ce4cc540fa3f0274f7339f"
    )
    if rebuild:
        active = trial_rows(1 << 40)
        assert data == primary(active)
        assert data == independent(40)
    grid = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").reshape(
        len(ROWS), END - FIRST
    )
    assert not grid[:, np.arange(FIRST, END) % 257 == 0].any()
    assert int(grid.sum()) == 4_734_622 == INITIAL - 1_774_331
    for s, q in [(6000, 25301), (6719, 18013)]:
        p = 608020993
        x = pow(A * (s * q) ** 6, D, p)
        assert fmpz(p).is_prime() and (x * x - x + 1) % p == 0
        assert not grid[ROWS.index(q), s - FIRST]
        print("First prime strikes s, q, X", s, q, x)
    return grid


def forecast(grid):
    # Cost the positions in size order using the size at each address.
    scale = float(arb.const_euler().exp()) * 40 * log(2)
    values = (
        np.array(ROWS, dtype=np.int32)[:, None] * np.arange(FIRST, END, dtype=np.int32)
    )[grid.view(bool)]
    values.sort()
    print("First and last surviving v", values[0], values[-1])
    for weight in (1.0, 0.8):
        cumulative = 0.0
        tests = None
        for start in range(0, len(values), 32768):
            sizes = 2 * D * (log(A) + 6 * np.log(values[start : start + 32768]))
            costs = -np.log1p(-weight * scale / sizes)
            after = cumulative + costs.sum()
            if tests is None and after >= log(2):
                costs = np.cumsum(costs) + cumulative
                index = int(np.searchsorted(costs, log(2)))
                tests = start + index + 1
                assert (
                    index > 0
                    and costs[index - 1] < log(2) - 1e-10
                    and costs[index] > log(2) + 1e-10
                )
                print("Bracket", costs[index - 1], costs[index])
            cumulative = after
        assert tests == (3_256_872 if weight == 1 else 4_074_941)
        print(
            "Rate weight, tests, seconds per test, total probability",
            weight,
            tests,
            31557600 / tests,
            -expm1(-cumulative),
        )
    for v in (FIRST * ROWS[0], (END - 1) * ROWS[-1]):
        rate = scale / (2 * D * log(A * v**6))
        print("Endpoint, median", v, ceil(log(0.5) / log1p(-rate)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    options = parser.parse_args()
    ctx.prec = 160
    started = process_time()
    parameters()
    reduced()
    full_witness_control()
    forecast(survivors(options.rebuild))
    print("Python CPU seconds", process_time() - started)
