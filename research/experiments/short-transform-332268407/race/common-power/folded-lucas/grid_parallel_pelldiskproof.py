"""Replay a single-plan, six-transform proof update on the additive Proth grid."""

import json
from argparse import ArgumentParser
from ctypes import CDLL, c_bool, c_size_t, c_void_p, create_string_buffer
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz

from grid_axis_shortproof import GOLD, RADIX
from grid_parallel_pelldisk import SHIFT, M, T, build_z, fingerprint
from grid_scalar_double import compile_native
from suffix import schedule, verify

LENGTH = 1 << 24
BITS = M + 30 - SHIFT


def native(folder):
    exe = compile_native(folder, Path(__file__).stem, "-fPIC", "-shared", "-Wno-unused-function")
    lib = CDLL(exe)
    lib.disk_new.argtypes = [c_size_t]
    lib.disk_new.restype = c_void_p
    lib.disk_free.argtypes = [c_void_p]
    lib.disk_free.restype = None
    lib.disk_pair.argtypes = [c_void_p] * 5
    lib.disk_pair.restype = c_bool
    lib.disk_finish.argtypes = [c_void_p] * 4
    lib.disk_finish.restype = c_bool
    return lib


def layout(q, bits):
    """All three outputs are linear products on this single power-of-two grid."""
    assert q % 2 == 0 and q > bits > 1
    low = (q // 2 + 19) // 20
    high = (q // 2 + bits + 19) // 20
    short = (bits + 19) // 20
    remainder = (q + 19) // 20
    n = max(4, 1 << (2 * high - 1).bit_length())
    assert short + remainder - 1 <= n <= LENGTH
    assert high * (RADIX - 1) ** 2 < GOLD // 2
    assert RADIX == 1 << 20 and (GOLD - 1) % n == 0
    root = pow(7, (GOLD - 1) // n, GOLD)
    assert pow(root, n // 2, GOLD) == GOLD - 1
    return n, low, high, short, remainder


class Plan:
    """Montgomery radix C=2^q, fixed multiplier a and label N=1+a*C."""

    def __init__(self, lib, a, q):
        self.lib = lib
        self.a = gmp.mpz(a)
        self.q = q
        self.n = 1 + (self.a << q)
        self.length = layout(q, self.a.bit_length())[0]
        self.size = 5 * self.length // 2
        self.constant = self.a.to_bytes(self.size // 2, "little")

    def __enter__(self):
        self.pointer = self.lib.disk_new(self.length)
        if not self.pointer:
            raise MemoryError("Could not allocate transform plan")
        return self

    def __exit__(self, *_):
        self.lib.disk_free(self.pointer)
        self.pointer = None

    def pair(self, state):
        """Obtain h,r with h*C+r=x0^2+2*sqrt(C)*x0*x1. Keep x1 transformed."""
        half = self.q // 2
        left = gmp.f_mod_2exp(state, half).to_bytes(self.size // 2, "little")
        right = (state >> half).to_bytes(self.size // 2, "little")
        square = create_string_buffer(self.size + 8)
        cross = create_string_buffer(self.size + 8)
        if not self.lib.disk_pair(self.pointer, left, right, square, cross):
            raise MemoryError("Could not allocate first two products")
        value = gmp.mpz.from_bytes(square, "little", signed=True)
        value += gmp.mpz.from_bytes(cross, "little", signed=True) << (half + 1)
        return value >> self.q, gmp.f_mod_2exp(value, self.q)

    def step(self, state, c):
        assert c in (1, 3) and abs(state) < self.n
        h, r = self.pair(abs(state))
        result = create_string_buffer(self.size + 8)
        if not self.lib.disk_finish(
            self.pointer, self.constant, r.to_bytes(self.size, "little"), result
        ):
            raise RuntimeError("Could not complete the third product")
        g = gmp.mpz.from_bytes(result, "little", signed=True)
        y = c * (g + h)
        quotient, remainder = divmod(y >> self.q, self.a)
        value = gmp.f_mod_2exp(y, self.q) + (remainder << self.q) - quotient
        if value >= self.n:
            value -= self.n
        assert -self.n < value < self.n
        return value


def seven(state, c, n, bits):
    """Reference update using the original signed half-radix construction."""
    base = 1 << bits
    a = (n - 1) >> bits
    assert 1 + base * a == n and a <= base // 16
    modulus = 2 * base**2 - 1
    x1, x0 = divmod(abs(state), base)
    s1, s0 = divmod(c * (x0**2 % modulus), base)

    def center(value):
        v = value % modulus
        return v - modulus if 2 * v > modulus else v

    z1, z0 = divmod(center(2 * c * x0 * x1 - a * s0 + s1), base)
    y = center(c * x1**2 - a * z0 + z1)
    assert abs(y) < n and (y * base**2 - c * state**2) % n == 0
    return y


def controls(lib):
    # Preserve N = 17 mod 24, N = 2 mod 5, q = 1 mod 3 and z odd.
    q = 400
    order = schedule(q, 18).order_bits
    checked = passed = repeated = 0
    for t in range(64):
        a = 15 + 256 * (1 + 15 * t)
        with Plan(lib, a, q) as plan:
            n = int(plan.n)
            assert n % 120 == 17
            state = gmp.mpz(3) << q
            baseline = (3 << 424) % n
            direct = 3
            bits = bin((n - 1) // 2)[3:]
            for index, bit in enumerate(bits):
                c = 3 if bit == "1" else 1
                state = plan.step(state, c)
                baseline = seven(baseline, c, n, 212)
                direct = direct**2 * c % n
                assert state % n == (direct << q) % n
                assert baseline % n == (direct << 424) % n
                if index == len(bits) - order:
                    witness = direct
                    assert direct == pow(3, (n - 1) >> order, n)
                checked += 1
            prime = bool(fmpz(n).is_prime())
            assert prime == (direct == n - 1) == verify(a, q, 1, witness, order)
            assert not verify(a, q, 1, 0, order)
            passed += prime
            repeated += order - 1
    assert passed == 2
    print(
        "Reduced labels, prime hits, states, independent check squares",
        64,
        passed,
        checked,
        repeated,
    )
    rng = Random(20261219)
    count = 0
    for q, bits in [(64, 16), (238, 17), (1240, 19), (3264, 53), (16384, 240)]:
        with Plan(lib, (1 << bits) - 1, q) as plan:
            n = plan.n
            base = gmp.mpz(1) << (q // 2)
            for v in (0, 1, base - 1, base, base + 1, n - 1, rng.randrange(int(n))):
                for sign in (1, -1):
                    for c in (1, 3):
                        value = plan.step(gmp.mpz(v) * sign, c)
                        assert ((value << q) - c * gmp.mpz(v) ** 2) % n == 0
                        count += 1
    print("Signed boundary and random cases", count)


def prize():
    assert fmpz(GOLD).is_prime()
    z = build_z()
    assert z % 2 and SHIFT % 3 == 1 and SHIFT % 2 == 0
    multiplier = z + ((1 + 15 * (T - 1)) << (M - SHIFT))
    assert multiplier.bit_length() == BITS and BITS == 2_097_182
    n, low, high, short, remainder = layout(SHIFT, BITS)
    assert n == LENGTH
    print("Length, low, high, multiplier and remainder limbs", n, low, high, short, remainder)
    order, rounds = schedule(SHIFT, BITS)
    h = 4 * order - SHIFT
    assert h >= 6 + (2 * rounds + 1) * BITS
    assert rounds * (h - 1 - 2 * BITS) >= SHIFT - 3 * order + BITS + 2
    assert (order, rounds) == (87_860_681, 4)
    generation = SHIFT + BITS - 2
    total = generation + order - 1
    print("Maximum generation, independent squarings, total", generation, order - 1, total)
    year = 365 * 86400
    print("Maximum milliseconds/step with no selection cost", year * 1000 / total)
    print("One read and write per transform, days at 320 GB/s", total * 6 * n * 16 / 320e9 / 86400)
    timing = Path(__file__).resolve().parents[2] / "broad-screen/cuda/summary.json"
    for trial in json.loads(timing.read_text())["trials"][:2]:
        # Sensitivity only. The measured Mersenne FFT is a different kernel.
        seconds = 3 * trial["checked_ms"] * total / 1000
        print(
            "If three reference steps, days and shared seconds/index",
            seconds / 86400,
            (year - seconds) / T,
        )
    return multiplier


def full_width(lib, multiplier):
    """Exercise one dense, signed state on the last label, independently with GMP."""
    rng = gmp.random_state(20261219)
    v = -gmp.mpz_urandomb(rng, SHIFT + BITS - 1)
    assert v.bit_length() > SHIFT + BITS - 8
    start = process_time()
    with Plan(lib, multiplier, SHIFT) as plan:
        result = plan.step(v, 3)
        n = plan.n
    print("Full-width NTT update including setup, CPU seconds", process_time() - start)
    start = process_time()
    square = v * v
    expected = 3 * ((square >> SHIFT) - multiplier * gmp.f_mod_2exp(square, SHIFT))
    assert result % n == expected % n
    print("GMP square and independent reduction, CPU seconds", process_time() - start)
    digest = fingerprint(result % n)
    assert digest == "da582feef70b5278be575796c053e283acc5efee8ac4f2cbcfd9f2111745a446"
    print("Canonical residue SHA-256", digest)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full", action="store_true", help="Include a single prize-size NTT update"
    )
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    multiplier = prize()
    with TemporaryDirectory() as directory:
        library = native(directory)
        controls(library)
        if args.full:
            full_width(library, multiplier)
