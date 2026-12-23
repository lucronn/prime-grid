"""Check the shifted-square screen with one extra bit of the sampled root."""

from fractions import Fraction
import json
from math import ceil, isqrt
from pathlib import Path

from flint import acb, arb, ctx, fmpz

from readout_root import probability_ppm
from shift_test import M, SIEVE, shifted_count


HERE = Path(__file__).resolve().parent


def parameters():
    paired = json.loads((HERE / "paired_band.json").read_bytes())["result"]
    assert M == 332192808 and SIEVE["k0"] == (1 << 30) + 1
    assert SIEVE["stride"] == 6 and SIEVE["count"] == 1 << 27
    assert SIEVE["trial_limit"] == paired["lower"] == 1 << 27
    assert paired["upper"] == 1 << 30
    remaining = paired["families"]["riesel"]["after"]
    assert remaining == 10874643

    # Use deliberately short lower bounds for n and the larger CRT factor.
    assert M > 512
    n_min = 1 << 512
    gap = Fraction(1, 1 << 30) + Fraction(1, 1 << 256)
    caps = []
    for bit in range(9):
        q = 2 << bit
        cap = Fraction(2, 3) + (q * gap / 3 + Fraction(1, n_min)) * (1 << 20)
        cap += 4 * (gap + Fraction(1, n_min))
        caps.append(ceil(cap * 10**9))
    assert caps[2] < 670000000 and caps[8] < 833334000

    small, large = 1 << 32, 1 << 25
    limit, radius = 1 << 64, 1 << 136
    assert (limit * small + radius)**2 < n_min
    assert 4 * large < 1 << 30 and 2 * large**2 < limit
    assert (large * (1 << 256) + 1)**2 < (large**2 + 2) * n_min
    assert ((1 << 256) + 1 + large)**2 < 2 * n_min
    assert Fraction(4 * small, radius) + Fraction(2 * small, n_min**2) < Fraction(1, 1 << 100)
    pi = arb.pi()
    carrier = (2 / pi) * (1 - pi**2 / (8 * n_min**2))
    assert 1 - 2 * carrier**2 + arb(8 * large) / (limit - 1) < arb("0.190")

    recovery = []
    for band, loss in ((small, arb(2)**-100), (large, arb("0.190"))):
        energy = 1 - arb("0.1") / (1 - arb(1 << 19) / band)
        lower = ((energy * (1 - loss)).sqrt() - ((1 - energy) * loss).sqrt())**2
        recovery.append(int((lower * 10**9).floor().unique_fmpz()))
    assert recovery[0] > 899980000 and recovery[1] > 509000000
    return dict(survivors=remaining, composite_ppb_ceilings_bits_0_to_8=caps,
                recovery_ppb_floors_small_large=recovery)


def profile(t, n):
    """An asymmetric circle sign with two jumps, encoded as a bit."""
    return (8 * t + n) % (8 * n) >= 4 * n


def sign_bit(square, label, q, n):
    root = pow(square, (n + 1) // 4, n)
    if bool(root & (q // 2)) != label:
        root = -root % n
    return profile(root, n)


def sampled_profile(n, q, length):
    bits = bytearray()
    labels = bytearray()
    for t in range(n):
        label = bool(t & (q // 2))
        labels.append(label)
        bits.append(sign_bit(t * t % n, label, q, n))
    return bits, dict(pairs=n * length, oriented_hits=shifted_count(bits, length),
                      label_only_hits=shifted_count(labels, length))


def decode(frequency, square, inverse, p, q, mode):
    """The only inputs tied to a hidden root are its square and the measurement."""
    if mode == "scaled":
        frequency = frequency * ((p + 1) // q) % p
    c = frequency**2 * inverse % p
    if mode == "lift":
        lifts = (c % q, (c - 1) % q)
    elif mode == "scaled":
        lifts = (0, 1)
    else:
        assert mode == "direct"
        lifts = (0,)
    for lift in lifts:
        candidate = c + lift * p
        d = isqrt(candidate)
        if d % p and d * d == candidate:
            root = frequency * pow(d, -1, p) % p
            assert root * root % p == square
            return root, lift
    return None, None


def protected_frequencies(p, q, mode, band, radius=0):
    assert (p + 1) % q == 0
    if mode == "direct":
        bound = q * band + radius
        assert bound**2 < p
        return {k % p for k in range(-bound, bound + 1) if k}
    if mode == "lift":
        assert (q * band + 1)**2 < p * q
    else:
        assert mode == "scaled" and ((p + 1) // q + band)**2 < 2 * p
    assert 2 * (q * band + 1) < p
    return {(q * k + r) % p for k in range(-band, band + 1) if k for r in (-1, 0, 1)}


def prime_control(p, q, mode):
    assert fmpz(p).is_prime() and p % 8 == 7
    length = (p + 1) // 16
    bits, report = sampled_profile(p, q, length)
    assert bits == bytearray(profile(t, p) for t in range(p))
    assert report["oriented_hits"] * 20 > 19 * report["pairs"]
    protected = protected_frequencies(p, q, mode, 16, 64)
    square = 2
    inverse = pow(square, -1, p)
    x = pow(square, (p + 1) // 4, p)
    assert x**2 % p == square
    inverse_x = pow(x, -1, p)
    total, inside, success = arb(0), arb(0), arb(0)
    nonzero_lifts = 0
    for label in (False, True):
        # Oracle call uses only z, the chosen label and u. The independent
        # control selects ±xqu by its bit without using the root formula.
        state = []
        for u in range(p):
            z = square * (q * u)**2 % p
            value = sign_bit(z, label, q, p)
            t = x * q * u % p
            oriented = t if bool(t & (q // 2)) == label else -t % p
            assert value == profile(oriented, p)
            state.append(-1 if value else 1)
        for frequency, amplitude in enumerate(acb.dft(state)):
            mass = (abs(amplitude) / p)**2 / 2
            total += mass
            root, lift = decode(frequency, square, inverse, p, q, mode)
            if frequency * inverse_x % p in protected:
                assert root in (x, p - x)
                nonzero_lifts += int(lift > 0)
                inside += mass
            if root is not None:
                success += mass
    assert abs(total - 1) < arb(2)**-90 and inside > arb("0.5")
    assert (nonzero_lifts > 0) == (mode != "direct")
    return dict(p=p, q=q, mode=mode, **report, protected_modes=len(protected),
                nonzero_lifts=nonzero_lifts, protected_ppm=probability_ppm(inside),
                recovered_ppm=probability_ppm(success))


def composite_control(a, b, q):
    n = a * b
    assert fmpz(a).is_prime() and fmpz(b).is_prime() and a < b
    assert (n + 1) % 32 == (n + 1) % q == 0
    length = (n + 1) // 16
    _, report = sampled_profile(n, q, length)
    left, right = pow(b, -1, a), pow(a, -1, b)
    table = {}
    signs = bytearray()
    uniform = bytearray(n)
    for t in range(n):
        # A deliberately split-aware control, modified on one label.
        z = t * t % n
        label = bool(t & (q // 2))
        i, j = t * left % a, t * right % b
        value = (a < 4 * i < 3 * a) ^ (b < 4 * j < 3 * b) ^ (label and z % 17 == 0)
        assert table.setdefault((z, label), value) == value
        signs.append(value)
        for bit in (0, 1):
            root = (-1)**bit * q * min(t, n - t) % n
            assert root**2 % n == (q * t)**2 % n
            assert not root or bool(root & (q // 2)) == bit
            uniform[root] += 1
    assert uniform.count(2) == n
    split_hits = shifted_count(signs, length)
    cap = Fraction(2, 3) + Fraction(q * (a + b) + 3, 3 * length)
    cap += Fraction(4 * (a + b + 1), n)
    assert max(split_hits, report["oriented_hits"], report["label_only_hits"]) <= cap * n * length
    assert cap < 1
    return dict(a=a, b=b, n=n, q=q, **report, split_hits=split_hits,
                bound_ppm_ceiling=ceil(cap * 10**6))


def run():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    ctx.prec = 160
    primes = [(22783, 2, "direct"), (39679, 128, "lift"), (58111, 256, "scaled")]
    composites = [(167, 233, 2), (157, 331, 4), (337, 463, 8)]
    return dict(benchmark=parameters(),
                primes=[prime_control(*row) for row in primes],
                composites=[composite_control(*row) for row in composites])


if __name__ == "__main__":
    result = run()
    assert result == json.loads((HERE / "side_bit.json").read_bytes())
    print(json.dumps(result, indent=2))
