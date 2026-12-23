"""Pack a prime address mask into a single dyadic norm window."""

from dataclasses import dataclass
from math import isqrt, prod
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import arb, ctx

from grid_sphere_aligned import HIGH, LIMIT, LOW, WIDTH
from grid_sphere_plain import digest
from proth_diffusion_fareyaggregate import direction, restrict
from proth_diffusion_filter import PROOF, SETUP, YEAR
from proth_eta_strips import ceil_div

BITS = 110_730_978
STRIDE = 332_192_824
SLOTS = 1 << 15
LABELS = 264
DRAWS = 40_000
SEED = 20261227


def combine(pairs):
    """Balanced CRT, with each pair supplied as (residue, modulus)."""
    while len(pairs) > 1:
        merged = []
        for index in range(1, len(pairs), 2):
            x, a = pairs[index - 1]
            y, b = pairs[index]
            merged.append((x + a * ((y - x) * gp.invert(a, b) % b), a * b))
        if len(pairs) % 2:
            merged.append(pairs[-1])
        pairs = merged
    return pairs[0]


def primes(limit):
    odds = np.ones((limit + 1) // 2, dtype=bool)
    odds[0] = False
    for p in range(3, isqrt(limit) + 1, 2):
        if odds[p // 2]:
            odds[p * p // 2 :: p] = False
    return 2 * np.flatnonzero(odds) + 1


def mask(slots, limit):
    """Keep prime addresses in one class. Give each other slot its own inert prime."""
    assert 8 <= slots and 2 * slots < limit
    odds = primes(limit)
    eligible = odds[(slots < odds) & (odds < 2 * slots) & ((odds - slots) % 21 == 0)]
    keep = [int(r) - slots for r in eligible]
    skip = sorted(set(range(slots)) - set(keep))
    available = odds[(odds > max(slots, limit // 8)) & np.isin(odds % 7, [3, 5, 6])]
    if len(available) < len(skip):
        raise ValueError("Insufficient inert primes for this window")
    return keep, dict(zip(skip, map(int, available[: len(skip)]), strict=True))


def encode(slots, limit, s, stride, excluded):
    """Return c,C for starts 1+2^s(c+C v), with codes for every physical slot."""
    wheel = gp.primorial(limit) // 2
    small = gp.primorial(slots) // 42
    coded = [
        (gp.mpz((p - t * pow(2, stride, p * p)) % (p * p)), gp.mpz(p * p))
        for t, p in excluded.items()
    ]
    value, squares = combine(coded)
    extra = gp.isqrt(squares)
    assert extra**2 == squares
    ordinary = wheel // (21 * small * extra)
    odd = wheel * extra
    unit = gp.mpz(1)
    jump = (unit << stride) % odd
    start, modulus = combine(
        [
            (gp.mpz(8), gp.mpz(21)),
            (jump * slots % small, small),
            (jump % ordinary, ordinary),
            (value, squares),
        ]
    )
    assert modulus == odd
    low = (unit << s) % odd
    code = (start - 1) * gp.invert(low, odd) % odd
    assert (1 + low * code) % odd == start
    return code, odd, extra.bit_length()


def verify_encoding(slots, limit, s, stride, code, odd, keep, excluded):
    """Remainder tree checks every wheel prime and every squared obstruction."""
    unit = gp.mpz(1)
    start = (1 + (unit << s) * code) % odd
    step = (unit << stride) % odd
    assigned = {p: t for t, p in excluded.items()}
    assert set(excluded).isdisjoint(keep) and len(keep) + len(excluded) == slots
    assert all(t % 21 == 0 and gp.is_prime(t + slots) for t in keep)
    wheel_primes = primes(limit)
    batches = [wheel_primes[i : i + 128] for i in range(0, len(wheel_primes), 128)]
    moduli = [
        prod((p * p if p in assigned else p for p in map(int, batch)), start=gp.mpz(1))
        for batch in batches
    ]
    levels = [moduli]
    while len(moduli) > 1:
        moduli = [moduli[i] * moduli[i + 1] for i in range(0, len(moduli) - 1, 2)] + (
            moduli[-1:] if len(moduli) % 2 else []
        )
        levels.append(moduli)
    assert moduli == [odd]
    residues = [(start, step)]
    for row in reversed(levels[:-1]):
        residues = [
            (residues[i // 2][0] % m, residues[i // 2][1] % m)
            for i, m in enumerate(row)
        ]
    for i, p in enumerate(map(int, wheel_primes)):
        a, b = residues[i // 128]
        if p in assigned:
            assert p > slots and pow(-7, (p - 1) // 2, p) == p - 1
            assert (a + assigned[p] * b) % (p * p) == p
        elif p in (3, 7):
            assert a % p == 8 % p
        elif p <= slots:
            assert (a - slots * b) % p == 0
        else:
            assert (a - b) % p == 0
    return len(wheel_primes)


@dataclass
class Work:
    cells: int = 0
    dropped: int = 0
    tests: int = 0


def points(first, stride, slots, bits, radius, work, discard=True):
    """All positive matches outside discarded directions on a reduced window."""
    base = 1 << bits
    assert first % (8 * base) == 1 and stride >= 2 * bits + 3
    assert first + ((slots - 1) << stride) <= radius**2
    horizontal = radius // (2 * base)
    vertical = radius // (4 * base)
    assert vertical >= 1 and 4 * horizontal * vertical < base
    phase = ((first - 1) // (8 * base)) % base
    for seed in range(base):
        work.cells += 1
        j0 = seed * pow(1 + 28 * seed**2, -1, base) % base
        z0 = -14 * seed * j0 % base
        inv = pow(1 + 4 * z0, -1, base)
        slope = -28 * j0 * inv % base
        r, q, w = direction(slope, base, 2 * vertical)
        if discard and q <= vertical and abs(w) <= horizontal:
            work.dropped += 1
            continue
        norm = z0 + 2 * z0**2 + 14 * j0**2
        assert norm % base == 0
        offset = (phase - norm // base) * inv % base
        lo = ceil_div(-radius - 1 - 4 * z0, 4 * base)
        hi = (radius - 1 - 4 * z0) // (4 * base)
        start = int(j0 == 0)
        end = (radius // 4 - j0) // base
        # The real interval for q Z - w J has width less than the modulus.
        line = ceil_div(q * (lo - offset) - max(w * start, w * end), base)
        if q * (hi - offset) - min(w * start, w * end) < line * base:
            continue
        v = start + (line * pow(r, -1, q) - start) % q
        u = (q * offset + line * base + w * v) // q
        left, right = restrict(0, (end - v) // q, u, w, lo, hi)
        assert not discard or right <= left
        for h in range(left, right + 1):
            work.tests += 1
            x = 1 + 4 * (z0 + base * (u + w * h))
            j = j0 + base * (v + q * h)
            index, rem = divmod(x * x + 112 * j * j - first, 1 << stride)
            if not rem and 0 <= index < slots:
                yield index, abs(x), j


def single(points):
    """Return the one occupied slot if exactly one pair occurs, stopping on pair two."""
    point = next(points, None)
    if point is None or next(points, None) is not None:
        return None
    return point[0]


def bounds():
    ctx.prec = 160
    logtwo = arb(2).log()
    assert STRIDE + 15 < HIGH < 3 * (BITS + 3) - 1
    assert LOW * logtwo > 100_000_000 * arb(10).log()
    assert STRIDE >= 2 * BITS + 3
    span = 209_364_480 - 11 - 23 * (SLOTS - LABELS) + 1
    assert span - 42_000_000 - HIGH // 2 > 500_000
    assert span - 208_000_000 - 80 > 500_000
    upper = arb("28.3950646982")
    lower = arb("28.3950646877")
    assert WIDTH * lower / (HIGH * logtwo) > arb(".99999988")
    assert WIDTH * upper / (LOW * logtwo) < 1
    constant = logtwo * arb.pi() * arb(".842166614") / (arb(7).sqrt() * lower)
    for z, cap in [(21_000_000, 12800), (104_000_000, 5800)]:
        harmonic = (
            2 * (z + 1026) * (constant * (z + 1026) / arb.pi()).sqrt() / (z - 1026)
        )
        simple = WIDTH * upper / (z * logtwo)
        print("Sieve bits, prime, supported", z, simple, simple * harmonic)
        assert simple < 16 and simple * harmonic < cap - 1
    standard = arb(LABELS) / WIDTH
    clean = standard * (arb(".9999998") - arb(LABELS - 1) * (12800 + 8) / WIDTH)
    extra = DRAWS * standard * 5800 / LIMIT + arb(2) ** -50
    a = HIGH // 2 - BITS - 1
    assert 2 * a - BITS == -96 and 2 * a + 1 < BITS
    directions = arb(DRAWS * LABELS * 15) * arb(2) ** (26 + 2 * a - BITS)
    assert directions < arb(2) ** -42
    net = 1 - (1 - clean) ** DRAWS - extra - directions
    print("Per draw, extra, discarded, final", clean, extra, directions, net)
    print("Seconds per window", (YEAR - SETUP - 2 * PROOF) / DRAWS)
    assert net > arb(".53204")


def low_example(phase):
    """Build one retained low match at the prize exponent with a two-term expansion."""
    a = BITS // 2
    power = a - 52
    scale = gp.mpz(1) << power
    # Make (phase-Z)/14/2^92 an integer near one in the 2-adic metric.
    z = (phase - (14 << 92)) % (7 * scale)
    assert z < (gp.mpz(1) << (a - 49)) and (phase - z) % (14 << 92) == 0
    delta = (phase - z) // (14 << 92) - 1
    assert not gp.f_mod_2exp(delta, power - 93)
    bits = BITS - 93
    assert 3 * (power - 93) - 4 >= bits
    # Only a short slice of delta contributes to the square term modulo 2^bits.
    low = gp.f_mod_2exp(delta, bits + 3 - (power - 93))
    half = gp.mpz(1) << (bits - 1)
    root = gp.f_mod_2exp(1 + delta // 2 - low * low // 8, bits - 1)
    root = min(root, half - root)
    assert root > 0 and root % 2 and root.bit_length() <= bits - 2
    assert not gp.f_mod_2exp(root * root - 1 - delta, bits)
    return 1 + (z << (BITS + 2)), root << (a + 46)


def full():
    start = process_time()
    s = BITS + 3
    keep, excluded = mask(SLOTS, LIMIT)
    assert len(keep) == LABELS
    code, odd, extra = encode(SLOTS, LIMIT, s, STRIDE, excluded)
    print(
        "Slots, labels, endpoints, prefix",
        SLOTS,
        len(keep),
        keep[0],
        keep[-1],
        keep[:5],
    )
    print(
        "Code, modulus, extra bits, setup CPU",
        code.bit_length(),
        odd.bit_length(),
        extra,
        process_time() - start,
    )
    checked = verify_encoding(SLOTS, LIMIT, s, STRIDE, code, odd, keep, excluded)
    print("Wheel classes checked, code digest", checked, digest(code))
    span = 209_364_480 - 11 - extra + 1
    assert LOW < odd.bit_length() + s + span <= LOW + 2 < STRIDE - 1
    assert (1 + SLOTS).bit_length() + STRIDE <= HIGH
    state = gp.random_state(SEED)
    v = gp.mpz_random(state, gp.mpz(1) << span) + (gp.mpz(1) << span)
    address = code + odd * v
    assert address.bit_length() + s <= STRIDE
    print("Draw bits, address digest", span, digest(address))
    phase = address % (gp.mpz(1) << BITS)
    distance = min(phase, (gp.mpz(1) << BITS) - phase)
    print("Phase distance bits and CPU", distance.bit_length(), process_time() - start)
    assert distance.bit_length() >= BITS - 1
    assert BITS % 2 == 0 and BITS // 2 - 49 == HIGH // 2 - BITS - 2
    # In units of U/128 the large cross term costs at most 28, the rest under one.
    assert 28 * 2**42 < 2 ** (49 - 2) and BITS // 2 > 100
    x, j = low_example(phase)
    assert max(x.bit_length(), j.bit_length() + 2) <= HIGH // 2
    diff = x * x + 112 * j * j - 1 - (address << s)
    assert not gp.f_mod_2exp(diff, 2 * BITS + 3)
    slot, rem = divmod(diff, gp.mpz(1) << STRIDE)
    print(
        "Actual low match x and j bits, trailing match, in window",
        x.bit_length(),
        j.bit_length(),
        gp.bit_scan1(abs(diff)),
        not rem and 0 <= slot < SLOTS,
    )
    print("Pair digests", digest(x), digest(j))


if __name__ == "__main__":
    bounds()
    full()
