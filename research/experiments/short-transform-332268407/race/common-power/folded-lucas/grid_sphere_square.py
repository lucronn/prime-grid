"""An ordinary prefix series shared by ten prime-search lines."""

from math import prod
from time import process_time

import gmpy2 as gp
from flint import arb, ctx

from grid_sphere_hurwitzproof import witness
from grid_sphere_plain import S as EXPONENT
from grid_sphere_plain import Y, digest, wheel_product
from proth_diffusion_pascalprefix import select

POWER = 39_324_390
EXTRA = 224
J_BITS = 110_731_611
HIGH = 332_192_841
LOW = 332_192_813
WIDTHS = (2_450_000,) + tuple(1 << k for k in range(21, 12, -1))
SEED = 20261221


def base(q, slots, wheel, small, below):
    """Sample e uniformly subject to the wheel and the norm-seven residue."""
    if slots % wheel or wheel % small or small % 7:
        raise ValueError("Need 7 | small | wheel | slots")
    first = (3 - 4 * (q % 7)) * pow(8 * (q % 7), -1, 7) % 7
    reduced = q % small
    while True:
        low = first + 7 * below(small // 7)
        if gp.gcd(4 * reduced * (1 + 2 * low) - 1, small) == 1:
            break
    # Once low is fixed the admissible fraction is the same for every low.
    while True:
        e = low + small * below(slots // small)
        b = 4 * q * (1 + 2 * e) - 1
        if gp.gcd(b, wheel // small) == 1:
            return b


def draw(length, widths, below):
    """Return the slope and the independent origins in the sectioned series."""
    slope = length + below(length // 1024)
    starts = tuple(length // 2 + below(length // 2) for _ in widths)
    return slope, starts


def decision(n, exponent):
    """Use only for members of the proved 11 mod 24, norm-seven family."""
    q = 3**exponent
    if not (q * q < n < q**3 // 4 and n % 24 == 11 and n % 7 == 2 and (n + 1) % q == 0):
        raise ValueError("Outside the prime grid's size or residue conditions")
    a = (n + 1) // q
    delta = (a + q // 2) % q - q // 2
    product = (a - delta) // q
    if product > 0 and gp.is_square(delta**2 + 4 * product):
        return False
    return witness(n, 7, exponent)


def limits():
    ctx.prec = 144
    logtwo = arb(2).log()
    bits = arb(3).log() / logtwo
    wheel_bits = 48_402_918 - 50 + arb(604328719212428).log() / logtwo
    assert arb(604328719212429).log() / logtwo + 48_402_918 - 50 < wheel_bits + arb(
        "1e-12"
    )
    size = POWER * bits + wheel_bits + arb("0 +/- 1e-12")
    assert 110730600 < size < arb("110730600.99")
    assert 2 * size - EXPONENT * bits > 110730236
    assert LOW + 1 < 3 + 2 * size + J_BITS - 1
    assert 3 + 2 * size + J_BITS + 23 < HIGH
    assert LOW * logtwo > 100_000_000 * arb(10).log()
    assert 2 * EXPONENT * bits < LOW < HIGH < 3 * EXPONENT * bits - 2
    assert (max(WIDTHS) + 2) * 1025 < 2**23 * 1024
    assert sum(WIDTHS) == 6_636_112
    assert max(i + 1 + (t - 1).bit_length() for i, t in enumerate(WIDTHS)) == 23
    assert 2 * (81 - J_BITS + 224) + HIGH - (110730236 - 6) < 0
    assert 2 * (81 + 100) + HIGH < 2 * (110730236 + J_BITS - 1)
    count, low, high = wheel_product()
    lo = low / (HIGH * logtwo)
    hi = high / (LOW * logtwo)
    prime = sum(
        (t * lo - t * (t - 1) * hi**2) * prod(1 - u * hi for u in WIDTHS[i + 1 :])
        for i, t in enumerate(WIDTHS)
    )
    false = sum(WIDTHS) * (high / ((LOW - 161) * logtwo * Y) + 62 * arb(2) ** -80)
    floor = prime - false - arb(2) ** -100
    print("Prime bound, square cost, selection floor", prime, false, floor)
    assert floor > arb(".5003386")

    # Check both the unrefined box and the indexed lift with the same wheel.
    assert count - 2 == 2_063_687
    assert 48_402_918 + count - 2 + 28 < 55_365_300
    assert 26 + 110730601 * 3 / 2 - HIGH / 2 < -450
    assert (1 << 28) > 110730601
    assert 2 * 110730600 + 110731641 == HIGH
    lifted = size + EXTRA * bits
    assert POWER + EXTRA < EXPONENT and EXTRA < POWER
    assert lifted / 2 < (POWER + EXTRA) * bits
    assert 110730955 < lifted < 110730956
    assert 3 * lifted - HIGH > 24
    assert 8 + 6120 / 2**12 + 128 / 2**24 < 10
    assert 2 * EXTRA * bits < J_BITS - 2
    flat = HIGH - 2 * size - arb(67).log() / logtwo
    assert flat > 110731632
    total_width = max(WIDTHS) * len(WIDTHS)
    cap = 56 * 8 * len(WIDTHS) + 3 * 4 * total_width * 10
    assert lifted + arb(cap).log() / logtwo < 110730988
    expected = 56 * 8 * len(WIDTHS) * arb(2) ** (lifted - 110730970)
    expected += 3 * 4 * total_width * 1323 * arb(2) ** (HIGH - 2 * lifted - 110730970)
    assert expected < 1
    print("Log2 M and U, fraction of expected node cap", size, lifted, expected)
    print("All labels, maximum questions", sum(WIDTHS), 23)


def full():
    start = process_time()
    q = gp.mpz(3) ** EXPONENT
    wheel = gp.primorial(Y) // 6
    assert wheel.bit_length() == 48_402_918
    assert wheel >> (wheel.bit_length() - 50) == 604328719212428
    m = gp.mpz(3) ** POWER * wheel
    step = 8 * m**2
    slots = gp.mpz(3) ** (2 * POWER - EXPONENT) * wheel**2
    assert slots.bit_length() == 110730237
    length = gp.mpz(1) << J_BITS
    state = gp.random_state(SEED)

    def below(n):
        return gp.mpz_random(state, n)

    print("Parameters CPU", process_time() - start)
    b = base(q, slots, wheel, gp.primorial(65536) // 6, below)
    assert 0 < b < step and b % 7 == 2 and b % (8 * q) == 4 * q - 1
    print("Base bits, digest, CPU", b.bit_length(), digest(b), process_time() - start)
    slope, starts = draw(length, WIDTHS, below)
    assert length <= slope < length + length // 1024
    assert all(length // 2 <= a < length for a in starts)
    assert len(set(starts)) == len(WIDTHS)
    address = starts[0] + (WIDTHS[0] - 1) * slope
    n = b + step * address
    assert LOW < n.bit_length() <= HIGH and n % 24 == 11 and n % 7 == 2
    print(
        "First address and terminal candidate",
        address.bit_length(),
        digest(address),
        n.bit_length(),
        digest(n),
    )
    # Two supplied response paths check the large indices without evaluating a bit.
    for line in (0, len(WIDTHS) - 1):
        index = starts[line] + (WIDTHS[line] - 1) * slope
        calls = []

        def synthetic(k, only=index, log=calls):
            log.append(k)
            return int(k == only)

        result = select(synthetic, starts, slope, WIDTHS)
        assert result == (line, range(WIDTHS[line] - 1, WIDTHS[line]))
        assert len(calls) <= 23
        print("Synthetic last hit, calls", line, len(calls))
    print("Full CPU", process_time() - start)


if __name__ == "__main__":
    limits()
    full()
