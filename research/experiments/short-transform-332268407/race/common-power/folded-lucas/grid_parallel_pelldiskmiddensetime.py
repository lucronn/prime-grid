"""Check a tiled integer-square schedule and the dense Proth GPU budget offline."""

import json
from pathlib import Path
from random import Random
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz

from grid_parallel_pelldiskmiddenseproof import WIDTH, Dense, Q
from grid_record_shortbasis import GOLD, RADIX, transform
from suffix import schedule

GROUP = 32
TILE = GROUP**2
LENGTH = GROUP**5
LOCAL_ROOT = pow(7, (GOLD - 1) // GROUP, GOLD)
LOCAL_BACK = pow(LOCAL_ROOT, -1, GOLD)
CUDA_LOGS = Path(__file__).resolve().parents[2] / "broad-screen" / "cuda"


def twist(values, phase):
    """Multiply a line by successive powers of a single field element."""
    weight = 1
    result = []
    for value in values:
        result.append(value * weight % GOLD)
        weight = weight * phase % GOLD
    return result


def forward_tile(values, root, offset, stride):
    """Two radix-32 splits within one tile. Frequency address is k1 + 32 k2."""
    rows = [[] for _ in range(GROUP)]
    for col in range(GROUP):
        line = transform(values[col::GROUP], LOCAL_ROOT)
        phase = pow(root, offset + col * stride, GOLD)
        for row, value in zip(rows, twist(line, phase), strict=True):
            row.append(value)
    inner = pow(root, GROUP * offset, GOLD)
    result = []
    for row in rows:
        result.extend(twist(transform(row, LOCAL_ROOT), inner))
    return result


def backward_tile(values, back, offset, stride):
    """Reverse both splits with no normalization until the end."""
    inner = pow(back, GROUP * offset, GOLD)
    rows = []
    for first in range(0, TILE, GROUP):
        line = twist(values[first : first + GROUP], inner)
        rows.append(transform(line, LOCAL_BACK))
    result = [0] * TILE
    for col in range(GROUP):
        phase = pow(back, offset + col * stride, GOLD)
        line = twist([row[col] for row in rows], phase)
        result[col::GROUP] = transform(line, LOCAL_BACK)
    return result


def square_passes(values):
    """Reference schedule for lengths 32, 32^3 and 32^5, tested through 32^3."""
    size = len(values)
    if size == GROUP:
        spectrum = transform(values, LOCAL_ROOT)
        return transform([x * x % GOLD for x in spectrum], LOCAL_BACK)
    assert size in (GROUP**3, LENGTH)
    root = pow(7, (GOLD - 1) // size, GOLD)
    back = pow(root, -1, GOLD)
    stride = size // TILE
    for offset in range(stride):
        values[offset::stride] = forward_tile(
            values[offset::stride], root, offset, stride
        )
    for base in range(0, size, stride):
        values[base : base + stride] = square_passes(values[base : base + stride])
    for offset in range(stride):
        values[offset::stride] = backward_tile(
            values[offset::stride], back, offset, stride
        )
    return values


def integer_square(state, size):
    """Reconstruct the unsigned square with base-2^20 carries."""
    digits = list(map(int, gmp.unpack(abs(state), 20)))
    assert 2 * len(digits) <= size
    raw = square_passes(digits + [0] * (size - len(digits)))
    norm = pow(size, -1, GOLD)
    carry = 0
    normalized = []
    for value in raw:
        word = value * norm % GOLD + carry
        assert 0 <= word < GOLD
        carry, digit = divmod(word, RADIX)
        normalized.append(digit)
    assert not carry
    return gmp.pack(normalized, 20)


def layout():
    """Prove the sizes and test isolated full-size tiles without a full transform."""
    assert GOLD == (1 << 64) - (1 << 32) + 1 and fmpz(GOLD).is_prime()
    assert RADIX == 1 << 20 and LENGTH == 1 << 25
    assert LOCAL_ROOT == pow(2, 78, GOLD)
    assert pow(2, 96, GOLD) == GOLD - 1
    assert pow(2, 167, GOLD) * LENGTH % GOLD == 1
    assert (1 + 30 * (WIDTH - 1)).bit_length() == 32
    for width in (9, 32):
        slots = (Q + width + 19) // 20
        assert LENGTH // 2 < 2 * slots - 1 < LENGTH
        peak = slots * (RADIX - 1) ** 2
        assert peak + slots * (RADIX - 1) < GOLD
        print("Width, digits, coefficients, peak", width, slots, 2 * slots - 1, peak)

    rng = Random(Q)
    for size in (LENGTH, GROUP**3):
        stride = size // TILE
        root = pow(7, (GOLD - 1) // size, GOLD)
        assert pow(root, size // 2, GOLD) == GOLD - 1
        assert pow(root, size // GROUP, GOLD) == LOCAL_ROOT
        for offset in (0, 1, stride - 1):
            values = [rng.randrange(GOLD) for _ in range(TILE)]
            transformed = forward_tile(values, root, offset, stride)
            control = transform(values, pow(root, stride, GOLD))
            control = twist(control, pow(root, offset, GOLD))
            for index, value in enumerate(transformed):
                k1, k2 = divmod(index, GROUP)
                assert value == control[k1 + GROUP * k2]
            result = backward_tile(transformed, pow(root, -1, GOLD), offset, stride)
            assert result == [TILE * v % GOLD for v in values]
    print("Tile checks", 6 * TILE)


def reduced():
    """Check reduced squares, the producer and the independently scaled verifier."""
    q = 321_772
    assert (Q - q) % 960 == 0
    rng = Random(q)
    for j in (10, WIDTH - 1):
        ring = Dense(q, j)
        state = -gmp.mpz(rng.randrange(int(ring.n) // 2, int(ring.n)))
        square = integer_square(state, GROUP**3)
        assert square == state * state
        high, low = gmp.f_divmod_2exp(square, q)
        quotient, digit = divmod(high, ring.k)
        signed = low + (digit << q) - quotient
        assert signed == ring.square_run(state, 1)
        assert signed % ring.n == square % ring.n
        folded = high - ring.k * low
        carry = (folded >> q) // ring.k
        scaled = folded - carry * ring.n
        assert scaled == ring.scaled_run(state, 1)
        assert (scaled << q) % ring.n == square % ring.n
        print("Reduced bits, j, signed and scaled passed", ring.n.bit_length(), j)
    maximal = (gmp.mpz(1) << (20 * GROUP**3 // 2)) - 1
    assert integer_square(maximal, GROUP**3) == maximal * maximal
    print("All-maximal digits passed", GROUP**3 // 2)


def mersenne():
    """Recompute the two checked 9M T4 timings from the archived trial logs."""
    source = json.loads((CUDA_LOGS / "report.json").read_text())
    summary = json.loads((CUDA_LOGS / "summary.json").read_text())
    assert not summary["errors"]
    for trial, timing in zip(source["trials"][:2], summary["trials"][:2], strict=True):
        assert trial["plan"] == timing["plan"] == "1:512:9:1K:101"
        assert trial["exponent"] == timing["exponent"]
        records = trial["log"].splitlines()
        assert any("Tesla T4" in line for line in records)
        assert records.count("PASS cumulative base-3 Gerbicz identity") == 3
        times = [line.split() for line in records if line.startswith("SECONDS ")]
        phase = trial["exponent"] % 64
        assert [int(line[1]) - phase for line in times] == [2048, 4096]
        ms = sum(float(line[2]) for line in times) * 1000 / 4096
        assert abs(ms - timing["checked_ms"]) < 1e-10
        print("Mersenne control exponent, ms", trial["exponent"], ms)


def budget():
    """Count the logical field traffic only, with optional twiddle loads."""
    s = schedule(Q, 32).order_bits
    total = Q + 32 + s - 3
    assert total == 415_259_278
    year = 365 * 86400
    twiddles = 2 * sum(
        (LENGTH // GROUP**i) * (GROUP ** (i - 1) - 1) * (GROUP - 1) for i in range(2, 6)
    )
    assert twiddles == 257_949_698
    print("Annual ms budget", 1000 * year / total)
    print(
        "Required G butterflies/s, G twiddle and pointwise products/s",
        total * 25 * LENGTH / year / 1e9,
        total * (twiddles + LENGTH) / year / 1e9,
    )
    for passes, reads in ((51, 0), (9, 0), (5, 0), (5, twiddles), (7, twiddles)):
        traffic = passes * 16 * LENGTH + 8 * reads
        print(
            "Passes, table words, bytes, 320 GB/s ms and days, 365 and 180 day GB/s",
            passes,
            reads,
            traffic,
            traffic / 320e6,
            traffic * total / 320e9 / 86400,
            traffic * total / 1e9 / year,
            traffic * total / 1e9 / (180 * 86400),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    mersenne()
    layout()
    reduced()
    budget()
    print("CPU seconds", process_time() - start)
