"""Transfer short prime progressions from 1 + 16*3^i to the ternary prize grid."""

from hashlib import sha256
from math import gcd, prod
from time import process_time
from typing import NamedTuple

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pellseed import H, extra_strikes
from grid_parallel_pellternary import DEEP_LIMIT, S, T, screen

K = 24_576
U = S // 4
MASK_SHA256 = "09588bdc7ba476b66747ce9fd2254ef7e94260003b884c5347aae1b01e46b6f7"


class Strike(NamedTuple):
    prime: int
    period: int
    source: int
    first: int
    incidences: int
    added: int
    example: int | None


def strip_small(value, primorial):
    """Remove every power of the trial primes already covered by the initial grid."""
    while (common := gmp.gcd(value, primorial)) > 1:
        value //= common
    return int(value)


def collect(primorial, *, direct):
    """Every d up to the limit has a multiple in its upper half."""
    limit = K // 2 if direct else K
    primes = set()
    largest = 0
    nonempty = 0
    power = gmp.mpz(3) ** (limit // 2)
    for k in range(limit // 2 + 1, limit + 1):
        power *= 3
        modulus = power - 1
        sign = -1 if k % 2 else 1
        multiplier = gmp.powmod(2, S * k, modulus) if direct else gmp.mpz(1) << (4 * k)
        residual = strip_small(gmp.gcd(modulus, multiplier - sign), primorial)
        if residual == 1:
            continue
        nonempty += 1
        largest = max(largest, residual.bit_length())
        assert residual.bit_length() <= 61
        if direct:
            assert (pow(16, k, residual) - sign) % residual == 0
        factors = [(int(p), e) for p, e in fmpz(residual).factor()]
        assert prod(p**e for p, e in factors) == residual
        for p, _ in factors:
            assert p > DEEP_LIMIT and fmpz(p).is_prime()
            primes.add(p)
    exceptions = {p for p in primes if (p - 1) % U == 0}
    print(
        "Direct, nonempty, largest bits, primes, exceptions",
        direct,
        nonempty,
        largest,
        len(primes),
        sorted(exceptions),
    )
    assert not exceptions
    expected = (105, 37, 85) if direct else (363, 61, 292)
    assert (nonempty, largest, len(primes)) == expected
    return primes


def progression(prime):
    """Walk the source once. The first return gives the exact period."""
    value = 16
    source = None
    for d in range(1, K + 1):
        value = value * 3 % prime
        if value == prime - 1:
            assert source is None
            source = d
        if value == 16:
            return d, source
    raise AssertionError("Source period exceeded the certified limit")


def transfer(live, primes):
    initial = int(live.sum())
    records = []
    for p in sorted(primes):
        assert gcd(U, p - 1) == 1
        period, source = progression(p)
        scale = pow(2, S, p)
        assert (source is not None) == (pow(-scale, period, p) == 1)
        if source is None:
            continue
        first = (U * source - 1) % period + 1
        assert (16 * pow(3, source, p) + 1) % p == 0
        assert (scale * pow(3, first, p) + 1) % p == 0
        line = live[first - 1 :: period]
        additions = np.flatnonzero(line) * period + first
        assert all((scale * pow(3, int(j), p) + 1) % p == 0 for j in additions)
        example = int(additions[0]) if len(additions) else None
        records.append(Strike(p, period, source, first, len(line), len(additions), example))
        line[:] = False

    incidences = sum(row.incidences for row in records)
    added = sum(row.added for row in records)
    positive = sum(row.added > 0 for row in records)
    short = [row for row in records if row.period <= K // 2]
    best = max(records, key=lambda row: row.added)
    remaining = int(live.sum())
    digest = sha256(np.packbits(live, bitorder="little")).hexdigest()
    assert initial - added == remaining == 10_163_554 and added == 161_372
    assert (len(records), incidences, records[-1].prime) == (178, 1_060_378, 238_437_457)
    assert (positive, len(short), sum(row.added for row in short)) == (142, 54, 88_288)
    assert best == (893_521, 1241, 1182, 758, 54_076, 8442, 6963)
    assert digest == MASK_SHA256
    print(
        "Sources, active, incidences, new, remaining",
        len(primes),
        len(records),
        incidences,
        added,
        remaining,
    )
    print(
        "Active with new exclusions, periods at most K/2, short additions",
        positive,
        len(short),
        sum(row.added for row in short),
    )
    print("Largest active", records[-1])
    print("Most new in ascending order", best)
    print("Endpoints", int(live.argmax()) + 1, T - int(live[::-1].argmax()))
    print("Mask SHA-256", digest)


def prefix_work(live):
    """Price the same prefix before and after exclusions and the odd sixth power."""
    p, q = 630_138_897, 397_573_379
    assert gcd(p, q) == 1 and H < q and H * p < 2**63
    assert abs(arb(3).log() / arb(2).log() - arb(p) / q) * q * H < 1
    direct = saved = 0
    block = 1 << 19
    for start in range(0, H, block):
        indices = np.flatnonzero(live[start : min(H, start + block)]) + start + 1
        direct += int((S - 1 + (p * indices) // q).sum())
        odd = indices[indices % 2 == 1]
        saved += int(((p * odd) // q - (p * (odd - 1)) // q).sum())
    return int(live[:H].sum()), direct, saved


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    assert S == 4 * U and U % 2 and fmpz(U).is_prime() and T < U
    primorial = gmp.primorial(DEEP_LIMIT)
    candidates = collect(primorial, direct=False)
    short = collect(primorial, direct=True)
    assert short <= candidates
    print("Source and direct CPU seconds", process_time() - start)
    live = screen(DEEP_LIMIT)
    extra_strikes(live)
    before = prefix_work(live)
    assert before == (8_039_890, 3_003_765_881_065_021, 7_327_884)
    print("Prefix tests, half-power squares and possible savings before", *before)
    transfer(live, candidates)
    after = prefix_work(live)
    assert after == (7_913_992, 2_956_731_329_334_559, 7_199_088)
    assert live[304]
    print("Prefix tests, half-power squares and possible savings after", *after)
    print(
        "Prefix tests and squares removed by transfer", before[0] - after[0], before[1] - after[1]
    )
    limits = [(T + bound) // (bound + 1) for bound in (K, K // 2)]
    assert limits == [2731, 5461]
    print("Remaining per-prime hit limits", *limits)
    print("CPU seconds", process_time() - start)
