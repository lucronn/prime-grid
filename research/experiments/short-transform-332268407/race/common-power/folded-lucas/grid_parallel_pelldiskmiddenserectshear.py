"""Verify the 2^28 sieve and combine it with the independent archive and deep patch."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from math import ceil, exp, expm1, fsum, log, log1p
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectbalance import NEW, prime_segments, read_mask
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectdeep import diagonal
from grid_parallel_pelldiskmiddenserectinherit import survivors as inherited
from grid_parallel_pelldiskmiddenserecttraffic import DEPTH, LABEL_BITS, YEAR, width

CUTOFF = 1 << 28
BASE = Path(__file__).with_name("grid_parallel_pelldiskmiddenserectbalance.bits")
WITNESSES = Path(__file__).with_suffix(".gz")
PROOF_DIGEST = "6bd2596ed90d964d018da8c87f6304f9d07da29e6154367aeb772386185fb774"
COMPLETE = "ce29b73b229bbc68c43966283100d61c5e8a70c71100ecf4b1fecca2a66b2f65"
FINAL = "4e1078b6ec8c694a0dc5ba84e2cc7960efc086c4dc80e3a38dca0c29464f0ee9"


def rebuild(bound=CUTOFF):
    source = Path(__file__).resolve()
    with TemporaryDirectory() as temp:
        work = Path(temp)
        for name, tag in (
            ("more", "rectcore"),
            ("wheel", "rectwheel"),
            ("balance", "rectbalance"),
        ):
            text = source.with_name(
                f"grid_parallel_pelldiskmiddenserect{name}.cpp"
            ).read_text()
            header, sep, _ = text.partition("int main(")
            assert sep
            (work / f"{tag}.hpp").write_text(header)
        run(
            [
                "rtk",
                "proxy",
                "clang++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-mcpu=native",
                "-I",
                work,
                source.with_suffix(".cpp"),
                "-o",
                work / "screen",
            ],
            check=True,
        )
        raw = BASE.read_bytes()
        assert sha256(raw).hexdigest() == NEW
        (work / "input.bits").write_bytes(raw)
        run(["rtk", "proxy", work / "screen", str(bound)], cwd=work, check=True)
        output = (work / "verified.bits").read_bytes()
        proof = (work / "proof.txt").read_bytes()
        assert len(output) == len(raw)
        print(
            "Rebuilt digest and proof",
            sha256(output).hexdigest(),
            sha256(proof).hexdigest(),
        )
        return proof, output


def verify(rows, proof, bound=CUTOFF):
    counts = Counter()
    seen = 0
    for line in proof.splitlines():
        i, j, p = map(int, line.split())
        assert 0 <= i < SIDE and 0 <= j < SIDE
        assert 1 << 27 < p < bound and p % 6 == 1
        assert rows[j] >> i & 1
        assert (pow(2, A + 4 * i, p) * pow(3, B + 4 * j, p) + 1) % p == 0
        rows[j] ^= 1 << i
        if p not in counts:
            assert fmpz(p).is_prime()
        counts[p] += 1
        seen += 1
    print(
        "Total removed, active primes, strongest",
        seen,
        len(counts),
        counts.most_common(5),
    )
    print("Remaining", sum(r.bit_count() for r in rows), digest(rows))
    return counts


def check_band(rows, proof, p, period, start, slope, spacing, raw_count, live_count):
    """Check the entire proposed band against independent power tables."""
    band = diagonal(rows, p, period, start, slope, 0, spacing)
    columns = {pow(2, A + 4 * i, p): i for i in range(SIDE)}
    assert len(columns) == SIDE
    raw = 0
    for j in range(SIDE):
        i = columns.get(-pow(3, -B - 4 * j, p) % p)
        expected = (start + slope * (j // spacing)) % period
        if j % spacing or expected >= SIDE:
            assert i is None and band[j] == 0
        else:
            assert i == expected
            assert band[j] == rows[j] & (1 << i)
            raw += 1
    assert raw == raw_count and count(band) == live_count
    earlier = 0
    actual = 0
    for line in proof.splitlines():
        i, j, q = map(int, line.split())
        if q > p:
            break
        if band[j] >> i & 1:
            earlier += int(q < p)
            actual += int(q == p)
    assert earlier + actual == live_count
    print("Band, raw, live, earlier, fresh", p, raw, live_count, earlier, actual)


def survivors(replay=False):
    """Verify explicit divisors and return the combined bit mask in row order."""
    initial = read_mask(BASE)
    assert digest(initial) == NEW
    proof = decompress(WITNESSES.read_bytes())
    assert sha256(proof).hexdigest() == PROOF_DIGEST
    if replay:
        witnesses, mask = rebuild()
        assert witnesses == proof and sha256(mask).hexdigest() == COMPLETE
    rows = initial.copy()
    counts = verify(rows, proof)
    assert len(counts) == 172307 and sum(counts.values()) == 205611
    assert digest(rows) == COMPLETE and count(rows) == 5570463
    check_band(initial, proof, 175042501, 70017, 22420, 5856, 1, 961, 146)
    check_band(initial, proof, 143762191, 18941, 14689, 16511, 5, 709, 47)
    multiple = [k for k in counts.values() if k > 1]
    print("Repeated removals and number of divisors", sum(multiple), len(multiple))
    assert (sum(multiple), len(multiple)) == (55421, 22117)

    # Intersect with the two deeper screens. Their distinct prime intervals
    # still allow the same label to have been removed more than once.
    extra = inherited()
    final = [a & b for a, b in zip(rows, extra, strict=True)]
    assert count(rows) - count(final) == 7173
    assert count(initial) - count(extra) - 7173 == 276
    remaining = count(final)
    deep = sum((r & ((1 << 70) - 1)).bit_count() for r in final[:54])
    first = sum(r.bit_count() for j, r in enumerate(final) if (B + 4 * j) % 3)
    assert remaining == 5563290 and first == 3052899 and deep == 277
    assert digest(final) == FINAL
    print(
        "Remaining, excluded, branches, deep",
        remaining,
        SIDE**2 - remaining,
        first,
        remaining - first,
        deep,
    )
    print("Combined", digest(final))
    return final


def count(rows):
    return sum(r.bit_count() for r in rows)


def forecast(population, deep):
    mid = (A + 2 * (SIDE - 1)) * log(2) + (B + 2 * (SIDE - 1)) * log(3)
    terms = [log(2)]
    total = 1
    for end, primes in prime_segments(0, 1 << 30):
        terms.append(float(-np.log1p(-1.0 / primes).sum()))
        total += len(primes)
        if end == CUTOFF:
            assert total == 14630843
            low = exp(fsum(terms)) / mid
            print("Complete prime count, multiplier, rate", total, low * mid, low)
    high = exp(fsum(terms)) / mid
    tests = deep + ceil((log(0.5) - deep * log1p(-high)) / log1p(-low))
    assert tests == 4617727
    print("Rate on patch, 14 attempts", high, -expm1(14 * log1p(-high)))
    print(
        "50% count, improvement, seconds allowed",
        tests,
        (1 - tests / 4788741) * 100,
        31557600 / tests,
    )
    for weight in (1.0, 0.8):
        chance = -expm1(
            (population - deep) * log1p(-low * weight) + deep * log1p(-high * weight)
        )
        print("Whole grid", weight, chance)

    bits = tests * LABEL_BITS - width(SIDE, tests)
    print(
        "Full residue bytes, minimum 4096-step write years",
        bits / 8,
        bits * (DEPTH // 4096) / YEAR,
    )
    assert bits > 191 * 10**12 * 8 and bits * (DEPTH // 4096) > 1.53 * YEAR


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError("Enable assertions for the screen replay")
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    result = survivors(parser.parse_args().rebuild)
    forecast(count(result), 277)
