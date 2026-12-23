"""Count hits of the predetermined doubly cubic norm family."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import accumulate, combinations, pairwise
from math import exp, fsum, isqrt, log1p
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz

import grid_parallel_pelldiskmiddenserectmore as prior
from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectdeep import diagonal

LOW, HIGH = 1 << 24, 1 << 26
NEW = "6669e908500583a2e5befbd54a25758d6d02a4fd752b86210e878513ca3f7f34"


def cubic_primes():
    """Enumerate p=u²+243v² in the two classes 7,31 modulo 36."""
    divisors = {}
    pairs = 0
    for v in range(1, isqrt(HIGH // 243) + 1, 2):
        y = 243 * v * v
        end = isqrt(HIGH - y)
        for residue in (2, 4, 14, 16):
            for u in range(residue, end + 1, 18):
                p = u * u + y
                if p <= LOW:
                    continue
                pairs += 1
                if not fmpz(p).is_prime():
                    continue
                assert p not in divisors and p % 36 in (7, 31)
                assert all(pow(x, (p - 1) // 3, p) == 1 for x in (2, 3))
                divisors[p] = (u, v)
    primes = sorted(divisors)
    print(
        "Norm pairs, primes, lower half",
        pairs,
        len(primes),
        sum(p < 2 * LOW for p in primes),
    )
    for start in (LOW, HIGH - (1 << 19)):
        end = start + (1 << 19)
        check = {
            p
            for r in (7, 31)
            for p in range(start + (r - start) % 36, end, 36)
            if fmpz(p).is_prime()
            and pow(2, (p - 1) // 3, p) == pow(3, (p - 1) // 3, p) == 1
        }
        assert check == {p for p in primes if start <= p < end}
        print("Direct catalog control", start, end, len(check))
    return primes, divisors


def optimize(path, base, rows):
    """Compute the exact coverage profile of the connected divisor components."""
    by_prime = defaultdict(set)
    by_cell = defaultdict(list)
    lower = set()
    for line in path.read_text().splitlines():
        p, address = map(int, line.split())
        assert address not in by_prime[p]
        by_prime[p].add(address)
        by_cell[address].append(p)
        if p < 2 * LOW:
            lower.add(address)
    assert len(by_cell) == sum((r ^ b).bit_count() for r, b in zip(rows, base))
    assert all(((rows[a // SIDE] ^ base[a // SIDE]) >> (a % SIDE)) & 1 for a in by_cell)
    print(
        "Incidences, lower interval, union",
        sum(map(len, by_prime.values())),
        len(lower),
        len(by_cell),
    )
    unseen = set(by_prime)
    components = Counter()
    gains = []
    while unseen:
        start = unseen.pop()
        component = [start]
        for p in component:
            for cell in by_prime[p]:
                for other in by_cell[cell]:
                    if other in unseen:
                        unseen.remove(other)
                        component.append(other)
        size = len(component)
        components[size] += 1
        assert size <= 15
        best = [0]
        for k in range(1, size + 1):
            best.append(
                max(
                    len(set().union(*(by_prime[p] for p in choice)))
                    for choice in combinations(component, k)
                )
            )
        increments = [b - a for a, b in pairwise(best)]
        assert increments == sorted(increments, reverse=True)
        gains.extend(increments)
    print("Component sizes", sorted(components.items()))
    profile = list(accumulate(sorted(gains, reverse=True), initial=0))
    assert profile[-1] == len(by_cell)
    for k in (1, 10, 100, 1000, 4096, 10000):
        print("Budget, best possible union", k, profile[k])
    for percentage in (50, 90, 99, 100):
        required = (len(by_cell) * percentage + 99) // 100
        print("Percentage, minimum budget", percentage, bisect_left(profile, required))
    return by_prime


def ranking(by_prime, base, forms):
    ranked = sorted(
        ((p, len(cells)) for p, cells in by_prime.items()),
        key=lambda item: (-item[1], item[0]),
    )
    print("Active and leading ten", len(ranked), ranked[:10])
    prime, count = ranked[0]
    assert (prime, count) == (21_140_719, 210)
    assert fmpz(31_181).is_prime()
    band = diagonal(base, prime, 31_181, 23_889, 598, 0, 1)
    assert sum(row.bit_count() for row in band) == count
    print("Top divisor, norm coordinates, hits", prime, forms[prime], count)
    print("Single-hit divisors", sum(hits == 1 for _, hits in ranked))
    # Recount the best divisor independently with one Python power table per axis.
    columns = {}
    for i in range(SIDE):
        value = pow(2, A + 4 * i, prime)
        columns[value] = columns.get(value, 0) | (1 << i)
    found = 0
    first = []
    for j, row in enumerate(base):
        target = -pow(3, -B - 4 * j, prime) % prime
        bits = columns.get(target, 0) & row
        assert bits == band[j]
        found += bits.bit_count()
        while bits and len(first) < 4:
            bit = bits & -bits
            first.append((bit.bit_length() - 1, j))
            bits ^= bit
    assert found == count
    print("First four masked positions", first)


def forecast(primes):
    for end in (2 * LOW, HIGH):
        chance = fsum(log1p(-6 / (p - 1)) for p in primes if p <= end)
        print(
            "Independent forecast, cumulative removals",
            end,
            round(6_494_721 * (1 - exp(chance)), 2),
        )
    for bits in (26, 32, 48, 64, 128, 256):
        print(
            "Cutoff bits, all-prime model survivors, selective model survivors",
            bits,
            round(6_494_721 * 24 / bits),
            round(6_494_721 * (24 / bits) ** (1 / 9)),
        )


def survivors(base=None, transpose=False):
    """Return packed survivor rows. The input is the verified 2^24-trial mask."""
    if base is None:
        base = prior.survivors()
    assert digest(base) == prior.NEW
    ctx.threads = 1
    start = process_time()
    primes, forms = cubic_primes()
    forecast(primes)
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        source = Path(prior.__file__).with_suffix(".cpp").read_text()
        core, marker, _ = source.partition("int main(")
        assert marker
        (tmp / "rectcore.hpp").write_text(core)
        unit = Path(__file__).with_suffix(".cpp")
        exe = tmp / "strike"
        run(
            [
                "rtk",
                "proxy",
                "clang++",
                "-std=c++17",
                "-O3",
                "-mcpu=native",
                "-Wall",
                "-Wextra",
                "-I",
                tmp,
                unit,
                "-o",
                exe,
            ],
            check=True,
        )
        (tmp / "base.bits").write_bytes(
            b"".join(row.to_bytes(SIDE // 8, "little") for row in base)
        )
        (tmp / "divisors.txt").write_text("".join(f"{p}\n" for p in primes))
        run(
            ["rtk", "proxy", exe, "transpose" if transpose else "forward"],
            cwd=tmp,
            check=True,
        )
        rows = prior.read_mask(tmp / "new.bits")
        assert all(r & b == r for r, b in zip(rows, base))
        assert digest(rows) == NEW and sum(r.bit_count() for r in rows) == 6_437_355
        hits = optimize(tmp / "incidences.txt", base, rows)
        ranking(hits, base, forms)
    print("Added exclusions", sum((r ^ b).bit_count() for r, b in zip(rows, base)))
    print("Python extension CPU s", round(process_time() - start, 4))
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", type=Path)
    parser.add_argument("--transpose", action="store_true")
    args = parser.parse_args()
    survivors(prior.read_mask(args.base) if args.base else None, args.transpose)
