"""Matched fixed and random-stride strikes for the reciprocal sieve."""

from collections import Counter, defaultdict
from math import ceil
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory

from prime_norm_window_reciprocal_ten import H, M, ORIGINS, P, S, direct


WORD = direct.WORD
FIXED = 2**2048
LIMITS = [2**j for j in (43, 52, 60, 64, 65, 66, 67)]+[direct.LAST]


def words(x, n):
    assert 0 <= x < WORD**n
    return " ".join(str(x >> (64*i) & (WORD-1)) for i in reversed(range(n)))


def output(args, rows):
    data = "\n".join(rows)+"\n"
    return run(args, input=data, text=True, capture_output=True, check=True).stdout


def panel(exe, held, fixed):
    rng = Random(32501+held)
    origin = H+rng.randrange(ORIGINS)
    draws = [1+2*rng.randrange(M//2) for _ in range(512)]
    selected = int(output([exe, "--choose"], [words(a, 6) for a in draws]))
    a = draws[selected]
    assert origin+a*(S-1) < P
    print("panel, draw, stride bits, origin bits", held, selected+1, a.bit_length(), origin.bit_length())
    offset = 2**37 if held else 2**35
    return [(fixed, origin, a, direct.public_primes(limit-offset, 1024)) for limit in LIMITS]


def root(p):
    scale = pow(2, direct.R, p)
    return -(scale+pow(scale, -1, p)+3)*pow(6, -1, p) % p


def controls():
    primes = [5, 7, 13, 31, 373, 65537, direct.public_primes(S, 1)[0],
              direct.public_primes(S+1000, 1)[0], WORD-59, WORD+13,
              direct.public_primes(direct.LAST, 1)[0]]
    assert all(direct.fmpz(p).is_prime() for p in primes)
    for p in primes:
        target = root(p)
        for i in (0, S-1, S, p-1):
            yield (target-i*FIXED) % p, (target-i*(M-1)) % p, M-1, [p]
        for delta in (0, 1):
            yield 0, target+delta, p, [p]
    for fixed in (0, FIXED-1):
        for o in (0, H, H+ORIGINS-1, P-1, P):
            for a in (1, M-1, M):
                yield fixed, o, a, primes


def check(p, o, a, actual, stats):
    scale = pow(2, direct.R, p)

    def value(i):
        return (scale**2+(3+6*(o+i*a))*scale+1) % p

    if a % p == 0:
        all_hits = o % p == root(p)
        assert actual == p+all_hits
        assert all((value(i) == 0) == all_hits for i in (0, 1, S-1))
        stats["all" if all_hits else "none"] += 1
    else:
        assert actual == (root(p)-o)*pow(a, -1, p) % p
        assert value(actual) == 0 and value(actual+1) != 0
        stats["unique"] += 1
        for i in (0, S-1, S, p-1):
            if actual == i:
                stats[f"index {i}" if i != p-1 else "p-1"] += 1


def benchmark(exe, cases):
    rows = []
    for fixed, origin, a, primes in cases:
        rows.extend([str(len(primes)), words(3+6*fixed, 33), words(3+6*origin, 6), words(a, 6)])
        rows.extend(words(p, 2) for p in primes)
    lines = iter(output([exe], rows).splitlines())
    stats = Counter()
    samples = defaultdict(list)
    for fixed, origin, a, primes in cases:
        times = list(map(float, next(lines).split()))
        old, new = times[::2], times[1::2]
        assert len(old) == len(new) == 11
        for p in primes:
            original, short = (int(x, 16) for x in next(lines).split())
            check(p, fixed, FIXED, original, stats)
            check(p, origin, a, short, stats)
        rates = median(old), median(new), median(y-x for x, y in zip(old, new))
        samples[primes[0] > WORD].append(rates)
    assert next(lines, None) is None
    print("arithmetic", dict(stats))
    return samples


def prices(rates):
    return tuple(50*(ceil(max(column)/50)+1) for column in zip(*rates))


def main():
    source = Path(__file__).with_suffix(".c")
    compiler = ["clang", "-std=c11", "-O3", "-Wall", "-Wextra", "-Werror"]
    rng = Random(24702)
    with TemporaryDirectory() as temp:
        exe = str(Path(temp)/"pilot")
        run([*compiler, str(source), "-o", exe], check=True)
        seen = set()
        panels = []
        for held in (False, True):
            cases = panel(exe, held, rng.randrange(FIXED))
            for *_, primes in cases:
                assert seen.isdisjoint(primes)
                seen.update(primes)
            samples = benchmark(exe, cases)
            panels.append(samples)
            for wide, rates in samples.items():
                print("held, wide, old/new/extra ns", held, wide,
                      [tuple(round(t, 2) for t in row) for row in rates])
                if not held:
                    print("frozen", prices(rates))
                    continue
                calibration = panels[0][wide]
                accepted = tuple(max(col) <= cap for col, cap in zip(zip(*rates), prices(calibration)))
                print("pass", accepted, "envelope", prices(calibration+rates))
        assert len(seen) == 16*1024
        benchmark(exe, list(controls()))
    direct.benchmark(2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
