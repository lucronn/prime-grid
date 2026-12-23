"""Paired CPU timings and independent checks for the signed quartic word screen."""

from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory

from flint import fmpz

import prime_norm_window_wheel_quarticeven as even

START = 83_048_202
SIZE = 26*4096
PILOT_SEED = 20261221317
FRESH = (20261221318, 20261221319)


def allowed(v, sign):
    return -239 <= v <= 239 and v not in (-3, -2, -1, 0, 2) and (v+sign) % 3 != 1


def literal(p, first, length):
    # Invert the original quadratic coefficient for this one known modulus.
    hits = []
    for j in range(length):
        x = pow(2, first+j, p)
        square = x*x % p
        for t in (1, -1):
            v = (-(x**4+t*x**3+1)*pow(square, -1, p)+239) % p-239
            sign = -t if j & 1 else t
            if allowed(v, sign):
                assert (x**4+t*x**3+v*square+1) % p == 0
                hits.append((j << 10)+(512 if sign == 1 else 0)+v+239)
    return hits


def controls():
    planted = {}
    # Small prime quartic values can be translated to hit any compatible lane.
    for exponent in (13, 14):
        x = 1 << exponent
        for t in (-1, 1):
            sign = -t if exponent & 1 else t
            for v in range(-239, 240):
                if not allowed(v, sign):
                    continue
                p = x**4+t*x**3+v*x*x+1
                if fmpz(p).is_prime():
                    for lane in range(exponent % 2, 16, 2):
                        first = p-1+exponent-lane
                        code = (lane << 10)+(512 if sign == 1 else 0)+v+239
                        planted[p, first, 16, lane//2 % 2] = code
                    break
    assert len(planted) == 32
    cases = list(planted)
    for boundary in (256*239, 1 << 17, 1 << 26, 1 << 48, 1 << 61):
        for direction in (-1, 1):
            p = boundary+direction
            while not fmpz(p).is_prime():
                p += 2*direction
            if 256*239 < p < 1 << 61:
                cases.append((p, START, 4096, int(direction > 0)))
    return planted, cases


def compare(program, cases, validate=False):
    lines = [" ".join(map(str, case)) for case in cases]
    output = even.read_output(program, lines)
    for case, line in zip(cases, output, strict=True):
        fields = list(map(int, line.split()))
        assert tuple(fields[:4]) == case
        p, first, length, lead = case
        count = fields[4]
        position = 5
        times = [[], []]
        kept = [set(), set()]
        faults = set()
        for arm in (lead, 1-lead, 1-lead, lead):
            duration, retained = fields[position:position+2]
            position += 2
            times[arm].append(duration)
            kept[arm].add(retained)
            if validate and arm:
                faults.add(tuple(fields[position:position+2]))
                position += 2
        assert len(kept[0]) == len(kept[1]) == 1
        if validate:
            assert len(faults) == 1
            hits = fields[position:]
            assert len(hits) == count and hits == literal(p, first, length)
            yield hits, faults.pop()
        else:
            assert position == len(fields)
            yield count, times, [values.pop() for values in kept]


def verify(folder):
    program = even.compile_binary(folder, "word", "-DWORD_VALIDATE",
                                  "-fsanitize=undefined", "-fno-sanitize-recover=all")
    planted, cases = controls()
    total = Counter()
    planted_losses = Counter()
    for case, (hits, losses) in zip(cases, compare(program, cases, True), strict=True):
        if case in planted:
            assert planted[case] in hits
            planted_losses.update(wrong=losses[0], tight=losses[1])
        total.update(hits=len(hits), wrong=losses[0], tight=losses[1])
    assert planted_losses["wrong"] > 0 and planted_losses["tight"] > 0
    print("Checked controls, planted targets, hits, swap and tight losses",
          len(cases), len(planted), total["hits"], total["wrong"], total["tight"])
    print("Planted losses", planted_losses)
    # Retain the hit order through two restarts and independent suffix scans.
    for p in even.reference.SMALL:
        cuts = (0, 4096, 8192, 16384)
        visits = [(p, START+left, right-left, 0) for left, right in zip(cuts, cuts[1:])]
        visits.extend((p, START+left, cuts[-1]-left, 1) for left in cuts[:-1])
        hits = [rows for rows, _ in compare(program, visits, True)]
        for i, suffix in enumerate(hits[3:]):
            joined = [code+((cuts[j]-cuts[i]) << 10) for j in range(i, 3) for code in hits[j]]
            assert joined == suffix
        assert hits[3]
        print("Split and suffix hits", p, [len(row) for row in hits])


def sample():
    rng = Random(PILOT_SEED)
    cases = []
    for bits in (54, 61):
        primes = set()
        while len(primes) < 16:
            p = rng.randrange((1 << (bits-1))+1, 1 << bits, 2)
            if p not in primes and fmpz(p).is_prime():
                cases.append((p, START, SIZE, len(primes) % 2))
                primes.add(p)
    return cases


def summary(pairs):
    old, new = zip(*pairs)
    ratio = sum(new)/sum(old)
    mid = median(b/a for a, b in pairs)
    print("Pairs, wins, cost ratio and median", len(pairs),
          sum(b < a for a, b in pairs), round(ratio, 6), round(mid, 6))
    return ratio, mid


def pilot(folder):
    program = even.compile_binary(folder, "word")
    cases = sample()
    results = list(compare(program, cases))
    pairs = [tuple(map(sum, times)) for _, times, _ in results]
    assert all(min(pair) > 0 for pair in pairs)
    ratio, mid = summary(pairs)
    assert max(ratio, mid) < 1
    for group in (pairs[:16], pairs[16:], pairs[::2], pairs[1::2]):
        assert summary(group)[0] < 1
    observations = len(results)*SIZE
    for arm in range(2):
        times = [value for _, clock, _ in results for value in clock[arm]]
        retained = sum(counts[arm] for _, _, counts in results)
        print("Arm, ns/phase, peak ns, retained fraction", arm,
              round(sum(times)/(2*observations), 6), max(times), round(retained/observations, 7))
    high = max(value for _, times, _ in results for value in times[1])
    rates = [D(i)/10 for i in range(4, 15, 2) if high <= 10000+D(i)*SIZE/10]
    assert rates, "no prespecified price covers the new pilot"
    print("Nominal ns, matched ratio ns", min(rates), round(1.6*ratio, 7))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    with TemporaryDirectory(prefix="quarticword-") as directory:
        verify(Path(directory))
        if not parser.parse_args().verify_only:
            pilot(Path(directory))
