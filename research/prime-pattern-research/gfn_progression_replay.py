"""Verify shared progression headers, T4 receipt and raw-to-verified cost projections."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
from pathlib import Path
from struct import iter_unpack
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz
import gmpy2 as mp

import gfn_progression_price as prices
import gfn_progression_t4 as trial
import gfn_t4
from mersenne_guarded_replay import RACE
from structure import primes_through


L = 1 << 23
BLOCK = 8192
FIELD = (1 << 31)-1
SMALL = primes_through(BLOCK)[1:]
MASK = (1 << 29)-1
RADIX = 1 << 87
BANDS = prices.BANDS
PILOT = "1b149d30316445f0932c83edc979e0d4"
PILOT_MANIFEST = "88dd58a02d3d74f316dc8f495b5ba5744b6b4ab09c941c38f747a6923523c3b1"
PILOT_WORST = D(".031900472")/(1 << 19)
# Regenerated independently by gfn_progression_transfer.transfer().
TRANSFER = ("TRANSFER 41 143056 6db38a81469650ba", "TRANSFER 42 139258 0301fe4ff034a0a5")


def windows(pilot):
    if not pilot:
        for b in BANDS:
            yield b, 5 << (b-27), 1 << 22
        for i in range(64):
            yield 83, (7 << (83-27))+(i << 22), 1 << 22
        return
    size = 1 << 19
    for b in BANDS:
        first = 1 << (b-25)
        choices = [first, 2*first-size]
        for start in choices if b % 2 else reversed(choices):
            yield b, start, size
    for b in (79, 83):
        yield b, 3 << (b-26), 1 << 22


def gate(start, size):
    """Sieve a single entire interval, independently of the 8192-element GPU rows."""
    live = bytearray([1])*size
    for p in SMALL:
        first = (-pow(2*L, -1, p)-start) % p
        live[first::p] = bytes(1+(size-1-first)//p)
    passing = []
    for j, keep in enumerate(live):
        if keep:
            k = start+j
            if mp.powmod(2, L*k, 2*L*k+1) == 1:
                passing.append(k)
    return sum(live), passing


def fingerprint(words):
    h = 0
    for w in words:
        h = ((h^w)*1099511628211) % (1 << 64)
    return f"{h:016x}"


def limbs(value):
    return value&MASK, (value >> 29)&MASK, value >> 58


def keys(k, left, right):
    q = 2*L*k+1
    xs = [pow(x, L, q)*RADIX % q for x in left]
    ys = [-pow(16*y, -L, q)*RADIX % q for y in right]
    return xs, ys


def audit(b, fixture, left, right):
    k, x = fixture
    q = 2*L*k+1
    masked, passed = gate(1 << (b-25), BLOCK)
    assert k in passed and fmpz(q).is_prime()
    xs, ys = keys(k, left, right)
    digest = fingerprint(w for z in xs+ys for w in limbs(z))
    assert set(xs).isdisjoint(ys)
    assert pow(x, L, q)*RADIX % q == ys[0] and ys.count(ys[0]) == 1
    params = trial.parameters()
    parts = [1, k % 2**21, (k >> 21) % 2**21, k >> 42]
    coeff = [sum(a*t for a, t in zip(params[j:j+4], parts, strict=True)) % FIELD
             for j in range(0, 16, 4)]

    def tag(z):
        a, b, c = limbs(z)
        return (a*coeff[0]+b*coeff[1]+c*coeff[2]+coeff[3]) % FIELD

    counts = Counter(tag(z) for z in ys)
    confirmations = 3*counts[tag(ys[0])]+sum(counts[tag(z)] for z in xs[3:])
    return f"AUDIT {b} {k} {masked} {len(passed)} {fingerprint(passed)} {digest}", confirmations


HOST = r"""
#include <cassert>
#include <cstdio>
#include "gfn_progression.cuh"
using namespace progression;
struct Fixture { W k, low; U high; };
#include "gfn_progression_plan.h"

int main() {
    W k;
    while (std::fread(&k,sizeof(W),1,stdin)==1) {
        Position p(k);
        for (int side=0; side<2; ++side) {
            const Axis& a = host_axes[side];
            Digits cache[1024];
            for (U i=1; i<=a.seeds; ++i)
                cache[i] = p.seed(k,a.code[i],side);
            U first = a.seeds+1;
            for (U end : a.ends) {
                assert(first<=end && end<=1024);
                for (U i=first; i<end; ++i) {
                    assert((a.code[i]&1023)<first && (a.code[i]>>10)<first);
                    cache[i] = p.assemble(a.code[i],cache);
                }
                first = end;
            }
            for (U code : a.output) {
                const Big z = p.assemble(code,cache).value();
                Digits key(side ? p.q-z : z);
                assert(std::fwrite(&key,12,1,stdout)==1);
            }
        }
    }
}
"""


def host():
    left, right = (axis[0] for axis in trial.axes())
    cases = list(trial.fixtures(right[0]))
    positions = [k for k, x in cases]
    for b in (41, 42, *BANDS):
        k = (1 << (b-24))-1
        while not fmpz(2*L*k+1).is_prime():
            k -= 1
        positions.append(k)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/trial.Trial.generated).write_text(trial.header())
        binary = folder/"keys"
        run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined",
             "-fno-sanitize-recover=all", "-I", folder, "-I", gfn_t4.DIR,
             "-x", "c++", "-", "-o", binary], input=HOST, text=True, check=True, timeout=30)
        raw = run([binary], input=b"".join(k.to_bytes(8, "little") for k in positions),
                  capture_output=True, check=True, timeout=15).stdout
    values = iter_unpack("<III", raw)
    for k in positions:
        xs, ys = keys(k, left, right)
        assert all(next(values) == limbs(z) for z in xs+ys)
    assert next(values, None) is None
    for b, case in zip(BANDS, cases, strict=True):
        print(*audit(b, case, left, right))
    print("Host keys checked and SHA256", len(raw)//12, sha256(raw).hexdigest())


def verify(report, pilot):
    lines = iter(report["trial"].splitlines())
    assert not report["trial_stderr"] and next(lines) == "DEVICE Tesla T4 7.5"
    for kernel, threads, shared in (("gate", 256, 17412), ("join", 416, 30080)):
        row = next(lines)
        print(row)
        name, label, *values = row.split()
        size, regs, local, memory, active = map(int, values)
        assert name == "KERNEL" and label == kernel and size == threads
        assert shared <= memory < shared+128 and 0 < regs <= 255 and local >= 0
        registers = size*((regs+7)//8*8)
        assert 0 < active <= min(1024//size, 65536//memory, 65536//registers)

    def seconds(label):
        key, value = next(lines).split()
        time = D(value)
        assert key == label and time.is_finite() and time > 0
        return time

    elapsed = seconds("SETUP")
    left, right = (axis[0] for axis in trial.axes())
    for b, case in zip(BANDS, trial.fixtures(right[0]), strict=True):
        expected, minimum = audit(b, case, left, right)
        prefix, checks, hits = next(lines).rsplit(" ", 2)
        assert prefix == expected and int(checks) >= minimum and hits == "2"
    if not pilot:
        for expected in TRANSFER:
            assert next(lines) == expected
            print(expected)
    samples = []
    masked = joined = checked = actual = 0
    for index, (b, start, size) in enumerate(windows(pilot)):
        hits = set()
        row = next(lines)
        while row.startswith("HIT "):
            k, i, j = map(int, row.split()[1:])
            assert start <= k < start+size and 0 <= i < len(left) and 0 <= j < len(right)
            q = 2*L*k+1
            assert (k, i, j) not in hits and pow(16*left[i]*right[j], L, q) == q-1
            hits.add((k, i, j))
            row = next(lines)
        key, band, first, count, kept, used, confirm, reported, duration = row.split()
        assert key == "WINDOW" and (int(band), int(first), int(count)) == (b, start, size)
        m, n, c, h = map(int, (kept, used, confirm, reported))
        assert 0 <= n <= m <= size and n*len(left)*len(right) >= c >= h == len(hits)
        assert h <= (64 if pilot else 1 << 19)
        if pilot or (index < len(BANDS) and b % 2) or index in (len(BANDS), len(BANDS)+63):
            truth, accepted = gate(start, size)
            assert (m, n) == (truth, len(accepted))
        time = D(duration)
        assert time.is_finite() and time > 0
        elapsed += time
        masked += m
        joined += n
        checked += c
        actual += h
        samples.append((time/size, b, start, size))
    assert elapsed <= seconds("WALL") <= D(str(report["trial_seconds"]))
    assert next(lines) == trial.Trial.success and next(lines, None) is None
    positions = sum(s[3] for s in samples)
    total = sum(s[0]*s[3] for s in samples)
    print("Timed raw, masked, joined, checked, ordinary hits", positions, masked, joined, checked, actual)
    print("Measured seconds, pooled M/s, slowest M/s, window", total, positions/total/10**6,
          1/max(samples)[0]/10**6, max(samples)[1:])
    if not pilot:
        extended = samples[len(BANDS):]
        seconds = sum(s[0]*s[3] for s in extended)
        print("83-bit extended seconds and M/s", seconds, sum(s[3] for s in extended)/seconds/10**6)
    return max(samples)[0]


def replay(attempt):
    runner = gfn_t4.supervisor(trial.Trial)
    folder = runner.latest(RACE/("cuda-"+trial.Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] and not ledger["metered"]
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
        expected = {name: sha256(src.encode()).hexdigest()
                    for name, src in trial.Trial.payload().items()}
    pilot = folder.name == PILOT
    if pilot:
        assert sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest() == PILOT_MANIFEST
    else:
        assert report["source"] == expected
    print("Attempt and SHA256", folder.name, receipt["report_sha256"])
    print("Build, trial, release seconds, metered CU", report["build_seconds"], report["trial_seconds"],
          receipt["released"]-receipt["started"], ledger["metered"])
    worst = verify(report, pilot)
    if pilot:
        assert worst == PILOT_WORST
    worst = max(worst, PILOT_WORST)
    print("Pricing ns per k before premium", worst*10**9)
    for premium in (D("1.25"), D("2.50")):
        print("Cost multiplier over maximum seconds per position", premium)
        seconds = {b: premium*worst for b in BANDS}
        prices.fixed_list(prices.screen_prices(seconds))
        priced = prices.study(seconds)
        for density, values in priced.items():
            reference = prices.plans()[density][0]
            best = min(values.values(), key=lambda x: x.total)
            print("Gate", density, best.bits, best.jobs < values[79].jobs and best.total < D(".99")*reference)
    return worst


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--attempt", help="replay the archived T4 receipt for this attempt")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable all validation checks")
    with localcontext() as ctx:
        ctx.prec = 60
        if args.attempt:
            replay(args.attempt)
        else:
            host()
