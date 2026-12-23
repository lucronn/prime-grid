"""Audit and time five complete 8,192-position host screens on identical windows."""

from argparse import ArgumentParser
from array import array
from contextlib import redirect_stdout
from hashlib import sha256
from io import BytesIO
from math import ceil, gcd, prod
from pathlib import Path
from random import Random
from struct import pack, unpack_from
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import fmpz

import gfn_group_seeds as grouped
import gfn_inverse_gate as gate
from gfn_group_seeds import POWER, RADIX, trial
from gfn_strided_mask import ALL, PRIMES, STEP, STOP, WIDTH, parts


ROOT = Path(__file__).resolve().parent
AXIS_WORDS = 2*(6+1024+4800)
PLAN_BYTES = 4*(AXIS_WORDS+135*17+161)
KNOWN = (
    ("cd8679ac073b45d143e19b1aa0b6a6675cd4b3a6980fb622c7c42334ac118d89",
     "398228590d42c93124ff3354cecdbb6a9438252820976a567461b955267e2d87"),
    ("7ae986d8e341118d4a312fba15c99d090d15b9bd1912a624b9a3c4b5f16deb45",
     "4ab89d343c1d05ca6abdc64bdbe12ecf54db2fd553230dd819a5cfce7df54546"),
    ("51fc04dbec14e9797d82055acbe36325c02b617389ce3b3c4e6b13dcba69c506",
     "600c619c9d2318bd5b284f120cba8241ae3bdee70f9a7202cc8bdd506b780870"),
)
SEEDS_SHA = "3e1ff33648dd53bcc0401626928ad64ad62343fb8f2ed1c7eb2f5e6a39c5a2a5"
FRESH = (
    ("0096f3ae74264ecb7a76e13e70042376c035bea0a9c432cc3ed943700858b243",
     "e5b8cb840c57503fd780bb413eb1c41ebbe65792f870521a16c99017f65de62f"),
    ("251d566c57f6b285777633cebe791074f404d2460a7f936d5722799de2f2d8dd",
     "c176f41481a9bc0b450d43fd408ba798eb2d7fefc342b1e8ed8bc709f586ea4f"),
    ("55fdfb8e6cb4c26eeb49b9d795cf0cfa6f3d179164aaeaf92c2acfb3777dd6de",
     "457ad821fcdee42b9ba58382093c1bfcdc98b331c65293fe0caeab704b02260c"),
)
FRESH_SEEDS_SHA = "ec25849f4b085f11364d76f43c947423703aa7ceb282af759e8300cc694820b1"


def wide_plan(plan):
    """Reuse the singleton subranges and replace the shared residue tables."""
    shared = []
    for i in range(85):
        offset = 4*(AXIS_WORDS+17*i)
        _, count = unpack_from("<2I", plan, offset)
        shared.extend(unpack_from("<5I", plan, offset+8+20*j) for j in range(count))
    shared.sort()
    assert len(shared) == len(set(row[0] for row in shared)) == 254
    assert shared[-1][0] == 1619
    table = array("H", plan[PLAN_BYTES:])
    records, definitions = bytearray(), []
    for i in range(0, 254, 32):
        group = shared[i:i+32]
        product = prod(row[0] for row in group)
        members = []
        for p, start, _, left, right in group:
            cofactor = product//p
            reciprocal = -(-(1 << 112)//p)
            records += pack("<4I2Q", p, start, left, right, reciprocal % (1 << 64), reciprocal >> 64)
            members.append((p, start, cofactor, reciprocal))
            for j in range(p):
                value = ((j << 24)+1)*cofactor % p
                g = pow(value, -1, p) if value else 0
                assert g*value % p == int(bool(value)) and bool(g) == bool(table[start+j])
                table[start+j] = g
        definitions.append((product, members))
    records += bytes(64)
    assert len(records) == 8192 and table.count(0) == 304
    lengths = [p.bit_length() for p, _ in definitions]
    assert lengths == [181, 251, 279, 298, 311, 322, 331, 318]
    print("Group bit lengths and shared table entries", lengths, sum(row[0] for row in shared))
    return table, records, definitions


def setup():
    start = perf_counter()
    import gfn_shift_four  # All arms need the same planner. Measure its lazy import once.
    assert gfn_shift_four.SIZE == 2400
    import_time = perf_counter()-start
    start = perf_counter()
    with redirect_stdout(None):
        x, y = trial.axes()
    axes = array("I", grouped.axis_words(trial.compile_axis(x, False), True)
                 +grouped.axis_words(trial.compile_axis(y, True), False)).tobytes()
    ordinary = perf_counter()-start
    start = perf_counter()
    plan, _, left, right = grouped.schedule()
    grouped_time = perf_counter()-start
    assert plan[:4*AXIS_WORDS] == axes
    start = perf_counter()
    table, records, definitions = wide_plan(plan)
    conversion = perf_counter()-start
    start = perf_counter()
    mask = bytearray()
    for p in PRIMES:
        origin = pow(-STEP, -1, p)
        for i in range(parts(p)):
            mask += pack("<4I", p, (2**32-1)//p, (origin+i*p) | (1 << 13), parts(p)*p)
    assert len(mask) == 2696*16
    params = pack("<16I", *trial.parameters())
    common = perf_counter()-start+import_time
    prices = np.array([ordinary]*2+[grouped_time]*2+[grouped_time+conversion])+common
    print("Setup seconds ordinary, grouped, conversion, common", ordinary, grouped_time, conversion, common)
    payload = plan+table.tobytes()+records+mask+params
    return payload, table, definitions, left, right, prices


def panels(y, replicate):
    rng = Random(20261221545 if replicate else 20261221542)
    widths = (74, 80, 83) if replicate else (73, 79, 84)
    windows, controls = [], bytearray()
    for bits, (digest, key_digest) in zip(widths, FRESH if replicate else KNOWN, strict=True):
        first = WIDTH*rng.randrange((1 << (bits-25))//WIDTH, min(1 << (bits-24), STOP)//WIDTH)
        flags = gate.flat(first, 1, WIDTH)
        passes = []
        for i in map(int, np.flatnonzero(flags)):
            k = first+i
            q = (k << 24)+1
            passed = pow(2, k << 23, q) == 1
            assert passed == bool(fmpz(q).is_prime())  # Observed only on this panel.
            if passed:
                passes.append(k)
        packed = array("Q", passes).tobytes()
        assert sha256(packed).hexdigest() == digest
        k = passes[0]
        q = (k << 24)+1
        root = next(pow(a, k, q) for a in range(2, 256) if pow(a, k << 23, q) == q-1)
        x = root*pow(16*y, -1, q) % q
        controls += pack("<4Q", first, k, x % (1 << 64), x >> 64)
        windows.append((flags, passes, packed, key_digest))
        print("Bits, first, masked, passes", bits, first, int(flags.sum()), len(passes))
    return windows, controls


def wide_control(table, definitions):
    """Select a near-boundary seed outside the canonical interval before timing."""
    _, members = definitions[-1]
    for k in range(1 << 48, (1 << 48)+100000):
        q = 1+(k << 24)
        if gcd(q, ALL) != 1:
            continue
        total = sum(table[start+k % p]*recip for p, start, _, recip in members)
        x = q*((total+2**25-1) >> 25) % RADIX
        if x >= q:
            print("Extra wide control k, x/q", k, x/q)
            return k
    raise AssertionError("no noncanonical seed in control range")


def check_seed(k, x, product, members, table):
    q = (k << 24)+1
    assert 0 < 1000*x < 1002*q and x*product % q == RADIX % q
    # Independent exact quotient via the complementary CRT coefficients.
    numerator = sum((-RADIX*table[start+k % p] % p)*d for p, start, d, _ in members)
    canonical, remainder = divmod(RADIX+q*(numerator % product), product)
    assert remainder == 0 and x % q == canonical == RADIX*pow(product, -1, q) % q
    return x/q


def audit(binary, payload, definitions, table, windows, left, right, replicate):
    extra = wide_control(table, definitions)
    raw = run([binary], input=payload+pack("<Q", extra), stdout=-1, check=True, timeout=45).stdout
    stream = BytesIO(raw)

    def take(size):
        block = stream.read(size)
        assert len(block) == size
        return block

    def number():
        return int.from_bytes(take(12), "little")

    endpoints = sha256()
    ratios = []
    for flags, passes, packed, digest in windows:
        assert take(WIDTH//8) == np.packbits(1-flags, bitorder="little").tobytes()
        assert number() == len(passes) and take(len(packed)) == packed
        keys = sha256()
        for k in passes:
            for product, members in definitions:
                x = number()
                ratios.append(check_seed(k, x, product, members, table))
                if k in (passes[0], passes[-1]):
                    endpoints.update(x.to_bytes(12, "little"))
            if k in (passes[0], passes[-1]):
                keys.update(take(4800*12))
            if k == passes[0]:
                positives, checks_planted = number(), number()
                assert positives >= 2 and checks_planted > positives
        assert keys.hexdigest() == digest
        walked, checks, count = number(), number(), number()
        print("Links, natural checks, hits, planted positives/checks",
              walked, checks, count, positives, checks_planted)
        for _ in range(count):
            k, i, j = number(), number(), number()
            q = (k << 24)+1
            assert k in passes and pow(16*left[i]*right[j], POWER, q) == q-1
    assert endpoints.hexdigest() == (FRESH_SEEDS_SHA if replicate else SEEDS_SHA)
    print("Wide starts, noncanonical, max ratio, endpoint digest",
          len(ratios), sum(r >= 1 for r in ratios), max(ratios), endpoints.hexdigest())
    q = (extra << 24)+1
    for product, members in definitions:
        x, power = number(), number()
        check_seed(extra, x, product, members, table)
        assert power == RADIX*pow(product, -POWER, q) % q
    assert x >= q and not stream.read()


def timing(binary, payload, prices, replicate):
    option = "--replicate" if replicate else "--time"
    raw = run([binary, option], input=payload, stdout=-1, check=True, timeout=45).stdout
    rounds = 6 if replicate else 5
    arms = [0, 3, 4] if replicate else list(range(5))
    times = np.zeros((rounds, 5, 3))
    for line in raw.decode().splitlines():
        trial_id, arm, window, elapsed = line.split()
        at = int(trial_id), int(arm), int(window)
        assert not times[at]
        times[at] = float(elapsed)
    scored = times[:, arms]
    assert (scored > 0).all() and np.count_nonzero(times) == scored.size
    totals = scored.sum(axis=(0, 2))
    print("Arms", arms)
    print("Round totals by arm", scored.sum(axis=2).round(9).tolist())
    print("Window totals by arm", scored.sum(axis=0).round(9).tolist())
    print("Aggregate time by arm", totals.round(9).tolist())
    for base, arm in [(0, arm) for arm in arms[1:]]+[(3, 4)]:
        a, b = times[:, base], times[:, arm]
        savings = 1-b.sum()/a.sum()
        windows = 1-b.sum(axis=0)/a.sum(axis=0)
        wins = int((b.sum(axis=1) < a.sum(axis=1)).sum())
        omitted = 1-(b.sum()-b.sum(axis=1))/(a.sum()-a.sum(axis=1))
        threshold = .02 if base == 3 else .0665
        gate_ok = savings > threshold and min(windows) > 0 and wins >= rounds-1
        if replicate:
            gate_ok = gate_ok and min(omitted) > threshold
        print("Pair, saving, speedup, window savings, wins, clears",
              (base, arm), savings, a.sum()/b.sum(), windows.tolist(), wins, gate_ok)
        print("Omit-one range", float(min(omitted)), float(max(omitted)))
        if savings > 0:
            overhead = max(prices[arm]-prices[base], 0)
            print("Full windows to amortize setup, slower-campaign sensitivity (%)",
                  ceil(a.size*overhead/(a.sum()-b.sum())), 100*1894.998723792*savings/125907.976)


def study(folder, replicate):
    payload, table, definitions, left, right, prices = setup()
    windows, controls = panels(right[0], replicate)
    payload += controls
    (folder/"reference_euler.h").write_text(gate.reference().replace("__clzll", "__builtin_clzll"))
    compiler = ["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3", "-I", folder,
                ROOT/"gfn_complete_screen.cpp"]
    checker, timer = folder/"audit", folder/"timer"
    run([*compiler, "-fsanitize=undefined", "-fno-sanitize-recover=all", "-o", checker],
        check=True, timeout=30)
    start = perf_counter()
    audit(checker, payload, definitions, table, windows, left, right, replicate)
    print("Audit seconds excluding compile", perf_counter()-start)
    run([*compiler, "-o", timer], check=True, timeout=30)
    timing(timer, payload, prices, replicate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with correctness checks enabled")
    parser = ArgumentParser()
    parser.add_argument("--replicate", action="store_true")
    with TemporaryDirectory() as tmp:
        study(Path(tmp), parser.parse_args().replicate)
