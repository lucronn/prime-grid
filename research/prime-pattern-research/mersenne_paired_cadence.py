"""Align a power-11 PRP proof to ordinary power-10 check intervals."""

from collections import Counter
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import localcontext
from itertools import pairwise, product
from math import ceil, gcd
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

import gmpy2 as g

import prime_norm_window_wheel_quarticproofsplit as split
from mersenne_checkpoint_replay import verify
from mersenne_endpoint_units import audit_records
from mersenne_proof_power import captured_points, proof_from_points, proof_points


exchange = split.exchange
trial = exchange.crossover
ORIGINAL = split.Inputs(
    rates=(.007261895029052734, .00879430821098111), fold=.01100031256676,
    fixed=43996808.67612944, slot=99.420782430025, floor=.5000875716605632,
    hazard=.5083808780616047, old_gpu=4320013656028.7666, short=727_173,
    pure_gpu=6606294173415.154, min_exponent=332_237_683,
)
PADDED = replace(ORIGINAL, size=1_457_931, pure_size=2_070_315,
                 hazard=.5154651787893072, old_gpu=4399786011799.402,
                 pure_gpu=6698191459443.774)
FIRST = 340_000
TOTAL = 590_824
JOINED = 20_546_358_661_785_510
BLOCK = trial.SPACING


def pairs(p):
    """Check the closed carry formula against independently sorted subset sums."""
    parents = [0] + proof_points(p, 10)
    children = proof_points(p, 11)
    assert parents[1:] == children[1::2]
    left = (p+2047)//2048
    excess = 2048*left-p
    for j, (start, end) in enumerate(pairwise(parents), 1):
        carries = (j & -j).bit_length()-1
        right = left-(excess >> (10-carries)).bit_count()
        assert start+left == children[2*j-2] and start+left+right == end
        yield left, right


def positions(left, right, block):
    """Sample both halves backwards from the requested points."""
    mid = list(range(1+(left-1) % block, left+1, block))
    tail = list(range(left+1+(right-1) % block, left+right+1, block))
    return [0, *mid, *tail]


def paired(samples, left, right, block, modulus):
    """One accumulator and a descending schedule of two seed insertions."""
    seed, middle, end = samples[0], samples[left], samples[left+right]
    first = 1+(left-1) % block
    second = 1+(right-1) % block
    # At natural alignment, the middle already belongs in the product.
    inserts = [(first, seed)]
    lhs = end
    if second != block:
        inserts.append((second, middle))
        lhs = lhs*middle % modulus
    interior = None
    for step, x in samples.items():
        if step == 0 or step == left+right or (step == left and second != block):
            continue
        interior = x if interior is None else interior*x % modulus
    current = block
    if interior is None:
        # Tiny controls can have no ordinary interior point.
        interior = 1
    lhs = lhs*interior % modulus
    rhs = interior
    for gap, value in sorted(inserts, reverse=True):
        rhs = pow(rhs, 1 << (current-gap), modulus)*value % modulus
        current = gap
    return lhs == pow(rhs, 1 << current, modulus)


def direct(samples, modulus):
    """No accumulator. Recompute each sampled transition from its own predecessor."""
    return all(pow(x, 1 << (b-a), modulus) == y
               for (a, x), (b, y) in pairwise(samples.items()))


def faults():
    stats = Counter()
    for modulus, block, left, right in product((5, 7, 8, 10, 15, 21, 25), (2, 3, 4),
                                                (1, 3, 5, 8), (1, 2, 5, 7)):
        seed = 2 if modulus % 2 else 3
        steps = positions(left, right, block)
        exact = [seed]
        for _ in range(left+right):
            exact.append(exact[-1]**2 % modulus)
        clean = {i: exact[i] for i in steps}
        assert paired(clean, left, right, block, modulus) and direct(clean, modulus)
        stats["layouts"] += 1
        for location in range(1, left+right+1):
            for changed in range(modulus):
                if changed == exact[location]:
                    continue
                stream = exact[:location]+[changed]
                while len(stream) < len(exact):
                    stream.append(stream[-1]**2 % modulus)
                samples = {i: stream[i] for i in steps}
                ok = paired(samples, left, right, block, modulus)
                unit = gcd(stream[-1], modulus) == 1
                visible = samples != clean
                assert (ok and unit) == direct(samples, modulus) == (not visible)
                if stream[left] != exact[left] and stream[-1] == exact[-1]:
                    stats["healed midpoint rejected"] += 1
                if not unit:
                    stats["nonunit masked"] += int(ok)
                stats["changed squares"] += 1
                stats["visible"] += visible
    assert stats["healed midpoint rejected"] and stats["nonunit masked"]
    # Sign at the midpoint heals before the old grid. A second sign can cancel it.
    clean = {i: pow(3, 1 << i, 17) for i in positions(5, 5, 3)}
    old = {i: pow(3, 1 << i, 17) for i in (0, 1, 4, 7, 10)}
    clean[5] = -clean[5] % 17
    assert 5 not in old and direct(old, 17) and not paired(clean, 5, 5, 3, 17)
    clean[10] = -clean[10] % 17
    assert paired(clean, 5, 5, 3, 17) and not direct(clean, 17)
    print("Fault controls", dict(stats))


def proofs():
    with TemporaryDirectory(prefix="paired-points-") as folder:
        for p in (8191, 11213):
            modulus = (g.mpz(1) << p)-1
            state = g.mpz(3)
            saved = {}
            start = 0
            for left, right in pairs(p):
                samples = {0: state}
                previous = 0
                for step in positions(left, right, 3)[1:]:
                    for _ in range(previous, step):
                        state = state*state % modulus
                    samples[step] = state
                    previous = step
                assert paired(samples, left, right, 3, modulus)
                saved[start+left] = samples[left]
                start += left+right
                saved[start] = state
            assert start == p and saved == captured_points(p, 11)
            payload = proof_from_points(p, 11, saved)
            file = Path(folder)/f"{p}.proof"
            file.write_bytes(payload)
            report = verify(file, p)
            assert report["proof_verified"] and report["proof_power"] == 11
            assert report["base3_fermat_test_passed"] == (p == 11213)
            assert audit_records(p, 11, payload, saved) == (True, 0)
            print("Verified", p, len(saved), len(payload), report["sha256"])


def costs(left, right, block):
    """Main-stream squares are common. Count products including both sides."""
    ordinary = (left+right-1)//block+1
    nested = (left-1)//block+(right-1)//block+2+int(right % block != 0)
    assert 0 <= nested-ordinary <= 2
    return ordinary, nested


def arithmetic(p, square, update):
    counts = Counter(pairs(p))
    extra = Counter()
    results = [0., 0.]
    best = [set(), set()]
    for (left, right), count in counts.items():
        base, paired_cost = costs(left, right, BLOCK)
        extra[paired_cost-base] += count
        if min(left, right) < BLOCK:
            raise ValueError("this price assumes long intervals")
        limit = ceil(BLOCK+paired_cost*update/square)
        assert limit < min(left, right)
        for arm in (0, 1):
            price, chosen = min((b*square+costs(left, right, b)[arm]*update, b)
                                for b in range(1, limit+1))
            results[arm] += count*price
            best[arm].add(chosen)
    print("Geometry", p, sorted(counts.items()), "extra products", dict(extra))
    print("Best ms per parent and spacings", [t/1024 for t in results], *best)
    if p == trial.EXPONENT:
        assert extra == {1: 1024}
        for left, right in counts:
            assert min(b+1.5*costs(left, right, b)[1] for b in range(1, 1514)) == 1512.5


def calibration():
    path = exchange.eleven.RACE/"cuda-389151821-crossover/report.json"
    assert exchange.eleven.digest(path) == trial.REPORT_SHA256
    with redirect_stdout(None):
        data = trial.verify_crossover(exchange.loads(path.read_bytes()))
    starts, blocks, _, reads, checks = data
    load, _, copy = starts[0]
    square = mean(row[0] for row in blocks[0])/BLOCK
    updates = [row[1] for row in blocks[0] if row[1]]
    fee = (load+copy+reads[0]+2*max(updates))/1000
    print("Load, copy, read, checks ms", load, copy, reads[0], checks[0])
    print("Square, mean and max update ms, stress seconds", square, mean(updates), max(updates), fee)
    parent = trial.totals(data, 0, projected=True)/1000
    assert abs(parent*1024/trial.EXPONENT-ORIGINAL.rates[1]) < 1e-14
    print("Retry threshold per original span and per job", (12-fee)/(parent+fee+1),
          (12-fee)/(parent+fee+1)*1024)
    for p in (trial.EXPONENT, exchange.lane.EXPONENT, *split.caps):
        arithmetic(p, square, mean(updates))
    for delta in (-1, 0, 1, 2, 1023, 1024, 1025, 2047):
        assert sum(a+b for a, b in pairs((trial.EXPONENT//2048)*2048+delta)) == (
            trial.EXPONENT//2048)*2048+delta
    return fee


def calendar(params, fee, restricted):
    """Solve for an integer number of short power-11 upgrades at the CPU kink."""
    gpu, replay, drain = split.jobs(params, (10, 11), split.SLOW, fee)
    short, long = split.caps
    rate = params.rates[0]
    gpu_delta = split.native(short, 11, rate, 12)-split.native(short, 10, rate, 12)
    released = split.replay(short, 10, split.SLOW)-split.replay(short, 11, split.SLOW)
    scan1, scan2 = split.service(True, JOINED, 2)
    early = FIRST*split.steps.SIZES[2]*params.fold
    late = (TOTAL-FIRST)*split.steps.SIZES[3]*params.fold
    fixed = params.fixed+TOTAL*params.slot+exchange.RESERVE
    available = gpu+drain
    if restricted:
        old_native = (params.short*exchange.stock_cost(short, rate)
                      +(params.size-params.short)*exchange.stock_cost(long, params.rates[1]))
        available = (params.old_gpu-old_native)/1.01
    deficit = replay+scan1+max(0., scan2-early)-available
    slope = released+(0 if restricted else gpu_delta)
    assert 0 < gpu_delta < slope
    crossing = min(params.short, max(0, ceil(deficit/slope)))

    def finish(n):
        spare = available-replay+n*slope
        wait1 = max(0., scan1-spare)
        wait2 = max(0., scan1+scan2-spare-wait1-early)
        assert abs(wait1+wait2-max(0., deficit-n*slope)) < .005
        elapsed = gpu+drain+n*gpu_delta+wait1+early+wait2+late+fixed
        return elapsed/split.YEAR, n, (spare-scan1)/split.YEAR

    if not restricted:
        reference = split.calendar(params, (10, 11), FIRST, TOTAL, JOINED, split.SLOW, 2, fee)
        assert abs(reference[0]-finish(0)[0]) < 1e-8
    best = min(finish(n) for n in {0, max(0, crossing-1), crossing, 125_000})
    print("Size, main only, surcharge, unadjusted, best, at 125k",
          params.size, restricted, fee, finish(0)[0], best, finish(125_000)[0])
    return best[0]


def main():
    faults()
    fee = calibration()
    for params in (ORIGINAL, PADDED):
        scale = split.D(1) if params == ORIGINAL else split.D(".99")
        hazard = params.hazard if params == ORIGINAL else params.hazard*.9899999977819928/.99
        scores = split.scores(FIRST, TOTAL, hazard, scale)
        print("Probability floor, scores", params.floor, scores)
        assert min(scores) >= params.floor
        for restricted in (False, True):
            old = calendar(params, 12, restricted)
            new = calendar(params, fee, restricted)
            print("Saving years, fraction, speedup", old-new, 1-new/old, old/new)
            assert new < old
    proofs()


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        main()
