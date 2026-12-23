"""CPU controls for checking at exact PRP proof points and locating a bad interval."""

from collections import Counter, deque
from dataclasses import dataclass
import json
from math import ceil, exp, gcd, log
from pathlib import Path
import tempfile

from mersenne_checkpoint_replay import decode, encode, g, verify
from mersenne_proof_power import (
    DAY, EXPONENT, NATIVE_PROOFS, SHORT, proof_from_points, proof_points, service,
)


@dataclass(frozen=True)
class Sample:
    step: int
    x: int
    before: int


def samples(seed, modulus, length, block, bad_step=None, multiplier=1):
    """First gap in [1, block]. Each later gap is a full block."""
    if min(length, block) < 1:
        raise ValueError("empty interval or block")
    x = seed
    product = 1
    for step in range(1, length + 1):
        x = x*x % modulus
        if step == bad_step:
            x = x*multiplier % modulus
        if (length - step) % block == 0:
            yield Sample(step, x, product)
            product = product*x % modulus


def passes(seed, modulus, block, sample):
    """Check a prefix from the trusted seed, even if the first gap is short."""
    first = (sample.step - 1) % block + 1
    if sample.step == first:
        return sample.before == 1 and sample.x == pow(seed, 1 << first, modulus)
    check = pow(sample.before, 1 << (block - first), modulus)
    check = pow(check*seed % modulus, 1 << first, modulus)
    return check == sample.before*sample.x % modulus


def locate(seed, modulus, block, provisional):
    """Use only after the last sample failed. Assumes a single main-stream unit fault."""
    good = Sample(0, seed, 1)
    lower, upper = 0, len(provisional)
    probes = 0
    while lower < upper:
        mid = (lower + upper) // 2
        point = provisional[mid]
        probes += 1
        if passes(seed, modulus, block, point):
            good = point
            lower = mid + 1
        else:
            upper = mid
    return good, probes


def segment(seed, modulus, length, block):
    last, = deque(samples(seed, modulus, length, block), maxlen=1)
    assert last.step == length and passes(seed, modulus, block, last)
    return last.x


def controls(check_segment=segment):
    """Rebase at every required point. Reload the middle endpoint through the native codec."""
    with tempfile.TemporaryDirectory() as folder:
        for p, cases in NATIVE_PROOFS.items():
            modulus = (g.mpz(1) << p) - 1
            for k, fingerprint in cases.items():
                block = 7 if k == 7 else 3
                points = proof_points(p, k)
                saved = {}
                start, seed = 0, g.mpz(3)
                for end in points:
                    x = check_segment(seed, modulus, end - start, block)
                    if end == points[len(points)//2 - 1]:
                        checkpoint = Path(folder) / "point"
                        checkpoint.write_bytes(encode(x.to_bytes((p+7)//8, "big"), p))
                        x = g.mpz.from_bytes(decode(checkpoint.read_bytes(), p), "big")
                    saved[end] = x
                    start, seed = end, x
                proof = Path(folder) / f"{p}-{k}.proof"
                proof.write_bytes(proof_from_points(p, k, saved))
                result = verify(proof, p)
                assert result["proof_verified"] and result["sha256"] == fingerprint
                assert result["base3_fermat_test_passed"] == (p == 9689)
                print("matched stock proof", p, k, len(points), fingerprint, flush=True)


def fault_trials():
    # Exhaust every fault position and every possible sampled prefix in these small runs.
    stats = Counter()
    for modulus in (127, 2047):
        for block in (1, 2, 3, 4, 7):
            for length in range(1, 27):
                normal = list(samples(3, modulus, length, block))
                for item in normal:
                    assert passes(3, modulus, block, item)
                    assert item.x == pow(3, 1 << item.step, modulus)
                    stats["clean prefixes"] += 1
                for step in range(1, length + 1):
                    for factor in (-1, 2, 5):
                        assert gcd(factor, modulus) == 1
                        trial = list(samples(3, modulus, length, block, step, factor))
                        verdicts = [passes(3, modulus, block, s) for s in trial]
                        first_bad = next((i for i, pair in enumerate(zip(normal, trial))
                                          if pair[0].x != pair[1].x), len(trial))
                        assert verdicts == [i < first_bad for i in range(len(trial))]
                        if verdicts[-1]:
                            assert normal == trial
                            stats["healed before sampling"] += 1
                            continue
                        if trial[-1].x == normal[-1].x:
                            stats["detected despite healed endpoint"] += 1
                        else:
                            stats["detected wrong endpoint"] += 1
                        provisional = trial[:-1][3::4]
                        good, probes = locate(3, modulus, block, provisional)
                        assert probes <= len(provisional).bit_length()
                        assert 0 < step - good.step <= 4*block
                        assert good.x == pow(3, 1 << good.step, modulus)
                        assert segment(good.x, modulus, length-good.step, block) == normal[-1].x
    print("unit trials", dict(stats))

    # An off-grid sign error heals before the next sample, but spoils the stored proof value.
    damaged = list(samples(3, 127, 8, 4, 3, -1))
    assert damaged == list(samples(3, 127, 8, 4))
    point = list(samples(3, 127, 3, 4, 3, -1))[-1]
    assert not passes(3, 127, 4, point)
    # Cancellation can fail for nonunits. A final unit check rejects this example.
    modulus = 2047
    factor = 23*pow(23, -1, 89)
    bad = list(samples(3, modulus, 12, 4, 4, factor))
    assert [passes(3, modulus, 4, item) for item in bad] == [False, True, True]
    assert gcd(bad[-1].x, modulus) == 23
    assert bad[-1].x != pow(3, 1 << 12, modulus)
    print("off-grid sign error and nonunit counterexample reproduced")
    # An intact pair transplanted from the same phase also passes at the wrong step.
    first, _, _, fourth, _ = samples(3, 31, 9, 2)
    stale = Sample(fourth.step, first.x, first.before)
    assert first.x != fourth.x and passes(3, 31, 2, stale)
    print("stale pair passed at wrong step", first.step, fourth.step)


def recovery_trials():
    """Exercise every rollback window of a real power-10 interval with tiny residues."""
    length = proof_points(EXPONENT, 10)[0]
    block = 512
    modulus = 8191
    normal = list(samples(3, modulus, length, block))
    provisional = normal[:-1][3::4]
    worst = Counter()
    # A factor of two on a prime modulus cannot disappear under repeated squaring here.
    expected_redo = 0
    for index in range(len(provisional) + 1):
        previous = provisional[index-1].step if index else 0
        step = provisional[index].step if index < len(provisional) else length
        trial = list(samples(3, modulus, length, block, step, 2))
        assert not passes(3, modulus, block, trial[-1])
        good, probes = locate(3, modulus, block, trial[:-1][3::4])
        assert good.step == previous and good.x == pow(3, 1 << previous, modulus)
        assert segment(good.x, modulus, length-good.step, block) == normal[-1].x
        expected_redo += (step - previous)*(length - good.step)
        worst["redo"] = max(worst["redo"], length-good.step)
        worst["gap"] = max(worst["gap"], step-good.step)
        worst["probes"] = max(worst["probes"], probes)
    assert worst["gap"] <= 4*block and worst["probes"] <= len(provisional).bit_length()
    print("full-length miniature", length, "windows", len(provisional)+1, dict(worst),
          "mean replay", expected_redo/length)


def periodic(block, interval):
    """From a fresh base-3 seed, count the first short gap and last partial check."""
    assert interval % block == 0
    skip = (-EXPONENT) % block
    full, tail = divmod(EXPONENT + skip, interval)
    spans = Counter({interval: full})
    if tail:
        spans[tail] += 1
    spans[interval] -= 1
    spans[interval - skip] += 1
    return spans


def work(spans, block, product_price, rate=0):
    """Full failed intervals retried independently. No salvage, disk, or fault in checks."""
    total = 0
    for length, count in spans.items():
        assert length > block
        units = length + block + product_price*ceil(length/block)
        total += count*units*exp(length*rate)
    return total


def crossover(left, right, price):
    """Bracket the per-main-step fault rate at equal retry-adjusted cost."""
    def difference(rate):
        return work(*left, price, rate) - work(*right, price, rate)

    low, high = 0, 1e-6
    initial = difference(low)
    assert initial*difference(high) < 0
    for _ in range(48):
        mid = (low+high)/2
        if initial*difference(mid) > 0:
            low = mid
        else:
            high = mid
    return (low+high)/2


def compare():
    trial = json.loads((SHORT / "race/broad-screen/cuda/summary.json").read_bytes())["trials"][0]
    assert trial["exponent"] == 337223773 and trial["plan"] == "1:512:9:1K:101"
    checked = trial["checked_ms"]/1000
    k = 10
    points = proof_points(EXPONENT, k)
    aligned = Counter(b-a for a, b in zip([0]+points[:-1], points, strict=True))
    print("power-10 spans", dict(aligned))
    schedules = {
        "configured": (periodic(64, 2048), 64),
        "shorter": (periodic(256, 32768), 256),
        "medium": (periodic(512, 131072), 512),
        "same spacing": (periodic(512, 634*512), 512),
        "aligned": (aligned, 512),
        "PrMers cadence": (periodic(1000, 600000), 1000),
        "PRPLL cadence": (periodic(1000, 1000000), 1000),
    }
    for name, (spans, block) in schedules.items():
        assert sum(n*s for s, n in spans.items()) == EXPONENT
        products = sum(n*ceil(s/block) for s, n in spans.items())
        print(name, "products", products, "checks", spans.total())
    odd = k - ((EXPONENT-1) % (1 << k)).bit_count()
    counts = points[0], 2**k-1-k, odd
    proof, cpu = service(k, counts, 0, checked, 0.7898870832577813)
    print("checked ms", checked*1000, "native proof s", proof, "CPU proof s", cpu)
    for price in (1, 1.5, 2):
        units = {name: work(spans, b, price) for name, (spans, b) in schedules.items()}
        square = EXPONENT*checked/units["configured"]
        print("product price", price, "imputed square ms", square*1000)
        base = units["configured"]*square+proof
        for name, cost in units.items():
            gpu = cost*square+proof
            print(name, "GPU, serial days", round(gpu/DAY, 6), round((gpu+cpu)/DAY, 6),
                  "savings % main, pipelined, serial",
                  round(100*(1-cost/units["configured"]), 5),
                  round(100*(1-max(gpu, cpu)/max(base, cpu)), 5),
                  round(100*(base-gpu)/(base+cpu), 5))
        if price == 1.5:
            print("alignment marginal s", square*(units["aligned"] - units["same spacing"]))
            print("extra s per aligned check to erase gain",
                  square*(units["configured"]-units["aligned"])/len(points))
            for mean in (100_000_000, 10_000_000, 1_000_000):
                costs = {name: work(spans, b, price, 1/mean)
                         for name, (spans, b) in schedules.items()}
                print("mean steps per fault", mean, "main % saved",
                      {name: round(100*(1-cost/costs["configured"]), 4)
                       for name, cost in costs.items()})
            for other in ("configured", "PrMers cadence"):
                rate = crossover(schedules["aligned"], schedules[other], price)
                print("aligned crossover vs", other, "mean steps", 1/rate,
                      "zero-event 95% exposure", -log(0.05)/rate)
    for stride in (4, 16, 64, 128):
        length = max(aligned)
        n = ceil(length/512)
        ends = [length - (n-j)*512 for j in range(stride, n, stride)]
        mean = sum((b-a)*(length-a) for a, b in zip([0]+ends, ends+[length], strict=True))/length
        size = 2*((EXPONENT+7)//8)*len(ends)
        assert all(ceil(s/512) == n for s in aligned)
        print("stride", stride, "pairs", len(ends), "live bytes", size, "write TB",
              size*len(points)/1e12, "max probes", len(ends).bit_length(), "mean replay", mean)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("controls require assertions")
    compare()
    fault_trials()
    controls()
    recovery_trials()
