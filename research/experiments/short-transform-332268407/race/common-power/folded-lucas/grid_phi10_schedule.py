"""Compare the fixed-witness population to the measured portion of the Mersenne census."""

from hashlib import sha256
import json
from math import ceil, exp, expm1, fsum, log, log1p, prod

import numpy as np
from flint import ctx

from grid_census import (CURRENT, DATA, GAMMA, PLAN, STEPS, YEAR, checked_ms,
                         extended_labels, pm1_model, range_data)
from grid_phi10_supply import M, MASK, PHI, SIZE, axes, odd


def population():
    raw = MASK.read_bytes()
    assert sha256(raw).hexdigest() == "ea318612c16e07f0d50f324479e9093d08408c1703ab3f37916bfd199e9f82b4"
    flags = np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little")
    assert not flags[SIZE:].any() and flags.sum() == 4_573_468
    values = axes()
    shifts = sorted((a & -a).bit_length()-1 for a in values)
    assert sum(shifts[:4]) == 4 and sum(shifts[-4:]) == 27
    print("Uniform nonresidue coverage floor", prod(1-1/p for p in sorted(map(odd, values))[:4]))
    # Use independent conservative endpoints for each model input.
    for b in (prod(values[:4]), prod(values[-4:])):
        bits = 4*M*log(b, 2)
        p = 44*exp(GAMMA)/bits
        print("Bits, estimated prime rate, 50% count, chance over the whole supply",
              bits, p, ceil(log(.5)/log1p(-p)), -expm1(flags.sum()*log1p(-p)))
    return ceil(bits), -log1p(-p)


def census():
    numbers, bits, legacy, past_work = range_data()
    labels, depths = extended_labels(numbers, bits, legacy)
    stop = labels.searchsorted(PLAN, side="right")
    assert stop == 727_184 and len(labels) == 2_329_806
    rates = (depths-1)/(GAMMA*labels)
    rough = depths*exp(GAMMA)/labels
    model = DATA/"pm1prob.c"
    assert sha256(model.read_bytes()).hexdigest() == json.loads(
        (DATA/"effort-ranking.json").read_bytes())["pm1_source_sha256"]
    survival = pm1_model(model)
    for p, row in past_work.items():
        i = labels.searchsorted(p)
        s = survival(p, *row)
        assert labels[i] == p and 0 < s <= 1
        rates[i] /= s
        rough[i] /= s
    cost = labels.copy()
    cost[labels.searchsorted(CURRENT)] -= STEPS
    seconds = cost*(checked_ms()["checked_ms"]/1000)
    weights = -np.log1p(-rates)
    assert .23674 < -expm1(-weights[:stop].sum()) < .23675
    assert 54120 < seconds[:stop].sum()/YEAR < 54122
    return seconds, stop, weights, -np.log1p(-rough)


def previous_timings(bits):
    primary = json.loads((PHI/"cuda/summary.json").read_bytes())["methods"]["compressed"]
    replica = json.loads((PHI/"tf/hybrid/summary.json").read_bytes())["modes"]["compressed2"]
    for measurement in (primary, replica):
        mix = measurement["mixed_ms"]
        plain = measurement["plain_ms"]
        # Use the most expensive suffix length under each set of timings.
        cost_ms = max((bits-k)*mix+k*plain for k in (4*M-1, 27*M-1))
        print("Prior T4 sample, maximum weighted ms per step", mix, plain, cost_ms/bits)


def estimates(name, bits, weight, seconds, stop, weights):
    # First reproduce the Mersenne-only crossing for the chosen density model.
    efficiency = weights/seconds
    order = np.argsort(-efficiency)
    count = int(weights[order].cumsum().searchsorted(log(2)))+1
    direct = seconds[order[:count]].sum()/YEAR
    assert fsum(weights[order[:count-1]]) < log(2) <= fsum(weights[order[:count]])
    if name == "census":
        assert count == 2_032_617 and 165_479.11 < direct < 165_479.12
    print(name, "Mersenne-only tests and T4-years", count, direct)

    # A fixed prefix makes the comparison reproducible even when the faster
    # arithmetic would move a few Phi10 tests ahead of some Mersennes.
    prefix = fsum(weights[:stop])
    extra = ceil((log(2)-prefix)/weight)
    assert 0 < extra < 4_573_468
    available = direct*YEAR-seconds[:stop].sum()
    limit = 1000*available/(bits*extra)
    print("Measured-size prefix, odds, extra tests, break-even ms",
          stop, -expm1(-prefix), extra, limit)
    for ms in (5.2, 5.55, 6.0):
        each = bits*ms/1000
        fixed = (seconds[:stop].sum()+extra*each)/YEAR
        print("Fixed prefix ms, T4-years, reduction, tolerable fractional loss of Phi10 hazard",
              ms, fixed, 1-fixed/direct, 1-ms/limit)
        # Allow any archived exponent. If the direct crossing comes first,
        # the existing Mersenne-only schedule is available.
        number = min(count, int(np.count_nonzero(efficiency >= weight/each)))
        selected = order[:number]
        prior = fsum(weights[selected])
        tests = max(0, ceil((log(2)-prior)/weight))
        assert tests <= 4_573_468 and prior+tests*weight >= log(2)
        assert tests == 0 or prior+(tests-1)*weight < log(2)
        years = (seconds[selected].sum()+tests*each)/YEAR
        print("Full census Mersennes, Phi10 tests, T4-years, reduction, one-year seconds/test",
              number, tests, years, 1-years/direct, YEAR/(number+tests))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    bits, weight = population()
    previous_timings(bits)
    seconds, stop, weights, rough = census()
    estimates("census", bits, weight, seconds, stop, weights)
    estimates("Mertens for both", bits, weight, seconds, stop, rough)
