"""Budget for a tenfold gain in modeled prime discoveries per T4-hour."""
import json
from math import ceil, prod
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
root = here.parents[1]

def load(path):
    return json.loads((root/path).read_bytes())

def split(k):
    # Factor only the tiny multipliers of the four observed divisors.
    out = {}
    p = 2
    while p*p <= k:
        if k%p == 0:
            power = 1
            while k%p == 0:
                power *= p
                k //= p
            out[p] = power
        p += 1
    if k > 1:
        out[k] = k
    return out

def evaluate():
    work = load("odds/next/comparison.json")
    detail = work["candidate"]
    schedule = load("next-prefix/prefixes.json")[str(detail["rank"])]
    n = detail["steps"]
    assert schedule["modulus_bits"]-2 == n
    # This is the multiplication-chain bound for the unreduced exponent.
    # It assumes a start at 3, with no separately supplied high powers.
    assert schedule["exponent_head_1024"][0] in "9ABCDEF" and schedule["B"] == detail["B"]
    plan = work["screening"]
    stage = {}
    for c in [load("tf/cuda/summary.json"), *load("tf/next/summary.json")["candidates"]]:
        if "factor" not in c:
            continue
        q = c["factor"]
        k = (q-1) >> 23
        assert (k << 23)+1 == q and pow(c["B"],detail["L"],q) == q-1
        powers = split(k)
        assert prod(powers.values()) == k
        # Prove q prime with a unit of exact order q-1, then check whether
        # the proposed stage-one or stage-two exponent would be a multiple.
        g = next(a for a in range(2,1000) if pow(a,q-1,q) == 1 and
                 all(pow(a,(q-1)//p,q) != 1 for p in set(powers)|{2}))
        extra = [v for v in powers.values() if v > plan["b1"]]
        assert not extra or len(extra)==1 and extra[0] in powers and extra[0]<=plan["b2"]
        stage[str(c.get("rank",0))] = dict(q=q, k=k, prime_powers=list(powers.values()),
                                           generator=g, stage=2 if extra else 1)
    assert len(stage)==4
    report = work["staged"]["comparison"]["mertens"]
    per_step_ms = report["equal_step_break_even_ms"]/10
    # Four array read/write pairs. Excludes twiddles, parity and redundant halo reads.
    volume = 4*2*detail["L"]*6*4
    nominal = 320e9
    target_days = work["mersenne"]["mertens"]["days_per_prime"]/work["tf_one_in"]/10
    assert abs(target_days*10 - (work["staged"]["days_per_tf_survivor"]+
                                  report["extra_hours"]/24)) < 1e-7
    timed = work["timing"]
    # At fixed full-test cost, the rough-number model gives odds proportional to bits.
    equal_bits = work["tf_bits"]*timed["full_days"]/work["staged"]["days_per_tf_survivor"]
    return dict(observed_factor_coverage=stage,
                stage_one_hours=plan["stage_one_steps"]*timed["mixed_ms"]/3_600_000,
                minimum_chain_products=n+1, tf_effective_bits_staged=equal_bits,
                tf_bits_double_vs_staged=ceil(2*equal_bits),
                time_per_tf_survivor_for_10x_days=target_days,
                tenfold_all_steps_ms=per_step_ms, array_bytes_per_step=volume,
                nominal_bandwidth_gb_s=nominal/1e9,
                bandwidth_reference="https://www.nvidia.com/en-us/data-center/tesla-t4/",
                nominal_streaming_ms=volume*1e3/nominal,
                tenfold_logical_bandwidth_tb_s=volume/per_step_ms/1e9,
                tenfold_fraction_of_traffic_at_nominal=nominal*per_step_ms/1e3/volume,
                tenfold_extra_rejection_if_free_before_staging=1-target_days/work["staged"]["days_per_tf_survivor"],
                tenfold_tf_bits_alone_if_free=ceil(work["tf_bits"]*timed["full_days"]/target_days),
                t4_units_per_full_test=timed["full_days"]*24*load("cuda-next/budget.json")["history"][0]["peak_rate"])

if __name__ == "__main__":
    out = evaluate()
    if sys.argv[1:] == ["--record"]:
        with (here/"limits.json").open("x") as f:
            json.dump(out,f,indent=2)
    else:
        assert out == load("odds/next/limits.json")
    print(json.dumps(out,indent=2))
