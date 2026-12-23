"""Compare new cofactor-screen acquisition rates at the observed sieve speed."""
import json
from pathlib import Path
from math import ceil, exp, isclose, log, log10, log1p
from statistics import fmean
import sys

HERE = Path(__file__).resolve().parent
CF = HERE.parents[1]
sys.path.insert(0, str(CF))
from yield_model import require, sieve, lcm_to
from rank_public_effort import GAMMA


def read(path):
    return json.loads(path.read_bytes())


def gcd_budget(n, arithmetic, budget):
    """Longest GCD per job fitting an average time budget on two machines."""
    if arithmetic > budget:
        return None
    # Each stage processes one job at a time. The bottleneck determines
    # whether the final GCD or the initial GPU calculation is exposed.
    gcd = min(n*(budget-arithmetic), budget-arithmetic/n)
    finished = 0
    for i in range(1, n+1):
        finished = max(i*arithmetic, finished) + gcd
    require(isclose(finished, n*budget), "pipeline budget mismatch")
    return gcd


def ideal_pairing(grid, square, baseline_rate):
    """Reprice the earlier two-orders-per-item bound with free GCDs."""
    limits = read(CF/"p1-limits/ceiling.json")
    require(limits["targets"] == grid["targets"] and
            len(grid["rows"]) == len(limits["rows"]) == 123, "grid changed")
    choices = []
    for row, bounds in zip(grid["rows"], limits["rows"]):
        require((row["b1"],row["b2"]) == (bounds["b1"],bounds["b2"]), "bounds differ")
        # Grant every product the same cost as a square, and every parent
        # the minimum arithmetic count. Ignore setup, transfer and proof.
        seconds = (bounds["min_steps"]+bounds["min_products"])*square
        rate = row["expected"]/(len(grid["targets"])*seconds)
        choices.append(dict(b1=row["b1"], b2=row["b2"], seconds_per_parent=seconds,
                            seconds_per_expected_screen=1/rate, vs_next_band=rate/baseline_rate))
    return max(choices, key=lambda r: r["vs_next_band"])


def evaluate():
    current = read(HERE/"audit.json")
    forecast = read(HERE.parent/"b73/marginal.json")
    actual, following = forecast["rows"][1:3]
    require(forecast["prior"] == current["previous_sha256"] and current["upper"] == 1<<74
            and current["hits"] == [] and actual["positions"] == current["totals"]["positions"]
            and following["low_bit"] == 74 and following["high_bit"] == 75,
            "changed search boundary")
    speed = actual["positions"]/current["totals"]["wall"]
    seconds = following["positions"]/speed
    probability = following["modeled_factor_probability"]
    rate = probability/seconds

    history = read(CF/"p1-records/audit.json")["primenet"]
    grid = read(CF/"yields.json")
    tables = read(CF/"p1-pairs/plans.json")
    t4 = read(CF.parent/"broad-screen/cuda/summary.json")
    trials = [r for r in t4["trials"] if r["plan"] == t4["fastest"]]
    square = fmean(t["checked_ms"] for t in trials)/1000
    targets = history["targets"]
    n = len(targets)
    bits = history["target_tf_bits"]
    require(n==11 and bits==76 and targets==grid["targets"]==tables["targets"]
            and max(targets)<=min(t["max_exp"] for t in trials)
            and history["target_known_factors"]==history["target_recorded_pm1"]==0,
            "invalid parent or transform")
    # Match the rough-number sensitivity in b73. Ignore correlations
    # between a factor and its complement and unreported P-1 work.
    one_in = fmean(targets)*exp(-GAMMA)/bits
    band_one_in = following["illustrative_cofactor_one_in"]
    schedules = []
    for trial in tables["ranges"]:
        b1, b2 = trial["b1"], trial["b2"]
        row, = [r for r in grid["rows"] if (r["b1"], r["b2"]) == (b1,b2)]
        plan = trial["plans"]["48"]
        e = lcm_to(sieve(b1), b1)
        lengths = [(2*p*e).bit_length()-1 for p in targets]
        require(lengths == trial["stage_one_squares"] and len(set(lengths))==1,
                "unequal arithmetic times")
        # For a single factor with q-1 dividing 2pEr, r <= B2, even
        # the largest possible q leaves a cofactor above the threshold.
        max_bits = (2*max(targets)*e*b2+1).bit_length()
        min_digits = int((min(targets)-1-max_bits)*log10(2))+1
        require(min_digits >= 100_000_000, "cofactor may be too small")
        squares = lengths[0]+plan["setup_squares"]
        products = plan["total_operations"]-plan["setup_squares"]
        require(products == plan["setup_products"]+plan["advances"]+plan["differences"]-1,
                "unexpected operation counts")
        factor_chance = row["expected"]/n
        # One new factor suffices to investigate a parent. Its underlying
        # residue has already been published. Price only reaching that point.
        budget = factor_chance/rate
        raw = square*(squares+products*grid["product_seconds"]/grid["square_seconds"])
        gcd = grid["gcd_seconds"]
        elapsed = max(n*raw+gcd, raw+n*gcd)
        relative = n*budget/elapsed
        sensitivity = []
        for multiplier in (1,1.5,2):
            arithmetic = square*(squares+products*multiplier)
            sensitivity.append(dict(product_to_square=multiplier, arithmetic_s=arithmetic,
                                    remaining_serial_s=budget-arithmetic,
                                    max_overlapped_gcd_s=gcd_budget(n, arithmetic, budget)))
        schedules.append(dict(b1=b1,b2=b2,slots=48,squares=squares,products=products,
                              estimated_factor_probability=factor_chance,
                              max_single_smooth_factor_bits=max_bits, min_cofactor_digits=min_digits,
                              break_even_seconds_per_parent=budget,
                              arithmetic_with_mac_ratio=raw,
                              allowable_overhead_s=budget-raw,
                              max_overlapped_gcd_s=gcd_budget(n, raw, budget),
                              overlapped_batch_seconds=elapsed,
                              modeled_probability_any_factor=row["probability_any"],
                              seconds_per_expected_screen=elapsed/row["expected"],
                              relative_screen_rate=relative,
                              illustrative_expected_prime_cofactors=row["expected"]/one_in,
                              illustrative_relative_prime_rate=relative*band_one_in/one_in,
                              sensitivity=sensitivity))
    # At that density, one year at even odds requires a much larger pool.
    required = ceil(log(0.5)/log1p(-1/one_in))
    return dict(measured_paired_positions_per_second=speed, next_trial_bits=[74,75],
                seconds_if_rate_holds=seconds, estimated_factor_probability=probability,
                next_band_seconds_per_expected_screen=1/rate,
                next_band_illustrative_cofactor_one_in=band_one_in,
                t4_checked_square_proxy=square, mac_gcd_seconds=grid["gcd_seconds"],
                parents=n, illustrative_cofactor_one_in=one_in,
                illustrative_screens_for_half=required,
                illustrative_seconds_per_screen_for_half_in_year=365*86400/required,
                ideal_pairing_with_free_gcd=ideal_pairing(grid, square, rate),
                schedules=schedules)


if __name__=="__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: next_cost.py [--record]")
    result=evaluate()
    file=HERE/"next_cost.json"
    if sys.argv[1:]==["--record"]:
        with file.open("x") as f:
            json.dump(result,f,indent=2)
    require(result==read(file),"cost replay changed")
    print(json.dumps(result,indent=2))
