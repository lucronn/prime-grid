"""Check a second screening stage on late flags of the paired-span search."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import product
from math import comb

from flint import ctx

from gfn_discovery_pair_price import (
    CASES, POWER, RISK_EXPONENT, SLOTS, YEAR, blocks, exponent, inventory,
    original_target, parameters, price,
)
from gfn_discovery_signed_middle_price import FEES


DIRECT = 32
BUFFER = 41-DIRECT
RETRIES = 20
SECONDS = 2_400_000
OUTCOMES = ("negative", "positive", "inconclusive")


def promote(index, fresh, slots=SLOTS):
    """One-based position among all flagged primaries, including quarantines."""
    if not 1 <= index <= slots+1:
        raise ValueError("flag pool exhausted")
    if index <= DIRECT:
        return True
    for _ in range(2):
        if fresh() != "negative":
            return True
    return False


def repeat(outcomes):
    """Stop on retry exhaustion. A final decision includes three matching copies."""
    tickets = 0
    for i in range(318):
        failures = 0
        while True:
            result = next(outcomes)
            if result != "retry":
                if i == 317:
                    assert result in OUTCOMES
                    return result
                assert result == "pass"
                break
            failures += 1
            if failures == 9 or tickets == RETRIES:
                return "inconclusive"
            tickets += 1


def exercise():
    # All small lists with up to four later flags. On the real schedule the
    # first 32 decisions are direct even if the proposed reruns would fail.
    for i in range(1, DIRECT+1):
        assert promote(i, None)
    checked = 0
    for count in range(1, 5):
        for outcomes in product(OUTCOMES, repeat=2*count):
            decisions = []
            for position in range(count):
                pair = outcomes[2*position:2*position+2]
                runs = iter(pair)
                decisions.append(promote(DIRECT+position+1, runs.__next__))
                assert len(list(runs)) == int(pair[0] != "negative")
            assert decisions == [any(v != "negative" for v in outcomes[i:i+2])
                                 for i in range(0, len(outcomes), 2)]
            checked += 1

    # A true positive can be last even after filling all nine composite slots.
    flags = 0
    for i in range(1, SLOTS+1):
        result = "inconclusive" if i <= 41 else "negative"
        flags += promote(i, lambda: result)
    assert flags == 41
    assert promote(SLOTS+1, iter(("negative", "positive")).__next__)
    assert not promote(SLOTS+1, lambda: "negative")
    try:
        promote(SLOTS+2, None)
    except ValueError:
        pass
    else:
        raise AssertionError("allowed excess flag")

    prefix = (["retry"]*8+["pass"])*2
    last = ["pass"]*314+["negative"]
    for extra in (3, 4, 5):
        stream = prefix+["retry"]*extra+["pass"]+last
        assert repeat(iter(stream)) == ("negative" if extra <= 4 else "inconclusive")
    assert repeat(iter(["retry"]*9)) == "inconclusive"
    assert repeat(iter(["pass"]*317+["retry"]*8+["positive"])) == "positive"
    assert repeat(iter(["pass"]*317+["retry"]*9)) == "inconclusive"
    print("Late histories, direct, buffer", checked, DIRECT, BUFFER)


def seconds_bound():
    # Use the original S rate on all full spans and pay all terminal calls.
    # Fixed primary fees already include the first three terminal copies.
    overhead_years = (FEES[0]+RETRIES*FEES[1])/YEAR
    case = blocks.parity.Budget(D(1), 1, RETRIES, D(0), overhead_years, D(0))
    premium = blocks.parity.PREMIUM
    slow = D("1.05")
    arithmetic = 318*2**20*max(blocks.RATES)
    costs = blocks.bill(case, (arithmetic, arithmetic), (0, 0), slowdown=slow)
    total = max(costs)*YEAR+RETRIES*premium*3*D("23.362664")
    assert total < SECONDS
    print("Upper replay price under slow rates and paid cap in seconds", round(total, 6), SECONDS)


def risk_bound(late):
    hazards = []
    for severity in (1, 2):
        u, q, _, _ = parameters(severity, D("1.05"))
        attempts = 318+RETRIES
        denial = (-exponent(attempts*u, RETRIES+1)).exp()
        exact = sum(comb(attempts, i)*u**i*(1-u)**(attempts-i)
                    for i in range(RETRIES+1, attempts+1))
        assert exact <= denial
        hazard = attempts*q+318*u**8+denial
        print("Law, attempt overload, quarantine, retry overflow, total",
              severity, *(float(x) for x in (attempts*q, 318*u**8, denial, hazard)))
        hazards.append(hazard)
    b = max(hazards)
    upper = exponent(2*late*b, BUFFER+1)
    # Compare the exponential bound with the independent dominating labels.
    exact = sum(comb(late, i)*(2*b)**i*(1-2*b)**(late-i)
                for i in range(BUFFER+1, late+1))
    assert exact <= (-upper).exp() and upper >= RISK_EXPONENT
    loss = b*b+(-D(RISK_EXPONENT)).exp()
    print("Exponent, two negatives on target, total extra debit", round(upper, 8),
          float(b*b), float(loss))
    return loss


def comparison(keys, factor, slots, densities):
    late = slots+1-DIRECT
    loss = risk_bound(late)
    old = 2*(slots-41)*POWER/YEAR
    new = D(2*late*SECONDS+86400)/YEAR
    assert promote(slots+1, iter(("negative", "positive")).__next__, slots)
    print("Incident factor, slots, direct extra years, replacement years, difference",
          factor, slots, *(round(x, 9) for x in (old, new, old-new)))
    for density in densities:
        target = original_target(density)
        result, delta = price(keys, density, factor, slots=slots)
        assert result.score-loss >= target
        saved = [x+old-new for x in delta]
        assert min(saved) > 0
        print("Density, after debit, excess, saved normal and slow primary",
              density, round(result.score-loss, 16), float(result.score-loss-target),
              *(round(x, 9) for x in saved[::2]))
    # Both schedules retain the same ordinary replays, so slower replay costs cancel.
    assert 2*BUFFER+2*DIRECT+82 == 164


def main():
    exercise()
    seconds_bound()
    with redirect_stdout(None):
        keys = inventory()[-1]
    comparison(keys, D(1), SLOTS, CASES)
    # Additional stress using the first feasible reserves from the direct study.
    comparison(keys, D("1.05"), SLOTS, (D(1), D(".99")))
    comparison(keys, D("1.05"), 166, (D(".95"),))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        main()
