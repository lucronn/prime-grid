"""Estimate extra P-1 coverage from the complete lists of prime orders above B2."""
import collections
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
from rank_public_effort import CURRENT, dickman_rho

source = here.parents[2] / "prime-candidate-shortcut/20261215/pm1prob.c"
rho = dickman_rho(source)
bits = 82
b1 = 2_000_000
previous = 30_000_000
subdivisions = 64


def contribution(log_order):
    """Coefficient of 1/r in the semismoothness estimate, for a single prime r."""
    # Following Prime95's quarter-bit slices, q = 2pk + 1. Given r|k,
    # the model requires k/r to have no prime divisor above B1.
    first = bits + math.log2((1 + 2**0.25)/2) - math.log2(2*CURRENT)
    if first < log_order:
        raise ValueError("order exceeds the first possible multiplier")
    rate = 0.0
    for i in range(2000):
        arg = (first + i/4 - log_order) / math.log2(b1)
        smooth = rho(arg)
        if not smooth:
            return rate
        rate += smooth / (4*bits+i+0.5)
    raise ArithmeticError("Dickman model did not converge")


def price(plan, bins, count, witnesses):
    # rho is nonincreasing, so the two edges bracket the binned estimate.
    low, high = [math.fsum(weight * contribution((bucket+edge)/subdivisions)
                           for bucket, weight in bins.items()) for edge in (0, 1)]
    if not 0 < low <= high:
        raise ValueError("invalid rate interval")
    return dict(**plan, extra_prime_orders=count, harmonic_weight=math.fsum(bins.values()),
                known_extra_order=witnesses, rate=[low, high])


def compare():
    data = subprocess.check_output([here/"orders", "--extra-orders"])
    archive = json.loads((here/"replay.json").read_bytes())
    options = {(row["wheel"], row["scale"], cost["degree"]): cost
               for row in archive["runs"] if row["capacity"] == 96 for cost in row["costs"]}
    plans = []
    for group in data.split(b"plan,")[1:]:
        lines = iter(group.splitlines())
        degree, bound, wheel, scale, square_cost, steps = map(int, next(lines).split(b","))
        if bound == previous:
            selected = options[wheel, scale, degree]
            if not selected["lowest_cost_for_degree"] or options[wheel, scale, 2]["stage2_ops"] != square_cost:
                raise ValueError("historical schedule differs")
            cost = selected["stage2_ops"]
        else:
            if degree != 2 or bound != 32_000_000:
                raise ValueError("unexpected extension")
            cost = square_cost
        plan = dict(degree=degree, bound=bound, wheel=wheel, scale=scale, cost=cost, advances=steps)
        bins = collections.defaultdict(float)
        last = previous
        witness = False
        count = 0
        for line in lines:
            d, r = map(int, line.split(b","))
            if d != degree or r <= last or not r % 2:
                raise ValueError("wrong or repeated order")
            witness |= r == 94_517_317
            count += 1
            bins[math.floor(math.log2(r)*subdivisions)] += 1/r
            last = r
        plans.append(price(plan, bins, count, witness))
    base, fourth, extension = plans
    if not fourth["known_extra_order"] or base["known_extra_order"] or extension["known_extra_order"]:
        raise ValueError("unexpected control coverage")
    for plan in (fourth, extension):
        extra = plan["cost"] - base["cost"]
        gain = [-math.expm1(a-b) for a, b in zip(reversed(base["rate"]), plan["rate"])]
        plan.update(extra_products=extra, conditional_hit_gain=gain,
                    break_even_gain=extra/(CURRENT-19_575),
                    net_saved_square_equivalents=[g*(CURRENT-19_575)-extra for g in gain])
    return dict(p=CURRENT, tf=bits, b1=b1, raw_sha256=hashlib.sha256(data).hexdigest(),
                scope="Conditional on surviving the ordinary common stage. Prime residual orders only. "
                      "Ranges measure binning, not model error. Equal charge per product and square.",
                plans=plans)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
