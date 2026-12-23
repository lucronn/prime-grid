"""Recover the quotient power from a stream of raw repeated-squaring checkpoints."""

from dataclasses import dataclass
import json
from pathlib import Path
import sys

from flint import fmpz
import giant
from phase import phase


HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Split:
    span: int
    weight: int
    correction: int


def schedule(p, depth):
    """Split (2^p-2)/(2p) with integral corrections at each level."""
    if depth < 1 or p < 5 or not fmpz(p).is_prime():
        raise ValueError("expected a positive depth and prime exponent >= 5")
    span, weight, scale = p, 2, 2
    steps = []
    for _ in range(depth):
        parity = 1 << (span % 2)
        span = (span+1)//2
        scale *= parity
        new = scale*(p + pow(2, span - (scale.bit_length()-1), p))
        if new.bit_length() > span:
            raise ValueError("the split is too deep for a positive final exponent")
        correction, rem = divmod(new*new - parity*weight, p*scale)
        assert not rem and correction > 0
        steps.append(Split(span, new, correction))
        weight = new
    tail, rem = divmod((1 << span)-weight, p*scale)
    assert tail > 0 and not rem
    return steps, tail


def indices(steps):
    """Visit each subset sum just once, in ascending order."""
    # At a fixed prefix all the remaining spans sum to less than its last span.
    suffix = 0
    for step in reversed(steps):
        if suffix >= step.span:
            raise ValueError("overlapping split tree")
        suffix += step.span
    for i in range(1 << len(steps)):
        yield sum(step.span for bit, step in enumerate(reversed(steps)) if (i >> bit) & 1)


def accumulate(steps, checkpoints, modulus):
    """Consume sorted (iteration, residue) pairs, reducing every prefix tree."""
    depth = len(steps)
    stacks = [[] for _ in steps]
    source = iter(checkpoints)
    for index, target in enumerate(indices(steps)):
        item = next(source, None)
        if item is None or item[0] != target or not 0 < item[1] < modulus:
            raise ValueError(f"missing or invalid checkpoint at {target}")
        if target == 0 and item[1] != 3:
            raise ValueError("expected seed 3")
        # A prefix of length end uses the entries whose lower bits are zero.
        for end, stack in enumerate(stacks, 1):
            skip = depth-end
            if index % (1 << skip):
                continue
            code = index >> skip
            value = item[1]
            pos = end
            while code & 1:
                pos -= 1
                left = stack.pop()
                value = pow(left, steps[pos].weight, modulus) * value % modulus
                code >>= 1
            stack.append(value)
    if next(source, None) is not None:
        raise ValueError("trailing checkpoints")
    assert all(len(stack) == 1 for stack in stacks)
    return [3] + [stack[0] for stack in stacks]


def finish(p, steps, tail, folded, endpoint):
    """Recover 3^E and check compatibility with the ordinary PRP endpoint."""
    modulus = (1 << p)-1
    if len(folded) != len(steps)+1 or folded[0] != 3:
        raise ValueError("wrong number of folded records or initial value")
    value = pow(folded[-1], tail, modulus)
    for base, step in zip(folded, steps):
        value = value*pow(base, step.correction, modulus) % modulus
    if 9*pow(value, 2*p, modulus) % modulus != endpoint:
        raise ArithmeticError("quotient power disagrees with the endpoint")
    return value


def control(p, depth):
    modulus = (1 << p)-1
    steps, tail = schedule(p, depth)
    exponent = (modulus-1)//(2*p)
    targets = set(indices(steps))
    raw = []
    x = 3
    for n in range(p):
        if n in targets:
            raw.append((n, x))
        x = x*x % modulus
    folded = accumulate(steps, raw, modulus)
    # Reconstruct all the exponents in Z separately on these small controls.
    previous = 1
    rebuilt = 0
    for step, state in zip(steps, folded[1:]):
        rebuilt += previous * step.correction
        previous *= (1 << step.span) + step.weight
        assert pow(3, previous, modulus) == state
    assert rebuilt + previous*tail == exponent
    y = finish(p, steps, tail, folded, x)
    assert y == pow(3, exponent, modulus)
    return y, x, raw, folded


def validation():
    count = prime_hits = 0
    for p in range(31, 258, 2):
        if not fmpz(p).is_prime():
            continue
        for d in (1, 2, 3, 4):
            try:
                schedule(p, d)
            except ValueError:
                break
            y, _, _, _ = control(p, d)
            if fmpz((1 << p)-1).is_prime():
                assert y == (1 << p)-1-(1 << phase(p))
                prime_hits += 1
            count += 1

    stored = json.loads((HERE/"giant.json").read_bytes())
    complete = []
    for case in stored["full"] + stored["targeted"]:
        p = case["p"]
        plan = giant.Plan(p, case["bits"], case["guard"], case["rotations"])
        y, _, _, _ = control(p, 1)
        found = giant.search(plan, case["first"], case["last"], quotient_power=y)
        assert found == {k:v for k,v in case.items() if k != "prime_complements"}
        complete.append((p, found["found"]))
    p = 1279
    y, endpoint, raw, folded = control(p, 5)
    steps, tail = schedule(p, 5)
    for broken in (raw[1:], raw[:-1], raw[::-1], raw+raw[-1:]):
        try:
            accumulate(steps, broken, (1 << p)-1)
        except ValueError:
            continue
        raise AssertionError("accepted malformed checkpoint sequence")
    try:
        finish(p, steps, tail, folded, endpoint ^ 1)
    except ArithmeticError:
        pass
    else:
        raise AssertionError("accepted a changed endpoint")
    # A p-th-root shift passes that final check. This is a consistency check.
    assert y != 2*y % ((1 << p)-1)
    assert 9*pow(2*y, 2*p, (1 << p)-1) % ((1 << p)-1) == endpoint
    return dict(controls=count, prime_hits=prime_hits, giant_matches=complete)


def power_cost(k):
    return (k.bit_length()-1, k.bit_count()-1)


def cost(p, depth, ratio, full):
    steps, tail = schedule(p, depth)
    build_sq = build_mul = 0
    finish_sq, finish_mul = power_cost(tail)
    for i,step in enumerate(steps):
        repeats = (depth-i)*(1 << i)
        squares, products = power_cost(step.weight)
        build_sq += repeats*squares
        build_mul += repeats*(products+1)
        squares, products = power_cost(step.correction)
        finish_sq += squares
        finish_mul += products+1
    # The endpoint check raises the quotient to 2p, then multiplies by 9.
    check_sq, check_mul = power_cost(2*p)
    finish_sq += check_sq
    finish_mul += check_mul+1
    build_units = build_sq + ratio*build_mul
    finish_units = finish_sq + ratio*finish_mul
    return dict(p=p, depth=depth, inputs=1 << depth, span=steps[-1].span,
                last_index=sum(s.span for s in steps), stored_residues=depth,
                raw_bytes=(1 << depth)*((p+7)//8),
                folded_bytes=depth*((p+7)//8), build_squares=build_sq,
                build_products=build_mul, finish_squares=finish_sq,
                finish_products=finish_mul, build_units=round(build_units, 2),
                finish_units=round(finish_units, 2),
                incremental_reduction=round(full/(build_units+finish_units), 2),
                total_overhead_percent=round(100*(build_units+finish_units)/p, 5))


def projections():
    ratio = giant.projections()["product_ratio"]
    records = []
    for p in (337223773, 332268407, 1000000007):
        length = p-p.bit_length()-1
        sample = [cost(p, d, ratio, length) for d in range(6, 16)]
        best = max(sample, key=lambda x: x["incremental_reduction"])
        records.append(dict(p=p, best=best, curve=[[x["depth"], x["incremental_reduction"]]
                                                   for x in sample]))
    return records


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    result = dict(controls=validation(), projections=projections())
    path = HERE/"fold.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == json.loads(json.dumps(result))
    print(result["controls"], result["projections"][0]["best"])


if __name__ == "__main__":
    main()
