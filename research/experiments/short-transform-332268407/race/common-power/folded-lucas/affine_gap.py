"""Check the adaptive affine-Jacobi bound against literal square-fiber QFTs."""

from collections import defaultdict
import json
from math import gcd
import sys
from time import perf_counter, process_time

from flint import arb, ctx, fmpz

from keep_square import HERE, RANKING, decimal, norm_squared, roots, transform

# A node is (A, B, minus branch, zero branch, plus branch) for Jacobi(A*z+B).
TREES = {
    "zero_answer": (1, -1, 0, 1, 0),
    "adaptive": (1, -1, (3, -9, 1, 0, 0), 1, (2, -4, 0, 0, 1)),
    "shift_difference": (1, -1, 0, 1, (1, -24, 0, 0, 1)),
    "leading_coefficient": (7, 1, 0, 0, 1),
    "zero_shift": (2, 0, 0, 1, 0),
    "repeated_shift": (1, -1, (2, -2, 0, 0, 1), 0, (0, 1, 0, 0, 1)),
}


def jacobi(value, n):
    return int(fmpz(value).jacobi(n))


def depth(node):
    return 0 if isinstance(node, int) else 1+max(map(depth, node[2:]))


def evaluate(n, z, node):
    """Follow the actual replies, recording the first classical gcd event."""
    shifts = []
    event = None
    while not isinstance(node, int):
        a, b = node[:2]
        reply = jacobi(a*z+b, n)
        if a % n and event is None:
            if gcd(a, n) > 1:
                event = "coefficient"
            else:
                shift = -b*pow(a, -1, n) % n
                if 1 < gcd(shift, n) < n:
                    event = "shift"
                elif any(1 < gcd(shift-old, n) < n for old in shifts):
                    event = "difference"
                elif reply == 0:
                    event = "coincidence" if z == shift else "reply"
                shifts.append(shift)
        node = node[3+reply]
    return node, event


def clean_leaves(n, node, signs):
    """Prune defective queries and reuse constant or previously learned signs."""
    if isinstance(node, int):
        yield signs, node
        return
    a, b = node[:2]
    if a % n == 0:
        yield from clean_leaves(n, node[3+jacobi(b, n)], signs)
        return
    if gcd(a, n) != 1:
        yield signs, 0
        return
    shift = -b*pow(a, -1, n) % n
    coefficient = jacobi(a, n)
    if shift == 0 or shift in signs:
        reply = coefficient*signs.get(shift, 1)
        yield from clean_leaves(n, node[3+reply], signs)
    elif gcd(shift, n) != 1 or any(gcd(shift-old, n) != 1 for old in signs):
        yield signs, 0
    else:
        for sign in (-1, 1):
            yield from clean_leaves(n, node[3+coefficient*sign], signs | {shift: sign})


def laws(n):
    """Use y=1, since multiplication by a unit permutes the input frequencies."""
    xs = roots(n)
    assert len(xs) == 4
    h = min(x for x in xs if x not in (1, n-1))
    full = transform(n, xs)
    pairs = [transform(n, [x, n-x]) for x in xs if x < n-x]
    actual, control, classical = (defaultdict(arb) for _ in range(3))
    cosines = [(2*arb.pi()*t/n).cos() for t in range(n)]
    tolerance = arb(2)**-100
    for t in range(n):
        z = t*t % n
        joint = norm_squared(full[t])/(4*n)
        reference = sum(norm_squared(pair[t]) for pair in pairs)/(4*n)
        contrast = cosines[(1-h)*t % n]+cosines[(1+h)*t % n]
        assert abs(n*(joint-reference)-contrast) < tolerance
        assert joint < 2*reference+tolerance
        actual[z] += joint
        control[z] += reference
        classical[z] += 2*cosines[t]**2/n
    assert all(abs(sum(dist.values())-1) < tolerance for dist in (actual, control))
    assert all(abs(control[z]-classical[z]) < tolerance for z in control)
    return actual, control


def compare(n, actual, control, tree):
    leaves = list(clean_leaves(n, tree, {}))
    w = depth(tree)
    assert len(leaves) <= 2**w
    observed = baseline = arb(0)
    events = defaultdict(arb)
    contrasts = [arb(0) for _ in leaves]
    for z, mass in actual.items():
        answer, event = evaluate(n, z, tree)
        observed += answer*mass
        baseline += answer*control[z]
        if event:
            events[event] += control[z]
        # A zero at a new shift supplies a fair coin in the modified tree.
        total = 0
        for i, (signs, decision) in enumerate(leaves):
            weight = 1 << (w-len(signs))
            for shift, sign in signs.items():
                weight *= 1+sign*jacobi(z-shift, n)
            total += weight
            contrasts[i] += weight*(mass-control[z])/(1 << w)
        assert total == 1 << w
    tolerance = arb(2)**-100
    modified = arb(0)
    for contrast, (signs, decision) in zip(contrasts, leaves):
        length = len(signs)
        assert abs(contrast) < 2*length*(length+1)/arb(n).sqrt()+tolerance
        modified += decision*contrast
    gap = observed-baseline
    ambiguous = events.pop("coincidence", arb(0))
    split = sum(events.values(), arb(0))
    assert ambiguous < arb(8*2**w)/n
    assert abs(gap-modified) < split+ambiguous+tolerance
    bound = w*(w+1)*2**w/arb(n).sqrt()
    assert abs(modified) < bound+tolerance
    assert abs(gap) < split+bound+arb(8*2**w)/n
    return dict(queries=w, clean_leaves=len(leaves), experiment=decimal(observed),
                control=decimal(baseline), gap=decimal(abs(gap)),
                modified_gap=decimal(abs(modified)), split=decimal(split),
                split_by_event={name: decimal(value) for name, value in events.items()})


def scale():
    exponent = json.loads(RANKING.read_bytes())["leaders"][0]["p"]
    assert exponent == 337223773
    m = (exponent-1)//2
    w = 168611750
    # N > 2^(2m). Arb stores the exponent separately from the mantissa.
    root_ratio = arb(2)**(w-m)
    angle = w*(w+1)*root_ratio
    error = angle+8*arb(2)**(w-2*m)
    iq, ir = arb(2)**-84, arb(2)**(-m)
    safe = angle+2*(1+2*w)*(iq+ir)+4*w*root_ratio*(iq.sqrt()+ir.sqrt())
    assert error < arb(2)**-81 and safe < arb(2)**-54
    return dict(exponent=exponent, queries=w, split_error_below_power_of_two=-81,
                clean_paths_factor_floor_bits=84, clean_gap_below_power_of_two=-54)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first run")
    ctx.prec = 192
    start, cpu = perf_counter(), process_time()
    cases = [(5, 7), (7, 13), (11, 17), (7, 73), (23, 89), (3, 1019)]
    inputs = leaves = 0
    examples = {}
    for q, r in cases:
        assert q < r and fmpz(q).is_prime() and fmpz(r).is_prime()
        n = q*r
        actual, control = laws(n)
        inputs += n
        rows = {name: compare(n, actual, control, tree) for name, tree in TREES.items()}
        leaves += sum(row["clean_leaves"] for row in rows.values())
        if n == 2047:
            assert "difference" in rows["shift_difference"]["split_by_event"]
            examples[str(n)] = rows
        if n == 3057:
            assert arb(rows["zero_answer"]["gap"]) > arb("0.3")
            examples[str(n)] = {"zero_answer": rows["zero_answer"]}
    result = dict(moduli=[q*r for q, r in cases], frequencies=inputs,
                  decisions=len(cases)*len(TREES), clean_leaf_checks=leaves,
                  examples=examples, benchmark=scale())
    path = HERE / "affine_gap.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result["frequencies"], result["decisions"], result["clean_leaf_checks"])
    print(result["benchmark"])
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
