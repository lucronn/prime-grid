"""Polynomial certificates for the number of proper increments in a short window."""

from itertools import combinations, product
from math import factorial, prod

from flint import arb, ctx

from gfn_late_tag import TARGET, hit
from gfn_size_conditioning import HEIGHTS, INVENTORY, nominal


def polynomial(roots):
    """Return coefficients in the falling factorial basis."""
    coeff = [1]
    for root in roots:
        result = [0]*(len(coeff)+1)
        for j, value in enumerate(coeff):
            result[j] += (j-root)*value
            result[j+1] += value
        coeff = result
    return coeff


def propose(mean, pairs):
    """Choose a small grid of adjacent pairs, then check global optimality by duality."""
    powers = [float(mean)**j for j in range(2*pairs+1)]
    best = float("inf")
    proposal = None
    for bases in combinations(range(1, 21), pairs):
        roots = tuple(n for base in bases for n in (base, base+1))
        if len(set(roots)) < len(roots):
            continue
        value = sum(c*x for c, x in zip(polynomial(roots), powers, strict=True))/prod(roots)
        if value < best:
            best = value
            proposal = (0,)+roots
    return proposal


def weights(nodes, moments):
    """Expected Lagrange basis functions give masses at the interpolation nodes."""
    result = []
    for x in nodes:
        others = [y for y in nodes if x != y]
        coeff = polynomial(others)
        divisor = prod(x-y for y in others)
        result.append(sum(c*m for c, m in zip(coeff, moments, strict=True))/divisor)
    assert all(w > 0 for w in result)
    for j, moment in enumerate(moments):
        check = sum(w*prod(x-i for i in range(j)) for x, w in zip(nodes, result, strict=True))
        assert (check-moment).contains(0)
    return result


def certificate(depth, pairs, fixed=None):
    mean = (arb(depth)/44).log()
    nodes = fixed or propose(mean, pairs)
    assert nodes[0] == 0 and len(nodes) == 2*pairs+1
    assert all(nodes[i]+1 == nodes[i+1] for i in range(1, 2*pairs, 2))
    assert HEIGHTS[0] > (nodes[-1]+100)*depth
    # Enclose the finite baseline's moment and cell-probability errors.
    assert 10/arb.fac_ui(101) < arb("1e-140")
    unit = 1+arb(0, arb("1e-140"))
    moments = [arb(1)]+[unit*mean**j for j in range(1, len(nodes))]
    mass = weights(nodes, moments)
    cap = mass[0]
    cells = [unit*44/depth*mean**x/factorial(x) for x in nodes]
    prime = nominal(HEIGHTS[0], 44)
    assert cells[0] > prime
    rates = [prime*w/(cap*cell) for w, cell in zip(mass[1:], cells[1:], strict=True)]
    assert all(0 < r < 1 for r in rates)
    return nodes, cap, mean, max(rates, key=float)


def score(prime, jobs, cap):
    return hit(INVENTORY, jobs, prime, prime/cap)


def moment_sensitivity(nodes, mean):
    coeff = polynomial(nodes[1:])
    return sum(abs(c)*mean**j for j, c in enumerate(coeff) if j)/prod(nodes[1:])


def critical(prime, jobs):
    target = arb(str(TARGET))
    low, high = arb(".04"), arb(".10")
    for _ in range(42):
        middle = (low+high)/2
        if score(prime, jobs, middle) < target:
            low = middle
        else:
            high = middle
    assert score(prime, jobs, low) < target < score(prime, jobs, high)
    return low.union(high)


def tolerance(nodes, mean, probability, jobs):
    powers = [mean**j for j in range(len(nodes))]
    ideal = weights(nodes, powers)[0]
    sensitivity = moment_sensitivity(nodes, mean)
    needed = (critical(probability, jobs)-ideal)/sensitivity
    assert needed > 0
    trial = arb(".001365")
    assert needed < trial
    for error in (needed, trial):
        adverse = [powers[0]]+[powers[j]*(1+(-1)**j*error) for j in range(1, len(nodes))]
        new = weights(nodes, adverse)
        assert (new[0]-ideal-sensitivity*error).contains(0)
    print("k, sensitivity, necessary error", jobs, sensitivity.str(14), needed.str(12))


def crossing(probability):
    nodes = (0, 3, 4, 8, 9)
    target = arb(str(TARGET))
    low, high = 4096, 4300
    while high-low > 1:
        middle = (low+high)//2
        cap = certificate(middle, 2, nodes)[1]
        if score(probability, 13, cap) < target:
            high = middle
        else:
            low = middle
    good = score(probability, 13, certificate(low, 2, nodes)[1])
    bad = score(probability, 13, certificate(high, 2, nodes)[1])
    assert good > target > bad
    print("13-job crossing, adjacent scores", low, high, good.str(14), bad.str(14))


def study():
    target = arb(str(TARGET))
    nominal_low = nominal(HEIGHTS[0], 44)
    for jobs in (11, 12, 13):
        print("Required cap", jobs, critical(nominal_low, jobs).str(13))
    for depth, pairs in product((4096, 65536), (1, 2, 3)):
        nodes, cap, mean, maximum = certificate(depth, pairs)
        print("Depth, order, interpolation nodes, cap, largest cell rate",
              depth, 2*pairs, nodes, cap.str(14), maximum.str(12))
        for height, density in product(HEIGHTS, (arb(1), arb(99)/100)):
            prime = nominal(height, 44)*density
            values = [score(prime, jobs, cap) for jobs in (11, 12, 13)]
            assert all(v < target or v > target for v in values)
            print("H, density, iid scores", height, density.str(3), *(x.str(12) for x in values))
        if depth == 4096 and pairs == 2:
            assert nodes == (0, 3, 4, 8, 9)
            for jobs in (11, 12):
                tolerance(nodes, mean, nominal_low, jobs)
        if pairs == 3 or (depth == 65536 and pairs == 2):
            assert 13*cap < target
            sensitivity = moment_sensitivity(nodes, mean)
            shifts = [(target/jobs-cap)/sensitivity for jobs in (11, 12, 13)]
            print("Union ceiling 13, sensitivity, minimum relative shifts",
                  *(value.str(12) for value in (13*cap, sensitivity, *shifts)))
    crossing(nominal_low)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the moment certificates")
    with ctx.workprec(192):
        study()
