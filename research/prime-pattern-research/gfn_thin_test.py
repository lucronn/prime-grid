"""Visible count certificates and power bounds for a Poisson increment model."""

from itertools import product
from math import comb, factorial

from flint import arb, arb_mat, ctx

from gfn_late_tag import TARGET, hit
from gfn_size_conditioning import HEIGHTS, INVENTORY, nominal


JOBS = 11
LIMIT = 78


def poisson(mean, j):
    return (-mean).exp()*mean**j/factorial(j)


def conditioning_error(mean):
    """Bound total variation for the whole point record and one prime indicator."""
    assert HEIGHTS[0]-179*65536 >= 100*65536
    omega = (-arb.const_euler()).exp()
    width = arb(1)/factorial(101)
    ratio_error = 2*width/(omega-width)
    tail = poisson(mean, 180)/(1-mean/181)
    error = INVENTORY*(ratio_error+tail)
    assert error < arb("2e-153")
    print("Whole inventory conditioning error", error.str(8))


def kernel(x, p):
    return [comb(x, j)*p**j*(1-p)**(x-j) for j in range(x+1)]


def solve(matrix, rhs):
    vector = arb_mat(matrix).solve(arb_mat([[v] for v in rhs]))
    return [vector[i, 0] for i in range(len(rhs))]


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def observation(mean, p, weights):
    law = [arb(0)]*(max(weights)+1)
    for x, mass in weights.items():
        for j, probability in enumerate(kernel(x, p)):
            law[j] += mass*probability
    assert sum(law).contains(1)
    return law, [poisson(mean*p, j) for j in range(len(law))]


def tv_certificate(mean, p, nodes, ties, excess):
    """Solve for matched cells, then independently solve for a bounded dual score."""
    a = arb(str(TARGET))/JOBS
    table = [kernel(x, p) for x in range(LIMIT)]
    system = [[1]*len(nodes)]
    rhs = [1-a]
    for j in ties:
        system.append([table[x][j] if j <= x else 0 for x in nodes])
        rhs.append(poisson(mean*p, j)-(a if j == 0 else 0))
    weights = dict(zip(nodes, solve(system, rhs), strict=True))
    weights[0] = a
    for x, mass in weights.items():
        assert 0 < mass < INVENTORY*poisson(mean, x)/JOBS
    common = [x for x in nodes if x != 25]
    minimum = min(INVENTORY*poisson(mean, x) for x in common)
    shortage = len(common)*(4*(JOBS-1)-minimum*(1-(-arb(4)).exp())).exp()
    assert minimum > 2900 and shortage < arb("1e-1200")
    occupied = 1-(1-nominal(HEIGHTS[-1], 44)*99/100)**INVENTORY
    assert occupied-shortage > JOBS*a
    if 25 in nodes:
        present = 1-(1-poisson(mean, 25))**INVENTORY
        assert present-shortage > arb(".42") > JOBS*weights[25]
    r, q = observation(mean, p, weights)
    for j, (v, ref) in enumerate(zip(r, q, strict=True)):
        if j in ties:
            assert v.overlaps(ref)
        elif j in excess:
            assert v > ref
        else:
            assert v < ref
    distance = sum(r[j]-q[j] for j in excess)
    f = [arb(int(j in excess)) for j in range(len(r))]
    system = [[table[x][j] if j <= x else 0 for j in ties]+[-1] for x in nodes]
    *free, c = solve(system, [-dot(table[x], f) for x in nodes])
    for j, value in zip(ties, free, strict=True):
        assert 0 < value < 1
        f[j] = value
    assert f[0] > c > 0
    for x in range(1, LIMIT):
        score = dot(table[x], f)
        if x in nodes:
            assert score.overlaps(c)
        else:
            assert score > c
    tail = poisson(mean, LIMIT)/(1-mean/(LIMIT+1))
    dual = a*f[0]+(1-a)*c-dot(q, f)
    assert abs(dual-distance) < arb("1e-70")
    gap = c*INVENTORY*tail/JOBS
    assert gap < arb("5e-46")
    print("TV, dual error cap, weights on positive nodes", distance.str(17),
          gap.str(4), [round(float(weights[x]), 9) for x in nodes])
    return distance


def fit_tag(mean, p, nodes, purity, minimum_t):
    """KKT equations on a proposed support and a certified tail correction."""
    table = {x: kernel(x, p) for x in (0, *nodes)}
    q = [poisson(mean*p, j) for j in range(max(nodes)+1)]

    def gram(x, z):
        return sum(a*b/ref for a, b, ref in zip(table[x], table[z], q))

    matrix = [[gram(x, z) for z in nodes]+[-1] for x in nodes]
    matrix.append([1]*len(nodes)+[0])
    rhs = [-purity*gram(x, 0) for x in nodes]+[1-purity]
    *masses, eta = solve(matrix, rhs)
    weights = dict(zip(nodes, masses, strict=True))
    weights[0] = purity
    assert min(masses) > 0
    r, q = observation(mean, p, weights)
    ratio = [a/b for a, b in zip(r, q, strict=True)]
    assert ratio[0] > eta > 0
    cutoff = 1
    while cutoff < LIMIT:
        h = dot(kernel(cutoff, p), ratio)
        if cutoff in nodes:
            assert h.overlaps(eta)
        elif not h > eta:
            break
        cutoff += 1
    assert cutoff == LIMIT
    tail = poisson(mean, cutoff)/(1-mean/(cutoff+1))
    penalty = 2*eta*tail/minimum_t
    assert penalty < arb("1e-45")
    print("Tag support, weights, KKT cutoff and error", nodes, list(map(float, masses)),
          cutoff, penalty.str(5))
    return weights


def power(mean, p, weights, frequency):
    tagged, ref = observation(mean, p, weights)
    ratios = [a/b for a, b in zip(tagged, ref, strict=True)]
    chi = dot(tagged, ratios)-1
    total = (1+frequency*chi/(1-frequency))**INVENTORY-1
    alpha, desired, order = arb(".05"), arb(".8"), arb(".8")
    upper = alpha+(alpha*(1-alpha)*total).sqrt()

    def affinity(ratio):
        return frequency*ratio**order+(1-frequency)*((1-frequency*ratio)/(1-frequency))**order

    one = dot(ref, map(affinity, ratios))+(1-sum(ref))*affinity(arb(0))
    assert 0 < one < 1
    binary = alpha**(1-order)*desired**order+(1-alpha)**(1-order)*(1-desired)**order
    repeats = binary.log()/(INVENTORY*one.log())
    assert upper < arb(".2")
    return chi, upper, repeats


def study():
    mean = (arb(65536)/44).log()
    conditioning_error(mean)
    quarter = 83+(arb(5)/4).log()/arb(2).log()
    bands = (
        (48, (6, 7, 13, 14), (0, 1, 2), range(4, 9)),
        (64, (6, 7, 14, 15), (0, 1, 2), range(4, 11)),
        (79, (6, 7, 15, 16), (0, 1, 2), range(4, 14)),
        (quarter, (6, 7, 16, 17), (0, 1, 2), range(4, 15)),
        (128, (6, 7, 14), (0, 4), (2, *range(5, 11))),
        (256, (5, 6, 11, 25), (3, 4, 9), (0, 2, 5, 6, *range(10, 26))),
    )
    for b, nodes, ties, excess in bands:
        p = (arb(b)/44).log()/mean
        distance = tv_certificate(mean, p, nodes, ties, excess)
        if float(b) <= float(quarter):
            assert distance < arb(".001")

    purity = arb(".074")
    frequencies = []
    for height, density in product(HEIGHTS, (arb(1), arb(".99"))):
        prime = nominal(height, 44)*density
        t = prime/purity
        score = hit(INVENTORY, JOBS, prime, t)
        assert score > arb(str(TARGET))
        frequencies.append(t)
        print("Height, density, mean tags and gross", height, float(density),
              float(INVENTORY*t), float(score))

    shallow = (arb(48)/44).log()/mean
    for b, nodes in ((48, (7, 8, 18, 19)), (quarter, (7, 8, 15, 16))):
        p = (arb(b)/44).log()/mean
        weights = fit_tag(mean, p, nodes, purity, min(frequencies))
        maximum = max(max(frequencies)*weights[x]/poisson(mean, x) for x in nodes)
        assert maximum < 1
        print("Max composite tag rate", float(maximum))
        for t in frequencies:
            print("chi, power upper, minimum repeats", *(v.str(15) for v in power(mean, p, weights, t)))
        if b is quarter:
            print("Quarter tag at 48", *(v.str(15) for v in power(mean, shallow, weights, max(frequencies))))


if __name__ == "__main__":
    ctx.prec = 300
    study()
