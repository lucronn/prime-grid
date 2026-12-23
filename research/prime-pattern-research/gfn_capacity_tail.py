"""Sharp order-six aggregate perturbations with a finite 44-bit inventory."""

from math import factorial, prod

from flint import arb, ctx

from gfn_count_moments import polynomial, weights
from gfn_late_tag import TARGET
from gfn_size_conditioning import HEIGHTS, INVENTORY, nominal


DEPTH = 65_536
BASE = 44
COMMON = (6, 7, 11, 12)
TAIL_START = 31
ORDER = 6


def falling(x, r):
    return prod(x-i for i in range(r))


def population():
    """Enclose both the count cells and their unnormalized upper tail moments."""
    # The cell formula and the Campbell moments use Buchstab arguments above 100.
    assert HEIGHTS[0] > (100+74)*DEPTH
    assert 10/arb.fac_ui(101) < arb("1e-140")
    unit = 1+arb(0, arb("1e-140"))
    mean = (arb(DEPTH)/BASE).log()
    ideal = [mean**r for r in range(ORDER+1)]
    cells = [unit*BASE/DEPTH*mean**x/factorial(x) for x in range(75)]
    moments = [arb(1)]+[unit*m for m in ideal[1:]]
    tail = []
    for r, value in enumerate(moments):
        lower = sum(cells[x]*falling(x, r) for x in range(TAIL_START))
        tail.append(value-lower)
        assert tail[-1] > 0
    assert nominal(HEIGHTS[0], BASE) < cells[0]
    return ideal, cells, tail


def dual(roots, tilt):
    """Falling coefficients of (1+t x) times the normalized root polynomial."""
    a, b = tilt
    assert a >= 0 and b > 0
    raw = polynomial(roots)
    denominator = b*prod(-x for x in roots)
    if a:
        # x (x)_i = (x)_(i+1) + i (x)_i. Keep zeros exact.
        raw = [(b+a*i)*c + a*previous
               for i, (c, previous) in enumerate(zip(raw+[0], [0]+raw, strict=True))]
    assert len(raw) == ORDER+1 and raw[0] == denominator
    return [arb(c)/denominator for c in raw]


def extremum(jobs, nodes, tilt, ideal, fixed, *, marked=0):
    """Match the dual lower bound by a nonnegative residual interpolation law."""
    target = arb(str(TARGET))/jobs-marked
    roots = nodes[1:]
    c = dual(roots, tilt)
    occupied = sum(v*(m-z) for v, m, z in zip(c, ideal, fixed, strict=True))
    slope = sum(abs(c[r])*ideal[r] for r in range(1, ORDER+1))
    epsilon = (target-occupied)/slope
    assert epsilon > 0

    # Saturate signed moment constraints except where the dual coefficient vanishes.
    residual = [1-fixed[0]]
    for r in range(1, ORDER+1):
        direction = int(c[r] > 0)-int(c[r] < 0)
        residual.append(ideal[r]*(1+direction*epsilon)-fixed[r])
    if tilt[0]:
        assert roots == COMMON+(30,)
        # Integer sign is nonnegative through 30 and negative thereafter.
        missing, = [r for r, v in enumerate(c) if v.is_zero()]
        vanish = polynomial(nodes)
        known = sum(v*m for r, (v, m) in enumerate(zip(vanish, residual, strict=True))
                    if r != missing)
        residual[missing] = -known/vanish[missing]
        error = (residual[missing]+fixed[missing])/ideal[missing]-1
        assert abs(error) < epsilon
        if marked == 0:
            print("Interior order, relative error", missing, error.str(15))
    else:
        assert all(b == a+1 for a, b in zip(roots[::2], roots[1::2], strict=True))

    mass = weights(nodes, residual[:len(nodes)])
    assert (mass[0]-target).contains(0)
    for r, moment in enumerate(residual):
        check = sum(w*falling(x, r) for x, w in zip(nodes, mass, strict=True))
        assert (check-moment).contains(0)
    return epsilon, dict(zip(nodes, mass, strict=True))


def iid_fill(jobs, nodes, tilt, cells, ideal, tail):
    """Enclose the exact iid correction and check the remaining zero-cost choices."""
    n = INVENTORY
    maximum = HEIGHTS[-1]//BASE
    target = arb(str(TARGET))
    minimum_prime = nominal(HEIGHTS[-1], BASE)*99/100
    assert all(n*cells[x] > 2000 for x in COMMON)
    bad = len(COMMON)*(4*(jobs-1)-2000*(1-(-arb(4)).exp())).exp()
    mu = jobs*tail[0]
    assert mu < arb(".000206")

    # Fix the k cheapest rows off G, and the cheapest min(k,H) tail rows on G.
    # Given a tail row, at least k other tail rows are needed for overflow.
    # Allow for all unselected off-G tail rows and all off-G replacements.
    radii = [z*mu**jobs/factorial(jobs)+(arb(n)/jobs+1)*maximum**r*bad
             for r, z in enumerate(tail)]
    fixed = [z+arb(0, err) for z, err in zip(tail, radii, strict=True)]
    marked = arb(0, bad/jobs)
    _, mass = extremum(jobs, nodes, tilt, ideal, fixed, marked=marked)
    c = dual(nodes[1:], tilt)
    slope = sum(abs(c[r])*ideal[r] for r in range(1, ORDER+1))
    shift = (bad/jobs+sum(abs(v)*err for v, err in zip(c, radii, strict=True)))/slope
    assert shift < arb("1e-50")

    # With at most jobs-2 tail rows, a prime and a count-30 row can both fit.
    # For jobs=13 there is no mandatory tail, and the two rare nodes can coexist.
    unavailable = bad+mu**(jobs-1)/factorial(jobs-1)
    assert 1-(1-minimum_prime)**n-unavailable > target
    for x, w in mass.items():
        if x == 0:
            continue
        assert jobs*w < n*cells[x]
        if x not in COMMON:
            available = 1-(1-cells[x])**n-unavailable
            assert available > jobs*w
            print("Rare node, required, available lower", x,
                  (jobs*w).str(14), available.str(14))

    print("Expected mandatory tail, iid threshold correction upper",
          mu.str(14), shift.str(12))


def study():
    ideal, cells, upper_tail = population()
    empty = [arb(0)]*(ORDER+1)
    # The relaxed optimizer puts mass on unattainable high counts for 11 and 12.
    for jobs, roots in ((11, (6, 7, 12, 13, 73, 74)),
                        (12, COMMON+(38, 39)), (13, COMMON+(27, 28))):
        relaxed, mass = extremum(jobs, (0,)+roots, (0, 1), ideal, empty)
        print("Jobs, relaxed minimum", jobs, relaxed.str(18))
        epsilon = relaxed
        tail = empty
        tilt = (0, 1)
        if jobs < 13:
            x = roots[-1]
            assert jobs*mass[x] > INVENTORY*cells[x]
            print("Infeasible node, requested, supply", x,
                  (jobs*mass[x]).str(12), (INVENTORY*cells[x]).str(12))
            tail = [z*INVENTORY/jobs for z in upper_tail]
            tilt = (28, 479) if jobs == 11 else (1, 51)
            epsilon, mass = extremum(jobs, (0,)+COMMON+(30,), tilt, ideal, tail)
            assert epsilon > relaxed
        print("Finite minimum, relative increase %", epsilon.str(18),
              (100*(epsilon/relaxed-1)).str(12))
        print("Residual nodes, masses", tuple(mass), [w.str(12) for w in mass.values()])
        iid_fill(jobs, tuple(mass), tilt, cells, ideal, tail)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the capacity and interpolation checks")
    with ctx.workprec(256):
        study()
