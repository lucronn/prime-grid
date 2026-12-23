"""Small algebraic controls and the price of a formal batch zero test."""

from itertools import product
from math import comb

from flint import arb, ctx, nmod_poly


FIELD = 97
JOBS = 1_591_069
STEPS = 332_192_429


def path():
    """Check an adaptive OR with a division and extra false positives."""
    # Products x², y², y·y², then the quotient (p+q)/p. The first
    # test also guards the quotient. The generic path rejects.
    roots = []
    passed = extra = missed = open_points = wrong_adjoint = 0
    for x, y in product(range(FIELD), repeat=2):
        p, q = (x*x+1) % FIELD, (y**3+1) % FIELD
        if p == q == 0:
            roots.append((x, y))
        wanted = p == 0 or q == 0
        f = p*q*(p+q) % FIELD
        # Clearing the denominator exactly loses the first branch.
        missed += wanted and q*(p+q) % FIELD != 0
        if wanted:
            assert not f
            passed += 1
            continue
        ratio = (p+q)*pow(p, -1, FIELD) % FIELD
        assert p**2*q*ratio % FIELD == f
        if not f:
            assert not ratio
            extra += 1
            continue
        open_points += 1
        up, uq, ur = (pow(a, -1, FIELD) for a in (p, q, ratio))
        # Reverse the four gate equations. The logarithmic weights are
        # 2,1,1 for p,q,ratio. The quotient row is p*g4 - (p+q).
        l4 = ur*up % FIELD
        l3 = (uq+l4) % FIELD
        l2 = y*l3 % FIELD
        l1 = (2*up-(ratio-1)*l4) % FIELD
        dx = 2*x*q*(2*p+q)
        dy = 3*y*y*p*(p+2*q)
        assert (2*x*l1*f-dx) % FIELD == 0
        assert ((2*y*l2+y*y*l3)*f-dy) % FIELD == 0
        wrong_adjoint += (2*x*(2*up+l4)*f-dx) % FIELD != 0
    assert passed == 5*FIELD-6 and len(roots) == 6
    assert extra and missed == 2*(FIELD-3) and wrong_adjoint
    assert passed+extra+open_points == FIELD**2
    print("Required, extra, open, missed without excess, stale adjoints",
          passed, extra, open_points, missed, wrong_adjoint)
    return roots


def perturbation(roots):
    """Lift all six corners in one common deformation through order 20."""
    # Translate x by t*u and y by t^9*v. The two factors vanish to
    # orders 1 and 9. The extra factor p+q raises the total to 11.
    t = nmod_poly([0, 1], FIELD)
    for x, y in roots:
        u, v = nmod_poly([2], FIELD), nmod_poly([1], FIELD)
        value = 48*x*x*y*y % FIELD
        inverse = pow(value, -1, FIELD)
        for k in range(1, 21):
            a = 2*x*u+t*u*u
            b = 3*y*y*v+3*y*t**9*v**2+t**18*v**3
            g = a*b*(a+t**8*b)
            du = (2*x+2*t*u)*b*(2*a+t**8*b)-g
            dv = (3*(y+t**9*v)**2)*a*(a+2*t**8*b)-g
            assert g[0] == value and not du.truncate(k) and not dv.truncate(k)
            # At t=0 the Jacobian is diagonal with entries -value/2, -value.
            u += 2*inverse*int(du[k])*t**k
            v += inverse*int(dv[k])*t**k
        # Recheck the original untranslated derivatives without dividing by t.
        left, right = x+t*u, y+t**9*v
        p, q = left**2+1, right**3+1
        f = p*q*(p+q)
        assert not f.truncate(11) and f[11] == value
        assert not (t*2*left*q*(2*p+q)-f).truncate(32)
        assert not (t**9*3*right**2*p*(p+2*q)-f).truncate(32)
    print("Distinct simultaneous lifts, residual order at least", len(roots), 32)


def limitations():
    # Over F5 the roots of x²+1 are simple, but both have multiplicity
    # five in this detector. Its derivative vanishes everywhere.
    x = nmod_poly([0, 1], 5)
    f = (x*x+1)**5
    assert not f.derivative() and [i for i in range(5) if f(i) == 0] == [2, 3]
    # With one common input, the first test is contained in the second.
    assert not (x**9+1) % (x**3+1)
    print("Zero derivative and common-input controls passed")


def log_cap(m, s, h):
    """Log base 2 of the coefficient [U^(m+s) V^(s+h)] (2U)^s (U+V)^(m+s+h)."""
    total = arb(m+s+h+1).lgamma()-arb(s+h+1).lgamma()-arb(m+1).lgamma()
    return s+total/arb(2).log()


def costs():
    # In a product of generic linear factors, assign precisely m of the
    # bilinear equations to the primal group. Check by explicit enumeration.
    checks = 0
    for m in range(1, 5):
        for s, h in product(range(4), repeat=2):
            ways = sum(sum(choice) == m for choice in product((0, 1), repeat=m+s+h))
            assert ways == comb(m+s+h, m)
            exact = arb(ways << s).log()/arb(2).log()
            assert log_cap(m, s, h).overlaps(exact)
            checks += 1
    print("Small coefficient controls", checks)
    required = JOBS*STEPS
    assert required == 528_541_075_816_601
    for probes, expected in ((1, 528_541_028_482_089), (1 << 64, 528_541_004_471_215)):
        lo, hi = 0, required
        while hi-lo > 1:
            mid = (lo+hi)//2
            if log_cap(JOBS, mid, probes) < required:
                lo = mid
            else:
                hi = mid
        before = log_cap(JOBS, lo, probes)-required
        after = log_cap(JOBS, hi, probes)-required
        assert before < 0 < after and hi == expected
        print("Probes, first admissible products, adjacent log margins, gap per input",
              probes, hi, before.str(12), after.str(12), (required-hi)/JOBS)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all algebraic controls")
    perturbation(path())
    limitations()
    with ctx.workprec(192):
        costs()
