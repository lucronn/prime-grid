"""Exact lower bound for every packing of the mixed T4 boundary under the pressure model."""

from fractions import Fraction as Q
from itertools import product


# Converged paths from gfn_discovery_float_middle_native.py. Each vector
# counts visits, FP, integer and the wide/high subset of the integer sites.
ROLES = ("I", "F", "SI", "SF", "LI", "LF", "idleI")
VECTORS = {
    "I": (657, 0, 549, 79), "F": (610, 0, 503, 78),
    "SI": (1235, 792, 252, 2), "SF": (1187, 816, 180, 2),
    "LI": (1453, 1008, 252, 2), "LF": (1428, 1056, 180, 2),
    "idleI": (21, 0, 11, 1), "idleC": (12, 0, 4, 0),
    "C": (455, 0, 386, 107), "Kcarry": (411, 0, 356, 95),
    "seed": (652, 0, 561, 145), "skip": (422, 0, 360, 95),
    "M": (1327, 0, 1163, 280),
}
# Bootstrap values are sums over 16 warps. Dropping the packed bootstrap
# premium can only make the mixed scheme cheaper.
BOOT16 = (8185, 0, 6873, 1837)
COUNTS = (2048, 2048, 512, 512, 512, 512, 16)
CERTIFICATES = (
    ((2212, 1982, 1762, 1642, 2504, 2696, 60), 382),
    ((2528, 2340, 1253, 1133, 2068, 2308, 0), 468),
)


def branches(col, carry, t):
    """Full overlap minimizes max(visits/2, FP + INT − overlap*min(FP, INT))."""
    visits, fp, integer, wide = (x+y for x, y in zip(VECTORS[col], VECTORS[carry], strict=True))
    return Q(visits, 2), fp, integer+t*wide


def common(epochs):
    return 1423+10*(epochs-142)+(epochs-1)*Q(548, 32)


def control(t):
    # The K maxima over its 142 dispatch epochs, identical at both ends.
    # Control is convex in t, so its endpoint chord is an upper bound.
    def cost(col, carry):
        return max(branches(col, carry, t))

    boot = (cost("I", "seed")+15*cost("I", "skip"))/16
    front = common(142)+126*cost("I", "Kcarry")+13*cost("I", "idleC")+boot
    front += cost("F", "Kcarry")+cost("F", "idleC")
    visits, fp, integer, wide = VECTORS["M"]
    assert not fp and 2*integer >= visits
    return front, Q(141, 2)*(integer+t*wide)


def certificate(t, certificates=CERTIFICATES):
    """The sum of column prices plus p per 32 active carries bounds each epoch."""
    (left, p0), (right, p1) = certificates
    prices = [(1-t)*Q(x, 160)+t*Q(y, 160) for x, y in zip(left, right, strict=True)]
    premium = (1-t)*p0+t*p1
    idle = [max(branches(role, "idleC", t)) for role in ROLES]
    active = [max(branches(role, "C", t)) for role in ROLES]

    # For r active slots, take the largest price in each group. At r=0
    # use only the idle inequality. Interpolate the two at r/32 for r≤32.
    for i in range(len(ROLES)):
        assert 0 <= 40*prices[i] <= idle[i], "invalid idle price"
        for j in range(len(ROLES)):
            assert 32*prices[i]+8*prices[j]+premium <= max(active[i], idle[j]), "invalid pair price"
    return common(154)+128*premium+sum(n*v for n, v in zip(COUNTS, prices, strict=True))


def verify():
    assert sum(COUNTS) == 154*40 and 2*128*16 == 128*32
    assert all(x >= 16*y for x, y in zip(BOOT16, VECTORS["C"], strict=True))
    # t = wide/high weight − 1. Each role has a common maximizing
    # branch at t=0 and 1, so all individual prices are affine throughout.
    endpoints = Q(0), Q(1)
    for col, carry in product(ROLES, ("idleC", "C")):
        left, right = (branches(col, carry, t) for t in endpoints)
        assert any(x == max(left) and y == max(right) for x, y in zip(left, right, strict=True))

    knots = set(endpoints)
    for i, j in product(ROLES, repeat=2):
        a, b = (max(branches(i, "C", t))-max(branches(j, "idleC", t)) for t in endpoints)
        if a*b < 0:
            knots.add(a/(a-b))
    assert knots == {*endpoints, Q(73, 186), Q(121, 186), Q(119, 185), Q(167, 185)}
    floors = {t: certificate(t) for t in knots}
    print("Checked 56 inequalities at each endpoint and switch", *sorted(knots))

    for t in endpoints:
        front, middle = control(t)
        ratio = (floors[t]-front)/middle
        print("Weight, packed floor, K front, K middle, necessary middle saving, %",
              1+t, floors[t], front, middle, ratio, float(100*ratio))
    # The chord difference divided by the positive affine K middle cost
    # is fractional linear. Its minimum occurs at one of the endpoints.
    assert (floors[0], floors[1]) == (Q(1074249, 8), Q(5920637, 40))
    assert control(Q(0)) == (Q(2037507, 16), Q(163983, 2))
    assert control(Q(1)) == (Q(2411573, 16), Q(203463, 2))

    left, premium = CERTIFICATES[0]
    try:
        certificate(Q(0), ((left, premium+1), CERTIFICATES[1]))
    except AssertionError as error:
        assert str(error) == "invalid pair price"
        print("Rejected an inflated active carry premium")
    else:
        raise AssertionError("accepted a damaged certificate")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all certificate checks")
    verify()
