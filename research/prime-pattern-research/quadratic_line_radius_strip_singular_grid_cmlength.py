"""Reprice the 26-answer TF39 plan at a length with a short cubic period."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import comb, isqrt

from quadratic_line_radius_strip_singular_grid_cmcubic import START, ALT, order
from quadratic_line_radius_strip_singular_grid_cmdebris import COUNTS, OMISSION, REFERENCE

getcontext().prec = 40
LN = D(2).ln()
W = 1180672


def geometry(n):
    k = (n-1)//2
    h = n+2
    d = k-W
    assert n % 24 == 13 and d >= 2*W+7
    assert pow(2, h, 5) == 3 and (1+27*pow(2, d-1, 5)) % 5 == 0
    assert pow(2, h, 8) == 0
    counts = []
    for a in (22, 22, 22, 21, 20, 20):
        stride = pow(2, k-a-1, 5)
        end = isqrt(32 << (2*a))
        assert (F(end, 2 << a)+F(1, 1 << 60))**2 < 8*(1-F(1, 1 << 25))
        assert (F(end+1, 2 << a)-F(1, 1 << 60))**2 > 8
        admitted = [j for j in range(5) if j*stride % 5 in (0, 1, 4)]
        counts.append(sum((end-j)//5-(-end-1-j)//5 for j in admitted))
        e = k-a-2
        assert e-(d-1)-(W-75) >= 52
    assert tuple(counts) == COUNTS and 2*n+1 < 1 << 30
    bad_phases = sum(comb(4519, i) for i in range(60))
    assert ((2*n+1)*bad_phases << 4040) < 63 << (4519-6)
    digits = [int(t*LN/D(10).ln())+1 for t in (h-25, h)]
    assert digits[0] >= 100_000_000
    print("n, K, d, admissible digit range", n, k, d, digits)


def success(n, refined):
    lower = D("3.6999")/((n+2)*LN)
    denominator = (n-23)*LN if refined else 99999999*D(10).ln()
    upper = D("3.7003")/denominator
    floors = []
    for scaled in (False, True):
        v = D(0)
        for t, debit in reversed(list(zip(COUNTS, OMISSION))):
            prime = D(".95")*lower*t
            pairs = D("1.05")*upper**2*(t*t+3*t/D(".0665848")**2)*D("1.000000000003")
            false = D(".04")*t/REFERENCE if scaled else D(".04")
            assert v <= D(".75")
            v += (1-v)*(prime-pairs)-max(v, 1-v)*false-D(str(debit))
        floors.append(v-D(".002"))
    assert min(floors) > D(".50")
    print("Refined", refined, "fixed and scaled", *(round(x, 12) for x in floors))
    return floors


def proof_days(n):
    h = n+2
    year = D(365)-75-D(".789130")-D(1)/86400
    for scale in (D(1), D(h)/(START+2), D(2)):
        paths = [2*((h+7*W+13)*D(".0066899224")+(h+19*W+38)*linear)*scale/86400
                 for linear in (D(0), D(".001"))]
        print("Rate multiple, proof pair, per answer", round(scale, 9),
              [round(x, 6) for x in paths], [round((year-x)/26, 6) for x in paths])


def log_checks():
    count = 0
    wrong = 0
    for digits in (9, 16, 23, 32, 40):
        mod = 1 << digits
        value = sum(pow(4, i, mod)*pow(3*(2*i+1)*9**i, -1, mod)
                    for i in range((digits+1)//2)) % mod
        reciprocal = pow(value, -1, mod)
        assert (reciprocal-0x762c525f) % (1 << min(digits, 32)) == 0
        shift = digits+9
        group = 1 << (digits+shift-2)
        for v in (0, 1, 9, 51):
            for offset in (-11, -4, -1, 0, 1, 4, 11):
                b = 27+90*v+(offset << (digits-4))
                w = 1+(b << (shift-1))
                exponent = ((reciprocal*b) % mod) << (shift-2)
                assert pow(5, exponent, 4*group) == w*w % (4*group)
                wrong += pow(5, exponent//2, 4*group) != w*w % (4*group)
                count += 1
    assert count == wrong
    print("Signed shifts, errors from unsquared coordinate", count, wrong)


if __name__ == "__main__":
    log_checks()
    for n in (START, ALT):
        geometry(n)
        base = success(n, False)
        if n == START:
            assert abs(base[0]-D(".547169158271356")) < D("1e-14")
            assert abs(base[1]-D(".556095950369224")) < D("1e-14")
        else:
            success(n, True)
            proof_days(n)
    m = order(ALT)
    assert m == 84
    passes = W+7+4*m+28
    packed = (ALT+7)//8
    traffic = 6*packed*passes
    row = packed*((ALT-1)//2-25)
    print("Passes, state bytes, ideal days, one row per band days",
          passes, traffic, traffic/320e9/86400, row/320e9/86400)
    print("With four extra cache reads and four rows per band",
          (traffic+4*packed+4*row)/320e9/86400)
