"""Independent rational replay for binary projections of five screened cubes."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, prod


N, M = 2**20, 2**11
LOW, CUT, HIGH = F(".141285"), F(".16"), F("1.183")
CAP, DEFECT, DEBIT = F("2.75e-6"), F(".0000077"), F(".000326")
INCIDENCE = (5, 3, 2, 1, 1)


def inputs():
    # Round the screened-cube bounds outwards before doing any Walsh arithmetic.
    lo, hi = F(".76936610"), F(".76936611")
    p = F(".87")*(1-F(1, 2**27))/2**23-F(1, 2**100)
    y, ell = F(".1325"), 1-F(2*M, N)
    chi = F(8, 3)*M**5*y/(N**4*ell**3)
    bias = F(4, 3)*M**3*y/(N**2*ell**2)
    tilt = F(".00046")
    assert chi/(1-chi)*(CAP*hi/p-1) < tilt**2
    assert (F(2*M**2, N**2)+F(4*M**3, 3*N**3)/ell)/ell < DEFECT
    assert LOW < N*p*(1-tilt)/hi < N*F("8.67e-7")*(1+tilt)/lo < HIGH
    sites = 5*1_937_662
    loss = sites*(F(2*M, N)+F(1, 2**128))**6+F(2, 2**100)
    assert loss+5*N*(F(".0004")/2**23+F(1, 2**45))/(lo*(1-bias)) < DEBIT
    assert 19*F(1, 2**108)+F(35, 2**128) < F(1, 2**100)


def pairs(z):
    def colored(n):
        blocks, tail = divmod(n, 7)
        return 7*comb(blocks, 2)+tail*blocks

    rho = z/N
    joint = rho*(rho+DEFECT*(CAP-rho))
    extra = M*(CAP*rho-joint)
    return (comb(N, 2)*joint+comb(N//M, 2)*extra,
            colored(N)*joint+colored(N//M)*extra)


def low_floor(last):
    pair, color = pairs(LOW)
    total = 0
    for character in range(1 << (last-3)):
        sparse = prod(1-F(2, 2**(j-4)) for j in range(7, last+1)
                      if character & (1 << (j-4)))
        plain = twisted = 1
        for i, mask in enumerate(INCIDENCE):
            t = sparse if i >= 3 else 1
            if character & mask:
                t = 0
            plain *= 1-(1-t)*LOW+(1-t)**2*pair
            twisted *= (1-(1+t*F(1, 7))*LOW+(1+(2*t-t*t)*F(1, 7))*pair
                        +8*t*t*F(1, 7)*color)
        total += plain+7*twisted
    return 1-total/2**last-5*pairs(CUT)[0]/(N-1)-DEBIT


def toy_flats():
    for size in (1, 2, 4):
        flats = [row for row in combinations(range(8), size)
                 if all(x ^ y ^ z in row for x, y, z in combinations(row, 3))]
        t = 1-F(size, 4)
        assert all(sum(1-2*(i in a) for a in flats) == len(flats)*t for i in range(8))
        for i, j in combinations(range(8), 2):
            signed = sum(1-2*((i in a) != (j in a)) for a in flats)
            assert signed == len(flats)*(t*t-(1-t*t)/7)


if __name__ == "__main__":
    inputs()
    toy_flats()
    high_hit = min(z-sum(pairs(z)) for z in (CUT, HIGH))
    high = F(7, 8)*(1-max(F(1, 7), 1-8*high_hit/7)**5)-DEBIT
    floors = [low_floor(last) for last in (6, 11, 12)]
    assert floors[0] < F(1, 2) < min(floors[-1], high)
    print("Low floors at 6, 11, 12 rows and high floor", *map(float, floors), float(high))
    widths = [20*(N//7+1)]*3+[2**(25-j) for j in range(4, 13)]
    assert all(v <= 2**(24-i) for i, v in enumerate(widths))
    taps = max(sum(widths[:j+1])+v-1 for j, v in enumerate(widths))
    flat_bytes = sum((21*s+7)//8 for s in [1]*7+list(range(3, 9))*2)
    print("Tap cap, extra random bytes", taps, 9*flat_bytes+5*16)
