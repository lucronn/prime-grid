"""One-sided hit audit for the fixed family and all rational shifts through fourths."""

from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt, log2

from conic_orbit_bounds import FIELD
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from orbit_binomial import FORMS
from structure import primes_through


# Independent secrets.randbelow(FIELD) coefficients drawn before measurement.
DRAWS = (
    (564359972, 2130714827), (545266814, 440120532),
    (165698321, 755504834), (1689434192, 2134914795),
    (2136443995, 1160112128), (343460265, 638653524),
    (733666136, 714294537), (805269947, 156993165),
    (9196021, 803137905), (90176840, 315233029),
    (1737929217, 2147250310), (1933842478, 1112542846),
    (834625315, 205585564), (478242240, 220454960),
    (1197699960, 709595408), (2007021587, 320594383),
    (1825123982, 1032444210), (864223701, 933797712),
    (2067415910, 1694889911), (990093198, 1535330782),
    (1362483222, 1245840725), (883893394, 1414397821),
    (1894851509, 1982112400), (817044748, 1057663696),
    (531222710, 34142307), (1480033209, 160733642),
    (1703914954, 2073785205), (670343307, 996344707),
    (416275861, 290348590), (1598455585, 676964690),
    (869810790, 733704930), (1697332066, 2014270359),
    (561498909, 1132424190), (1446713321, 538401577),
    (460680843, 1442816278), (926877828, 637004008),
    (927755561, 803714243), (1336500334, 1336950515),
    (2134707308, 2033030412), (1824873476, 2100787925),
    (545944549, 850777926), (222672038, 361565810),
    (822946723, 873067777), (999066821, 260155181),
    (791680109, 1687192348), (1935145255, 1047461096),
    (471266225, 1278891729), (25581682, 1022512800),
)
LENGTH = 256
SLOTS = (BOUND+2)//3
RATIOS = [(r, d) for d in range(1, 5) for r in range(1, d+1) if gcd(r, d) == 1]


def resultants(n):
    """Every entry A-B*k^r is a multiple of the corresponding primitive gcd."""
    values = set()
    for r, d in RATIOS:
        shift = (r*n+d-1)//d
        for a, b in FORMS:
            if a*b == 0:
                continue
            common = gcd(a, b)
            leading = (a//common)**d << (d*shift-r*n)
            for sign in (-1, 1):
                values.add((r, leading, (sign*b//common)**d))
    return sorted(values)


def controls():
    counts = Counter()
    for n in (7, 9, 11):
        forms = set(resultants(n))
        for k in range(1, 65, 3):
            value = (k << n)-1
            for r, d in RATIOS:
                shift = (r*n+d-1)//d
                for a, b in FORMS:
                    if a*b == 0:
                        continue
                    common = gcd(a, b)
                    assert gcd(common, value) == 1
                    left = (a//common)**d << (d*shift-r*n)
                    for sign in (-1, 1):
                        g = gcd((a << shift)+sign*b, value)
                        right = (-sign*b//common)**d
                        assert (r, left, right) in forms
                        determinant = left-right*k**r
                        assert determinant % g == 0
                        counts["checks"] += 1
                        counts["proper hits"] += 1 < g < value
                        counts["vanishing"] += determinant == 0
    print("resultant controls", dict(counts))


def audit():
    assert all(FIELD % p for p in primes_through(isqrt(FIELD)))
    assert 1+3*(SLOTS-1) == BOUND
    exceptions = (SUPPLY+10)//11
    mean = Q(LENGTH*exceptions*(FIELD//SLOTS), FIELD)
    risk = (1/(1+mean))**len(DRAWS)
    assert risk < Q(1, 2**64)
    print("slots, hit threshold, mean floor, log2 miss", SLOTS, exceptions, float(mean),
          log2(float(risk)))
    forbidden = [(p, pow(2, -N_BITS, p)) for p in primes_through(8192)[1:]]
    forms = resultants(N_BITS)
    counts = Counter()
    for a, b in DRAWS:
        assert 0 <= a < FIELD and 0 <= b < FIELD
        for j in range(LENGTH):
            k = 1+3*(((a*j+b) % FIELD)*SLOTS//FIELD)
            counts["draws"] += 1
            if any(k % p == residue for p, residue in forbidden):
                continue
            counts["TF8192"] += 1
            powers = (1, k, k*k, k**3)
            for r, left, right in forms:
                candidate = abs(left-right*powers[r])
                if candidate == 0:
                    counts["possible"] += 1
                    break
                if candidate <= BOUND:
                    continue
                g = gcd(pow(2, N_BITS, candidate)*k-1, candidate)
                counts["gcds"] += 1
                counts["small hits"] += 1 < g <= BOUND
                if g > BOUND:
                    counts["possible"] += 1
                    break
    print("ratios, distinct resultants, audit", RATIOS, len(forms), dict(counts))
    assert counts["possible"] == 0


if __name__ == "__main__":
    controls()
    audit()

