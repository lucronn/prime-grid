"""What finite power moments reveal about the prime mass in the unit-mask model."""

from fractions import Fraction
from math import comb
from time import process_time

from flint import arb, ctx
from proth_cm58renew import FIELD, SIZE, weight

LABELS = 13_876_596
DEGREE = 66
GROUPS = 74
SUPPORT = 32_157
WIDTH = 143
EXPONENT = 51_500


def collision(block, steps):
    """An explicit signed difference whose first moments vanish on a raw index block."""
    polynomial = [1]
    for step in steps:
        polynomial = [a-b for a, b in zip(polynomial+[0]*step, [0]*step+polynomial)]
    assert set(polynomial) == {-1, 0, 1}
    indices = [block(j) for j in range(len(polynomial))]
    values = [weight(i) for i in indices]
    left = [j+(sign != 1) for j, sign in enumerate(polynomial)]
    right = [j+(sign != -1) for j, sign in enumerate(polynomial)]
    assert left.count(0) == 1 and left[0] == 0 and right.count(0) == 0
    for order in range(len(steps)-2):
        difference = sum(w*(a**order-b**order) for w, a, b in zip(values, left, right))
        assert bool(difference) == (order > len(steps)-4)
    return list(zip(indices, left, right))


def explicit():
    steps = [1, 2, 3, 5, 7, 8, 11, 13, 14]
    assert 81**4 < FIELD
    first = collision(lambda j: j, steps+[17])
    second = collision(lambda j: SIZE-1-j, steps)
    combined = first+[(i, b, a) for i, a, b in second]
    print("Raw supports", len(first), len(second))
    print("Zero locations", [i for i, a, b in combined if not a], [i for i, a, b in combined if not b])
    for j in range(6):
        assert sum(weight(i)*a**j for i, a, b in combined) == sum(weight(i)*b**j for i, a, b in combined)
    # Verify the two 143-bit waiting-time results after an independent rescaling.
    for column in (1, 2):
        total = 0
        modulus = 1 << WIDTH
        for row in combined:
            if not row[column]:
                total += weight(row[0])
            else:
                ratio = Fraction(1 << EXPONENT, (1 << EXPONENT)-row[column])
                assert ratio.denominator % 2
                total += weight(row[0])*(ratio.numerator % modulus)*pow(ratio.denominator, -1, modulus)
        assert total % modulus == weight(0 if column == 1 else SIZE-1)


def entropy():
    # In the centered binomial basis the sum of absolute values is bounded by
    # twice a single binomial coefficient, by the hockey-stick identity.
    half = (SUPPORT+1)//2
    weight_bound = 1+((FIELD-1) << 27)*sum(1 << (29*j) for j in range(4))
    bound = sum((2*weight_bound*comb(half+j, j+1)).bit_length()
                for j in range(DEGREE+1))
    assert bound < SUPPORT
    assert EXPONENT-(SUPPORT.bit_length()-1) >= 51_353
    assert SUPPORT < 1 << 15
    assert LABELS//GROUPS >= SUPPORT
    eligible = LABELS//GROUPS-SUPPORT+1
    print("Subset bits, range bits, switches per group", SUPPORT, bound, eligible)
    for mean in ("1.5", "1.78825", "2.2"):
        p = arb(mean)/LABELS
        miss = (1-p)**LABELS*(1+eligible*p/(1-p))**(GROUPS-12)
        assert miss > arb("0.5009")
        print("Mean and upper success bound", mean, (1-miss).str(14))
    return eligible


def finite_check(eligible):
    # Exhaust small optional groups. Grant a free inspection of any one group.
    for count in range(1, 9):
        for probes in range(count+1):
            values = [sum(1 for value in range(1 << count)
                          if value.bit_count() == h and value % (1 << probes) == 0)
                      for h in range(count+1)]
            assert values == [comb(count-probes, h) for h in range(count+1)]
    # Independently sum the binomial miss terms at the worst mean.
    p = arb(11)/(5*LABELS)
    missed = sum(comb(GROUPS-12, h)*(p*eligible)**h*(1-p)**(LABELS-h)
                 for h in range(GROUPS-12+1))
    assert arb("0.50090") < missed < arb("0.50091")
    # Compare centered binomial absolute sums with the range bound on small supports.
    for n in range(2, 48):
        half = (n+1)//2
        for j in range(13):
            actual = sum(comb(x, j) if x >= 0 else comb(j-1-x, j)
                         for x in range(-(n//2), half))
            assert actual <= 2*comb(half+j, j+1)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    explicit()
    finite_check(entropy())
    print("CPU seconds", process_time()-start)
