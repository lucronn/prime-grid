"""One unweighted dyadic coefficient per reply, with independent exact pricing."""

from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, prod

from quadratic_line_radius_strip_flats import CAP, DEFECT, HIGH, LOW, M, N, inputs


THETA, LIMIT, DEBIT = F(".0005"), F("2.884"), F(".000522")
EIGHT = (21, 21, 20, 19, 18, 17, 16, 15)
NINE = tuple(range(22, 13, -1))


def floor(bits):
    widths = [F(2**b, N) for b in bits]
    cuts = {(1/f-THETA*LIMIT)/(1-THETA) for f in widths}
    cuts = {LOW, HIGH} | {t for t in cuts if LOW < t < HIGH}

    def miss(f, t):
        return 1-max(0, f*t*(1-f*((1-THETA)*t+THETA*LIMIT)))

    return min((1-prod(miss(f, t) for f in widths)-DEBIT, t) for t in cuts)


def comparison():
    assert F(3, 4)*((1-THETA)*HIGH+THETA*LIMIT) < 1
    for length in (7, 8):
        passing = []
        best = 0
        for i, j, k in product(range(19, 23), range(19, 22), range(19, 21)):
            if i >= j >= k:
                bits = (i, j, k)+NINE[3:length]
                score = floor(bits)[0]
                best = max(best, score)
                if score > F(1, 2):
                    passing.append(bits)
        print("Groups, best floor, passing heads", length, float(best), passing)
        if length == 7:
            assert best+DEBIT < F(1, 2)
        else:
            assert passing == [EIGHT, NINE[:8]]
            for bits in passing:
                for i in range(3, 8):
                    shorter = bits[:i]+(bits[i]-1,)+bits[i+1:]
                    assert floor(shorter)[0]+DEBIT < F(1, 2)


def price(bits):
    groups = len(bits)
    widths = [2**b for b in bits]
    slots = sum(widths)
    visits = max(sum(widths[:i+1])+v-1 for i, v in enumerate(widths))
    assert all(b+j <= 23 and 2**b % M == 0 for j, b in enumerate(bits, 1))
    draws = 2*groups+sum(max(0, b-20) for b in bits)
    high = draws*((34_650_774+135)//8)
    sites = groups*1_937_662
    rejection = F(1, 256)+F(1, 2**128)
    attempts = sites/(1-rejection)
    failure = sites*rejection**6+F(draws, 2**128)
    bias = F(4, 3)*M**3*F(".1325")/(N-2*M)**2
    noise = slots*(F(".0004")/2**23+F(1, 2**45))/(F(".76936610")*(1-bias))
    assert noise+failure < DEBIT
    score, t = floor(bits)
    print("Bits, minimum, at t, loss", bits, float(score), float(t), float(noise+failure))
    print("Slots, visits, H draws, failure", slots, visits, draws, float(failure))
    print("Local attempts, expected bytes, cap", ceil(attempts), ceil(high+55*attempts),
          high+330*sites)
    square = F(".0066899224")
    for doubling in (0, square):
        path = 332192831*square+166096416*doubling
        spare = 290*86400-2*path-F(slots, 1000)
        print("Days/path, seconds/reply, seconds/visit", float(path/86400),
              spare//23, float(spare/visits))


def cofactor_check():
    # In the old progression modulo five a lag of five always repeats.
    samples = [[(a+b*(i % 4)+c*(i//4 % 2)+d*(i//8)) % 5 for i in range(16)]
               for a, b, c, d in product(range(5), repeat=4)]
    for x, y in combinations(zip(*samples), 2):
        counts = [0]*25
        for i, j in zip(x, y):
            counts[5*i+j] += 1
        assert counts == [25]*25


if __name__ == "__main__":
    inputs()
    assert CAP*N < LIMIT and DEFECT+F(1, M) < THETA
    cofactor_check()
    comparison()
    price(EIGHT)
    price(NINE)
