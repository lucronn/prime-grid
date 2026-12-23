"""Controls for a universal multiple and a cost target for reusable modular prefixes."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
import json
from math import isqrt, prod

from proth_eta_stages import CHECK, DEPTH, EXPONENT, HERE, N, TEST, YEAR, shuffled_floor


LAST = 1 << 26
RISK = Fraction(1, 50)
COST = Fraction(TEST, 332_268_407)
GCD = json.loads((HERE.parents[1]/"cofactor/yields.json").read_text())["gcd_seconds"]


class Circuit:
    """Every data operation below is a binary gate. Index arithmetic is offline."""
    def __init__(self):
        self.additions = 0
        self.products = 0

    def add(self, a, b):
        self.additions += 1
        return a+b

    def sub(self, a, b):
        self.additions += 1
        return a-b

    def mul(self, a, b):
        self.products += 1
        return a*b

    def convolution(self, left, right):
        n = len(left)
        assert n == len(right) and n & (n-1) == 0
        if n == 1:
            return [self.mul(left[0], right[0]), 0]
        half = n//2
        low = self.convolution(left[:half], right[:half])
        high = self.convolution(left[half:], right[half:])
        middle = self.convolution([self.add(left[i], left[i+half]) for i in range(half)],
                                  [self.add(right[i], right[i+half]) for i in range(half)])
        result = low+high
        for i in range(n):
            cross = self.sub(self.sub(middle[i], low[i]), high[i])
            result[i+half] = self.add(result[i+half], cross)
        return result

    def multiple(self, m):
        two = self.add(1, 1)
        powers = [1]
        for _ in range(m):
            powers.append(self.mul(two, powers[-1]))
        polys = [[self.sub(0, a), 1] for a in powers[:-1]]
        while len(polys) > 1:
            polys = [self.convolution(polys[i], polys[i+1]) for i in range(0, len(polys), 2)]
        # X = 2^m. Make X^j, X^binom(j,2), and X^(C-binom(j+1,2)).
        x = [1]
        triangular = [1]
        for j in range(m):
            x.append(self.mul(x[-1], powers[-1]))
            triangular.append(self.mul(triangular[-1], x[j]))
        reverse = [1]*(m+1)
        for j in range(m, 0, -1):
            reverse[j-1] = self.mul(reverse[j], x[j])
        left = [self.mul(polys[0][j], triangular[j]) for j in range(m+1)]+[0]*(m-1)
        right = [reverse[d if d >= 0 else -d-1] for d in range(1-m, m+1)]
        values = self.convolution(left, right)
        answer = two
        for i in range(1, m+1):
            answer = self.mul(answer, values[m-1+i])
        return answer


def circuit_controls():
    counts = []
    for m in (2, 4, 8, 16):
        circuit = Circuit()
        value = circuit.multiple(m)
        expected = 2
        for i in range(1, m+1):
            shift = m*(m*(m+1)-i*(i+1))//2
            expected *= prod((1 << (m*i))-(1 << j) for j in range(m)) << shift
        assert value == expected and value > 0
        primes = [q for q in range(2, m*m+1) if all(q%d for d in range(2, isqrt(q)+1))]
        assert all(value%q == 0 for q in primes)
        counts.append((m, circuit.additions, circuit.products, len(primes)))
    return counts


def growth_controls():
    assert {j-j//2-j//3-j//5+j//30 for j in range(30)} == {0, 1}
    assert 2**15*3**10*5**6 > 30*2**39  # Factorial bound coefficient > 39/30.
    cases = 0
    for g in range(1, 14):
        for schedule in product((0, 1), repeat=g):
            height = radical = 0
            for multiply in schedule:
                if multiply:
                    height *= 2
                else:
                    height += 1
                    radical += height
            r = g-sum(schedule)
            limit = r*(r+1)//2 + (r*r//4)*((1 << (g-r))-1)
            assert radical <= limit <= r*(r+1)//2 + 2**(g-2)
            cases += 1
    return cases


def depths():
    cutoffs = []
    a = DEPTH
    while a < LAST:
        step = max(1+isqrt(9*a-1), (a+49)//50)
        a = min(LAST, a+step)
        cutoffs.append(a)
    return cutoffs


def as_decimal(value):
    return Decimal(value.numerator)/value.denominator


def workload(prices, cutoffs):
    """Upper tail for a sum of nested per-label costs. Normalize by one full path."""
    if not prices or len(prices) != len(cutoffs) or any(c <= 0 for c in prices):
        raise ValueError("need one positive charge per stage")
    if any(a >= b for a, b in zip([DEPTH]+cutoffs, cutoffs)):
        raise ValueError("invalid depths")
    s = [Decimal(DEPTH)/a for a in [DEPTH]+cutoffs[:-1]]
    total = sum(prices)
    moment = Decimal(0)
    prefix = Decimal(0)
    for c, prob in zip(prices, s):
        moment += prob*(((prefix+c)/total).exp()-(prefix/total).exp())
        prefix += c
    # Independent check by the distribution of the stopping depth.
    direct = Decimal(0)
    prefix = Decimal(0)
    for c, prob, next_prob in zip(prices, s, s[1:]+[Decimal(0)]):
        prefix += c
        direct += (prob-next_prob)*(prefix/total).exp()
    assert abs(1+moment-direct) < Decimal("1e-38")
    limit = total*(N*(1+moment).ln()-as_decimal(RISK).ln())
    average = N*sum(c*prob for c, prob in zip(prices, s))
    return average, int(limit)+1, N*sum(s)


def replay():
    print("m, additions, products, primes", circuit_controls())
    print("Growth checks", growth_controls())
    cutoffs = depths()
    assert len(cutoffs) == 502 and cutoffs[-1] == LAST
    reserve = YEAR-CHECK-4*TEST
    floor = shuffled_floor(LAST, 4, 3)-RISK
    assert floor > Fraction(5124, 10000)
    print("Stages, seconds, model floor", len(cutoffs), reserve, float(floor))
    unit = as_decimal(COST)
    for initial, overhead in ((3, "0.020"), (8, "0.010")):
        gates = [cutoffs[0]+initial]+[b-a+1 for a, b in zip(cutoffs, cutoffs[1:])]
        prices = [unit*g+Decimal(overhead) for g in gates]
        average, cap, calls = workload(prices, cutoffs)
        assert cap < reserve
        print("First offset, overhead, mean sec, cap sec, spare sec, mean calls",
              initial, overhead, float(average), cap, reserve-cap, float(calls))
    old_depths = [DEPTH*3**j for j in range(1, 14)]
    restarted = [unit*b for b in old_depths]
    resumed = [unit*(b-a) for a, b in zip([DEPTH]+old_depths, old_depths)]
    for name, prices in (("Restart", restarted), ("Free prefix through 31", resumed)):
        average, cap, _ = workload(prices, old_depths)
        print(name, float(average), cap)
    print("Update sec, observed GCD sec, first wave CPU years, CRT minimum bytes",
          float(unit), GCD, N*GCD/(365*86400), (N*EXPONENT+7)//8)


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 55
        replay()
