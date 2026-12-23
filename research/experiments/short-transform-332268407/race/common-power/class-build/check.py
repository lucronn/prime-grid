"""Integer controls and independent Smith-form enumeration. Use --record once."""
from itertools import combinations, product
import json
from math import ceil, comb, isqrt
from fractions import Fraction
from pathlib import Path
import sys

from flint import fmpz_mat


K = 104_795_184
BITS = 332_192_809


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def binomials(twice_top, degree):
    """4^i * binomial(twice_top/2, i)."""
    result = [1]
    for i in range(1, degree + 1):
        term, rem = divmod(result[-1] * (2*twice_top - 4*i + 4), i)
        check(rem == 0, "nonintegral coefficient")
        result.append(term)
    return result


def approximants():
    check(8 * 27**13 < 32**13, "error constant")
    check(1331**5 < (128**5 << 17), "growth constant")
    check(6**5 < (1 << 13), "logarithm constant")
    for t in range(1, 65):
        m, n = 3*t, t-1
        factors = binomials(2*m-1, n)
        series = binomials(1, m+n+1)
        qcoeff = [a*comb(m+n-j, m) for j, a in enumerate(factors)]
        conv = [sum(qcoeff[j]*series[i-j] for j in range(min(n,i)+1))
                for i in range(m+n+2)]
        check(not any(conv[m+1:-1]) and conv[-1] < 0, "wrong Padé order")
        p = 4 * sum(a << (5*(m-i)) for i, a in enumerate(conv[:m+1]))
        q = 3 * sum(a << (5*(m-i)) for i, a in enumerate(qcoeff))
        check(q % (1 << (10*t+5)) == 0, "denominator divisibility")
        check(q**5 < 3**5 << (92*t), "denominator growth")
        check(p*p > 2*q*q, "wrong approximation side")
        check((p*32**t - 4*27**t)**2 < 2*q*q*32**(2*t), "approximation error")
    # Use the nearest admissible integer below the square root, without
    # any congruence restrictions on X or a decomposition of the remainder.
    worst = None
    for d in range(1, 8192, 2):
        power = 1 << (d+2)
        gap = power - isqrt(power)**2
        slack = 25*(gap.bit_length()-1) - 2*d + 25*21
        check(slack > 0, "near-square bound failed")
        worst = min(worst or (slack, d), (slack, d))
    return dict(approximants=64, odd_exponents=4096, least_bit_slack_times_25=worst[0])


def order_part(rows):
    matrix = fmpz_mat(rows).snf()
    answer = 1
    for i in range(len(rows)):
        x = abs(int(matrix[i, i]))
        if x:
            while x % 3 == 0:
                x //= 3
            answer = abs(int(matrix[i, i])) // x
    return answer


def smith_controls():
    # Quotient by permutations of rows, overall sign of each row, and
    # redundant duplicate rows. Include singular presentations.
    data = []
    for g in range(1, 5):
        rows = [row for row in product(range(-3, 4), repeat=g)
                if 1 <= sum(map(abs, row)) <= 3 and next(x for x in row if x) > 0]
        if g == 4:
            rows = [r for r in rows if sum(map(abs, r)) == 3]
        count = 0
        maximum = 0
        for relations in combinations(rows, g):
            part = order_part(relations)
            check(part <= 3 << (g-1), "3-primary order too large")
            maximum = max(maximum, part)
            count += 1
        data.append(dict(products=g, tested=count, maximum=maximum))
    # Nontrivial signed cycle: 2x=y, 2y=z, 2z=-x.
    check(order_part([[2,-1,0], [0,2,-1], [1,0,2]]) == 9, "cycle loss required")
    return data


def constants():
    check(3**16_266 > (1 << 25_781), "lower log bound")
    check(3**47_468 < (1 << 75_235), "upper log bound")
    check(BITS**940 < (1 << 26_609), "relation size")
    lower = Fraction(25_781, 16_266)
    upper = Fraction(75_235, 47_468)
    products = 1 + ceil((K-1)*lower)
    check(products == ceil(K*upper), "log bounds too wide")
    return dict(k=K, minimum_products=products, bits_per_direct_norm=BITS,
                minimum_direct_relations=ceil(K*lower*940/26_609))


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "use --record or no arguments")
    data = dict(bounds=constants(), pade=approximants(), smith=smith_controls())
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(data, out, indent=2)
            out.write("\n")
    check(json.loads(path.read_bytes()) == data, "record changed")
    print(data)
