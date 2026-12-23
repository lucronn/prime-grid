"""Remove the contributions of all proper ideal orders in the binary projections."""
from functools import lru_cache
import json
from math import lcm, isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"palindrome"))
from project import projective_columns, relation, power_of_x, reduce_poly, advance
from verify import require
from orders import primes_up_to, exact_order
from control import D, OTHER, P, PERIOD, signed_coordinates
from ideals import chain
from flint import fmpz

MAIN = 332_192_805
MODULI = (3,5,7,9,11,13,17,19,23,29,31)


def mobius_denominators(primes):
    divisors = [1]
    for p in primes:
        divisors += [d*p for d in divisors]
    return divisors


def dickson(m, x, norm, modulus):
    """Trace of the m-th power, by adjacent indices in the Lucas recurrence."""
    left, right, power = 2, x, 1
    for bit in bin(m)[2:]:
        mid = (left*right-power*x)%modulus
        if bit == "0":
            left = (left*left-2*power)%modulus
            right = mid
            power = power*power%modulus
        else:
            left = mid
            right = (right*right-2*norm*power)%modulus
            power = power*power*norm%modulus
    return left


def parities(items):
    odd = set()
    for x in items:
        odd.symmetric_difference_update([x])
    return frozenset(odd)


def get_projection(q):
    states, columns = projective_columns(q)
    polynomial, orbit = relation(columns)
    start = polynomial & -polynomial
    initial = reduce_poly(start, polynomial)
    step = initial
    for i in range(1, 100001):
        step = reduce_poly(2*step, polynomial)
        if step == initial:
            break
    else:
        raise ArithmeticError("period search limit")
    order = next(j for j in range(1,q+1) if pow(2,j,q)==1)
    period = lcm(4*i,2*order,q*(q*q-1))

    @lru_cache(None)
    def project(e):
        if e == 1:
            return frozenset([-1%q])
        h = (e-1)//2
        coeff = power_of_x(h//2, polynomial)
        bits = 0
        for j, vector in enumerate(orbit):
            if coeff >> j & 1:
                bits ^= vector
        # Only complete pairs of letters had their factor of 2 removed.
        scale = pow(2, 2*(h//2)-3, q)
        values = []
        while bits:
            j = bits.bit_length()-1
            v = states[j]
            bits ^= 1 << j
            ends = (advance(v,1), advance(v,-1)) if h%2 else (v,)
            for a,b,c,w in ends:
                numerator = (a+b)**2 + 4*c*(a+b) - 4*c*c + 8*w*(a-b)
                values.append((scale*numerator)%q)
        return parities(values)

    def transform(d, factors):
        answer = set()
        for m in mobius_denominators(factors):
            e = d//m
            image = parities(dickson(m,x,pow(2,e,q),q) for x in project(e))
            answer.symmetric_difference_update(image)
        return frozenset(answer)

    return transform, period, start.bit_length()-1


def direct(d):
    # Trial factorization and search for primitive norm representations.
    bound = 1 << (d+2)
    limit = isqrt(bound)
    table = primes_up_to(limit)
    exact = set()
    extra = set()
    for x in range(-limit+(limit+5)%8,limit+1,8):
        n = bound-x*x
        remaining = n
        odd = []
        for q in table:
            if q*q > remaining:
                break
            exponent = 0
            while remaining%q == 0:
                remaining //= q
                exponent += 1
            if exponent%2:
                odd.append((q,exponent))
        if remaining > 1:
            odd.append((remaining,1))
        if len(odd) != 1:
            continue
        p, power = odd[0]
        if p%16 != 7:
            continue
        r = exact_order(p,d)
        if r == d and power%4 == 1:
            exact.add(x)
        ratio = d//r
        if ratio%p == 0:
            while ratio%p == 0:
                ratio //= p
            if ratio == 1:
                extra.add(x)
    return exact, extra


def verify():
    small = {d:direct(d) for d in range(3,28,2)}
    rows = []
    common = 1
    main_factors = (3,5,7,137,3299)
    factors = (5,6317,10861)
    require(MAIN == 7*prod(main_factors) and D == prod(factors), "factorization")
    require(all(fmpz(p).is_prime() for p in main_factors+factors+(P,OTHER)), "primes")
    for q in MODULI:
        transform, period, start = get_projection(q)
        require((P-1)//4 >= start and PERIOD%period == 0, "bad period bound")
        common = lcm(period,common)
        for d,(exact,extra) in small.items():
            expected = parities(x%q for x in exact|extra)
            prime_divisors = [p for p in primes_up_to(d) if d%p == 0]
            require(expected == transform(d,prime_divisors), "small projection")
        main = transform(MAIN,main_factors)
        tested = transform(D,factors)
        first = transform(D*P,factors+(P,))
        second = transform(D*OTHER,factors+(OTHER,))
        require(first == second, "multipliers distinguished")
        _, gates = chain(P,D)
        x,_ = signed_coordinates(P,D,gates,fmpz(8*q))
        removed = int(dickson(P,x%q,pow(2,D,q),q))
        true_first = first.symmetric_difference([removed])
        require(len(tested)%2 and len(second)%2 and len(true_first)%2 == 0,
                "total parity")
        rows.append(dict(modulus=q, period=period, main=sorted(main),
                         control=sorted(tested), common_lift=sorted(first),
                         correction=removed, corrected_lift=sorted(true_first)))
    require(common == PERIOD, "unexpected joint period")
    return dict(main=MAIN, joint_period=common, inputs=[P,OTHER],
                small_checks=len(small)*len(rows),
                small_ramification={str(d):sorted(a) for d,(_,a) in small.items() if a},
                rows=rows)


if __name__ == "__main__":
    data = verify()
    record = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with record.open("x") as output:
            json.dump(data, output, indent=2)
            output.write("\n")
    require(json.loads(record.read_bytes()) == data, "record changed")
    print(data["small_checks"], data["small_ramification"], data["rows"][-1])
