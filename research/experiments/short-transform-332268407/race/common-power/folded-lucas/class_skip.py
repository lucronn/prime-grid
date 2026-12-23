"""Check the short Riesel ideal relations against ordinary class composition."""

from functools import cache
from itertools import product
import json
from math import gcd, prod
from pathlib import Path
import sys
from time import perf_counter, process_time

from flint import ctx, fmpz

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"full-order"))
import ideals


def factors(n):
    return {int(p): int(e) for p, e in sorted(fmpz(n).factor())}


def centered_form(norm, a, root):
    """The ideal (a,theta-root) has norm form [a,1-2*root,c]."""
    b = (1-2*root) % (2*a)
    if b > a:
        b -= 2*a
    c, remainder = divmod(b*b+4*norm-1, 4*a)
    assert remainder == 0 and gcd(a, b, c) == 1
    return a, b, c


def direct_power(k, length, h):
    """At most one swap for 0 <= h <= length."""
    a, c = 1 << h, k << (length-h)
    return (a, 1, c) if a <= c else (c, -1, a)


def lift(norm, p, root, exponent):
    """Newton lift a simple root of X²-X+norm from p to p^exponent."""
    modulus = p
    goal = p**exponent
    while modulus < goal:
        modulus = min(modulus*modulus, goal)
        value = root*root-root+norm
        root = (root-value*pow(2*root-1, -1, modulus)) % modulus
    assert (root*root-root+norm) % goal == 0
    return goal, root


def mixed_form(norm, generators, residual):
    """Construct the ideal after removing a multiple of the known relation."""
    a, root = 1, 0
    for (p, selected), power in zip(generators, residual, strict=True):
        if not power:
            continue
        modulus, local = lift(norm, p, selected, abs(power))
        if power < 0:
            local = 1-local
        root += a*((local-root)*pow(a, -1, modulus) % modulus)
        a *= modulus
    return centered_form(norm, a, root)


def reduced(norm, form):
    a, b, c = form
    assert b*b-4*a*c == 1-4*norm
    return ideals.reduce_ideal(norm, a, (1-b)//2)


def same_class(norm, left, right):
    """Test equality by composing with the conjugate, including boundary forms."""
    a, root = right
    return ideals.multiply(norm, left, (a, (1-root) % a)) == ideals.UNIT


def powers(k, m):
    length = m-2
    norm = k << length
    factors_k = factors(k)
    generators = [(2, 0)]+[(p, 0) for p in factors_k]
    limit = length*max(1, length//(2*k.bit_length()))
    value = ideals.UNIT
    direct = compressed = 0
    for h in range(limit+1):
        assert (value == ideals.UNIT) == (h == 0)
        if h <= length:
            form = direct_power(k, length, h)
            assert abs(form[1]) <= form[0] <= form[2]
            assert same_class(norm, value, reduced(norm, form))
            direct += 1
        if h > length:
            j = (h+length//2)//length
            residual = [h-j*length]+[-j*e for e in factors_k.values()]
            form = mixed_form(norm, generators, residual)
            assert form[0] < norm and same_class(norm, value, reduced(norm, form))
            compressed += 1
        value = ideals.twice_ideal(norm, value)
    return dict(k=k, m=m, prime=bool(fmpz(4*norm-1).is_prime()),
                direct=direct, compressed=compressed, last_exponent=limit)


def extra_split_prime(norm):
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        if norm % p == 0:
            continue
        for r in range(p):
            if (r*r-r+norm) % p == 0 and (2*r-1) % p:
                return p, r
    raise AssertionError("no extra split prime")


def mixed(k, m):
    norm = k << (m-2)
    split = factors(norm)
    generators = [(p, 0) for p in split]+[extra_split_prime(norm)]
    relation = list(split.values())+[0]

    @cache
    def power(i, e):
        if e == 0:
            return ideals.UNIT
        p, root = generators[i]
        if e < 0:
            root = (1-root) % p
        smaller = power(i, e-1 if e > 0 else e+1)
        return ideals.multiply(norm, smaller, (p, root))

    def compose(exponents):
        value = ideals.UNIT
        for i, exponent in enumerate(exponents):
            value = ideals.multiply(norm, value, power(i, exponent))
        return value

    assert compose(relation) == ideals.UNIT
    half = power(0, -(m-2)//2)
    assert same_class(norm, ideals.multiply(norm, half, half), compose([0]+relation[1:]))
    count = short = halvings = successful = 0
    for residual in product(range(-2, 3), repeat=len(generators)):
        form = mixed_form(norm, generators, residual)
        a, b, c = form
        if a >= norm:
            continue
        reference = compose(residual)
        assert same_class(norm, reference, reduced(norm, form))
        assert (reference == ideals.UNIT) == (a == 1)
        count += 1
        if a*a < norm:
            assert abs(b) <= a < c
            assert (ideals.multiply(norm, reference, reference) == ideals.UNIT) == (a == 1)
            short += 1
        for j in (0, 1):
            difference = [r+j*w for r, w in zip(residual, relation, strict=True)]
            target = [d % 2 for d in difference]
            candidate = [(d+v)//2 for d, v in zip(difference, target, strict=True)]
            left = compose(candidate)
            equal = same_class(norm, ideals.multiply(norm, left, left), compose(target))
            assert equal == (a == 1)
            if equal:
                assert target == [j*w % 2 for w in relation]
            halvings += 1
            successful += int(equal)
    return dict(k=k, m=m, extra_prime=generators[-1][0], products=count,
                direct_reductions=short, halvings=halvings, successful=successful)


def small_ratios(d, bound):
    """Enumerate numerator and denominator polynomials, then check every small root."""
    k, radix, maximum = 5, 1024, 5
    n = k*radix**d-1
    assert (k+1)*d*(1+maximum)*bound**2 < radix-1
    vectors = list(product(range(-bound, bound+1), repeat=d))
    values = [sum(c*radix**i for i, c in enumerate(v)) for v in vectors]
    allowed = {0: {0}, 1: {1, n-1}, 4: {2, n-2}}
    if d % 2 == 0:
        root = pow(radix, -(d//2), n)
        allowed[k] = {root, n-root}
    checked = small = 0
    for denominator in values:
        if gcd(denominator, n) != 1:
            continue
        inverse = pow(denominator, -1, n)
        for numerator in values:
            ratio = numerator*inverse % n
            constant = ratio*ratio % n
            if 2*constant > n:
                constant -= n
            if abs(constant) <= maximum:
                assert ratio in allowed[constant]
                small += 1
            checked += 1
    assert small > 0
    return dict(d=d, coefficient_bound=bound, checked=checked, small_roots=small)


def target():
    sieve = json.loads((HERE/"sieve.json").read_bytes())
    m, first = sieve["m"], sieve["k0"]
    last = first+sieve["stride"]*(sieve["count"]-1)
    length = m-2
    assert 2**30 < first < last < 2**31 and first % 6 == 5 and sieve["stride"] == 6
    assert factors(length) == {2: 1, 11: 1, 15_099_673: 1}
    assert 6**11 < first < last < 7**11
    assert factors(m) == {2: 3, 3: 2, 19: 1, 37: 1, 6563: 1}
    assert sieve["surviving_cubes"] == 0 and 3**19 % 6 != 5
    assert 2**19 < first <= 3**19 <= last < 4**19
    skips = length//62
    limit = length*skips
    assert length//2+31*skips <= length and limit == 1_779_871_780_522_088
    coefficient_bits = 83_048_168
    size = (last+1)*2*(1+2**31)
    assert size.bit_length()+2*coefficient_bits < m//2
    return dict(length=length, multiplier_max=last, skips=skips,
                order_strictly_above=limit, no_nontrivial_ambiguity_through=limit//2,
                quadratic_split_coefficient_power=coefficient_bits)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    ctx.threads = 1
    start, cpu = perf_counter(), process_time()
    cases = [(5, 8), (11, 8), (71, 8), (35, 10), (125, 10), (65, 16), (5, 64), (35, 128)]
    assert (71 << 8)-1 == 5**2*727
    result = dict(powers=[powers(k, m) for k, m in cases],
                  mixed=[mixed(k, m) for k, m in cases],
                  ratios=[small_ratios(2, 2), small_ratios(3, 2), small_ratios(4, 1)],
                  target=target())
    path = HERE/"class_skip.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(json.dumps(result["target"], indent=2))
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
