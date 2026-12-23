"""Find the first raw hit in each odd residue modulo 8 directly in the Delta coordinate.

Replay with uv run --offline --no-project --with python-flint --python 3.12 python -B tower.py.
Only the test controls below expand full series. The prize-size projection uses scalars.
"""
from collections import Counter
from hashlib import sha256
import json
from math import exp, isqrt, log, pi
import sys

from flint import nmod_poly

from identity import prime
from pool import check, HERE

OUTPUT = HERE / "tower.json"
ONE = nmod_poly([1], 2)


def delta(size):
    series = nmod_poly([], 2)
    for x in range(1, isqrt(size-1)+1, 2):
        series[x*x] = 1
    return series


def direct_lambert(i, size):
    # Odd multiples of positive d congruent to +1 or -1 modulo 2L.
    period = 1 << (i+2)
    series = bytearray(size)
    for residue in (1, period-1):
        for d in range(residue, size, period):
            for n in range(d, size, 2*d):
                series[n] ^= 1
    return nmod_poly(list(series), 2)


def check_lambert(precision):
    t = delta(precision)
    last = direct_lambert(0, precision)
    check(last == t, "odd square identity")
    levels = []
    for i in range(1, precision.bit_length()-1):
        current = direct_lambert(i, precision)
        product = current.mul_low(current+last, precision)
        check(product == t.pow_trunc(1 << (i+1), precision), "Lambert product")
        last = current
        levels.append(i)
    return dict(precision=precision, levels=levels)


def next_layer(previous, shift, size):
    # V=previous*(1+t^shift V²). Fix the first shift coefficients,
    # then double the number of known terms plus shift at every step.
    known = shift
    current = previous.truncate(known)
    while known < size:
        known = min(size, 2*known+shift)
        square = current.pow_trunc(2, known-shift)
        correction = previous.mul_low(square, known-shift).left_shift(shift)
        current = previous.truncate(known) + correction
    return current


def transform(bits):
    # Build V_i(t)*W(t), with no primality labels, divisors or square pairs.
    size = 1 << bits
    v = ONE
    for i in range(1, bits-1):
        v = next_layer(v, (1 << (i+1))-2, size)
    result = nmod_poly([], 2)
    for k in range(2, bits, 2):
        result += v.truncate(size-(1<<k)).left_shift(1<<k)
    return result


def odd_section(product, m, stop):
    return [u for u in range(1, stop, 2) if product[u << m]]


def first_by_residue(support):
    first = {}
    for u in support:
        first.setdefault(str(u%8), u)
    return first


def undo_coordinate(support, stop):
    # Small controls only. A leading term in a fixed residue class does
    # not need this cost. The full composition cross-checks every raw bit.
    series = nmod_poly([], 2)
    for u in support:
        series[u] = 1
    q_power = ONE.left_shift(stop)
    original = series.compose_mod(delta(stop), q_power)
    return [u for u in range(1, stop, 2) if original[u]]


def direct_counts(m, stop):
    # Independent enumeration of unweighted integer lattice points.
    cap = 1 + ((stop-1) << m)
    counts = Counter()
    for x in range(1, isqrt(cap)+1, 2):
        for y in range(4, isqrt(cap-x*x)+1, 4):
            u, rest = divmod(x*x+y*y-1, 1 << m)
            if not rest and u%2:
                counts[u] += 1
    return sorted(u for u, count in counts.items() if count%2)


def divisor_check(n):
    check(isqrt(n)**2 != n, "square in test range")
    return sum(n%d == 0 for d in range(1, isqrt(n)+1, 2)) % 2


def check_transform(bits):
    product = transform(bits)
    rows = []
    # Exclude the endpoint square (2^(m-1)-1)^2 by imposing bits < 2m-2.
    for m in range(bits//2+2, bits):
        stop = 1 << (bits-m)
        support = odd_section(product, m, stop)
        first = first_by_residue(support)
        actual = direct_counts(m, stop)
        check(undo_coordinate(support,stop)==actual, "coordinate inversion")
        check(first==first_by_residue(actual), "first-hit error")
        numbers = {u:1+(u<<m) for u in range(1,stop,2)}
        by_division = [u for u,n in numbers.items() if divisor_check(n)]
        check(by_division == actual, "divisor parity error")
        proven = {u for u,n in numbers.items() if prime(n)}
        check(proven.issubset(actual), "lost a prime")
        rows.append(dict(m=m, count=len(numbers), primes=len(proven), raw=len(actual),
                         first=first, first_primes=sum(u in proven for u in first.values()),
                         transformed_terms=len(support), changed=len(set(support)^set(actual))))
    bitmap = bytes(int(product[i]) for i in range(1<<bits))
    return dict(precision_bits=bits, depth=bits-2, sha256=sha256(bitmap).hexdigest(), rows=rows)


def projection():
    m, w = 332_192_808, 27
    bits = m+w+1
    count = 1 << w
    # Independent Poisson processes for true and false hits, split evenly
    # over the four odd residue classes. No empirical full-size rate assumed.
    rate = 2*count/(bits*log(2)-1)
    s = pi*pi/8
    per_class = (1-exp(-s*rate/4))/s
    return dict(m=m, count=count, depth=bits-2, exponent_bits=bits,
                digits=[int(m*log(2)/log(10))+1, int(bits*log(2)/log(10))+1],
                estimated_real=rate, estimated_false=rate*(s-1),
                earliest_real=(1-exp(-s*rate))/s, per_class=per_class,
                any_first_real=1-(1-per_class)**4, any_real=1-exp(-rate),
                seconds_per_layer_in_one_year=365*86400/(bits-2))


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "use --record or no arguments")
    controls = [check_transform(b) for b in (14,17,20)]
    totals = Counter()
    for control in controls:
        for row in control["rows"]:
            for key in ("count", "primes", "raw", "first_primes", "changed"):
                totals[key] += row[key]
            totals["first"] += len(row["first"])
    result = dict(lambert=check_lambert(1<<15), transforms=controls,
                  totals=totals, projection=projection())
    if sys.argv[1:]:
        with OUTPUT.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
    check(json.loads(OUTPUT.read_bytes()) == result, "changed results")
    print(totals, result["projection"])
