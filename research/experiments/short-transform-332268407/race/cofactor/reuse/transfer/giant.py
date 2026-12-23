"""A small reference implementation and symbolic projections for Mersenne giant steps."""

from dataclasses import dataclass
from fractions import Fraction
from math import gcd
from pathlib import Path
import json
import sys

from flint import fmpz


HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Plan:
    p: int
    bits: int
    guard: int = 64
    rotations: int = 8

    def __post_init__(self):
        assert self.p >= 5 and fmpz(self.p).is_prime()
        assert self.guard >= 3 and self.p >= self.step + self.precision
        assert 3**200 < 2**317

    @property
    def precision(self):
        return 2*self.bits + self.guard

    @property
    def step(self):
        return (self.p + self.rotations - 1) // self.rotations

    @property
    def width(self):
        slack = self.p - self.step - self.precision
        return 1 + (200*slack) // 317

    @property
    def last_k(self):
        return ((1 << self.bits) - 2) // (2*self.p)


def prefix(value, p, rotation, width):
    """Read the top bits after a cyclic left rotation, using at most two windows."""
    first = (p - width - rotation) % p
    low = min(width, p - first)
    top = (value >> first) & ((1 << low) - 1)
    if low < width:
        top |= (value & ((1 << (width-low)) - 1)) << low
    return top


def project(u, bits, precision):
    """At most one rational with denominator < 2^bits can satisfy the guard."""
    scale = 1 << precision
    fraction = Fraction(u, scale).limit_denominator((1 << bits)-1)
    a, d = fraction.as_integer_ratio()
    if abs(u*d - a*scale) < 2*d:
        return a, d
    return None


def exact_power(value, bound):
    """Return b in [0,bound) for 3^b = value, using exact small-input arithmetic."""
    low, high = 0, bound
    while low < high:
        mid = (low + high) // 2
        power = 3**mid
        if power == value:
            return mid
        if power < value:
            low = mid + 1
        else:
            high = mid
    return None


def recover(plan, modulus, rotated, fraction, first, last):
    a, d = fraction
    if modulus % d:
        return None
    error = abs(rotated - a*(modulus // d))
    if not error:
        return None
    offset = (error & -error).bit_length() - 1
    if offset >= plan.step:
        return None
    baby = exact_power(error >> offset, last-first+1)
    if baby is None:
        return None
    factor = 1 + 2*plan.p*(first+baby)
    if factor % d or modulus % factor:
        return None
    return factor


def search(plan, first, last, *, quotient_power=None):
    """Walk the giant blocks backwards with one fixed positive multiplier."""
    assert 0 <= first <= last <= plan.last_k
    p = plan.p
    modulus = (1 << p) - 1
    top = first + ((last-first) // plan.width) * plan.width
    if quotient_power is None:
        exponent = (modulus - 1) // (2*p)
        value = pow(3, exponent-top, modulus)
    else:
        value = quotient_power * pow(3, -top, modulus) % modulus
    multiplier = 3**plan.width
    found = set()
    windows = hits = accepted = 0
    for start in range(top, first-1, -plan.width):
        stop = min(last, start + plan.width - 1)
        for rotation in range(0, p, plan.step):
            u = prefix(value, p, rotation, plan.precision)
            windows += 1
            fraction = project(u, plan.bits, plan.precision)
            if fraction is None:
                continue
            hits += 1
            rotated = (value << rotation) % modulus
            assert rotated >> (p-plan.precision) == u
            factor = recover(plan, modulus, rotated, fraction, start, stop)
            if factor is not None:
                accepted += 1
                found.add(factor)
        if start > first:
            value = value * multiplier % modulus
    return dict(p=p, bits=plan.bits, guard=plan.guard, rotations=plan.rotations,
                width=plan.width, first=first, last=last, blocks=1+(top-first)//plan.width,
                windows=windows, prefixes=hits, discarded=hits-accepted, found=sorted(found))


def compare(plan, special=None):
    """Independently test every k, including composite complements, by a direct power."""
    p = plan.p
    modulus = (1 << p) - 1
    first, last = 0, plan.last_k
    if special is not None:
        assert modulus % special == 0 and (special-1) % (2*p) == 0
        k = (special-1) // (2*p)
        first = max(0, k - 2*plan.width + 1)
        last = min(last, k + plan.width)
    result = search(plan, first, last)
    expected = []
    primes = []
    for k in range(first, last+1):
        factor = 1 + 2*p*k
        if modulus % factor:
            continue
        q = modulus // factor
        power = pow(3, factor*((q-1)//(2*p)), q)
        if any(power == (s << j) % q for s in (-1, 1) for j in range(p)):
            expected.append(factor)
        if fmpz(q).is_prime():
            primes.append(factor)
    assert result["found"] == expected and set(primes) <= set(expected)
    if special is not None:
        assert special in primes
    result["prime_complements"] = primes
    return result


def synthetic():
    """Force the rational numerator to cancel some or all of the true denominator."""
    plan = Plan(73, 30, 3, 16)
    modulus = (1 << plan.p) - 1
    factor = 439 * 2298041
    q, remainder = divmod(modulus, factor)
    assert not remainder and fmpz(q).is_prime()
    k = (factor-1) // (2*plan.p)
    examples = 0
    denominators = set()
    for a in [0, 1, 439, 2298041, factor-1]:
        for phase in range(plan.p):
            for sign in (1, -1):
                for baby in range(plan.width):
                    raw = (a*q + sign * (3**baby << phase)) % modulus
                    # Choose the first sampled rotation after the phase wraps.
                    rotation = min(range(0, plan.p, plan.step),
                                   key=lambda r: (phase+r) % plan.p)
                    assert (phase + rotation) % plan.p < plan.step
                    rotated = (raw << rotation) % modulus
                    u = prefix(raw, plan.p, rotation, plan.precision)
                    assert u == rotated >> (plan.p-plan.precision)
                    fraction = project(u, plan.bits, plan.precision)
                    # The unreduced numerator gains the same power of two modulo G.
                    # A phase that wraps also shifts a multiple of M, preserving gcd.
                    assert fraction[1] == factor // gcd(a, factor)
                    denominators.add(fraction[1])
                    start = k-baby
                    assert recover(plan, modulus, rotated, fraction, start,
                                   start+plan.width-1) == factor
                    examples += 1
    return dict(examples=examples, p=plan.p, G=factor, denominators=sorted(denominators))


def prefix_controls():
    results = []
    for bits, guard in [(3, 3), (4, 4), (5, 3)]:
        precision = 2*bits + guard
        end = 1 << bits
        # Count the integer points in disjoint intervals around reduced fractions.
        predicted = 3
        for d in range(2, end):
            phi = sum(gcd(j, d) == 1 for j in range(1, d))
            predicted += (3 if d & (d-1) == 0 else 4)*phi
        count = sum(project(u, bits, precision) is not None for u in range(1 << precision))
        assert count == predicted
        results.append(dict(bits=bits, guard=guard, population=1 << precision, hits=count))
    return results


def estimate(p, lower, upper, square_ms, product_ratio):
    plan = Plan(p, upper)
    first = ((1 << lower) - 1 + 2*p-1) // (2*p)
    blocks = 1 + (plan.last_k - first) // plan.width
    rotations = len(range(0, p, plan.step))
    windows = rotations * blocks
    # Subtracting the highest block start cannot affect the seed's leading bit.
    assert p - 1 - p.bit_length() > upper + p.bit_length() + 1
    seed_steps = p - 1 - p.bit_length()
    result = dict(p=p, lower_bit=lower, upper_bit=upper, baby_width=plan.width,
                  k_count=plan.last_k-first+1, seed_steps=seed_steps, blocks=blocks,
                  giant_products=blocks-1, rotations=rotations, windows=windows,
                  prefix_bits=plan.precision, uniform_expected_hits_upper=4*windows/(1 << plan.guard))
    if square_ms is not None:
        days = square_ms / 86_400_000
        extra = (blocks-1) * product_ratio
        result.update(square_ms=square_ms, seed_days=round(seed_steps*days, 6),
                      giant_days_equal_square_cost=round((blocks-1)*days, 6),
                      giant_days=round(extra*days, 6), total_days=round((seed_steps+extra)*days, 6),
                      relative_to_p=round((seed_steps+extra)/p, 6))
    return result


def projections():
    archive = HERE.parent.parent
    t4 = json.loads((archive.parent / "broad-screen/cuda/summary.json").read_text())
    ratio_source = json.loads((archive / "yields.json").read_text())
    ratio = ratio_source["product_seconds"] / ratio_source["square_seconds"]
    times = {row["exponent"]: row["checked_ms"] for row in t4["trials"]
             if row["plan"] == t4["fastest"]}
    assert 340124137 in ratio_source["targets"]
    times[340124137] = sum(times.values()) / len(times)
    intervals = [(337223773, 0, 80), (337223773, 84, 85), (337223773, 84, 88),
                 (332268407, 82, 83), (340124137, 76, 80),
                 (1000000007, 75, 80), (1000000007, 80, 84)]
    return dict(product_ratio=ratio,
                intervals=[estimate(p, lo, hi, times.get(p), ratio) for p, lo, hi in intervals])


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    full = [(23, 6), (29, 8), (31, 10), (37, 12), (41, 14), (47, 15), (59, 18),
            (61, 17), (67, 16), (83, 18), (97, 16), (113, 16), (127, 17)]
    selected = [(67, 193707721), (73, 1008839999), (101, 7432339208719),
                (103, 2550183799), (109, 745988807)]
    record = dict(full=[compare(Plan(p, b, 3)) for p, b in full],
                  targeted=[compare(Plan(p, g.bit_length(), 3, 16), g) for p, g in selected],
                  synthetic=synthetic(), prefixes=prefix_controls(), projections=projections())
    path = HERE / "giant.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(record, stream, indent=2)
            stream.write("\n")
    assert record == json.loads(path.read_text())
    print("Complete searches, targeted windows, denominator controls:",
          len(full), len(selected), record["synthetic"]["examples"])
    for row in record["projections"]["intervals"]:
        print(row["p"], row["lower_bit"], row["upper_bit"], row["giant_products"],
              row.get("total_days"))


if __name__ == "__main__":
    main()
