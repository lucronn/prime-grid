"""Power-weighted divisor products and a one-call, two-position decoder."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod

from binary_rank import timed
from dyadic_mass import all_divisors
from inverse_block import certify, fibonacci_replay
from overlap_check import factor
from primitive import divisors
from structure import primes_through
from word_sigma import Q, blocks, first_zero


def fields(q):
    """Prove each auxiliary prime by forcing order divisible by q² at every factor."""
    choices = []
    for m in range(2, 4097, 2):
        p = m*q*q+1
        if p >= q**4:
            break
        if pow(2, p-1, p) == 1 and gcd(pow(2, m*q, p)-1, p) == 1:
            choices.append(p)
            if len(choices) == 2:
                return tuple(choices)
    raise ArithmeticError("Insufficient prime fields")


def power_product(ds, modulus):
    value = 1
    for d in ds:
        value = value*pow(d, d, modulus) % modulus
    return value


def combine(rows, modulus):
    """Each row gives the exact divisor sum and the power product modulo modulus."""
    total = value = 1
    for sigma, component in rows:
        value = pow(value, sigma, modulus)*pow(component, total, modulus) % modulus
        total *= sigma
    return total, value


def separate(values, modulus):
    def components():
        for n in values:
            ds = divisors(n)
            yield sum(ds), power_product(ds, modulus)

    return combine(components(), modulus)[1]


def tag(n, q, primes):
    a, remainder = divmod(n+1, q)
    assert not remainder
    if a % q == 0 or any(n % p == 0 for p in primes):
        return None
    inverse = pow(a, -1, q)
    return tuple(pow(n, (p-1)//q*inverse, p) for p in primes)


def project(value, q, primes):
    return (pow(value, q-1, q**3),
            *(pow(value, (p-1)//(q*q), p) for p in primes))


def stream(values, q, primes):
    """Accumulate three group elements of exponent q² and a divisor sum mod q²."""
    moduli = (q**3, *primes)
    sigma = 1
    weights = (1, 1, 1)
    for n in values:
        if any(n % p == 0 for p in primes):
            return None
        ds = divisors(n)
        total = sum(ds) % (q*q)
        part = project(power_product(ds, prod(moduli)), q, primes)
        weights = tuple(pow(x, total, p)*pow(y, sigma, p) % p
                        for x, y, p in zip(weights, part, moduli))
        sigma = sigma*total % (q*q)
    return weights


def observation(weights, q, primes):
    if not weights or 0 in weights:
        return None
    residue = weights[0]-1
    assert residue % q == 0
    if residue == 0:
        return None
    count = 1 if residue % (q*q) else 2
    unit = (residue//q**count) % q
    normalize = count*pow(unit, -1, q) % q
    response = []
    for component, p in zip(weights[1:], primes):
        projected = pow(component, q**(2-count), p)
        if pow(projected, q, p) != 1:
            return None
        response.append(pow(projected, normalize, p))
    return count, tuple(response)


def unique_match(tags, count, response, primes):
    """The dictionary records duplicate keys so they cannot hide ambiguous pairs."""
    if count == 1:
        hits = [j for j, key in enumerate(tags) if key == response]
        return tuple(hits) if len(hits) == 1 else ()
    seen = {}
    match = ()
    for j, key in enumerate(tags):
        other = tuple(z*pow(x, -1, p) % p for z, x, p in zip(response, key, primes))
        if other in seen:
            if match or seen[other] is None:
                return ()
            match = (seen[other], j)
        seen[key] = None if key in seen else j
    return match


def decode(values, weights, q, primes):
    observed = observation(weights, q, primes)
    if not observed:
        return ()
    tags = [tag(n, q, primes) for n in values]
    if None in tags:
        return ()
    return unique_match(tags, *observed, primes)


def local_checks():
    modulus = Q**3*prod(fields(Q))
    trial = primes_through(64)
    for n in range(1, 4096, 2):
        parts = factor(n, trial)
        rows = []
        for p, e in parts:
            ds = [p**j for j in range(e+1)]
            rows.append((sum(ds), pow(p, sum(j*p**j for j in range(e+1)), modulus)))
        ds = divisors(n)
        assert combine(rows, modulus) == (sum(ds), power_product(ds, modulus))
    pairs = 0
    for x in range(1, 128):
        for y in range(1, 128):
            if gcd(x, y) == 1:
                assert separate((x, y), modulus) == power_product(divisors(x*y), modulus)
                pairs += 1
    print("prime-power decompositions, coprime pairs", 2048, pairs)


def projection_checks():
    # The principal-unit logarithm turns this component into three divisor sums.
    for q in (11, 23, Q):
        modulus = q**3
        half = pow(2, -1, modulus)
        table = [0]*2048
        for d in range(1, len(table), 2):
            z = pow(d, q-1, modulus)
            term = d*(4*z-z*z-3)*half % modulus
            for k in range(d, len(table), 2*d):
                table[k] += term
        checked = 0
        for n in range(1, len(table), 2):
            if n % q:
                log_value = table[n] % modulus
                recovered = (1+log_value+half*log_value**2) % modulus
                assert recovered == pow(power_product(divisors(n), modulus), q-1, modulus)
                checked += 1
        print("principal projections", q, checked)


def direct_matches(tags, count, response, primes):
    return [indices for indices in combinations(range(len(tags)), count)
            if tuple(prod(tags[j][i] for j in indices) % p
                     for i, p in enumerate(primes)) == response]


def audit(rows, field_pairs):
    stats = Counter()
    cases = [n for _, row in rows for n in row]
    trial = primes_through(isqrt(max(cases)))
    prime = {n for n in cases if factor(n, trial) == [(n, 1)]}
    for q, row in rows:
        primes = field_pairs[q]
        modulus = q**3*prod(primes)
        for mask in range(1 << len(row)):
            part = [n for j, n in enumerate(row) if mask >> j & 1]
            hits = tuple(j for j, n in enumerate(part) if n in prime)
            value = power_product(all_divisors(part), modulus)
            assert value == separate(part, modulus)
            stats["subsets"] += 1
            stats["with prime"] += bool(hits)
            weights = project(value, q, primes)
            streamed = stream(part, q, primes)
            if 0 in weights:
                assert streamed is None
            else:
                assert streamed == weights
            answer = decode(part, weights, q, primes)
            if answer:
                stats["proposal"] += 1
                stats["wrong first"] += answer[0] not in hits
            tags = [tag(n, q, primes) for n in part]
            if None in tags:
                stats["invalid tag"] += 1
                continue
            if any(n not in prime and sum(divisors(n)) % q == 0 for n in part):
                stats["composite zero"] += 1
                continue
            if not hits:
                stats["clean empty"] += 1
                stats["empty proposed"] += bool(answer)
                continue
            if len(hits) > 2:
                stats["clean overflow"] += 1
                assert not answer
                continue
            observed = observation(weights, q, primes)
            assert observed and observed[0] == len(hits)
            matches = direct_matches(tags, *observed, primes)
            assert hits in matches
            if len(matches) == 1:
                assert answer == hits
                stats[f"clean recovery {len(hits)}"] += 1
            else:
                assert not answer
                stats["collision"] += 1
    print("audit", dict(stats))
    return prime


def controls():
    times = Counter()
    with timed(times, "setup"):
        rows, _ = blocks()
    with timed(times, "fields"):
        field_pairs = {q: fields(q) for q in sorted({q for q, row in rows})}
        moduli = {q: q**3*prod(pair) for q, pair in field_pairs.items()}
    with timed(times, "trial"):
        trial = primes_through(97)
    prime = audit(rows, field_pairs)
    print("toy auxiliaries", field_pairs)
    product_modes = ("joint", "separate", "stream")
    for mode in ("uniform", "TF97", "bisection", *product_modes):
        counters = Counter()
        found = set()
        extra = 0
        if mode in product_modes:
            extra = times["fields"]
        if mode == "TF97":
            extra = times["trial"]
        with timed(times, mode):
            for q, row in rows:
                if mode == "bisection":
                    remaining = row[:]
                    for _ in range(2):
                        n = first_zero(remaining, q, counters)
                        if n is None:
                            break
                        counters["tests"] += 1
                        if certify(n):
                            assert fibonacci_replay(n)
                            found.add(n)
                            break
                        remaining.remove(n)
                    continue
                selected = row
                if mode == "TF97":
                    selected = [n for n in row if all(n == p or n % p for p in trial)]
                if mode in product_modes:
                    if mode == "joint":
                        ds = all_divisors(row)
                        counters["visits"] += len(ds)
                        value = power_product(ds, moduli[q])
                        weights = project(value, q, field_pairs[q])
                    elif mode == "separate":
                        value = separate(row, moduli[q])
                        weights = project(value, q, field_pairs[q])
                    else:
                        weights = stream(row, q, field_pairs[q])
                    matches = decode(row, weights, q, field_pairs[q])
                    selected = [row[j] for j in matches[:1]]
                for n in selected:
                    counters["tests"] += 1
                    if certify(n):
                        assert fibonacci_replay(n)
                        found.add(n)
                        break
        assert found <= prime
        missed = sum(bool(prime.intersection(row)) and not found.intersection(row) for q, row in rows)
        print(mode, dict(counters), "hits, skipped primes, missed blocks, ms",
              len(found), len(prime-found), missed, (times["setup"]+extra+times[mode])*1000)


if __name__ == "__main__":
    local_checks()
    projection_checks()
    controls()
