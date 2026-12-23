"""Test what the full 64-position Pell modulus reveals about Mersenne primes."""
from math import lcm, prod
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_census import extended_labels, range_data, read, verified_tests
from grid_census_stream import ANCHOR, KNOWN, basis, build, odd_parts, solve, xor_columns
from grid_select_conditional import LATER, known, matched


def constants(parts):
    # Certify the small prime components of this fixed LCM by multiplication.
    prime_powers = {}
    for d in parts:
        factors = fmpz(d).factor()
        assert prod(int(q)**e for q, e in factors) == d
        for q, e in factors:
            prime_powers[int(q)] = max(int(e), prime_powers.get(int(q), 0))
    primes = sorted(prime_powers)
    assert all(q % 3 == 1 and fmpz(q).is_prime() for q in primes)
    assert prod(q**e for q, e in prime_powers.items()) == lcm(*parts)
    print("Local primes, repeated", len(primes), [(q, e) for q, e in prime_powers.items() if e > 1])
    return primes


def check_units(primes):
    # If q divides M_p, p prime, p>=100000, then p divides the part of
    # q-1 left after stripping all primes <=2267 and 2^part is 1 mod q.
    possible = []
    for q in primes:
        part = q-1
        for small in range(2, 2268):
            while part % small == 0:
                part //= small
        if part >= 100000 and pow(2, part, q) == 1:
            possible.append((q, part))
    assert possible == [(17927599, 229841)] and fmpz(229841).is_prime()
    print("Only nonunit, prime exponent at least 100000", possible)


def check_identity(parts):
    prime = parts[18]
    assert prime == 18405321661 and fmpz(prime).is_prime()
    factors = [2, 2, 3, 3, 3, 5, 11, 17, 19, 53, 181]
    assert prod(factors) == prime-1
    assert all(pow(2, (prime-1)//r, prime) != 1 for r in set(factors))
    print("Time 19, modulus, period of powers of two", prime, prime-1)


def binary_characters(sweep, parts, primes):
    """Match every multiplicative sign of the actual LCM residue with both outcomes."""
    census, bits, extra, _ = range_data()
    census, _ = extended_labels(census, bits, extra)
    assert len(census) == 2_329_806
    modulus = lcm(*parts)
    _, residue, _ = sweep(census, modulus)
    assert residue % parts[-1] == 111276054889649253353279344886423578

    def signature(value):
        signs = [fmpz(value).jacobi(q) for q in primes]
        assert 0 not in signs
        return sum(1 << i for i, s in enumerate(signs) if s == -1)

    target = signature(residue)
    results = verified_tests(read("all-prp.csv.gz"))
    negatives = sorted(p for (p, kind), word in results.items()
                       if kind == 1 and int(word, 16) > 1 and p < 4*ANCHOR and fmpz(p).is_prime())
    assert pow(2, ANCHOR, 2*ANCHOR+1) == 1
    labels = sorted(negatives+[ANCHOR, KNOWN])
    rows = []
    for q in primes:
        symbol, _, row = sweep(labels, q, True)
        assert symbol
        # The sweep returns (q/M). Use (M/q) here.
        rows.append((row if q % 4 == 1 else -row) < 0)
    data = np.packbits(np.stack(rows, axis=1), axis=1, bitorder="little")
    words = dict(zip(labels, (int.from_bytes(v, "little") for v in data)))
    assert primes[:2] == [7, 13] and all(v % 4 in (0, 3) for v in words.values())

    # Trade an odd subset of negatives against one historical positive.
    pool = negatives[:160]
    augmented = basis([(words[p] << 1) | 1 for p in pool])
    support, error = solve(augmented, (words[KNOWN] << 1) | 1)
    assert len(augmented) == 133 and not error
    used = [p for i, p in enumerate(pool) if (support >> i) & 1]
    pairs = list(zip(negatives[160:482:2], negatives[161:482:2]))
    switches = basis([words[a] ^ words[b] for a, b in pairs])
    assert len(switches) == 132 and len(pairs) == 161
    fixed = [ANCHOR, negatives[-1]]
    positive = [KNOWN]+used[1::2]
    negative = used[::2]
    initial = fixed+positive+[a for a, _ in pairs]
    choice, error = solve(switches, target ^ xor_columns(words, initial))
    assert not error
    shared = fixed+[pair[(choice >> i) & 1] for i, pair in enumerate(pairs)]
    print("Binary signatures, support, switch rank, target", len(primes), len(used),
          len(switches), hex(target))
    values = [residue]
    for unique in (positive, negative):
        group = sorted(shared+unique)
        assert len(group) == len(set(group)) == 192 and [group[0], group[-1]] == fixed
        # Direct Python powering and multiplication, independent of the switches.
        value = 1
        for p in group:
            value = value*(pow(2, p, modulus)-1) % modulus
        assert signature(value) == target
        values.append(value)
        print("Contains positive, cardinality, endpoints, residue at time 19",
              KNOWN in group, len(group), fixed, value % parts[18])
    assert len(set(values)) == 3
    print("Cubic positions differing between controls",
          sum(pow(values[1], (q-1)//3, q) != pow(values[2], (q-1)//3, q) for q in primes))


def raw_distances(labels, training, modulus):
    # Store only the current 3212-bit residue and the ten training values.
    reference = [int(pow(fmpz(2), p, modulus))-1 for p in training]
    step = fmpz(1)
    previous = 0
    distances = []
    for i, p in enumerate(map(int, labels)):
        gap = p-previous
        if gap < 4096:
            step = (step << gap) % modulus
        else:
            step = step * pow(fmpz(2), gap, modulus) % modulus
        value = int(step)-1
        if i % 397 == 0:
            assert value == pow(2, p, int(modulus))-1
        distances.append(sum((value ^ older).bit_count() for older in reference))
        previous = p
    return np.asarray(distances)


def cubic_codes(labels, q):
    # The three roots of x^3=1 have distinct sorted numerical values.
    # Codes 0,1,2 identify them consistently for a fixed q.
    exponent = (q-1)//3
    prime = fmpz(q)
    z = fmpz(1)
    previous = 0
    roots = {1: 0}
    codes = np.empty(len(labels), dtype=np.int8)
    for i, p in enumerate(map(int, labels)):
        gap = p-previous
        z = ((z << gap) if gap <= 256 else z*pow(fmpz(2), gap, prime)) % prime
        value = int(pow(z-1, exponent, prime))
        if value not in roots:
            assert value != 0 and pow(value, 3, q) == 1
            other = q-1-value
            roots[min(value, other)] = 1
            roots[max(value, other)] = 2
        codes[i] = roots[value]
        previous = p
    assert len(roots) in (1, 3)
    return codes


def scores(sweep, parts, primes, labels, training):
    indices = labels.searchsorted(training)
    assert list(labels[indices]) == training
    raw = raw_distances(labels, training, fmpz(lcm(*parts)))
    print("Raw distances calculated", len(raw))
    result = [raw]
    for moduli in (parts, primes):
        distance = np.zeros(len(labels), dtype=np.int32)
        for d in moduli:
            symbol, _, signs = sweep(labels, d, True)
            assert symbol and not np.any(signs == 0)
            nplus = int((signs[indices] == 1).sum())
            distance += np.where(signs == 1, len(training)-nplus, nplus)
        result.append(distance)
    print("Jacobi distances calculated")
    distance = np.zeros(len(labels), dtype=np.int32)
    for q in primes:
        codes = cubic_codes(labels, q)
        counts = np.bincount(codes[indices], minlength=3)
        distance += len(training)-counts[codes]
        for i in range(0, len(labels), 1021):
            value = pow(pow(2, int(labels[i]), q)-1, (q-1)//3, q)
            assert codes[i] == (0 if value == 1 else 1 if value < q-1-value else 2)
    result.append(distance)
    return np.column_stack(result)


def report(groups, labels, distances):
    print("Winner, survivors, ranks (raw, trace signs, local signs, cubic), best monotone")
    ranks = []
    for winner, population in groups:
        scores = distances[labels.searchsorted(population)]
        row = int(population.searchsorted(winner))
        before = np.arange(len(population)) < row
        earlier = (scores < scores[row]) | ((scores == scores[row]) & before[:, None])
        rank = 1+earlier.sum(axis=0)
        # Any score nondecreasing in all four distances must put these earlier.
        best = 1+int(np.count_nonzero(np.all(scores[:row] <= scores[row], axis=1)))
        assert best <= min(rank)
        print(winner, len(population), rank.tolist(), best)
        ranks.append([len(population), *rank, best])
    results = np.array(ranks)
    print("Top tenth counts for primary and later, all-group minimum ranks")
    for part in (results[:-2], results[-2:]):
        print((part[:, 1:5] <= part[:, :1]//10).sum(axis=0).tolist())
    print(results[:, 1:].min(axis=0).tolist())


def main():
    parts = list(odd_parts(64))
    primes = constants(parts)
    check_units(primes)
    check_identity(parts)
    primary, training = known()
    groups = [(winner, matched(winner, 24)[1]) for winner in primary+list(LATER)]
    labels = np.unique(np.concatenate([training]+[ps for _, ps in groups]))
    assert len(labels) == sum(len(ps) for _, ps in groups)+len(training)
    assert 229841 not in labels
    with TemporaryDirectory() as directory:
        sweep = build(directory)
        binary_characters(sweep, parts, primes)
        values = scores(sweep, parts, primes, labels, training)
    report(groups, labels, values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    main()
    print("CPU seconds", process_time()-start)
