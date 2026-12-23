"""Independent finite checks for ensembles of periodic torsion weights."""

from math import gcd, isqrt
from pathlib import Path
import json
import sys


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            leading = row.bit_length() - 1
            if leading not in pivots:
                pivots[leading] = row
                break
            row ^= pivots[leading]
    return len(pivots)


def shifts(bits, period):
    for _ in range(period):
        yield bits
        bits = (bits >> 1) | ((bits & 1) << (period - 1))


def lifted_shifts(bits, period, resolution, length):
    """All translates, each multiplied by every dyadic singleton mask."""
    for shifted in shifts(bits, period):
        for start in range(resolution):
            yield sum(1 << j for j in range(start, length, resolution)
                      if shifted >> (j % period) & 1)


def phi(n):
    return sum(gcd(j, n) == 1 for j in range(n))


def square_orbit(n):
    """Count residues directly, without a representation dimension formula."""
    squares = {j*j % n for j in range(n) if gcd(j, n) == 1}
    return squares, squares | {2*s % n for s in squares}


def prime_count(n):
    count = 0
    for p in range(3, isqrt(n)+1, 2):
        if n % p == 0:
            count += 1
            while n % p == 0:
                n //= p
    return count + int(n > 1)


def full_table(levels, resolution):
    # Binary elimination on actual residue indicators, including overlaps.
    size = resolution * sum(phi(n) for n in levels)
    length = size + 19
    rows = (sum(1 << j for j in range(start, length, n*resolution))
            for n in levels for start in range(n*resolution))
    observed = rank(rows)
    assert observed == size
    return {"D": resolution, "levels": levels, "rank": observed}


def dimension_check(d):
    orders = []
    for n in range(1, 15*d*d//4+1, 2):
        squares, orbit = square_orbit(n)
        assert len(squares) * (1 << prime_count(n)) == phi(n)
        assert 4*n <= 15*len(squares)**2
        if len(orbit) <= d:
            orders.append(n)
    table = full_table(orders, 4)
    cap = table["rank"] // 4
    return {"dimension": d, "orders": orders, "sum_phi": cap,
            "periodic_rank_at_D4": table["rank"]}


def binary_check(d):
    # Compare enumerated odd orders to the count by exact field degree.
    orders = [n for n in range(1, 1 << d, 2)
              if any(((1 << j)-1) % n == 0 for j in range(1, d+1))]
    degrees = {}
    for j in range(1, d+1):
        degrees[j] = (1 << j) - 1 - sum(c for k, c in degrees.items() if j % k == 0)
    cap = sum(phi(n) for n in orders)
    assert cap == sum(degrees.values())
    return {"odd_orders": orders, "exact_degree_counts": list(degrees.values()),
            "sum_phi": cap}


def companion_permutation(level, q, t):
    # The integer 'level' represents infinity in the projective line.
    return [level if (x+t) % level == 0 else -q*pow(x+t, -1, level) % level
            for x in range(level)] + [0]


def seven_weights(q, t):
    # Identify the eight lines with the additive space F_8.
    # Finite labels are successive powers of a root of X^3+X+1.
    labels = [1, 2, 4, 3, 6, 7, 5, 0]
    perm = companion_permutation(7, q, t)
    affine = [labels[perm[labels.index(x)]] for x in range(8)]
    linear = [x ^ affine[0] for x in affine]
    assert all(linear[x^y] == (linear[x] ^ linear[y])
               for x in range(8) for y in range(8))
    trace = sum(bool(linear[e] & e) for e in (1, 2, 4)) % 2
    dual = sum(bool(linear.index(e) & e) for e in (1, 2, 4)) % 2
    ratio = t*t*pow(q, -1, 7) % 7
    assert trace*dual == (ratio in (0, 2))
    return trace, trace*dual


def example_masks():
    rows = []
    families = []
    for level, d in ((3, 8), (5, 4)):
        bits = 0
        for m in range(level):
            perm = companion_permutation(level, 4, 1+4*m)
            bits |= (sum(i == x for i, x in enumerate(perm)) % 2) << m
        families.append((level, d, bits, level-1))
    for q in (1, 2, 4):
        values = [seven_weights(q, 1+4*m) for m in range(7)]
        single, tensor = [sum(bit << m for m, bit in enumerate(sequence))
                          for sequence in zip(*values)]
        assert rank(shifts(single, 7)) == 3
        assert rank(shifts(tensor, 7)) == 7
        if q == 4:
            families.extend([(7, 8, single, 3), (7, 2, tensor, 7)])
    local = []
    for level, resolution, bits, expected in families:
        observed = rank(shifts(bits, level))
        assert observed == expected
        local.append({"odd_period": level, "D": resolution,
                      "bits": hex(bits), "cyclic_rank": observed})
        rows.extend(lifted_shifts(bits, level, resolution, 150))
    # At order 7 the two lifts share three frequencies at multiplicity two.
    summed = sum(level_rank * d for _, d, _, level_rank in families)
    combined = rank(rows)
    assert combined == summed - 3*2
    return {"families": local, "separate": summed, "combined": combined}


def decoder_check():
    # All subsets of eight questions, and all assignments to nine trace bits.
    # The seven translations use the even dyadic class only.
    offsets = range(-4, 5)
    questions = [sum(seven_weights(4, 1+4*(m+shift))[1] << (m+4)
                     for m in offsets if m % 2 == 0) for shift in range(7)]
    questions.append(sum(1 << (m+4) for m in offsets if m % 3 == 0))
    target = 1 << 4
    successful = 0
    for subset in range(1 << len(questions)):
        selected = [row for j, row in enumerate(questions) if subset >> j & 1]
        possible = rank(selected) == rank(selected + [target])
        outputs = {}
        for assignment in range(1 << len(offsets)):
            key = tuple((row & assignment).bit_count() % 2 for row in selected)
            answer = bool(assignment & target)
            if outputs.setdefault(key, answer) != answer:
                assert not possible
                break
        else:
            assert possible
            successful += 1
    assert 0 < successful < 1 << len(questions)
    return {"question_subsets": 1 << len(questions), "assignments": 1 << len(offsets),
            "decodable": successful}


def exception_check():
    period = 20
    half = 59
    hits = [j for j in range(-half, half+1) if j and j % period == 0]
    observed = rank(shifts(1, period))
    assert len(hits) == 2*(half // observed)
    assert observed == half // (1+len(hits)//2) + 1
    # At the same trace the companion and scalar Frobenius types differ.
    q, t = 512, -23
    n = 4*q - t*t
    assert n == 49*31 and seven_weights(q, t)[1] == 0
    scalar = t*pow(2, -1, 7) % 7
    assert 2*scalar % 7 == t % 7 and scalar**2 % 7 == q % 7
    return {"half_interval": half, "rank": observed, "extra_hits": hits,
            "scalar_example": {"q": q, "t": t, "N": n}}


def scale(p, rank_factor):
    h = (p-3)//2
    # H > (7/10)*2^h for h >= 10. Use integer arithmetic throughout.
    assert h >= 10 and 2*705**2 < 1000**2 and 5*(1 << 10) > 1250
    saving = 0
    while (7 << (saving+1)) < 10*rank_factor:
        saving += 1
    # E+2 > 2^h/R with R <= 2^30 * rank_factor.
    return {"p": p, "h": h, "maximum_bits_saved_without_exceptions": saving,
            "minimum_K_without_exceptions": h-saving,
            "exponent_lower_bound_for_E_plus_2_at_K30": h-30-(rank_factor-1).bit_length(),
            "exponent_lower_bound_for_R_plus_E_plus_2": (h+2)//2}


def main():
    dimensions = [dimension_check(d) for d in (1, 2, 3, 4, 7, 9)]
    general = binary_check(9)
    caps = {row["dimension"]: row["sum_phi"] for row in dimensions}
    assert (caps[3], caps[9]) == (9, 55)
    budgets = {"all_odd_levels_through_2^64": 1 << 126,
               "SL2_dimension_through_9": caps[9],
               "SL2_dimension_through_3": caps[3],
               "binary_dimension_through_9": general["sum_phi"]}
    result = {"dimension_spectra": dimensions, "binary_dimension_9": general,
              "all_levels": full_table(list(range(1, 16, 2)), 8),
              "examples": example_masks(), "decoders": decoder_check(),
              "boundary_cases": exception_check(),
              "scales": {name: [scale(p, cap) for p in (332268407, 337223773)]
                         for name, cap in budgets.items()}}
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(result["examples"], result["decoders"], caps)


if __name__ == "__main__":
    main()
