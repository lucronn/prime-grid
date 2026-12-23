"""Repeat signed trace parities, including the multiples of three, from small grids."""
from collections import defaultdict
from math import isqrt
from pathlib import Path
from time import perf_counter, process_time

from flint import arb, ctx, fmpz

from grid_cube_verify import class_order, evaluate
from grid_record_level7_predict import LAST, cell as level_seven, pixels
from grid_run_theta import odd_pairs
from grid_strip_holdout import small_primes


# Target exponent, smaller power P0. At e=2P-s+2 the small exponent is 2P0-s+2.
EXPERIMENTS = ((29, 8), (31, 4), (33, 4))
WIDTH = 16
LARGE_WIDTH = 1 << 28


def cells(t, width):
    """First 2P complete cells, P with 3 not dividing t, P with 3 dividing t."""
    index = (t-1)//4
    half = 2*width if t % 3 else 3*width
    return (1 << (index % (2*width))) | (1 << (half+index % width))


def seven_bit(e, t):
    position = level_seven(e, t)
    return 0 if position is None else 1 << position


def traces(e, low=1, high=None):
    """Visit positive odd labels and choose each sign once."""
    scale = 1 << e
    first = 1 if high is None else 1+isqrt(max(0, scale-high-1))
    for a in range(first | 1, isqrt(scale-low)+1, 2):
        t = a if a % 4 == 1 else -a
        yield t, scale-t*t


def square_parts(e):
    """Return the maximal square root divisor for each affected absolute trace."""
    scale = 1 << e
    parts = defaultdict(lambda: 1)
    limit = isqrt(scale)
    for q in small_primes(isqrt(scale//7)):
        if q % 8 not in (1, 7):
            continue
        square = q*q
        root = int(fmpz(scale % q).sqrtmod(q))
        root = (root-(root*root-scale)*pow(2*root, -1, square)) % square
        assert root*root % square == scale % square
        for residue in (root, square-root):
            first = residue if residue % 2 else residue+square
            for a in range(first, limit+1, 2*square):
                n = scale-a*a
                while n % square == 0:
                    parts[a] *= q
                    n //= square
    return parts


def square_corrections(e, parts=None):
    """Visit only labels with a square factor. Return the cofactor to test."""
    scale = 1 << e
    if parts is None:
        parts = square_parts(e)
    for a, factor in parts.items():
        p = (scale-a*a)//(factor*factor)
        assert 7 <= p <= scale//49 and scale-a*a == p*factor**2
        parity = 0
        while factor % p == 0:
            parity ^= 1
            factor //= p
        if not parity:
            yield (a if a % 4 == 1 else -a), p


def check_width(width, small, s):
    assert width > small > 0
    assert width & (width-1) == 0 and small & (small-1) == 0
    assert s % 2 == 1 and 0 < s < small
    assert 2*small-s >= (8*small).bit_length()-1
    assert 2*width-s >= (8*width).bit_length()-1


def tiled(seed, small, width):
    """Expand only at reduced widths. Toggle the overall exceptional cell once."""
    assert width <= 64
    raw = seed % (1 << (2*small))
    filtered = (seed >> (2*small)) % (1 << small)
    repeated = 1
    eligible = 0
    for i in range(0, width, small):
        repeated ^= (raw ^ 1) << (2*i)
        eligible ^= filtered << i
    both = (repeated ^ (repeated >> width)) % (1 << width)
    return repeated | (eligible << (2*width)) | ((both ^ eligible) << (3*width))


def viewer_predictions():
    """Read only numbers at or below the viewer ceiling, including correction factors."""
    sources = {}
    for e, small in EXPERIMENTS:
        s = 2*WIDTH+2-e
        check_width(WIDTH, small, s)
        sources[e] = 2*small+2-s
    exponents = sorted(set(sources) | set(sources.values()) | {21})
    visible = {e: list(traces(e, high=LAST)) for e in exponents}
    corrections = {e: list(square_corrections(e)) for e in exponents}
    requests = [n for groups in (visible, corrections)
                for group in groups.values() for _, n in group]
    flags = pixels(requests)
    assert len(flags) == 21_592 and max(flags) == 536_837_423
    print("Viewer lookups", len(flags), "largest", max(flags))

    def observed(e, width):
        table = 0
        for group in (visible[e], corrections[e]):
            for t, n in group:
                if flags[n]:
                    table ^= cells(t, width)
        return table

    results = {}
    for e, small in EXPERIMENTS:
        source = sources[e]
        seed = observed(source, small)
        if e == 31:
            assert source == 7 and len(visible[source]) == 6
            assert seed & 255 == 0b01100111
            assert (seed >> 8) & 15 == 0b0101
        result = tiled(seed, small, WIDTH) ^ observed(e, WIDTH)
        print("Source, target, visible labels, composite corrections, predicted table (hex)",
              source, e, len(visible[e]), sum(flags[p] for _, p in corrections[e]), hex(result))
        results[e] = result
    # The level-seven table repeats from e=21 to e=29. Both exponents
    # have the same normalized row and column labels for the comparison.
    overlay = 0
    for e in (21, 29):
        for t, n in visible[e]+corrections[e]:
            if flags[n]:
                overlay ^= seven_bit(e, t)
    assert overlay == 0xa02510
    assert results == {29: 0x4400298c31025c8e, 31: 0x2142135b114b2352, 33: 0x1f1b3aba55337092}
    print("Level-seven prediction", hex(overlay))
    return results, overlay


def solve(unknown, masks, prediction):
    """Row reduction. Report uniquely determined positions even when rank is deficient."""
    pivots = {}
    for bit in range(max(max(masks), prediction).bit_length()):
        row = sum(1 << i for i, mask in enumerate(masks) if mask >> bit & 1)
        rhs = prediction >> bit & 1
        while row and row.bit_length()-1 in pivots:
            old, value = pivots[row.bit_length()-1]
            row ^= old
            rhs ^= value
        if row:
            pivots[row.bit_length()-1] = row, rhs
        else:
            assert rhs == 0
    fixed = {}
    for i in sorted(pivots):
        row, rhs = pivots[i]
        for j in sorted(pivots):
            if j >= i:
                break
            if row >> j & 1:
                old, value = pivots[j]
                row ^= old
                rhs ^= value
        pivots[i] = row, rhs
        if row == 1 << i:
            fixed[unknown[i][1]] = rhs
    return len(pivots), fixed


def recover_edge(prediction, overlay):
    """Infer bits at e=29 with a short screen and the two families of equations."""
    edge = list(traces(29, LAST+1))
    trial = list(small_primes(193))
    rejected = {n: 0 for _, n in edge if any(n % p == 0 for p in trial)}
    unknown = [(t, n) for t, n in edge if n not in rejected]
    complete = [cells(t, WIDTH) for t, _ in unknown]
    rotation = [seven_bit(29, t) for t, _ in unknown]
    joint = [x | (y << (4*WIDTH)) for x, y in zip(complete, rotation, strict=True)]
    rank_a, direct = solve(unknown, complete, prediction)
    rank_b, earlier = solve(unknown, rotation, overlay)
    rank, fixed = solve(unknown, joint, prediction | (overlay << (4*WIDTH)))
    assert direct.items() <= fixed.items() and earlier.items() <= fixed.items()
    assert (len(edge), len(rejected), len(unknown), rank, len(fixed)) == (91, 54, 37, 37, 37)
    assert (rank_a, len(direct), rank_b, len(earlier), sum(fixed.values())) == (33, 29, 15, 15, 14)
    print("Ranks and uniquely inferred positions, new/earlier/combined",
          (rank_a, len(direct)), (rank_b, len(earlier)), (rank, len(fixed)))
    print("Inferred primes", sorted(n for n, hit in fixed.items() if hit))
    print("Inferred primes with trace divisible by three",
          sorted(n for t, n in unknown if t % 3 == 0 and fixed.get(n)))
    return fixed | rejected


def direct_check(predictions, fixed):
    """Independent enumeration by directed t. Prime flags first used here on unseen labels."""
    checks = total = hits = compared = 0
    seven = 0
    for e, expected in predictions.items():
        bound = isqrt((1 << e)-LAST-1)
        observed = present = count = primes = 0
        for t in range(-bound+(bound+1) % 4, bound+1, 4):
            n = (1 << e)-t*t
            index = t//4 % (2*WIDTH)
            block = 2 + int(t % 3 == 0)
            positions = (1 << index) | (1 << (WIDTH*block+index % WIDTH))
            present |= positions
            prime = int(fmpz(n).is_prime())
            count += 1
            primes += prime
            if prime:
                observed ^= positions
            if e == 29:
                compared += 1
                assert prime == fixed[n]
                if prime:
                    seven ^= seven_bit(e, t)
        assert observed == expected
        checks += present.bit_count()
        total += count
        hits += primes
        print("Verified target, labels, primes, nonempty cells", e, count, primes, present.bit_count())
    assert (checks, total, hits, compared) == (192, 65_027, 10_988, 91)
    assert seven == 0xa02510
    print("Verified cells, total labels, primes", checks, total, hits)


def small_checks():
    """Factor all small complements for each eligible pair of tile widths."""
    blocks = cells_checked = 0
    for small in (4, 8):
        for s in range(1, small, 2):
            source = 2*small+2-s
            check_width(WIDTH, small, s)
            seed = actual = 0
            for t, n in traces(source):
                if odd_pairs(n):
                    seed ^= cells(t, small)
            for t, n in traces(2*WIDTH+2-s):
                if odd_pairs(n):
                    actual ^= cells(t, WIDTH)
            assert tiled(seed, small, WIDTH) == actual
            blocks += 1
            cells_checked += 4*WIDTH
    print("Direct tile tests, binary entries", blocks, cells_checked)


def large_tables():
    """Combine the two partitions without expanding hundreds of millions of cells."""
    width = LARGE_WIDTH
    degree = 2*width-3
    check_width(width, 4, 3)
    assert degree == 536_870_909 and fmpz(degree).is_prime()
    # The period-4 complete pattern is 0,1,1,0 with a single extra bit at zero.
    # The 3-free parent pattern is 1,0. Count the smallest joint support.
    forced = 0
    for residue in range(4):
        for special in (False, True):
            multiplicity = int(residue == 0) if special else width//4-int(residue == 0)
            raw = int(residue in (1, 2))
            left, right = raw ^ int(special), raw
            parent = int(residue % 2 == 0)
            minimum = min(a + (a ^ left) + (parent ^ a) + (parent ^ a ^ right)
                          for a in (0, 1))
            forced += minimum*multiplicity
    assert forced == 3*width//2-1 == 402_653_183
    limit = isqrt((1 << 51)//3)
    class_bound = limit*(1+arb(limit).log())
    assert class_bound < degree
    print("Large prime degree, forced prime factors, class bound", degree, forced, class_bound)

    folder = Path(__file__).parent
    verified = class_order(evaluate((folder/"grid_cube_pole.bits").read_bytes()))
    assert verified == (folder/"grid_cube_classes.bits").read_bytes()
    assert len(verified) == 1024 and verified[0] & 1
    ones = sum(byte.bit_count() for byte in verified)
    m = 166_096_419
    assert 2*m+3 == 332_192_841 and width <= 2*m+1
    free = width-8192-(m//8192)*8192
    assert free == sum(1 << b for b in (15, 16, 19, 20, 25, 26))
    original = ones*(width//8192//(1 << free.bit_count()))
    assert original == 2_069_504
    print("Original exponent, groups excluding/including multiples of three, combined",
          2*m+3, original, original-1, 2*original-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start, wall = process_time(), perf_counter()
    predictions, overlay = viewer_predictions()
    inferred = recover_edge(predictions[29], overlay)
    print("Prediction wall seconds with Node", round(perf_counter()-wall, 3))
    wall = perf_counter()
    direct_check(predictions, inferred)
    print("Independent verification wall seconds", round(perf_counter()-wall, 3))
    small_checks()
    large_tables()
    print("Total CPU seconds excluding Node", round(process_time()-start, 3))
