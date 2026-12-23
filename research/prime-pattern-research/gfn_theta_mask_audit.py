"""Independent binary-map check of projective probes and adaptive extraction."""

from fractions import Fraction as F
from itertools import product


def multiplication(bits):
    """Use the polynomial basis modulo X^bits + X + 1 in these three fields."""
    assert bits in (4, 6, 7)
    q = 1 << bits
    table = []
    for x in range(q):
        row = [0]
        power = x
        while len(row) < q:
            row += [power ^ old for old in row]
            power <<= 1
            if power >= q:
                power ^= q+3
        assert not x or len(set(row)) == q
        table.append(row)
    return table


def parity(n):
    return n.bit_count() % 2


def single_stage(bits):
    table = multiplication(bits)
    q = len(table)
    # Affine points (1,t) plus (0,1). Check every nonzero input pair.
    checks = 0
    for x, y in product(range(q), repeat=2):
        if x or y:
            assert table[y].count(x)+int(y == 0) == 1
            checks += 1
    for x in range(1, q):
        assert sum(parity(x & a) for a in range(1, q)) == q//2
    # Make the first two labels identical. The two corresponding marks cancel.
    bad_labels = (1, 1, 4, 8)
    assert all(parity(a & bad_labels[0]) == parity(a & bad_labels[1])
               for a in range(1, q))
    print("b, input pairs, projection checks", bits, checks, (q-1)**2)


def extraction():
    table = multiplication(4)
    q = len(table)
    points = [(1, t) for t in range(q)]+[(0, 1)]
    checks = successes = skipped = lost = many = 0
    for (a, b), projection in product(points, range(1, q)):
        # Pull the final projection back through each multiplication matrix.
        rows = []
        for scalar in (a, b):
            row = sum(parity(table[scalar][1 << j] & projection) << j for j in range(4))
            rows.append(row)
        full = rows[0] | rows[1] << 4
        for support in range(1, 256):
            checks += 1
            direct = 0
            for high, scalar in enumerate((a, b)):
                direct ^= table[scalar][(support >> (4*high)) & 15]
            assert parity(direct & projection) == parity(full & support)
            if not parity(direct & projection):
                continue
            successes += 1
            many += (full & support).bit_count() > 1
            left = parity(rows[0] & support)
            if not a or not b:
                assert left == bool(a)
                skipped += 1
            high = 1-left
            low = rows[high]
            offset = high*4
            assert parity((low << offset) & support)
            lost += not parity((projection << offset) & support)
            for half in (2, 1):
                select = ((1 << half)-1) << (offset % 4)
                subset = low & select
                candidate_mask = subset << (4*high)
                exact_mask = full & (((1 << half)-1) << offset)
                assert candidate_mask == exact_mask
                if not parity(candidate_mask & support):
                    offset += half
                    low ^= subset
                else:
                    low = subset
            assert full & support & (1 << offset)
    assert checks == 65_025 and successes == 32_640 and skipped and lost and many
    print("Slates, odd, skipped high, lost scalar errors, multiple", checks,
          successes, skipped, lost, many)


def price():
    hit = F(".647153921898836")
    square = F(".002837903847")
    execution = F(".0040042001")
    target = F(".504091771761")-execution
    count = 147_862_208
    depth = (count-1).bit_length()
    assert depth == 28
    for b, attempts, expected_pass in [(6, 3, False), (7, 3, True), (6, 4, True)]:
        q = 1 << b
        variables = depth-2
        once = F(q, q+1)**variables*F(q//2, q-1)
        joint = 1-(1-once)**attempts
        exhaustion = F((variables+1)*attempts, 2**64)
        net = (hit-square)*joint-execution-exhaustion
        assert (net > target) == expected_pass
        assert (hit-square)*once-execution < target
        quotas = [(31_557_600-F(fixed))/(depth+attempts)
                  for fixed in ("5190747.013", "5481887.417")]
        print("b, probes, one, combined, score, seconds per query", b, attempts,
              *map(float, (once, joint, net, *quotas)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    for dimension in (6, 7):
        single_stage(dimension)
    extraction()
    price()
