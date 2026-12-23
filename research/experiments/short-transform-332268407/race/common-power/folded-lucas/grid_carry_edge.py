"""Certify a wide strip of zeros and check the first possible weighted block."""
from math import isqrt
from time import process_time

from flint import ctx

from grid_carry_window import direct, independent, paths, reciprocal
from grid_run_theta import odd_pairs
from grid_translate_family import E


def check_coarse(depth, width):
    """Test every reachable coarse entry by recurrence and binary sections."""
    for shift in range(2):
        row = independent(depth-shift, width)
        found = set()
        for i in range(2*shift+3):
            for j in range(2*shift+3):
                x, y = width-i, width-j
                value = reciprocal(depth-shift, x, y)
                assert value == ((row[x] >> y) & 1)
                if value:
                    found.add((i, j))
        expected = set()
        if shift:
            expected = {(3, 1), (1, 3)}
            if depth == 9:
                expected.add((0, 0))
        assert found == expected


def exceptions(gap):
    """Two possible survivors on the maximal-difference lines, in deficits."""
    return {(2*gap, gap+1), (gap, 2*gap+1)}


def count_strip(rem, gap):
    # For i-j=d there are rem+1-ceil(|d|/2) points, and -gap-1 <= d <= gap-1.
    assert 0 < gap < 2*rem
    count = (2*gap+1)*(rem+1)-(gap+2)**2//4-gap**2//4
    return count-sum(i+j <= 2*rem for i, j in exceptions(gap))


def small_strip():
    q, rem = 4, 2
    gap = q-rem-1
    m, b = 9*q+rem, 8*q
    cap = 2*rem
    values = direct(m, cap, paths(cap))
    count = checks = 0
    for i in range(cap+1):
        for j in range(cap+1-i):
            if abs(1+i-j) > gap or (i, j) in exceptions(gap):
                continue
            shift = (b-1-i)*(2*m+2)+b-j
            for left in range(i+1):
                for right in range(j+1):
                    assert not (values.get((left, right), 0) >> shift) & 1
                    checks += 1
            count += 1
    assert count == count_strip(rem, gap)
    print("Small strip, weight blocks, separate loss checks", count, checks)


def explicit_edge(m, b, gap):
    """At the top right layer the right-hand loss is exactly zero."""
    transitions = {}
    for source, choices in paths(gap).items():
        state, _ = source
        if state[2] == 0:
            transitions[source] = [step for step in choices if step[4] == 0]
    values = direct(m, gap, transitions)
    shift = (b-1-gap)*(2*m+2)+b
    answer = 0
    for (left, right), polynomial in values.items():
        assert right == 0
        if (gap+1-left).bit_count() == 1:
            answer ^= (polynomial >> shift) & 1
    return answer


def reduced_parity(rem, q):
    """Independently factor ordinary discriminants on the reduced small field."""
    assert 2*rem+1 >= q.bit_length()+1
    four_field_size = 1 << (2*rem+3)
    bound = isqrt(four_field_size)
    step = 4*q
    first = 1-step*((bound+1)//step)
    return sum(odd_pairs(four_field_size-z*z)
               for z in range(first, bound+1, step) if z % 3) % 2


def small_edge():
    results = []
    for q in (4, 8, 16):
        for rem in range(max(2, q-5), q-1):
            gap = q-rem-1
            value = explicit_edge(9*q+rem, 8*q, gap)
            assert value == reduced_parity(rem, q)
            results.append((q, rem, gap, value))
    assert len(results) == 9 and sum(row[-1] for row in results) == 5
    print("Scale, remainder, deficit, weighted bit", results)


def prize():
    m, b = (E-3)//2, 1 << 27
    for power, depth in ((24, 9), (22, 39)):
        q = 1 << power
        rem = m-depth*q
        gap = q-rem-1
        assert gap == 1_675_740 and gap < rem < q
        check_coarse(depth, b//q)
        if power == 24:
            zeros = count_strip(rem, gap)
            assert 2*rem == 30_202_950 and zeros == 49_208_255_936_413
            print("Combined deficit limit, difference limit, zeros", 2*rem, gap, zeros)
            print("Excluded deficits", sorted(exceptions(gap)))
        else:
            assert (rem, 2*rem+1) == (2_518_563, 5_037_127)
            print("First possible block, reduced depth and field degree",
                  (b-1-gap, b), rem, 2*rem+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    small_strip()
    small_edge()
    prize()
    print("CPU seconds", round(process_time()-start, 3))
