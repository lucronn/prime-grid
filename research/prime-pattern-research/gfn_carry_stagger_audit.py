"""Audit the staggered last five forward depths by natural exponent classes."""

from gfn_carry_mid_audit import FIELDS, K, LIMIT, R, advance, fixed, primitive_errors, rounded, trace


def seams():
    """Trace register labels through both padded middle transposes."""
    first, second = {}, {}
    for lane in range(256):
        outer = (lane & 215) | ((lane & 8) << 2) | ((lane & 32) >> 2)
        for i in range(16):
            group = 17*(outer >> 6)+(outer & 15)+68*i
            first[group, (outer >> 4) & 3] = i
            group = 68*(lane >> 4)+17*(i >> 2)+(lane & 15)
            second[group, i & 3] = i
    assert len(first) == len(second) == 4096
    for lane in range(256):
        for i in range(16):
            mask = 4*((lane >> 4) & 3)
            group = 68*(lane >> 4)+17*((i ^ mask) >> 2)+(lane & 15)
            assert first[group, i & 3] == lane >> 4
            group = 17*(lane >> 2)+(i ^ (4*(lane & 2)))
            assert second[group, lane & 3] == lane & 15

    # Depth 14 has stride four. Mark both outputs whenever the plain is folded.
    corrected = set()
    for i in (0, 1, 10, 11):
        corrected.update((i, i+4))
    for group in range(4):
        for offset in range(2):
            i = 4*group+offset
            plain = i+2 if group & 2 else i
            assert plain in corrected and (plain ^ 2) not in corrected


def last_five(q, entry, errors):
    """Use independent parent bounds for the plain and weighted inputs at 15."""
    plain = K//2 + 2*abs(q-K)
    a = advance(q, entry, errors[0], 13)
    high = advance(q, a, errors[1], 14)
    low = [plain+rounded(q, a[j % len(a)], e) for j, e in enumerate(errors[1])]
    b = [low[j % len(low)]+rounded(q, high[j % len(high)], e)
         for j, e in enumerate(errors[2])]
    c = [plain+rounded(q, b[j % len(b)], e) for j, e in enumerate(errors[3])]
    d = [c[j % len(c)]+rounded(q, c[j % len(c)], e) for j, e in enumerate(errors[4])]
    rows = (a, high, low, b, c, d)
    failed = [(level, j) for level, row in zip((13, 14, 14, 15, 16, 17), rows, strict=True)
              for j, value in enumerate(row) if value >= LIMIT]
    return tuple(map(max, rows)), failed


def bounds(q, index):
    if index >= 2:
        worst = [[q//2]]*17
        peaks, entry = trace(q, worst[:12], 4)
        assert max(peaks) < LIMIT
        return last_five(q, entry, worst[12:])

    errors = []
    for depth in range(1, 18):
        row = primitive_errors(q, depth)
        if depth >= 16:
            errors.append([max(a, b) for a, b in zip(row, reversed(row))])
        else:
            errors.append(fixed(row, depth))
    peaks, boundary = trace(q, errors[:8], 4)
    assert max(peaks) < LIMIT
    for depth in range(9, 13):
        boundary = advance(q, boundary, errors[depth-1], depth)
        assert max(boundary) < LIMIT

    maximum = max(boundary)
    relaxed, failures = last_five(q, [maximum], errors[12:])
    if index == 1:
        return relaxed, failures
    assert [depth for depth, _ in failures] == [14]*10+[17]*4
    labels = {j % 4096 for _, j in failures}
    assert len(labels) == 14
    cap = max(boundary[j] for j in labels)
    physical = sorted(int(f"{j:012b}"[::-1], 2) for j in labels)
    print("Depth-12 labels, reduced and global caps", physical, cap, maximum)

    # Keep the best individual cap for each of the 512 rows as a negative control.
    rows = [max(boundary[j::512]) for j in range(512)]
    coarse, bad = last_five(q, rows, errors[12:])
    assert sorted((d, int(f"{j % 512:09b}"[::-1], 2)) for d, j in bad) == [(17, 65), (17, 446)]
    print("Relaxed and row-only peaks", max(relaxed), max(coarse))
    entry = [cap if j in labels else maximum for j in range(4096)]
    return last_five(q, entry, errors[12:])


def terminal(q, divide):
    """Allow any signed input at the octets, including both outer half-fold bins."""
    plain = K//2 + 2*abs(q-K)
    for d in range(-2, 3):
        lo = max(-LIMIT, d*K-K//2)
        hi = min(LIMIT-1, d*K+K//2-1)
        assert max(abs(lo-d*q), abs(hi-d*q)) <= plain
    wrapped = rounded(q, plain, q//2)
    assert max(2*plain, 2*wrapped) < LIMIT
    total = max((i+1)*plain**2+(7-i)*plain*wrapped for i in range(8))
    assert q*(2-q) % R == 1 and total+LIMIT*q < 1 << 63
    raw = (total+LIMIT*q)//R
    assert raw+plain < LIMIT
    join = 3*plain if divide else raw+plain
    assert join < LIMIT and max(q-K, 2*(K-q)) < q//4
    return plain, wrapped, total, raw, raw+plain, join


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    seams()
    results = []
    for index, k in enumerate(FIELDS):
        q = 1+(k << 19)
        peaks, failures = bounds(q, index)
        assert not failures, (q, failures[:3])
        print("Field, 13, 14 uncorrected, 14 folded, 15, 16, 17", q, *peaks)
        results.append(terminal(q, index < 6))
    print("Fold, weighted, accumulator, raw, prefix and join maxima", *map(max, zip(*results)))
