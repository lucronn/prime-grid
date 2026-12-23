"""Exact finite checks for pooled norm sections with wheel residues and carries."""

from collections import Counter, defaultdict
from math import gcd, isqrt


def chi(x, p):
    if x % p == 0:
        return 0
    return 1 if pow(x, (p-1)//2, p) == 1 else -1


def local(a, b, w, s, n):
    count = 1 << (s-(4 if a == 1 else 5))
    if w == 1:
        return count
    oriented = w-chi(-a*b, w)
    axes = (chi(n*a, w) == 1)+(chi(n*b, w) == 1)
    assert (oriented+2*axes) % 4 == 0
    return count*((oriented+2*axes)//4)


def binary_rank(rows):
    basis = {}
    for row in rows:
        while row:
            j = row.bit_length()
            if j not in basis:
                basis[j] = row
                break
            row ^= basis[j]
    return len(basis)


def reduce_poly(poly, degree):
    # The two checks use X^7+X+1 and X^31+X^3+1.
    shift = 1 if degree == 7 else 3
    mask = (1 << degree)-1
    while poly > mask:
        high = poly >> degree
        poly = (poly & mask) ^ high ^ (high << shift)
    return poly


def mul(u, v, degree):
    word = 0
    while v:
        if v & 1:
            word ^= u
        u <<= 1
        v >>= 1
    return reduce_poly(word, degree)


def field_rank(entries, degree):
    basis = {}
    for entries_row in entries:
        row = [reduce_poly(v, degree) for v in entries_row]
        for j, value in enumerate(row):
            if value == 0:
                continue
            if j not in basis:
                basis[j] = row
                break
            pivot = basis[j]
            row[j:] = [mul(x, pivot[j], degree) ^ mul(y, value, degree)
                       for x, y in zip(row[j:], pivot[j:])]
    return len(basis)


def sections(weight, limit, period):
    items = defaultdict(list)
    for x in range(1, isqrt(limit//weight)+1, 2):
        power = weight*x*x
        items[power % period].append(power)
    return items


def direct(a, b, n):
    total = 0
    for z in range(1, isqrt(n//b)+1, 2):
        x = n-b*z*z
        r = isqrt(x//a)
        if r % 2 and a*r*r == x:
            total += 1
    return total


def examine(a, b, w, s, norms, stats):
    period = 3*w*(1 << s)
    top = max(norms)
    target = (top+period-1)//period
    assert top > period*period//18
    assert all(n % 24 == 7 and gcd(n, w) == 1 for n in norms)
    left = sections(a, top, period)
    right = sections(b, top, period)
    matches = sorted(((top-j) % period, j) for j in right if (top-j) % period in left)
    size = local(a, b, w, s, top)
    assert len(matches) == size
    matches.sort(key=lambda pair: right[pair[1]][0])
    pooled = defaultdict(int)
    totals = Counter()
    cyclic = Counter()
    for n in norms:
        for j, second in right.items():
            i = (n-j) % period
            if i not in left:
                continue
            cyclic[i, j] ^= 1
            for u in left[i]:
                for v in second:
                    if u+v > n:
                        break
                    quotient, remainder = divmod(n-u-v, period)
                    assert not remainder
                    pooled[i, j] ^= 1 << (target-quotient)
                    totals[n] += int(quotient == 0)
        assert totals[n] == direct(a, b, n)
    assert sum(poly >> target for poly in pooled.values()) % 2 == sum(totals.values()) % 2
    actual_rows = []
    shifted_rows = []
    matrix = []
    for k, (i, j) in enumerate(matches):
        first = left[i][0]
        second = right[j][0]
        if a == 1:
            assert first < (period//6)**2
        else:
            assert first <= a*(period//16)**2
        assert second <= b*(period//(24 if b == 6 else 12))**2
        diff = top-first-second
        assert diff >= 0 and diff % period == 0
        diagonal = target-diff//period
        row = [pooled[i, c] for _, c in matches]
        assert row[k] & -row[k] == 1 << diagonal
        matrix.append(row)
        actual_rows.append(sum((v >> target) << x for x, v in enumerate(row)))
        shifted = sum(((v >> diagonal) & 1) << x for x, v in enumerate(row))
        assert shifted >> k == 1
        shifted_rows.append(shifted)
        stats["upper zero checks"] += size-k-1
    assert binary_rank(shifted_rows) == size
    if field_rank(matrix, 7) < size:
        stats["singular mod degree seven"] += 1
    assert field_rank(matrix, 31) == size, (a, b, w, s, norms)
    final = binary_rank(actual_rows)
    if len(norms) == 2:
        assert not any(cyclic.values())
        stats["zero cyclic masks"] += 1
    stats["minors"] += 1
    stats["total pivots"] += size
    stats["rank at final bit"] += final
    stats["zero final minors"] += int(final == 0)
    stats["direct positives"] += sum(totals.values())
    stats["largest minor"] = max(stats["largest minor"], size)


def main():
    for degree in (7, 31):
        # Prime degree, no linear factors, and X^(2^degree) = X.
        x = 2
        for _ in range(degree):
            x = mul(x, x, degree)
        assert x == 2
    for a, b in ((1, 6), (4, 3)):
        stats = Counter()
        for w in (1, 5, 7):
            for s in range(5, 10 if w == 1 else 7):
                period = 3*w*(1 << s)
                h = 4*period+1
                high = h*h-18
                other = h*h-2*(period+3)**2
                third = (h-2)**2-2*21**2
                assert high > third > other > 0
                for batch in ([high], [high, other], [high, third, other], [high, other, other], [high, high]):
                    norms = [n for n, m in Counter(batch).items() if m % 2]
                    assert sum(direct(a, b, n) for n in batch) % 2 == sum(direct(a, b, n) for n in norms) % 2
                    if not norms:
                        stats["cancelled masks"] += 1
                        continue
                    if len(norms) < len(batch):
                        assert norms == [high]
                        stats["repeated masks"] += 1
                        continue
                    examine(a, b, w, s, norms, stats)
        print(a, b, dict(stats))


if __name__ == "__main__":
    main()
