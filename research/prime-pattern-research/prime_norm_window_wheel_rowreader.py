"""Exact finite checks for the dyadic rectangle and odd-cofactor extension."""

from collections import Counter


def low(f):
    u = next(v for v in range(8) if (v+2*v*v-f) % 8 == 0)
    return u, (f-u-2*u*u)//8


def lifted(f, s, k):
    """Solve u+2u² = f-8s-144s² by 2-adic contraction."""
    rhs = f-8*s-144*s*s
    mask = (1 << (k-3))-1
    u = 0
    for _ in range(k-3):
        u = (rhs-2*u*u) & mask
    assert (u+2*u*u-rhs) & mask == 0
    r = 1+4*u
    return int(min(r, (1 << (k-1))-r) < (1 << (k-3)))


def complexity(word, length):
    """Subtract the multiplicity of X+1 from the power-of-two period."""
    order = 0
    while word and word.bit_count() % 2 == 0:
        # Polynomial division by 1+X from the leading term down.
        shift = 1
        while shift < length:
            word ^= word >> shift
            shift *= 2
        word >>= 1
        order += 1
    return length-order if word else 0


def direct_tables(k):
    limit = 1 << (k-3)
    mod = 9 << k
    tables = [Counter(), Counter(), Counter()]
    for z in range(1, limit, 2):
        x = 3*z
        tables[0][x*x % mod] += 1
        moved = 3*(z+4*limit)
        tables[1][moved*moved % mod] += 1
        tables[2][x*x % (3*mod)] += 1
    assert tables[0] == tables[1]
    return tables[0], tables[2]


def dyadic(k, labels):
    plain, odd = direct_tables(k)
    mod = 9 << k
    half = 1 << (k-7)
    period = 2*half
    totals = Counter()
    for f in labels:
        u, c = low(f)
        word = 0
        constrained = 0
        for s in range(period):
            y = 2+72*s
            target = 17+72*f-2*y*y
            bit = plain[target % mod]
            assert bit == lifted(f, s, k)
            word |= bit << s
            if s < half:
                constrained ^= odd[target % (3*mod)] & 1
            totals["rows"] += 1
        assert word ^ (word >> half) == ((word >> half) << half) | ((1 << half)-1)
        assert complexity(word, period) == half+1
        totals["sequences"] += 1
        totals["miss_low"] += (low(f % 8)[1]-c) & 1
        totals["miss_odd"] += (constrained-c) & 1
        for b in (1, 3, 5, 7):
            parity = sum((word >> ((b*t) % period)) & 1 for t in range(half)) & 1
            # Advancing by b reaches every start. The departing and
            # arriving entries differ since b times a half-period is odd
            # times that same half-period.
            for t in range(period):
                start = b*t % period
                assert parity == (c+start+(b-1)//2) & 1
                totals["windows"] += 1
                totals["miss_start"] += start & 1
                totals["miss_step"] += ((b-1)//2) & 1
                parity ^= ((word >> start) ^ (word >> ((start+half) % period))) & 1
        assert (u+2*u*u+8*c) == f
    return totals


def full_rectangles():
    totals = Counter()
    for k in (9, 10, 11):
        half = 1 << (k-7)
        for d in (1, 3, 5, 9, 15, 35):
            modulus = (9 << k)*d
            for j in (0, 1, 4):
                for start in (0, 1, 7):
                    for u in range(8):
                        a = 1+4*u+32*j
                        base = (a*a-1)//8+8*start+144*start*start
                        for shift in (0, 8*d, 8):
                            f = base+shift
                            root, c = low(f)
                            assert root == u
                            predicted = (c+start+j) & 1 if (f-base) % d == 0 else 0
                            xs = Counter((3*(a+32*d*w))**2 % modulus for w in range(half))
                            hits = 0
                            for t in range(half):
                                y = 2+72*(start+d*t)
                                hits += xs[(17+72*f-2*y*y) % modulus]
                            assert hits % 2 == predicted
                            totals["rectangles"] += 1
                            totals["odd"] += predicted
                            totals["failed_gate"] += (f-base) % d != 0
                            totals["pairs"] += half*half
    return totals


if __name__ == "__main__":
    small = sum((dyadic(k, range(1 << (k-3))) for k in range(9, 13)), Counter())
    holdout = sum((dyadic(k, [(1 << (k+2))+149*i for i in range(8)]) for k in range(13, 17)), Counter())
    for group in (small, holdout):
        assert all(group[key] for key in ("miss_low", "miss_odd", "miss_start", "miss_step"))
    print("small", dict(small))
    print("holdout", dict(holdout))
    print("odd extension", dict(full_rectangles()))
