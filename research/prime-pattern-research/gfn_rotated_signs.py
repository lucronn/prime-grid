"""Exact rank and sign-cost checks for a free dyadic rotation alphabet."""

def leaves(index, order):
    # Use the binary tree directly. The separate audit used arithmetic
    # progressions of odd residues instead of recursive splitting.
    node = min(index % order, -index % order)
    assert 0 < node < order//2
    if node % 2:
        return {node}
    half = node//2
    left = leaves(half, order)
    right = leaves(order//2-half, order)
    assert left.isdisjoint(right)
    return left | right


def reduce_row(row, pivots):
    while row and max(row) in pivots:
        row = row ^ pivots[max(row)]
    return row


def insert(row, pivots):
    residue = reduce_row(row, pivots)
    if not residue:
        return False
    pivots[max(residue)] = residue
    return True


def pure_basis(j, k):
    basis = {}
    for b in range(1, j//2, 2):
        assert insert(leaves(k*b, j*k), basis)
    assert len(basis) == j//4
    return basis


def first_dependency(j, k):
    pivots = pure_basis(j, k)
    entries = j//4
    for a in range(1, k//2+1):
        for b in range(j):
            if a%2 or b%2:
                insert(leaves(a+k*b, j*k), pivots)
                entries += 1
        if entries > len(pivots):
            return a, entries-len(pivots), entries
    raise AssertionError("no finite threshold")


def least_paying(j, k, cap):
    # For each incoming parity return two costs, without and with a
    # crossing. At a crossing a formal doubling identity leaves the window.
    infinity = j*k + 1

    def available(v):
        return min(v % k, -v % k) <= cap

    def solve(v):
        cost = [[infinity, infinity], [infinity, infinity]]
        allowed = available(v)
        charge = int(v % k != 0)
        if v % 2:
            cost[0][0] = 0
            if allowed:
                cost[1][0] = charge
            return cost
        left = solve(v//2)
        right = solve(j*k//2-v//2)
        assert available(v//2) == available(j*k//2-v//2)
        for incoming in (0, 1):
            for take in range(1+int(allowed)):
                parity = incoming ^ take
                crossing = parity and allowed and not available(v//2)
                for a in (0, 1):
                    for b in (0, 1):
                        flag = int(crossing or a or b)
                        total = left[parity][a] + right[parity][b] + take*charge
                        cost[incoming][flag] = min(cost[incoming][flag], total)
        return cost

    assert 0 < cap < k//2
    return solve(j*k//4)[0][1]


def brute(j, k, cap):
    basis = pure_basis(j, k)

    def formal(a, b):
        if a%2 or b%2:
            return 1 << ((a-1)*j+b)
        return formal(a//2, b//2) ^ formal(a//2, b//2+j//2)

    columns = []
    for a in range(1, cap+1):
        for b in range(j):
            # Encode in a bitset before applying the free-sign elimination.
            support = sum(1 << x for x in leaves(a+k*b, j*k))
            columns.append((support, formal(a, b)))
    assert len(columns) <= 16
    known = {0}
    for row in basis.values():
        mask = sum(1 << x for x in row)
        known |= {v ^ mask for v in known}
    actual = symbolic = previous = 0
    best = j*k+1
    for i in range(1, 1 << len(columns)):
        choice = i ^ (i >> 1)
        left, right = columns[(choice ^ previous).bit_length()-1]
        actual ^= left
        symbolic ^= right
        if symbolic and actual in known:
            best = min(best, choice.bit_count())
        previous = choice
    return best, 1 << len(columns)


def controls():
    cases = prefixes = nullity = entries = 0
    independent = [0]*4
    for jbit in range(2, 8):
        for kbit in range(1, 12):
            j, k = 1 << jbit, 1 << kbit
            first, deficit, count = first_dependency(j, k)
            assert first == (k+j)//(j+1)
            cases += 1
            prefixes += first
            nullity += deficit
            entries += count
            if jbit <= 6 and 2 <= kbit <= 10:
                for i, inc in enumerate((1, first, deficit, count)):
                    independent[i] += inc
    print("Rank panels, prefixes, nullity and columns", cases, prefixes, nullity, entries)
    print("Independent subset", *independent)
    trees = inversions = subsets = brute_cases = 0
    for jbit in range(2, 6):
        for kbit in range(1, 9):
            j, k = 1 << jbit, 1 << kbit
            basis = pure_basis(j, k)
            # At half width all single mixed signs are outside the free
            # span, but the two opposite choices yield the same class.
            for a in range(1, k//2+1):
                for b in range(j):
                    assert reduce_row(leaves(a+k*b, j*k), basis)
            assert leaves(k//2, j*k) == leaves(j*k-k//2, j*k)
            inversions += 1
            for r in range(2, min(jbit, kbit)+1):
                d = k >> r
                best = least_paying(j, k, d)
                assert best == 1 << r
                trees += 1
                if j*d <= 16:
                    result, size = brute(j, k, d)
                    assert best == result
                    subsets += size
                    brute_cases += 1
    print("Tree minima, half-width cases, brute panels, subsets", trees, inversions,
          brute_cases, subsets)


def pricing():
    # Even allow all initial and retry powers to save the full 47 squares.
    from contextlib import redirect_stdout
    from decimal import Decimal as D, localcontext
    import gfn_phase_transfer as study

    with localcontext() as ctx:
        ctx.prec = 60
        with redirect_stdout(None):
            fees = study.budget.carry.prices()
        for shift in (1, 4):
            for rate in (D(1), D(".99")):
                with redirect_stdout(None):
                    plan = study.build(shift, rate, fees)
                baseline = plan.bill(study.ADVERSE, study.P)
                jobs = plan.n + D("1.05")*plan.retries
                saving = 47 * jobs * study.ADVERSE / study.YEAR
                assert saving < 1
                print("Shift, density, jobs, retries, reference, ceiling, percent",
                      shift, rate, plan.n, plan.retries, round(baseline, 3), round(saving, 8),
                      round(100*saving/baseline, 9))
        for r in (1, 4, 12, 24):
            print("r, signs and break-even microseconds per sign", r, 1 << r,
                  round(r*study.ADVERSE*10**6/(1 << r), 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable rank assertions")
    controls()
    pricing()
