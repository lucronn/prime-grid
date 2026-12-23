"""Exact order sensitivities for three arms on three reversed depth pairs."""

from decimal import Decimal as D, localcontext
from itertools import permutations
from math import comb

from flint import fmpq, fmpq_mat, fmpq_poly


CURRENT = ("KNB", "BNK", "NBK", "KBN", "BKN", "NKB")
ALTERNATE = ("BKN", "NKB", "NBK", "KBN", "KNB", "BNK")


def indicators(label):
    return [int(label == arm) for arm in "BN"]


def design(orders, last_warm, across):
    """Model within-round and optionally across-redraw predecessor effects."""
    rows = []
    previous = last_warm
    for draw, order in enumerate(orders):
        for slot, arm in enumerate(order):
            level = [int(draw == r) for r in range(6)]
            # Slot effects already include a common linear term. Round
            # intercepts absorb the offset of each depth's time origin.
            slope = [(slot - 1) * int(draw // 2 == block) for block in (0, 1)]
            row = indicators(arm) + level + [int(slot == 1), int(slot == 2)]
            row += slope + [(3 * draw + slot)**2]
            row += indicators(previous if slot else None)
            if across:
                row += indicators(previous if not slot else None)
            rows.append(row)
            previous = arm
    return fmpq_mat(rows)


def contrasts(orders, last_warm, across=True):
    matrix = design(orders, last_warm, across)
    transposed = matrix.transpose()
    weights = (transposed * matrix).solve(transposed)
    arms = fmpq_mat(weights.tolist()[:2])
    identity = [[int(i == j) for j in range(matrix.ncols())] for i in (0, 1)]
    assert arms * matrix == fmpq_mat(identity)
    return arms.tolist()


def norms(weights):
    return tuple(sum(x*x for x in row) for row in weights)


def variance(row):
    """Polynomial for unit marginal variance and correlation rho**lag."""
    coefficients = [sum(x*x for x in row)]
    for lag in range(1, len(row)):
        coefficients.append(2 * sum(x*y for x, y in zip(row[:-lag], row[lag:], strict=True)))
    return fmpq_poly(coefficients)


def lower_coefficient(difference):
    """Lower bound on a variance difference divided by 1-rho on [0,1]."""
    quotient, remainder = divmod(difference, fmpq_poly([1, -1]))
    assert not remainder
    # Convert powers to the degree-16 Bernstein basis, including the zero polynomial.
    return min(sum(quotient[k] * fmpq(comb(j, k), comb(16, k)) for k in range(j+1))
               for j in range(17))


def correlated(choices):
    """Keep the last warm arm at K. Use the same weights for every rho."""
    first, second = map(variance, contrasts(ALTERNATE, "K"))
    assert lower_coefficient(first - second) >= 0
    for _, last, orders in choices:
        if last == "K":
            bounds = [lower_coefficient(variance(row) - first)
                      for row in contrasts(orders, last)]
            assert max(bounds) >= 0
    current = contrasts(CURRENT, "K")
    limits = (lower_coefficient(variance(current[0]) - 5 * first),
              lower_coefficient(variance(current[1]) - fmpq(117, 40) * second))
    assert min(limits) >= 0
    print("Minimum Bernstein coefficients for factors 5 and 117/40", *limits)

    # The minimax choice can change when slots have different variance.
    def middle_noise(orders):
        return max(sum(w*w*(4 if i % 3 == 1 else 1) for i, w in enumerate(row))
                   for row in contrasts(orders, "K"))

    other = ("BNK", "KNB", "NKB", "BKN", "KBN", "NBK")
    assert middle_noise(ALTERNATE) == fmpq(4, 3) and middle_noise(other) == fmpq(2, 3)
    print("Fourfold variance in slot two, alternate and counterexample",
          middle_noise(ALTERNATE), middle_noise(other))


def search():
    choices = []
    all_orders = ["".join(p) for p in permutations("KBN")]
    for orders in permutations(all_orders):
        if any(orders[i] != orders[i+1][::-1] for i in (0, 2, 4)):
            continue
        sequence = "".join(orders)
        positions = [[i for i, a in enumerate(sequence) if a == arm] for arm in "KBN"]
        if any(sum(i*i for i in pos) != 595 for pos in positions):
            continue
        assert all(sum(pos) == 51 and sorted(i % 3 for i in pos) == [0,0,1,1,2,2]
                   for pos in positions)
        for last in "KBN":
            sizes = norms(contrasts(orders, last))
            choices.append((max(sizes), last, orders))
    minimum = min(choices)[0]
    winners = [x for x in choices if x[0] == minimum]
    assert (len(choices), len(winners)) == (36, 6)
    assert (fmpq(5, 9), "K", ALTERNATE) in winners
    assert norms(contrasts(CURRENT, "K")) == (fmpq(29, 8), fmpq(13, 8))
    for orders in (CURRENT, ALTERNATE):
        print("Following K", *orders)
        for across in (False, True):
            weights = contrasts(orders, "K", across)
            print("Redraw effects", across, "squared norms", *norms(weights),
                  "largest coefficient", max(abs(x) for row in weights for x in row))
    print(len(choices), "designs,", len(winners), "minimizers, worst squared norm", minimum)
    correlated(choices)


def sensitivity(report, rename=None):
    """Read scored clocks from an already verified trial with the current order."""
    times = {}
    for line in report["trial"].splitlines():
        if line.startswith("TIMED "):
            _, index, arm, gpu, host, _ = line.split()
            key = int(index), (rename or {}).get(arm, arm)
            assert key not in times
            times[key] = D(gpu), D(host)
    orders = ("KBN", "NBK", *CURRENT)
    assert list(times) == [(r, a) for r, order in enumerate(orders) for a in order]
    with localcontext() as ctx:
        ctx.prec = 60
        data = [pair for (r, _), pair in times.items() if r >= 2]
        equal = [[fmpq(int(a == arm) - int(a == "K"), 6) for a in "".join(CURRENT)]
                 for arm in "BN"]
        for label, weights in (("equal", equal), ("within", contrasts(CURRENT, "K", False)),
                               ("both", contrasts(CURRENT, "K"))):
            b, n = weights
            difference = [y-x for x, y in zip(b, n, strict=True)]
            for arm, row in (("B/K", b), ("N/K", n), ("N/B", difference)):
                w = [D(int(x.p)) / int(x.q) for x in row]
                gains = []
                for clock in (0, 1):
                    effect = sum(c * pair[clock].ln() for c, pair in zip(w, data, strict=True))
                    gains.append(round(100*(1-effect.exp()), 7))
                print(label, arm, "GPU and host saving %", *gains)


if __name__ == "__main__":
    search()
