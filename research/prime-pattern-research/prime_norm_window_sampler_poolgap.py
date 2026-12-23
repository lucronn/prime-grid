"""One-panel capture bounds for weighted averages of local comparisons."""

from itertools import product
from math import ceil, comb, log

from flint import arb, ctx

from prime_norm_window_sampler_cutscan import LOG2, N, TWO, inverse_density

PANEL = 2_686_976
RANK = 1000
LIST = 8000
BINS = 1000
GAPS = {
    16_384: [(64, 981), (32, 790), (16, 540), (8, 336), (4, 230), (2, 162), (1, 114)],
    768: [(64, 200), (32, 140), (2, 36), (1, 26)],
}


def tails(draws, count, k):
    """Enclose a binomial tail using a geometric remainder once terms decrease."""
    p = arb(count)/BINS
    term = comb(draws, k)*p**k*(1-p)**(draws-k)
    total = term
    odds = p/(1-p)
    for j in range(k, draws):
        ratio = odds*(draws-j)/(j+1)
        term *= ratio
        if ratio < 1 and term < arb("1e-12"):
            return total, total + term/(1-ratio)
        total += term
    return total, total


def capture(draws, gap):
    penalty = arb(N-RANK)/(LIST-RANK+1)
    minimum = 1
    for left in range(gap, BINS):
        right = left+1-gap
        # Only a threshold proposal uses floating point. Any integer k is valid.
        slope = log((BINS-right)/(BINS-left))
        k = ceil((log(float(penalty))+draws*slope)/(log(left/right)+slope))
        assert 1 <= k <= draws
        win, _ = tails(draws, left, k)
        _, other = tails(draws, right, k)
        difference = win-penalty*other
        assert difference > arb(".074")
        minimum = min(minimum, float(difference))
    return minimum


def miniature():
    """Enumerate all binary tables, allowing fully dependent rival scores."""
    rows = list(product((0, 1), repeat=3))
    samples = list(product(range(3), repeat=2))
    checked = 0
    for table in product(rows, repeat=4):
        totals = list(map(sum, table))
        order = sorted(range(4), key=lambda i: -totals[i])
        if totals[order[1]] <= totals[order[2]]:
            continue
        for winner in order[:2]:
            captured = 0
            for a, b in samples:
                scores = [row[a]+row[b] for row in table]
                captured += winner in sorted(range(4), key=lambda i: -scores[i])[:3]

            def tail(i, k):
                hits = totals[i]
                return sum(comb(2, j)*hits**j*(3-hits)**(2-j) for j in range(k, 3))

            for k in (1, 2):
                assert captured >= tail(winner, k)-tail(order[2], k)
                checked += 1
    print("miniature inequalities", checked)


def main():
    with ctx.workprec(160):
        miniature()
        c = inverse_density(40)/(22_600_000*LOG2)
        cap = (LIST*c+N*TWO**-350)/arb(".074")+768*TWO**-128
        assert cap < arb(".341016")
        print("joint bound", float(cap))
        for length, examples in GAPS.items():
            for lines, gap in examples:
                draws = PANEL//(length*lines)
                print(draws, gap/BINS, capture(draws, gap))


if __name__ == "__main__":
    main()
