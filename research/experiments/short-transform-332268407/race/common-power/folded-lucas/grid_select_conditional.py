"""Conditional test of a mirrored divisor weight on proven Mersenne primes."""

import gzip
from hashlib import sha256
from itertools import combinations
from math import exp, expm1, fsum, isclose, isqrt, log, log1p
from pathlib import Path
import re
from time import process_time

from flint import ctx, fmpz
import numpy as np

from principal_mersenne_power_sign_sieve import direct, prime_table
from proth_recent_research import (
    BUDGET, CURRENT, MINIMUM, THETA, divisor_counts,
    exponent_sieve, report,
)

LIST = Path(__file__).resolve().parents[2]/"ll-prefix/primes.html.gz"
DIGEST = "9ee4a7cc913a887b376368fdc94a5d1d075d43dce266bb21292641ee996ca9c4"
WIDTH = 1_000_000
UPPER = 2.34
LATER = (82_589_933, 136_279_841)


def band(p):
    width = min(WIDTH, 10**(len(str(p))-2))
    return p//width*width, width


def known():
    html = gzip.decompress(LIST.read_bytes())
    assert sha256(html).hexdigest() == DIGEST
    body = html.decode().split('<table id="report1"')[1].split('</table>', 1)[0]
    exponents = [int(p) for p in re.findall(r'<sup><a href="/M(\d+)"', body)]
    assert len(exponents) == 52 and tuple(exponents[-2:]) == LATER
    chosen = [p for p in exponents if 10*WIDTH <= p < 80*WIDTH]
    assert len(chosen) == len(set(map(band, chosen))) == 12
    older = [p for p in exponents if WIDTH//10 <= p < 10*WIDTH]
    assert len(older) == len(set(map(band, older))) == 10
    return chosen, older


def matched(winner, stride):
    low, width = band(winner)
    first = low+(winner-low) % stride
    length = len(range(first, low+width, stride))
    flags = np.ones(length, dtype=bool)
    for q in prime_table(isqrt(low+width)):
        if stride % q:
            flags[-first*pow(stride, -1, q) % q::q] = False
    primes = first+stride*np.flatnonzero(flags)
    assert all(fmpz(int(p)).is_prime() for p in primes)
    survivors = primes
    for step in range(2, 40, 2):
        # Any divisor at this size is itself prime, since (2p+1)^2 > 40p+1.
        q = step*survivors+1
        check = ((q % 8 == 1) | (q % 8 == 7)) & (q % 3 != 0) & (q % 5 != 0)
        removed = np.zeros(len(survivors), dtype=bool)
        removed[check] = direct(survivors[check], step)
        survivors = survivors[~removed]
    assert winner in survivors
    for p in map(int, survivors[::127]):
        assert all(pow(2, p, step*p+1) != 1 for step in range(2, 40, 2))
    return len(primes), survivors


def tau_neighbors(candidates):
    return np.array([(int(fmpz(int(p)-1).divisor_sigma(0)),
                      int(fmpz(int(p)+1).divisor_sigma(0))) for p in candidates],
                    dtype=np.int32).T


def matched_log_lift(weights, score, row, mask):
    return log(score[row]*weights[mask].sum()/(weights[mask]@score[mask]))


def top_tenth(ps, scores):
    order = np.lexsort((ps, -scores))
    subset = np.zeros(len(ps), dtype=bool)
    subset[order[:len(ps)//10]] = True
    return order, subset


def best_monotone_rank(ps, minus, plus, row):
    """Minimum rank for smaller p, larger tau(p-1), smaller tau(p+1), ties by p."""
    assert (np.diff(ps) > 0).all()
    ahead = (minus[:row] >= minus[row]) & (plus[:row] <= plus[row])
    return 1+int(np.count_nonzero(ahead))


def later_sensitivity():
    """Use the two already-known winners with incomplete surrounding coverage."""
    joint = 1.0
    print("Later sensitivity, p, before, after, tau pair, rank, tie range, raw LR, best monotone rank")
    for winner in LATER:
        assert band(winner) == (winner//WIDTH*WIDTH, WIDTH)
        count, ps = matched(winner, 24)
        row = ps.searchsorted(winner)
        minus, plus = tau_neighbors(ps)
        # Exact integer comparisons preserve the entire tie block.
        difference = minus*plus[row]-plus*minus[row]
        first = 1+int(np.count_nonzero(difference > 0))
        last = int(np.count_nonzero(difference >= 0))
        rank = first+int(np.count_nonzero(difference[:row] == 0))
        weights = np.log(40*ps)/ps
        mirror = minus/plus
        lr = mirror[row]*weights.sum()/(weights@mirror)
        joint *= lr
        print(winner, count, len(ps), minus[row], plus[row], rank, first, last, lr,
              best_monotone_rank(ps, minus, plus, row))
    print("Later sensitivity, joint raw LR", joint)


def historical(cases, stride=24):
    strata = []
    published_log_lr = same_minus_log_lr = same_v2_log_lr = 0.0
    capped_log_lr = tenth_log_lr = 0.0
    tail = np.array([1.0])
    hits = strict = raw = kept = 0
    print("Stride", stride, "p, candidates before and after, tau pair, rank, worst tie, same-minus count, best monotone rank")
    for winner in cases:
        count, ps = matched(winner, stride)
        raw += count
        kept += len(ps)
        row = ps.searchsorted(winner)
        minus, plus = tau_neighbors(ps)
        mirror = minus/plus
        weights = np.log(40*ps)/ps
        weights /= weights.sum()
        strata.append((weights, np.log(mirror), row))
        published = 1-THETA+THETA*minus/np.log(ps)
        published_log_lr += log(published[row]/(weights@published))
        same_minus = minus == minus[row]
        low_minus = (ps-1) & -(ps-1)
        low_plus = (ps+1) & -(ps+1)
        same_v2 = (low_minus == low_minus[row]) & (low_plus == low_plus[row])
        same_minus_log_lr += matched_log_lift(weights, mirror, row, same_minus)
        same_v2_log_lr += matched_log_lift(weights, mirror, row, same_v2)
        order, selected = top_tenth(ps, mirror)
        rank = int(np.flatnonzero(order == row)[0])+1
        worst = int(np.count_nonzero(mirror >= mirror[row]))
        hits += int(selected[row])
        strict += int(worst <= len(ps)//10)
        prob = weights[selected].sum()
        tail = np.convolve(tail, [1-prob, prob])
        capped = np.minimum(mirror, 24)
        capped_log_lr += log(capped[row]/(weights@capped))
        tenth_log_lr += log((1+8*selected[row])/(1+8*prob))
        best_rank = best_monotone_rank(ps, minus, plus, row)
        assert best_rank <= rank
        print(winner, count, len(ps), minus[row], plus[row], rank, worst, same_minus.sum(), best_rank)

    def log_lr(alpha):
        return fsum(alpha*values[row]-log(weights@np.exp(alpha*values))
                    for weights, values, row in strata)

    def derivative(alpha):
        result = 0.0
        for weights, values, row in strata:
            tilt = weights*np.exp(alpha*values)
            result += values[row]-(tilt@values)/tilt.sum()
        return result

    def crossing(function):
        lo, hi = 0.0, 4.0
        assert function(hi) < 0
        for _ in range(50):
            mid = (lo+hi)/2
            if function(mid) > 0:
                lo = mid
            else:
                hi = mid
        return hi

    best = 0.0 if derivative(0) <= 0 else crossing(derivative)
    upper = crossing(lambda alpha: log_lr(alpha)+log(20))
    print("Historical before and after", raw, kept)
    print("Top tenth hits, guaranteed by ties, upper-tail probability", hits, strict, tail[hits:].sum())
    print("Mirror LR, transferred published LR", exp(log_lr(1)), exp(published_log_lr))
    print("Post hoc LR for cap at 24, ninefold top tenth", exp(capped_log_lr), exp(tenth_log_lr))
    print("Mirror LR with exact tau-minus, with exact 2-adic matches",
          exp(same_minus_log_lr), exp(same_v2_log_lr))
    print("Maximum-likelihood nonnegative power, LR", best, exp(log_lr(best)))
    print("Upper endpoint for LR >= 1/20", upper)
    print("LR at conservative endpoint", UPPER, exp(log_lr(UPPER)))
    assert upper < UPPER and log_lr(UPPER) < -log(20)


def envelope(weights, scores, groups, budget, alpha):
    """Relax each k-entry choice to the best fractional slice of equal baseline mass."""
    best = np.full(budget+1, -np.inf)
    best[0] = 0.0
    for mask in groups:
        w, x = weights[mask], scores[mask]
        count = min(budget, len(w))
        mass = np.r_[0.0, np.sort(w)[::-1][:count].cumsum()]
        order = np.argsort(-x)
        baseline = np.r_[0.0, w[order].cumsum()]
        tilted = np.r_[0.0, (w[order]*x[order]**alpha).cumsum()]
        caps = np.interp(mass, baseline, tilted)*w.sum()/tilted[-1]
        updated = np.full_like(best, -np.inf)
        for spent, cap in enumerate(caps):
            updated[spent:] = np.maximum(updated[spent:], cap+best[:budget+1-spent])
        best = updated
    return best


def check_envelope():
    """Compare the continuous relaxation to every choice on a reduced population."""
    weights = np.array([3, 11, 5, 8, 1, 9, 8, 13, 6, 2], dtype=float)
    scores = np.array([1, 8, 5, 9, 9, 1, 2, 3, 8, 2], dtype=float)
    groups = [np.arange(len(weights)) % 3 == j for j in range(3)]
    caps = envelope(weights, scores, groups, 4, UPPER)
    tested = 0
    for power in (0, 0.25, 0.5, 1, 1.5, 2, UPPER):
        values = weights*scores**power
        for mask in groups:
            values[mask] *= weights[mask].sum()/values[mask].sum()
        for size in range(1, 5):
            for chosen in combinations(values, size):
                assert sum(chosen) <= caps[size]+1e-12
                tested += 1
    print("Reduced envelope checks", tested)


def archive():
    flags = exponent_sieve()
    ps = np.flatnonzero(np.frombuffer(flags, dtype=np.uint8))+MINIMUM
    counts = divisor_counts(ps)
    base = report(counts)
    ps = np.array(list(base))
    probabilities = np.array(list(base.values()))
    minus, plus = tau_neighbors(ps)
    assert all(counts[p] == value for p, value in zip(ps, minus, strict=True))
    mirror = minus/plus
    print("Archive size, mass, mirror min and max", len(ps), probabilities.sum(),
          mirror.min(), mirror.max())
    by_residue = [ps % 24 == residue for residue in np.unique(ps % 24)]
    caps = envelope(probabilities, mirror, by_residue, BUDGET, UPPER)
    null_caps = envelope(probabilities, mirror, by_residue, BUDGET, 0)
    assert isclose(null_caps[-1], np.sort(probabilities)[-BUDGET:].sum(), rel_tol=1e-12)
    all_rows = [np.ones(len(ps), dtype=bool)]
    for name, groups, alpha in (("matched", by_residue, 0.0), ("matched", by_residue, 1.0),
                                ("matched", by_residue, UPPER), ("global", all_rows, 1.0),
                                ("capped", by_residue, 1.0), ("decile", by_residue, 1.0)):
        model = np.zeros(len(ps))
        for mask in groups:
            local = probabilities[mask]
            tilt = mirror[mask]**alpha
            if name == "capped":
                tilt = np.minimum(tilt, 24)
            if name == "decile":
                _, chosen = top_tenth(ps[mask], tilt)
                tilt = 1+8*chosen
            model[mask] = local*tilt*local.sum()/(local@tilt)
            assert isclose(model[mask].sum(), local.sum(), rel_tol=1e-12)
        order = np.lexsort((ps, -model))
        winner = order[0]
        print(name, "power, leader, tau pair, lift, current rank", alpha, ps[winner],
              minus[winner], plus[winner], model[winner]/probabilities[winner],
              int(np.flatnonzero(ps[order] == CURRENT)[0])+1)
        for budget in (BUDGET-1, BUDGET):
            values = model[order[:budget]]
            prob = -expm1(fsum(log1p(-p) for p in values))
            print("Slots, union bound, independent probability", budget, values.sum(), prob)
            if name == "matched":
                assert values.sum() <= caps[budget]
    print("Matched simultaneous ceilings, 12 and 13 slots", caps[-2], caps[-1])
    print("Archive absolute ceiling from pool mass", probabilities.sum())


if __name__ == "__main__":
    start = process_time()
    ctx.threads = 1
    recent, older = known()
    historical(recent)
    historical(older)
    later_sensitivity()
    historical(recent, 2)
    check_envelope()
    archive()
    print("CPU seconds", round(process_time()-start, 3))
