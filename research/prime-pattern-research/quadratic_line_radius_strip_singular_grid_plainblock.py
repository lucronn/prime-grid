"""Length and robustness tests for complete dyadic parity queries."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, log, prod

from flint import arb, fmpz

from quadratic_line_radius_strip_singular_grid_sparseproof import double, negative_trace, together
from quadratic_line_radius_strip_singular_grid_wholeblock import K, H, W

REFERENCE = 21_090_281


def count_residue(n, j):
    """Number in [0,n) congruent to j modulo three."""
    return (n+2-j) // 3


def histograms(lo, span, forbidden):
    """Size histogram after every binary refinement of the raw residue."""
    result = []
    for depth in range((span-1).bit_length()+1):
        stride = 1 << depth
        whole, extra = divmod(span, stride)
        hist = Counter()
        for start, stop, size in ((0, extra, whole+1), (extra, stride, whole)):
            for j in range(3):
                bins = count_residue(stop, j)-count_residue(start, j)
                if not bins:
                    continue
                missing = 0
                if forbidden is not None:
                    first = (forbidden-lo-j)*pow(stride, -1, 3) % 3
                    missing = count_residue(size, first)
                hist[size-missing] += bins
        assert sum(hist.values()) == stride
        result.append(hist)
    total = next(iter(result[0]))
    assert all(sum(x*n for x, n in row.items()) == total for row in result)
    assert max(result[-1]) == 1 and result[-1][1] == total
    return result


def geometric(lag, scale, *, include_multiples_of_three=False):
    denom = 1 << (lag+1)
    last = isqrt(8*denom**2)//scale
    bound = arb(2)**-60
    end = arb(scale*last)/denom
    assert end+bound < arb(8).sqrt() < end+arb(scale)/denom-bound
    low = 8-(end+bound)**2
    margin = 2*K+(low.log()-99_999_999*arb(10).log())/arb(2).log()
    assert margin > 0
    assert (9+18*(1 << 2040)+(scale*last << (W-lag)))**2 < 1 << (2*W+5)
    step = scale*pow(2, K-lag-1, 3)
    bad = None
    if scale == 1 and not include_multiples_of_three:
        bad = -pow(step, -1, 3) % 3
    levels = histograms(-last, 2*last+1, bad)
    depth = len(levels)-1
    count = levels[-1][1]
    assert max(levels[-2]) == 2
    assert (scale*2*last)**2 < 1 << (2*lag+7)
    print("Lag, scale, J, count, depth, last collisions, empty leaves, size margin",
          lag, scale, last, count, depth, levels[-2][2], levels[-1][0], margin)
    return count, depth


def paths(k):
    states = [(2, 3, 1)]
    for _ in range(k-1):
        states = [(2*b, 3*c+s*a, c-s*a)
                  for a, b, c in states for s in (1, -1)]
    return Counter((-1)**(k+1)*(b+s*a) for a, b, c in states for s in (1, -1))


def label(n):
    factors = fmpz(n).factor()
    marked = prod(e+1 for _, e in factors) % 4 == 2
    prime = len(factors) == 1 and factors[0][1] == 1
    reps = 1
    for p, e in factors:
        if int(p) % 24 in (1, 5, 7, 11):
            reps *= e+1
        elif e % 2:
            reps = 0
    return reps//2, marked, prime


def toy(k):
    center = 1 << (2*k+3)
    limit = isqrt(center-1)
    by_x = paths(k)
    assert sum(by_x.values()) == 1 << k
    stats = Counter()
    for lag in range(1, 5):
        base = 1 << (k-lag-1)
        d = max(3, k-lag-6)
        for b, scale in product((9, 27), (1, 3)):
            w = 1+(b << (d-1))
            step = base*scale
            lo, hi = -((limit+w)//step), (limit-w)//step
            assert center < min((w+(lo-1)*step)**2, (w+(hi+1)*step)**2)
            forbidden = None if scale == 3 else -pow(step, -1, 3) % 3
            levels = histograms(lo, hi-lo+1, forbidden)
            marks, bad = {}, 0
            for j in range(lo, hi+1):
                x = w+j*step
                reps, bit, prime = label(center-x*x)
                if x % 3 == 0:
                    assert not by_x[x] and j % 3 == forbidden
                    bad ^= bit
                    continue
                assert by_x[x] == reps and reps % 2 == bit
                marks[j] = bit
                stats["positions"] += 1
                stats["negative"] += x < 0
                stats["impostors"] += bit and not prime
            actual = {x: n for x, n in by_x.items() if (x-w) % step == 0}
            assert sum(actual.values()) == sum(by_x[w+j*step] for j in marks)
            if scale == 1:
                stats["ignore three errors"] += bad
                stats["lost sign errors"] += sum(bit for j, bit in marks.items()
                                                 if (w+j*step) % 3 == 2) % 2
            for depth, hist in enumerate(levels):
                stride = 1 << depth
                sizes, parity, independent = Counter(), Counter(), Counter()
                for j, bit in marks.items():
                    sizes[j % stride] += 1
                    parity[j % stride] += bit
                for x, n in actual.items():
                    independent[(x-w)//step % stride] += n
                assert Counter(sizes[j] for j in range(stride)) == hist
                assert all((parity[j]-independent[j]) % 2 == 0 for j in range(stride))
                stats["bins"] += stride
    print("Toy k and totals", k, dict(stats))
    return stats


def proof_row():
    width, lag = 13, 5
    k = 3*width+9
    d = k-width
    counts = Counter()
    for b in (9, 27):
        w = 1+(b << (d-1))
        step = 1 << (k-lag-1)
        limit = isqrt((1 << (2*k+3))-1)
        for j in range(-((limit+w)//step), (limit-w)//step+1):
            x = w+j*step
            if x % 3 == 0:
                continue
            n = (1 << (2*k+3))-x*x
            coeff = b+(j << (width-lag))
            a = (1 << (2*width+5))-coeff*coeff
            assert a > 0 and n == (a << (2*d-2))-(coeff << d)-1
            prime = bool(fmpz(n).is_prime())
            for replay in (False, True):
                chain = negative_trace if replay else double
                common = chain(-4 if replay else 4, d-1, n)
                left, right = together(common, a, abs(coeff), n, replay)
                assert ((chain(left, d-2, n)+right) % n == 0) == prime
            counts["paths"] += 1
            counts["primes"] += prime
            counts["opposite sign"] += x % 3 == 2
    print("New proof checks", dict(counts))


def wheel():
    primes = (7, 17, 23)
    period = prod(primes)
    density = prod(F(p-2, p) for p in primes)
    controls = collisions = 0
    for multiplier, length, bad in product((1, 7, 19), (5, 29, 90), range(3)):
        # Change the root separation, keeping the translation step invertible.
        pairs = [(0, multiplier % p or 1) for p in primes]
        allowed = [all(i % p not in roots for p, roots in zip(primes, pairs))
                   for i in range(period)]
        positions = [i for i in range(length) if i % 3 != bad]
        counts = [sum(allowed[(u+i) % period] for i in positions) for u in range(period)]
        total = len(positions)
        assert sum(counts) == total*density*period
        moment = F(sum(x*x for x in counts), period)
        assert moment <= (total*density)**2+2*total
        collisions += moment != total*density*(1-density)+(total*density)**2
        controls += 1
    print("Wheel tests and incorrect independent moments", controls, collisions)


def schedules(groups, adverse, false, fixed):
    rates = {}
    for (kind, lag), (count, depth) in groups.items():
        single = (1-adverse)*3.6999*count/(H*log(2))
        pair = (1+adverse)*(3.7003/(99_999_999*log(10)))**2
        progressions = 2 if kind == "U" else 1
        pair *= (count**2+progressions*count/.0665848**2)*(1+3e-12)
        fee = false if fixed else false*count/REFERENCE
        rates[(kind, lag)] = depth, single-pair, fee
    # Index by remaining query budget. Default to a last, unqueried block.
    best = [(0., ())]
    for budget in range(1, 31):
        candidates = [best[-1]]
        for group, (depth, odd, fee) in rates.items():
            if depth <= budget:
                candidates.append((odd-fee, (group,)))
            if depth < budget:
                later, plan = best[budget-1]
                candidates.append((odd-fee+(1-odd)*later, (group,)+plan))
        best.append(max(candidates))
    print("Tolerance, false, fixed", adverse, false, fixed)
    for budget in range(27, 31):
        chance, plan = best[budget]
        assert all(min(i+1, len(plan)-1)+rates[group][0] <= budget
                   for i, group in enumerate(plan))
        schedule = [kind+str(lag) for kind, lag in plan]
        print(budget, " ".join(schedule), round(chance-.002, 8))
    return best


if __name__ == "__main__":
    total = sum((toy(k) for k in (9, 11, 13, 15, 16)), Counter())
    print("All toy checks", dict(total))
    assert min(total[key] for key in total) > 0
    proof_row()
    wheel()
    unsigned = {("U", lag): geometric(lag, 1) for lag in range(19, 23)}
    signed = {("S", 22): geometric(22, 3)}
    for groups in (unsigned, signed, unsigned | signed):
        for adverse, false in ((.01, .03), (.03, .036), (.05, .04)):
            for fixed in (False, True):
                best = schedules(groups, adverse, false, fixed)
    assert best[28][1] == (("U", 22),)*2+(("S", 22),)*3
    assert best[28][0]-.002 > .51
