"""Analytic conventional sieve control at 36 bits. No large prime census."""

from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, exp, factorial, log, log1p
from time import process_time

from flint import arb, ctx

from quadratic_line_cells import progression_mass
from quadratic_line_isolation import WHEEL_MASS, WHEEL_ROOTS
from quadratic_line_marks import PROOF_DAYS, RHO, STRIKES
from quadratic_line_masks import budget, parity
from quadratic_line_rank import ball
from quadratic_line_stride import MEANS
from quadratic_line_supply import errors
from quadratic_line_visible import partial, prefix
from quadratic_line_window import RAW, WINDOW


SPLIT_LIMIT = 2**27
LIMIT = 2**36
CLASSES = 2**33
MASS = WHEEL_MASS+Q(".31")
LOWER = Q(".08848490")
NARROW = (Q("1.1489"), Q("1.2169"))
OLD_WIDTHS = (2**25, 2**24, 2**23, 2**23)
SIEVE_DAYS = 10


def check_upper(profile):
    failed = 0
    for s, t in product(range(33), repeat=2):
        terms = [(-1)**j*comb(t, j)*partial(s, d) for j, d in enumerate(profile)]
        assert sum(terms) >= int(s+t == 0)
        failed += sum(terms[:-1]) < int(s+t == 0)
    assert failed > 0
    print("Orders, pointwise checks, negative control", profile, 33**2, failed)


def profile_cost(profile, small, large, classes, product_cap):
    check_upper(profile)
    error = product_cap*large**len(profile)/factorial(len(profile))
    endpoints = 0
    for j, d in enumerate(profile):
        error += large**j*small**(d+1)/(factorial(j)*factorial(d+1))
        endpoints += comb(CLASSES, j)*errors(classes, d)
    print("Mean error, endpoint bits, endpoint loss", float(error), endpoints.bit_length(),
          float(Q(endpoints, RAW)))
    return error+Q(endpoints, RAW)


def density():
    generic_upper = 8*progression_mass(27, 36)[0]
    generic_lower = 2*(arb(36)/27).log()-generic_upper
    assert generic_lower > arb(".28745") and generic_upper < arb(".28792")
    # At most two split roots are lost on A, one on split D.
    min_mass = Q(".28745")-Q(".013747")
    old = Q(".12652981")/Q("1.03844718")
    complete = ball(old)*(-ball(min_mass)).exp()
    small = profile_cost((10, 9, 8, 7, 4), WHEEL_MASS, Q(".31"), WHEEL_ROOTS, old)
    _, lo, hi, count = prefix()
    better = profile_cost((16, 15, 14, 11, 10, 7, 4), hi, MASS-lo, count, Q(".206"))
    print("Split mass, complete product cap, finite upper via octave and short prefix",
          float(generic_lower), float(generic_upper), float(complete),
          float(complete+ball(small)), float(complete+ball(better)))
    rounded = Q(ceil(float(complete+ball(better))*10**6), 10**6)
    assert complete+ball(better) < ball(rounded)
    return rounded


def strike_loss(length, cap):
    mean = length*(MASS+Q(CLASSES, RAW))
    variance = length*(MASS+MASS**2+Q(CLASSES+CLASSES**2, RAW))
    assert cap > mean
    return variance/(variance+(cap-mean)**2)


def direct(rho):
    assert Q(".28792")*SPLIT_LIMIT/(SPLIT_LIMIT-4) < Q(".287921")
    exceptions = (4*Q(".00003714")+2*Q(166_096_418//36, LIMIT))*LIMIT/(LIMIT-4)
    assert exceptions < Q(".000283")
    reference = 1.34042580e-7*1.00000033759101
    low = reference*exp(.03921531560-.000000121+.28745)*1.03844718
    high = reference*exp(.03921532070+.000000121+.287921+.000283)*1.03844719
    strikes = strike_loss(WINDOW, 165_000_000)
    print("Deep raw supply lower, loss to strike cap, maximum full size",
          float(WINDOW*LOWER), float(strikes), float(WINDOW*rho))
    for rate in (low, high):
        count = ceil(log(.5)/log1p(-rate))
        gap = WINDOW*LOWER-count
        assert gap > 0
        v = WINDOW*rho*(1-rho)
        loss = v/(v+gap*gap)+strikes
        days = 75+(count+1)*PROOF_DAYS+(SIEVE_DAYS+Q(WINDOW, 86_400_000))/(1-loss)
        print("Deep rate, tests, rejected-scan risk, T4 years", rate, count, float(loss),
              float(days/365))
    for guesses in (2**21, 2**22):
        p = MEANS[-1]/(WINDOW*(LOWER-Q(guesses, RAW)))
        print("One-guess uniform adversary, leaves and upper success",
              guesses, 1-exp(-float(guesses*p/(1-p))))


def forward(mu, false_mean, nonempty, widths, caps, rho, strikes):
    # Sum the chance of the first successful stop, weighted by continuation.
    reached = Q(1)
    success = Q()
    for length, cap in zip(widths, caps):
        gap = cap-length*rho
        assert gap > 0
        v = length*rho*(1-rho)
        x = mu*length/WINDOW
        y = false_mean*length/WINDOW
        stop = x*(1-(x+y)/(1+nonempty))-v/(v+gap*gap)
        assert 0 < stop <= 1-y
        if nonempty:
            assert 1-x-y/2 > 0
        else:
            assert 2*(1-y-stop) > (2*x+y-1)**2
        success += reached*stop
        reached *= 1-y-stop
    return success-strikes


def schedules(rho):
    old_caps = [w//8 for w in OLD_WIDTHS]
    caps = [w//16 for w in OLD_WIDTHS]
    for band in (MEANS, NARROW):
        print("Raw mean range", *map(float, band))
        for nonempty, phi in ((False, Q(".065")), (True, Q(".45")),
                              (True, Q(".57156")*band[0])):
            scores = [forward(mu, phi, nonempty, OLD_WIDTHS, old_caps, RHO, STRIKES)
                      for mu in band]
            print("Old OR flag, false mean and minimum", nonempty, float(phi), float(min(scores)))
        for nonempty, phi in product((False, True), (Q(), Q(".02"))):
            outcomes = []
            for percent in range(60, 68):
                widths = [w*percent//100 for w in OLD_WIDTHS]
                size = sum(widths)
                risk = strike_loss(size, 145_000_000)
                scores = [forward(mu, phi, nonempty, widths, caps, rho, risk) for mu in band]
                outcomes.append((min(scores), percent, size, risk))
            floor, percent, size, risk = max(outcomes)
            days = budget(size)-SIEVE_DAYS
            print("OR flag, false mean, best floor, scale, draws, strikes, days per query",
                  nonempty, float(phi), float(floor), percent, size, float(risk), float(days/22))


def refinement(rho):
    for factors in ((662, 657, 657), (662, 657, 649, 649)):
        original = OLD_WIDTHS if len(factors) == 4 else (2**25, 2**24, 2**24)
        caps = [w//16 for w in original]
        widths = [w*f//1000 for w, f in zip(original, factors)]
        size = sum(widths)
        strikes = strike_loss(size, 145_000_000)
        days = budget(size)-SIEVE_DAYS
        print("Proposed factors, widths, strike loss, total days, days per query",
              factors, widths, float(strikes), float(days), float(days/22))
        for phi in (Q(), Q(".04"), Q(".05")):
            floors = [min(forward(mu, phi, True, widths, caps, rho, strikes)
                          for mu in band) for band in (MEANS, NARROW)]
            print("False mean and OR floors", float(phi), *map(float, floors))
    print("Two attempts on old 22 parity plan, days per query",
          float((budget(WINDOW)-PROOF_DAYS)/22))


def parity_bound():
    leaves = 2**22
    pairs = (leaves-1)*(leaves-2)//6
    mean = Q("1.111")
    p = ball(mean/(LOWER*WINDOW))
    assert leaves*p < 1
    excluded = mean*WINDOW/(Q(".001")**2*RAW)
    cap = 1-(1-p)**leaves-pairs*p**2*(1-p)**(leaves-2)
    assert 2*cap < 1-ball(excluded)
    print("Padded mean, iid upper, out-of-band probability", float(leaves*p),
          float(cap), float(excluded))


def tiny_trees():
    # Restricted growth strings give leaf labelings modulo permutation.
    assignments = [labels for labels in product(range(4), repeat=4)
                   if all(x <= 1+max(labels[:i], default=-1) for i, x in enumerate(labels))]
    assert len(assignments) == 15
    trees = exceptions = 0
    for root, zero, one in product(range(16), repeat=3):
        def leaf(flags):
            branch = parity(root & flags)
            return 2*branch+parity((one if branch else zero) & flags)

        singletons = [leaf(1 << i) for i in range(4)]
        pairs = [(mask, leaf(mask)) for mask in range(16) if mask.bit_count() == 2]
        for labels in assignments:
            missed = sum(labels[j] != i for i, j in enumerate(singletons))
            failures = sum(not (mask >> labels[output] & 1) for mask, output in pairs)
            assert failures+2*missed >= 1
            exceptions += failures < 1
            trees += 1
    assert (trees, exceptions) == (61_440, 384)
    print("Depth-two trees, failures if singleton loss ignored", trees, exceptions)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 112
    start = process_time()
    upper = density()
    direct(upper)
    schedules(upper)
    refinement(upper)
    parity_bound()
    tiny_trees()
    print("CPU excluding imports", process_time()-start)

