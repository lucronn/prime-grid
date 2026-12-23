"""Replay the first two timing sets without collecting new measurements."""

from decimal import Decimal as D, localcontext

import prime_norm_window_wheel_quarticwordpeaks as peaks


# Entrywise upper envelope of the two observed word panels, in ns.
UPPER = [9000, 10000, 18000, 14000, 17000, 49000, 25000, 20000]
KEYS = {"byte": (216, 220, 236, 236, 236, 238, 240, 242),
        "word": (216, 220, 238, 240, 241, 242, 244, 244),
        "word+25%": (216, 220, 237, 239, 240, 241, 244, 244)}
PRIOR = D("269031.044254")


def tolerance(offer, cost, scheduled, raised, target):
    # A common fraction of calls moves from the old to the raised cost.
    # A one-sided bound on this fraction in each pass gives the same worst case.
    counts, generation, squares = peaks.steps.inputs(offer)
    prefix = excess = 0
    suffix = sum(squares)
    limits = []
    for i, count in enumerate(counts):
        prefix += generation[i]+count*(10000+scheduled[i])
        excess += count*(raised[i]-scheduled[i])
        seconds = D(prefix)/10**9+D(cost[0])*suffix/10**14+cost[1]+offer.count*cost[2]
        assert seconds <= target*31557600
        if excess:
            limits.append(((target*31557600-seconds)*10**9/excess, i+1))
        suffix -= squares[i]
    return min(limits)


def replay(cost):
    pool, floors = peaks.price.candidates()
    frozen = {name: next(o for o in pool if o.key == key) for name, key in KEYS.items()}
    for offer in frozen.values():
        peaks.steps.verify(offer, floors)
    old = peaks.ARMS["byte"]
    assert all(b > a for b, a in zip(old, UPPER, strict=True))
    byte = peaks.check(frozen["byte"], cost, old)
    same = peaks.check(frozen["byte"], cost, UPPER)
    n = peaks.steps.service(KEYS["byte"][0])[0]
    assert byte-same >= D(n)*(old[0]-UPPER[0])/(10**9*31557600)-D("1e-45")
    print("Worst-case same queue saving", round(byte-same, 6))
    for name in ("word", "word+25%"):
        low = peaks.ARMS[name]
        high = list(map(max, low, UPPER))
        for target in (byte, PRIOR):
            fraction, cut = tolerance(frozen[name], cost, low, high, target)
            print(name, "target, fraction and binding cut", target, round(fraction, 10), cut)

    # Two overruns across all eight ordinary word releases, each <=10 us.
    # Assign both to every affected release for a conservative empirical mean.
    low = peaks.ARMS["word"]
    empirical = [base+D(min(10000, top-base))*2/32 for base, top in zip(low, UPPER, strict=True)]
    print("Upper bound from recorded counts on sampled word means", empirical)
    assert peaks.check(frozen["word"], cost, empirical) < PRIOR

    chosen = min(pool, key=lambda item: peaks.elapsed(item, cost, UPPER))
    peaks.steps.verify(chosen, floors)
    print("Retrospective all-peak depths in quarters and slots",
          chosen.key, [row[2] for row in chosen.plan()[0]])
    print("Total tests, squares and scores", chosen.count, chosen.work,
          *(round(x, 12) for x in chosen.scores))
    years = peaks.check(chosen, cost, UPPER)
    assert years <= same
    print("Compared with byte, saving in years and percent, factor",
          round(byte-years, 6), round(100*(1-years/byte), 6), round(byte/years, 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        replay(peaks.price.matched_cost())
