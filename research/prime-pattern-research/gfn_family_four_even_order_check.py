"""Decimal replay of the 40-bit price order from the independent packed census."""
from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256
from math import ceil, gcd
from struct import pack

import numpy as np

import gfn_prefix_recovery as recovery


SPAN = 1 << 20
PROPOSALS = 1 << 20
CAP = 1_670_000
TARGET = D(".500089126765061")
YEAR_MS = 31_557_600_000
MIXED = D("5.451383687508")
LO, HI = 589_405_034_240, 640_080_325_293


def census(path, rank_paths):
    """Count a class and its sampled members via endpoints in the sorted rank streams."""
    live = np.memmap(path, dtype="<u8", mode="r")
    assert sha256(live).hexdigest() == "ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c"
    assert LO <= live[0] and live[-1] <= HI and np.all(live[1:] > live[:-1])
    samples = []
    for stream in rank_paths:
        ranks = np.memmap(stream, dtype="<u4", mode="r")
        assert 0 < len(ranks) <= PROPOSALS and ranks.max() < len(live)
        print("Ranks, repeats, SHA-256", len(ranks), len(ranks)-len(np.unique(ranks)),
              sha256(ranks).hexdigest())
        samples.append(np.sort(ranks))

    log2 = D(2).ln()

    def height(z):
        value = (1 << 21)*(2+4*D(int(z)).ln()/log2)
        assert abs(value-round(value)) > D("1e-40")
        return int(value)

    bottom, top = height(live[0])-374, height(live[-1])-38
    assert 332_192_594 <= bottom < top <= 333_190_935
    counts = Counter()
    hits = [Counter(), Counter()]
    low_byte = live.view(np.uint8)[::8]
    for a in range(7):
        belongs = low_byte % (2 << a) == 1 << a
        indices = np.flatnonzero(belongs)
        in_strip = [r[belongs[r]] for r in samples]
        starts = [0, 0]
        for i in range(0, len(indices), 4096):
            block = indices[i:i+4096]
            spans = (height(live[block[0]])-374)//SPAN
            upper = height(live[block[-1]])-38
            bucket = min(top, ((upper+16_383)//16_384)*16_384)
            assert spans in (316, 317) and upper <= bucket
            key = spans, bucket, 2+4*a
            counts[key] += len(block)
            for j, ranks in enumerate(in_strip):
                end = int(ranks.searchsorted(block[-1], side="right"))
                hits[j][key] += end-starts[j]
                starts[j] = end
        assert starts == list(map(len, in_strip))
    assert counts.total() == len(live)
    assert [h.total() for h in hits] == list(map(len, samples))
    digest = sha256(b"".join(pack("<IIII", *k, v) for k, v in sorted(counts.items())))
    print("Extremes, classes, population, SHA-256", bottom, top, len(counts),
          counts.total(), digest.hexdigest())
    assert digest.hexdigest() == "8853e66f6e80fe5e7d5c1db1b4172f2c3ed7a99cdb32e71bd39c0a3681396b6f"
    return counts, hits


def root(n, degree):
    low, high = 0, 1 << ((n.bit_length()+degree-1)//degree)
    while high-low > 1:
        mid = (low+high)//2
        if mid**degree <= n:
            low = mid
        else:
            high = mid
    assert low**degree <= n < (low+1)**degree
    return low


def variance_rate():
    # In the seven strips count possible multipliers coprime to six.
    rate = D(".25")
    for e in range(2, 257):
        phi = sum(gcd(i, e) == 1 for i in range(1, e))
        largest = root(HI, e)
        spread = largest+1-root(LO, e)
        total = 2*(largest//6)+(largest % 6 >= 1)+(largest % 6 == 5)
        interval = 2*(spread//6)+min(2, 1+spread % 6//2)
        alternatives = min(phi, 16)*min(total, 7*interval)-1
        assert alternatives >= 0
        rate += D(phi*alternatives)/(e*(65_536-e))
    return rate


def exposure(h):
    def penalty(u):
        return u-h-h*(D(u)/h).ln()

    low, high = h, PROPOSALS
    while high-low > 1:
        mid = (low+high)//2
        if penalty(mid) < 27:
            low = mid
        else:
            high = mid
    assert penalty(high-1) < 27 < penalty(high)
    return D(45*65_536*high)/(PROPOSALS*65_535), high


def price(key, mixed_factor, plain_factor):
    b, top, s = key
    accelerated = (b-2*s)*1_047_024
    plain = (s << 21)-1
    covered = (2*s-1)*1_048_234
    exits = b-2*s+663+683*(317-b+2*s)
    fast = D("5.386190571241010")*11_894_915_517/12_102_613_775
    fast *= D(5_902_312_256)/5_929_925_049
    cost = accelerated*fast*mixed_factor+(top-plain-accelerated)*MIXED
    cost += (covered*D("5.350468649519841")+(plain-covered)*D("5.423939039535"))*plain_factor
    return cost+2*max(0, exits-13_959)


def packing(ranked, counts, hits, hazard, rate, use_cdf):
    """Allocate the increases of the running mean floor to each successive price."""
    length = counts.total()
    totals = [h.total() for h in hits]
    radii = [(D(27)/(2*h)).sqrt() for h in totals]
    accumulated = [0, 0]
    capacity = floor = 0
    previous = cheapest = ranked[0][0]
    loss = D(0)
    batches = []
    digest = sha256()
    for charge, key in ranked:
        loss += (charge-previous)*(capacity*rate).sqrt()/(2*cheapest)
        previous = charge
        capacity += counts[key]
        for j in range(2):
            accumulated[j] += hits[j][key]
        fraction = D(1)
        if use_cdf:
            upper = max(D(accumulated[j])/totals[j]+radii[j] for j in range(2))
            fraction = min(fraction, upper)
        estimate = capacity*(-hazard*length*fraction/capacity).exp()
        assert estimate < D(".5") or abs(estimate-round(estimate)) > D("1e-40")
        updated = max(floor, int(estimate))
        assert floor <= updated <= capacity
        digest.update(pack("<7I", *key, counts[key], *accumulated, updated))
        batches.append((charge, updated-floor))
        floor = updated
    assert capacity == length and accumulated == totals
    assert floor == int(length*(-hazard).exp()) > CAP
    global_loss = length*rate/(4*(floor-CAP))
    assert global_loss <= 10
    debit = ceil(1+loss+global_loss)
    print("Prefix digest, packing, global, debit", digest.hexdigest(),
          round(loss, 12), round(global_loss, 12), debit)
    return batches, debit


@cache
def risks(n):
    """Solve the retry inequality, retaining the established incident model."""
    p = 1-(-D(".00622298")).exp()
    z = -D(".0005").ln()
    c = 7*39-1
    linear = z*(p+D(1)/3)
    delta = linear+(linear**2+2*z*p*(318*n+c)).sqrt()
    grants = ceil((delta+318*n*p+c)/(1-p))-1186+5000
    caps = grants, grants
    rows = [recovery.pressure(n-gap, recovery.MASS, caps, D("1.00000002"))[0]
            for gap in recovery.MASS.gaps]
    assert all(0 <= b <= a <= 1 for a, b in zip(rows, rows[1:]))
    return grants, rows


@cache
def quota(windows, missed):
    p = D("1.781072417990198")*(46+D(windows).ln()/D(2).ln())/333_192_839
    shortest = p*333_192_839/332_192_807
    debit = D(".0030042202")+D("1e-5")+D("1e-10")+D(256)/((windows << 22)-1)

    def score(n):
        fill = 1-D(missed)/n
        gross = fill*(1-(1-p)**n)
        grants, bounds = risks(n)
        # Sum the first-hit probability in each interval times its delivery floor.
        tail = delivered = D(0)
        for gap, risk in reversed(list(zip(recovery.MASS.gaps, bounds, strict=True))):
            cdf = max(1-(1-gross)/(1-shortest)**gap, fill*(1-(1-p)**(n-gap)))
            assert tail <= cdf
            delivered += (cdf-tail)*(1-risk)
            tail = cdf
        return delivered-debit, grants

    n = ceil((1-debit-TARGET).ln()/(1-p).ln())
    while True:
        assert n <= CAP
        value, grants = score(n)
        if value >= TARGET:
            prior, _ = score(n-1)
            if prior < TARGET:
                return n, grants, prior, value
            n -= 1
        else:
            n += ceil((TARGET-value)/(p*(1-p)**n))


def fees(n, grants, windows, plain_factor=1):
    """Milliseconds including the old height envelope and the extra day for ordering."""
    terminal = D("32.214769")
    boundary = (683*D("23.203218")+684*D("7.853344"))/1000
    initial = 4625+D("2206533.442829159813891905")/100+D("18340.652215")
    initial += 3*terminal+318*boundary
    retry = 4625+D("1.05")*(D("58.055971")+boundary)
    replay = 8225+D("1.10")*(333_190_935*D(".006885231")+27_420_482*D(".012741798")+3*terminal)
    assert replay == D("2916162.38575408310")
    fixed = 7200+100*(YEAR_MS//1000)+41*(3_045_904+3*terminal)+164*replay
    fixed += D("1.05")*12_000*3*terminal
    later = windows-67_108_864
    late = later*D(".1099594984375")+((later+63)//64)*D(".353919623")
    total = 1000*(n*initial+grants*retry+fixed+9*86_400+D("1.1120471")*late)
    total += YEAR_MS*D("58.675")*D("1.25")*5675/5300
    restarts = D("1.05")*grants
    total += D("1204.122262")*(n+restarts)
    total += (D("160.2131")+684*5+683*(D("34.324597")-D("23.203218")))*(318*n+restarts)
    raw = max(MIXED, D("5.423939039535")*plain_factor)
    total += 2*(13_959*n+683*restarts)+restarts*SPAN*raw
    return total


def report(batches, debit, plain_factor):
    results = []
    for tick in range(82*16, 85*16+1):
        windows = root((1 << (tick-46*16))-1, 16)+1
        jobs, grants, prior, achieved = quota(windows, debit)
        left, primary = jobs, D(0)
        for charge, count in batches:
            take = min(left, count)
            primary += take*charge
            left -= take
            if left == 0:
                break
        assert left == 0
        reserved = ceil(primary/1000)
        years = (reserved*1000+fees(jobs, grants, windows, plain_factor))/YEAR_MS
        results.append((years, tick, windows, jobs, grants, prior, achieved, primary, reserved))
    assert len(results) == 49
    best = min(range(len(results)), key=results.__getitem__)
    print("Bits, windows, jobs, grants, preceding and selected, raw and funded seconds, years")
    for row in results[max(0, best-1):best+2]:
        years, tick, windows, jobs, grants, prior, achieved, primary, reserved = row
        print(tick/16, windows, jobs, grants, round(prior, 17), round(achieved, 17),
              round(primary/1000, 6), reserved, round(years, 12))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", help="sorted little-endian uint64 surviving z")
    parser.add_argument("ranks", nargs=2, help="little-endian uint32 compatible draws including repeats")
    args = parser.parse_args()
    counts, hits = census(args.live, args.ranks)
    rate = variance_rate()
    bounds = [exposure(h.total()) for h in hits]
    for mass, upper in bounds:
        mean = int(counts.total()*(-mass).exp())
        assert mean > CAP
        print("Upper, mean, variance per cell", upper, mean, round(rate, 14))
    assert (2+2*3*2)*D(-27).exp() < D("1e-10")
    assert quota(388_736_063_997, 125)[:2] == (1_548_551, 3_084_942)
    premium = D(498_989_671_330)/489_359_784_594
    for label, mixed, plain in (("base", 1, 1), ("mixed", premium, 1), ("both", premium, premium)):
        ranked = sorted((price(key, mixed, plain), key) for key in counts)
        for use_cdf in (True, False):
            print(label, "DKW" if use_cdf else "global exposure only")
            batches, debit = packing(ranked, counts, hits, max(bounds)[0], rate, use_cdf)
            report(batches, debit, plain)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    with localcontext() as context:
        context.prec = 65
        main()
