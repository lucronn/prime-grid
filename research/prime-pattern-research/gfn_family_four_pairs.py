"""Paired replication of an odd-input deficit in the reduced fourth-power census."""

from argparse import ArgumentParser
from array import array
from hashlib import sha256
from math import exp, fsum, log, log2, sqrt
from pathlib import Path
from statistics import NormalDist
from time import process_time

import numpy as np
from flint import ctx

from gfn_family_four_yield import (DEPTHS, EULER, REFERENCE, corrections, labels, load,
                                   residue_table, screen)
import gfn_family_four_yield_check as audit


FROZEN = {
    0: "9991919a91caa55f907b5fb45edb6b8fc085cffed5475ec476924db00fc8b713",
    3: "600736234ee39af7cb2735ffbd7d555885952e1b5b40512ea3c0e54d2709b9a7",
}


def inputs(path):
    z = load(path, "<u8", REFERENCE[40][2])
    lower = z[z % 8 == 4]//4
    upper = z[z % 4 == 2]//2
    h = np.concatenate((lower, upper))
    assert np.all(h[1:] > h[:-1]) and np.all(h & 1)
    assert h[-1] < z[0] < z[-1] < 8*int(h[0])
    assert 2**24-1 == 3**2*5*7*13*17*241
    for q in (17, 241):
        struck = ~residue_table(2, q)
        assert np.array_equal(struck, struck[(8*np.arange(q)) % q])
        assert struck.sum() == 8
    print("Source counts, valuations 2 and 1", len(lower), len(upper))
    return h, len(lower)


def arm(h, shift, correction, classify):
    values = h << shift
    panels = screen(values, 2)
    print("Shift, selected and survivors", shift, len(values), *(len(v) for v in panels.values()))
    x = panels[max(DEPTHS)]
    print("14-bit survivor digest", sha256(x).hexdigest())
    survivor_index = h.searchsorted(panels[12] >> shift)
    predicted = np.zeros(len(h))
    heights = 4+8*np.log2(panels[12].astype(float))
    assert heights.min() > 299
    predicted[survivor_index] = EULER*12*correction/heights
    print("Expected primes", predicted.sum())
    if not classify:
        return None, predicted
    assert sha256(x).hexdigest() == FROZEN[shift]
    positive = labels(x, 2)
    hit = np.zeros(len(h), dtype=bool)
    hit[h.searchsorted(positive >> shift)] = True
    assert np.array_equal(values[hit], positive) and (predicted[hit] > 0).all()
    for b, y in panels.items():
        simple = EULER*b/(4+8*np.log2(y.astype(float)))
        print("Cut, hits, simple expected, hits/simple", b, len(positive),
              simple.sum(), len(positive)/simple.sum())
    return hit, predicted


def examine(odd, even, split):
    def rates(index):
        first, second = [float(hit[index].sum()/expected[index].sum()) for hit, expected in (odd, even)]
        return first, second, first/second

    for a, region in [(2, slice(None, split)), (1, slice(split, None))]:
        print("Source, ratios and contrast", a, rates(region))
    first, second, ratio = rates(slice(None))
    print("Pooled ratios, contrast", first, second, ratio)
    influence = np.zeros(len(odd[0]))
    noise = 0.0
    for (hit, expected), value, sign in [(odd, first, 1), (even, second, -1)]:
        influence += sign*(hit-value*expected)/hit.sum()
        noise += float((expected*(1-expected)).sum())/float(expected.sum())**2
    error = sqrt(float(influence @ influence))
    independent = sqrt(noise)
    level = NormalDist().inv_cdf(.975)
    spread = exp(error*level)
    print("Paired SE, normal interval, upper toward deficit", error, ratio/spread,
          ratio*spread, NormalDist().cdf(log(ratio)/error))
    print("Independent SE, normal interval", independent, ratio*exp(-level*independent),
          ratio*exp(level*independent))
    print("Paired positives", int((odd[0] & even[0]).sum()))


def replay(path):
    """Use the independent gcd and order test. Rebuild h directly from row residues."""
    v1 = array("Q")
    v2 = array("Q")
    for z in audit.inventory(path):
        if z % 4 == 2:
            v1.append(z//2)
        elif z % 8 == 4:
            v2.append(z//4)
    pairs = v2+v1
    del v1, v2
    observed = []
    for shift in (0, 3):
        start = process_time()
        passed = audit.screen((h << shift for h in pairs), 2)
        assert sha256(passed).hexdigest() == FROZEN[shift]
        positive = array("Q", (z for z in passed if audit.certify(z, 2)))
        print("Independent shift, primes, digest and CPU seconds", shift, len(positive),
              sha256(positive).hexdigest(), process_time()-start)
        # The common finite-progression multiplier cancels in the contrast.
        survivors = screen(np.frombuffer(pairs, dtype="<u8") << shift, 2)[12]
        expected = fsum(1/log2(16*int(z)**8+1) for z in survivors)
        observed.append(len(positive)/expected)
    print("Direct contrast", observed[0]/observed[1])


def main():
    if not __debug__:
        raise RuntimeError("Enable checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("live", type=Path)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--labels", action="store_true")
    mode.add_argument("--replay", action="store_true")
    args = cli.parse_args()
    if args.replay:
        return replay(args.live)
    h, split = inputs(args.live)
    with ctx.workprec(192):
        correction = corrections(8)[12]
    odd, even = [arm(h, k, correction, args.labels) for k in (0, 3)]
    if args.labels:
        examine(odd, even, split)
    else:
        noise = sum(float((p*(1-p)).sum())/float(p.sum())**2 for _, p in (odd, even))
        print("Independent SE, detectable effect", sqrt(noise), 2.802*sqrt(noise))


if __name__ == "__main__":
    main()
