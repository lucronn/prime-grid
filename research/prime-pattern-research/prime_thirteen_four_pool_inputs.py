"""Test available inputs and price an independent occupancy reporter on the public inventory."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx

import gfn_clipped_pool as pool
import gfn_family_four_even_margin_check as check
from gfn_family_four_axis import EVALUATION_TWO, split_panels
from gfn_family_four_even_order import RANKS
from gfn_family_four_sign_temporal import direct_screen
from prime_thirteen_four_alerts import score
from prime_thirteen_four_bins import M, RATES, ball, words
from prime_thirteen_four_pools import CUT, FALSE, FIELD, ROWS, codebook, decode, evaluate, tail
from prime_thirteen_four_rank import PROVED, euler


def panels(path):
    """Measure the actual occupancy of every pool at the two reduced powers."""
    start = process_time()
    codes, order = codebook(*words(path))
    pools = evaluate(codes)
    inverse = np.empty(M, dtype=np.int32)
    inverse[order] = np.arange(M, dtype=np.int32)
    assert np.array_equal(order[inverse], np.arange(M))
    sizes = np.stack([np.bincount(row, minlength=FIELD) for row in pools])
    nonempty = sizes > 0
    assert np.count_nonzero(nonempty) == 859
    assert nonempty[:4, :64].all() and not nonempty[:4, 64:].any() and nonempty[4:].all()
    with redirect_stdout(None):
        source, _, tests, _ = split_panels(path)
    print("Setup CPU", process_time()-start, flush=True)
    seen = np.zeros(M, dtype=bool)
    for n, rows in tests.items():
        start = process_time()
        screened = rows[direct_screen(rows, n)]
        positive = np.fromiter((z for z in memoryview(screened) if euler(z, n)), dtype="<u8")
        digest = sha256(positive).hexdigest()
        assert digest == (EVALUATION_TWO if n == 2 else PROVED[4])
        positions = source.searchsorted(positive)
        assert not seen[positions].any() and np.array_equal(source[positions], positive)
        seen[positions] = True
        marks = inverse[positions]
        print("Power, screened, known positives, SHA-256, CPU", n, len(screened), len(positive),
              digest, process_time()-start, flush=True)
        counts = np.stack([np.bincount(row[marks], minlength=FIELD) for row in pools])
        assert np.all(counts.sum(axis=1) == len(positive)) and np.all(counts <= sizes)
        for section in (slice(0, 4), slice(4, ROWS)):
            active = counts[section][nonempty[section]]
            print("Available, positive pools, least and most known primes", len(active),
                  np.count_nonzero(active), active.min(), active.max())
        reports = counts > 0
        assert np.array_equal(reports, nonempty)
        chosen, admitted = decode(pools, reports, CUT, 18)
        print("Power, admitted, first ordered indices", n, admitted, chosen[:3].tolist())
    return int(sizes.max())


def transcripts(max_size):
    """A single changed input changes the response law in exactly thirteen places."""
    f = FALSE
    tv = tail(ROWS, 1-f, 7)-tail(ROWS, f, 7)
    direct = F(0)
    for flags in product([0, 1], repeat=ROWS):
        def weight(rate):
            return prod(rate if b else 1-rate for b in flags)
        direct += abs(weight(f)-weight(1-f))
    assert direct == 2*tv
    print("Transcript TV, minimum expected reads on empty, expected unread upper",
          tv, float(M*tv), float(M*(1-tv)))
    # A shared per-item alarm, combined by OR inside a pool, with full true recall.
    maximum = 1-((1-ball(f)).log()/max_size).exp()
    assert (1-(1-maximum)**max_size).overlaps(ball(f))
    print("Largest pool, maximum common per-item false probability", max_size, float(maximum))
    for rate, p in RATES.items():
        chance = score({1: M}, ball(p), maximum, 1)
        print(rate, "one pick with direct access to all shared alarms", float(chance))


def prices(path, rank_paths, groups):
    """Use the largest observed class. No late windows are required in this sensitivity."""
    audit = check.audit
    factor = D(492295285250)/489359784594
    with redirect_stdout(None):
        assert tuple(sha256(x.read_bytes()).hexdigest() for x in rank_paths) == RANKS
        counts, _ = audit.census(path, rank_paths)
    prices = check.ranked_classes(counts, factor)
    assert len(prices) == 337 and counts.total() == M
    # Difference the archived fees to remove the long campaign's fixed charges.
    def fees(n, grants):
        return audit.fees(n, grants, 1 << 26)/1000

    terminal = D("32.214769")
    extra_setup = D(".159510316")
    primary = prices[-1][0]/1000+fees(1, 0)-fees(0, 0)+extra_setup
    retry = fees(0, 1)-fees(0, 0)
    retry += D("1.05")*(3*terminal+extra_setup+check.SPAN*audit.MIXED*(factor-1)/1000)
    generic = 8225+D("1.10")*(333190935*D(".006885231")+27420482*D(".012741798")+3*terminal)
    assert generic == D("2916162.38575408310")
    wide = 3045904+3*terminal
    fixed = 7200+86400+4*generic+wide
    year = D(audit.YEAR_MS)/1000
    print("Primary, retry, generic, wide, setup and verification s", primary, retry, generic, wide, fixed)
    print("Full fee reserve before late windows, years", fees(0, 0)/year)
    print("Expected T4-years on empty input, optimistic full-test tariff",
          float(M*(tail(13, 1-FALSE, 7)-tail(13, FALSE, 7))*F("5.269")*332192594/audit.YEAR_MS))
    fits = []
    for k in range(1, 19):
        grants = pool.retry_limit(k)
        probability = 1-(-pool.ONE).exp()
        overrun = (-pool.bernstein(k, grants, probability)).exp()
        overload = max(pool.overload(k, grants, 2))+(318*k+grants)*probability**8
        assert max(overload, overrun) < pool.RISK
        total = fixed+primary*k+grants*retry
        if total < year:
            fits.append(k)
        if k in (1, 8, 9, 12, 14, 18):
            print("Cap, grants, retry and overload risks, years, spare s, per report s", k,
                  grants, *(round(x, 10) for x in (overrun, overload, total/year, year-total,
                                                 (year-total)/groups)))
    print("Largest short-list cap within year before reports", max(fits))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable input, arithmetic and replay checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    parser.add_argument("ranks", type=Path, nargs=2, help="Two published rank streams")
    args = parser.parse_args()
    with ctx.workprec(224), localcontext(prec=64):
        prices(args.live, args.ranks, 859)
        biggest = panels(args.live)
        transcripts(biggest)
