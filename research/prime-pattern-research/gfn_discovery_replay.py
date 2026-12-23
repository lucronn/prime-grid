"""Reconstruct the two direct checks and compare the bounded full-width trial."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import localcontext
from pathlib import Path
import re

import gfn_coded_replay as coded
from gfn_discovery_t4 import Trial
from gfn_t4 import inspect_run, supervisor
from mersenne_guarded_replay import RACE


def mask(seed, chunks, changes, modulus):
    samples = []
    x = seed
    for i, word in enumerate(chunks):
        dispatched = word+changes[i]
        assert 0 <= dispatched < 1 << coded.BLOCK
        x = pow(x,1 << coded.BLOCK,modulus)*pow(3,dispatched,modulus) % modulus
        samples.append(x)
    failed = 0
    for k in (0,1):
        acc = 1
        correction = 0
        for j, word in enumerate(chunks):
            correction = (correction << k)+word
            if j < len(chunks)-1:
                acc = pow(acc,1 << k,modulus)*samples[j] % modulus
        rhs = coded.joint(acc,seed,k,coded.BLOCK+k*coded.INTERIORS,
                          coded.BLOCK,correction,modulus,True)
        failed |= int(x != rhs) << k
    return failed, x


def controls(source, schedule):
    # Original reader checks all words against GMP, FLINT and the direct caches.
    with redirect_stdout(None):
        coded.inputs(source,schedule)
    words = list(map(int,re.findall(r"\d+",schedule.split("coded_words[] = {")[1].split("}")[0])))
    assert len(words) == 20
    faults = ((0,0,0,0,-2), (0,0,0,2,-2), (0,0,1,-3,2))
    assert words[4]^2 == words[4]-2 and words[3]^2 == words[3]+2
    for p in coded.MODULI:
        seed = pow(3,coded.prefix() >> 384,p)
        totals = [[],[]]
        for batch in range(4):
            chunks = words[5*batch:5*batch+5]
            end, corrections = coded.check_interval(p,seed,chunks)
            assert mask(seed,chunks,[0]*5,p) == (0,end)
            if batch == 0:
                for changes, expected in zip(faults,(3,2,0),strict=True):
                    failed, wrong = mask(seed,chunks,changes,p)
                    assert failed == expected and wrong != end
                    print("Modulus, injected changes, mask, endpoint",p,changes,failed,wrong)
            totals[0].append(coded.price(corrections,True))
            totals[1].append(coded.price(corrections,False,direct_pair=True))
            seed = end
        print("Modulus, terminal",p,seed)
    for label, arm in zip(("seven","two"),totals,strict=True):
        print(label,"squares, products, predicted seconds",*(sum(col) for col in zip(*arm)))


def compare_long_schedules():
    """Keep the partial-band quota and all common fees, swapping only checks and recovery."""
    import gfn_discovery as direct
    import gfn_partial_band as band

    pool = band.pool
    trim = band.trim
    with redirect_stdout(None):
        prices = pool.receipts()
        separate, single, pair = pool.schedules(prices.fast)
        initial, _, _, worst = direct.checks(126)
    rows = pool.Checks("Direct", pool.upward(initial), pool.upward(worst))
    generic = (prices.fixed-3600-100*band.YEAR-41*3_045_904)/82
    direct_cost, direct_retry = prices.split(rows)
    index = 157
    screen_credit = trim.credit()*band.DROPPED+band.slope()*(band.GRID-index)/band.GRID
    for law in band.LAWS:
        jobs, previous, score = band.rectangle.quota(
            band.depth(index), law, band.LIVE, extra_debit=pool.LOOKUP_RISK)
        assert previous < band.FLOOR <= score and band.pressure(jobs) < pool.RISK
        _, _, bill = trim.budget(prices, law)
        years = bill(jobs, trim.SLOTS)-screen_credit
        direct_recovery = band.attempts(jobs)*direct_retry+2*trim.SLOTS*generic
        print("Jobs, score, two direct years", jobs, float(score), float(years))
        limit = pool.retry_limit(jobs)
        assert max(pool.overload(jobs, limit, 5)) < pool.RISK
        for other in (separate, single, pair):
            slot, retry = prices.split(other)
            saved = (jobs*(slot-direct_cost)+limit*retry-direct_recovery)/band.YEAR
            total = years+saved
            print(other.name, "years, direct saving %, speedup",
                  float(total), float(100*saved/total), float(total/years))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("attempt",nargs="?")
    parser.add_argument("--compare-cut", action="store_true",
                        help="also reprice long schedules at the fixed 157/256 final band")
    args = parser.parse_args()
    attempt = args.attempt
    if attempt:
        runner = supervisor(Trial)
        folder = runner.latest(RACE/("cuda-"+Trial.name),attempt)
        report = inspect_run(folder,runner)
        controls((folder/"source/gfn_live.cu").read_text(),
                 (folder/"source/quartet_schedule.h").read_text())
        coded.timings(report,discovery=True)
    else:
        controls(Path(__file__).with_name("gfn_live.cu").read_text(),coded.extended_schedule())
    if args.compare_cut:
        with localcontext() as context:
            context.prec = 55
            compare_long_schedules()
