"""Audit the December T4 screen offline and reprice the fixed mixed search."""

from decimal import localcontext
from math import fsum, isfinite
from typing import NamedTuple

import gfn_depth_mix as mix
import gfn_t4
from gfn_bases import RAW, YEAR
from gfn_screen_host import BASES, CONTROLS, POWER
from gfn_screen_t4 import Trial
from mersenne_guarded_replay import RACE, digest
from structure import primes_through


ATTEMPT = "906811f3ad3b481a907ee25ed6aa7007"
REPORT = "d141be0b735af4c704cf3a2d3869ffeabdf3033130b73029db3bc3a8b92ae75c"
BLOCK = 8192
SHORT = 1 << 28
BANDS = range(62, 73)


class Window(NamedTuple):
    bits: int
    positions: int
    kept: int
    separate: float
    shared: float


def audit_row(start, control=0, root=None):
    mask = bytearray([1])*BLOCK
    for p in primes_through(BLOCK)[1:]:
        first = (-pow(2*POWER, -1, p)-start) % p
        mask[first::p] = bytes(1+(BLOCK-1-first)//p)
    checksum = 0
    hits = []
    for j, keep in enumerate(mask):
        if not keep:
            continue
        k = start+j
        q = 2*POWER*k+1
        x = pow(root if k == control else BASES[0] << 53, POWER, q)
        y = pow(BASES[1] << 53, POWER, q)
        if x == q-1:
            hits.append((k, BASES[0]))
        if y == q-1:
            hits.append((k, BASES[1]))
        checksum += (j+1)*(x+3*y+5*(x >> 64)+7*(y >> 64))
    assert hits == ([(control, BASES[0])] if control else [])
    return f"AUDIT {start} {control} {sum(mask)} {checksum % (1 << 64):016x}"


def check_report(report):
    lines = iter(report["trial"].splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5"
    windows = []
    for b in BANDS:
        low, high = 1 << (b-24), 1 << (b-23)
        for start in (low, high-BLOCK):
            assert next(lines) == audit_row(start)
        windows.extend([(b, low, SHORT), (b, high-SHORT, SHORT)])
    for _, k, generator, root, _ in CONTROLS:
        assert pow(generator, k, 2*POWER*k+1) == root
        assert next(lines) == audit_row(k-k%BLOCK, k, root)
    windows.append((67, 3 << 42, 32*SHORT))

    def seconds(label):
        key, value = next(lines).split()
        elapsed = float(value)
        assert key == label and isfinite(elapsed) and elapsed > 0
        return elapsed

    setup = seconds("SETUP")
    samples = []
    for b, start, count in windows:
        key, band, first, length, kept, separate, shared = next(lines).split()
        assert key == "WINDOW" and (int(band), int(first), int(length)) == (b, start, count)
        w = Window(b, count, int(kept), float(separate), float(shared))
        assert count//BLOCK <= w.kept <= count
        assert all(isfinite(t) and t > 0 for t in (w.separate, w.shared))
        samples.append(w)
    wall = seconds("WALL")
    assert setup+fsum(w.separate+w.shared for w in samples) <= wall <= report["trial_seconds"]
    assert next(lines) == "PASS SCREEN" and next(lines, None) is None
    return samples


def compare(windows):
    separate = fsum(w.separate for w in windows)
    shared = fsum(w.shared for w in windows)
    positions = sum(w.positions for w in windows)
    print("Windows, blocks, positions, kept, separate, shared, saved %",
          len(windows), positions//BLOCK, positions, sum(w.kept for w in windows),
          separate, shared, 100*(1-shared/separate))
    return shared <= .95*separate


def prices(windows, method):
    # Both arms time the same two bases. Include the cold first window.
    rates = {b: max(getattr(w, method)/(2*w.positions) for w in windows if w.bits <= b)
             for b in BANDS}
    print(method, "seconds per base-position, through 67 and globally", rates[67], max(rates.values()))
    return {61: 0., **{b: 1.25*rate*((1 << (b-23))-(1 << 38)) for b, rate in rates.items()}}


def study(stock, law, costs, chosen):
    offers = [mix.optimize(stock, b, law) for b in mix.DEPTHS]
    prior = min(offers, key=lambda o: o.bill())
    print(law, "prior depth, years", prior.bits, prior.bill())
    for method, extra in costs.items():
        for multiplier in (1, 2):
            def screen(bits):
                return 60+multiplier*extra[bits]

            def bill(offer):
                return offer.years+RAW*screen(offer.bits)/YEAR

            best = min(offers, key=bill)
            years = bill(best)
            assert years < min(o.lower+RAW*screen(o.bits)/YEAR for o in offers if o != best)
            score = float(mix.audit(stock, best, law, selected=False))
            assert score >= mix.FLOOR and abs(score-best.score) < 1e-12
            if method == chosen and multiplier == 1:
                mix.audit(stock, best, law)
                print("At prior depth", bill(prior), "new screening years", years-best.years)
            print(method, multiplier, "67 s, depth, s/raw, GFN, M, score, years, saved %, speedup",
                  screen(67), best.bits, screen(best.bits), best.gfn, best.mersenne,
                  score, years, 100*(1-years/prior.bill()), prior.bill()/years)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    runner = gfn_t4.supervisor(Trial)
    run = runner.latest(RACE/("cuda-"+Trial.name), ATTEMPT)
    assert digest(run/"report.json") == REPORT
    samples = check_report(gfn_t4.inspect_run(run, runner))
    short_ok = compare(samples[:-1])
    long_ok = compare(samples[-1:])
    chosen = "shared" if short_ok and long_ok else "separate"
    print("Selected", chosen)
    costs = {method: prices(samples, method) for method in ("separate", "shared")}
    with localcontext() as ctx:
        ctx.prec = 55
        stock = mix.Archive()
        for law in (mix.Law(), mix.Law(supply=.80, dispersion=200, rates=.99)):
            study(stock, law, costs, chosen)
