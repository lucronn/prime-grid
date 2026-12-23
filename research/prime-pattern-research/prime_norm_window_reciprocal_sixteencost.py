"""Reconcile 16M and 18M costs and find equal-odds complete-square prices."""

from decimal import Decimal as D
from math import ceil

import prime_norm_window_reciprocal_early as early
import prime_norm_window_reciprocal_streamcount as old
from prime_norm_window_reciprocal_sixteenjitter import (
    CAP, FIELDS, GROUP, M, N, RISK, STEPS, threshold,
)
from prime_norm_window_reciprocal_sixteenpass import LIVE, N as PAD, FIELDS as ASCENDING


def layout():
    assert LIVE == N+1 and ASCENDING == tuple(sorted(FIELDS))
    assert N == 2*M and PAD == 2**24 and 2*N+1 < PAD
    groups = ceil(M/GROUP)
    raw = 1  # the signed top square
    for start in range(0, M, GROUP):
        width = min(M-start, GROUP)
        raw += sum(width+min(start, halo) for halo in (13, 5, 5, 13))
    raw += 2*(13+5)  # the boundary prepass
    assert raw == 4*M+36*groups+1
    # Fields, padding check, output row, and corrections crossing the launch.
    transforms = 3*(20*PAD+8*LIVE)
    padding = PAD-(2*N+1)
    edges = 2*23*32
    # One metadata word encodes both the predecessor nibble and its jitter.
    # First lower predecessor unused: include the last upper position there.
    packed = 2*groups*(GROUP//8+2)*4
    stream = transforms+12*(raw+padding)+8*LIVE+edges+packed+4
    assert stream == 1_485_134_884
    # Charge the untrimmed end-tap loops too.
    taps = 2*(M+2+3*groups)*9+12*9+27+144
    scratch = 12*2*(269+261)+16*267+24*2*259+68*4+256*8
    assert scratch == 31_744 and scratch <= 32_768
    print("groups per half, reads, padding, tap products, shared", groups, raw, padding, taps, scratch)
    print("transforms, threshold table, bytes, shifted digit visits", transforms, packed, stream, N+2*groups)
    for t in range(16):
        for s in (0, 1, 2**23, 2**24-1):
            metadata = t << 24 | s
            high = metadata >> 24
            low = metadata & 0xffffff
            assert (((128*high+63) << 24)+2*low+1) << 5 == threshold(t, s)
    # Count the same three-field transfer classes in the deployed 18M layout.
    old_reads = 4*old.M+38*ceil(old.M/253)-2
    old_base = 3*(20*old.PAD+8*old.N)+8*old.N
    control = old_base+old.EDGES+12*(old_reads+old.PAD-old.LIVE)+8*1_611_972
    assert control == 1_675_456_572
    old_centers = old.PAD//8
    old_unity = 2*(7*4608+8*4096)
    old_products = 3*(450_350_394-5*old_centers-old.N-old_unity)
    comparison = {
        "transforms": (old_products, 3*367_067_136),
        "with Garner": (old_products+5*old_reads, 3*367_067_136+5*raw),
        "add/sub": (3*(1_011_351_552-2*old_centers), 3*838_860_800),
        "buffer bytes": (control, stream),
        "with twiddles": (control+12*(251_904_000-2*old_centers-old_unity), stream+12*209_829_888),
        "free 18M halos, parity and edges": (old_base+12*old.PAD, stream),
    }
    for label, (before, after) in comparison.items():
        print(label, before, after, f"{1-after/before:.6%}")
    return control, stream


def prices(control, stream):
    assert CAP == early.CAP and STEPS == early.SQUARES
    stages = early.releases(early.PLANS[0], 8, early.direct.LAST)
    times, ratios = early.ten_schedule(stages)
    p = early.direct.GAMMA_EXP*stages[-1].log_b/(early.direct.HEIGHT*early.direct.LN2)
    # One second once for initialization, two seconds per candidate for handoff
    # and setup, charged to both GPU spacing and the CPU service upper dates.
    second = early.TICKS
    schedule = [t+second+2*early.PAUSE for t in times], ratios
    reserve = early.RESERVE+second
    debit = D(RISK.numerator)/RISK.denominator
    assert debit == D("1.25e-33")

    def evaluate(day, price, density=p):
        end = day*early.DAY-reserve
        slots = early.launches(schedule, end, STEPS*price+2*second, CAP)
        return early.ten_score(slots, density)-debit, slots[0]

    def fits(density):
        lo, hi = 1, 15*early.MS
        while hi-lo > 1:
            tick = (lo+hi)//2
            if evaluate(early.QUARTIC, tick, density)[0] >= early.GOAL:
                lo = tick
            else:
                hi = tick
        good, count = evaluate(early.QUARTIC, lo, density)
        bad = evaluate(early.QUARTIC, hi, density)[0]
        assert good >= early.GOAL > bad
        print("break-even ms, launches, scores, required logical GB/s",
              f"{lo/early.MS:.7f}", count, f"{good:.15f}", f"{bad:.15f}", f"{stream*10/lo:.4f}")

    def days(price):
        lo = (times[0]+reserve)//early.DAY
        hi = ceil((schedule[0][-1]+reserve+CAP*(STEPS*price+2*second))/early.DAY)
        while hi-lo > 1:
            day = (lo+hi)//2
            if evaluate(day, price)[0] >= early.GOAL:
                hi = day
            else:
                lo = day
        good, count = evaluate(hi, price)
        assert good >= early.GOAL > evaluate(lo, price)[0]
        return hi, count

    fits(p)
    fits(p*D(".95"))
    for rate in (225, 250, 320):
        ticks = [ceil(size*10/rate) for size in (control, stream)]
        (base, _), (elapsed, count) = map(days, ticks)
        print("GB/s, ms, days, years, launches, saving, ratio", rate,
              *(f"{t/early.MS:.7f}" for t in ticks), base, elapsed,
              f"{base/365.25:.2f}", f"{elapsed/365.25:.2f}", count,
              f"{1-elapsed/base:.5%}", f"{base/elapsed:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for the calendar checks")
    prices(*layout())
