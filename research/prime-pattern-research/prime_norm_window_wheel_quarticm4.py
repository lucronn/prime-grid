"""Translate recorded warm square timings to a serial, one-M4-thread sensitivity."""

from decimal import Decimal as D, localcontext
from json import loads
from pathlib import Path
from statistics import mean

from prime_norm_window_wheel_quartictriple import (
    CACHE, END, KEY, calendar, fifo, m, q, reserve, verify,
)


REPORT = Path(__file__).with_name("prime_norm_window_wheel_quarticfull.md")


def measurements():
    result = []
    for line in REPORT.read_text().splitlines():
        if not line.startswith("| −") or " / " not in line:
            continue
        v, step, scale, lead, negative, positive, _ = map(str.strip, line.strip("|").split("|"))
        price = tuple(D(pair.split(" / ")[0]) for pair in (negative, positive))
        result.append((int(v.replace("−", "-")), step, price))
    assert len(result) == 10
    assert all([s for v, s, _ in result if v == row] == ["Setup", "1", "2", "3", "4"]
               for row in (-5, -235))
    return result


def samples(data, row=None):
    setup = [p for v, s, p in data if s == "Setup" and row in (None, v)]
    warm = [p for v, s, p in data if s != "Setup" and row in (None, v)]
    initial = tuple(map(mean, zip(*setup)))
    return initial, list(zip(*warm))


def years(seconds):
    return tuple(round(x/q.YEAR, 6) for x in seconds)


def replay():
    records = measurements()
    initial, warm = samples(records)
    typical = tuple(map(mean, warm))
    print("setup, seconds per warm square", initial, typical)
    print("difference from rounded source in microseconds",
          [(a-b)*10**6 for a, b in zip(typical, (D(".671312"), D(".632345")))])
    assert all(abs(a-b) <= D(".0000005")
               for a, b in zip(typical, (D(".671312"), D(".632345"))))
    raw, counts = next((raw, c) for mode, k, raw, c in loads(CACHE.read_text()) if (mode, k) == KEY)
    assert raw == 109970845 and sum(counts) == 15993105
    plan = reserve()
    score, shortage = verify(counts, plan)
    slots = sum(s for _, _, s, _ in plan)
    squares = sum((4*q.last(end-1)-1)*s for _, end, s, _ in plan)
    assert score > D(".5") and calendar(plan, .8)[4] == squares
    print("score, shortage, slots, squares", score, shortage, slots, squares)
    first = 4*q.START-1
    print("first exponent primary years", *years(a+(first-1)*b for a, b in zip(initial, typical)))
    once = D(2001)+D(raw)/1000+D(4**17)/4_000_000+75*86400+slots*D("1.080")
    ratio = D(m.WIDE*m.additions(m.WIDE))/(m.SHORT*m.additions(m.SHORT))
    assert ratio == D(33)/28
    proof = D("1.120")+ratio*(max(initial)+(4*END-2)*max(typical))
    print("base setup, proof years", *years((once, proof)))
    for ns in (.8, 1):
        end = 0
        sieve = 0
        for depth, stop, _, _ in plan:
            setup, scan = fifo.publication(depth, ns)
            sieve += setup+(stop-end)*scan
            if not end:
                print("first release years", ns, *years([sieve]))
            end = stop
        assert abs(sieve/q.YEAR-calendar(plan, ns)[1]) < D("1e-25")
        print("phase ns, serial screening years", ns, *years([sieve]))
        for row, reduce in ((None, mean), (-5, mean), (-235, mean), (None, min), (None, max)):
            starts, values = samples(records, row)
            primary = [a*slots+b*(squares-slots) for a, b in zip(starts, map(reduce, values))]
            tot = [z+sieve+once+proof for z in primary]
            print(row, reduce.__name__, "primary years, all years, saving %, speedup",
                  *years(primary), *years(tot), round(100*(1-tot[1]/tot[0]), 6),
                  round(tot[0]/tot[1], 7))
            if reduce == mean:
                assert tot[1] < tot[0]
            if row is None and reduce == mean:
                print("10x proof years", *years(z+9*proof for z in tot))
                print("increment from charging first calls, years",
                      *years((a-b)*slots for a, b in zip(starts, typical)))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        replay()
