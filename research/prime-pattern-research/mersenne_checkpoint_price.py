"""Offline cost sensitivity for adding an independent audit to the T4 crossover trial."""

import json
from bisect import bisect_right
from math import gcd
from statistics import mean

import mersenne_direct_t4 as direct
from mersenne_checkpoint_audit import BENCHMARK, BITS, ROWS, gaps, gate_exponent
from mersenne_crossover_t4 import EXPONENT, REPORT_SHA256, SPACING, VISIT, parse, totals
from mersenne_direct_checks import costs
from mersenne_folded_correction import N, window_candidates
from mersenne_guarded_replay import RACE, digest
from mersenne_lane_correction import Q, SLACK, peak
from mersenne_proof_power import DAY, service
from mersenne_table_carry import LIMIT, fits

UNIT_SECONDS = 196.405363191


def crt_safe(n, p):
    return peak(n, p, 0) <= LIMIT


def coverage():
    # The 11M cutoff falls within width 34. Check the earlier width transitions.
    n = 11 << 20
    lo, hi = 34*n, 35*n
    assert crt_safe(n, lo) and not crt_safe(n, hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if crt_safe(n, mid):
            lo = mid
        else:
            hi = mid
    assert lo == 394_733_696
    # Check the scale-one carry invariant at the minimum supported width.
    half = 1 << 30
    assert (12 << 20)*(half+SLACK)**2 < (SLACK-6)*half**2
    selected = window_candidates()
    split = bisect_right(selected, lo)
    for m, band in ((11, selected[:split]), (12, selected[split:])):
        size = m << 20
        assert all(gcd(p, size) == 1 and p//size >= 31 for p in band)
        # The peak is monotone within each fixed floor width.
        for width in range(band[0]//size, band[-1]//size+1):
            assert crt_safe(size, min(band[-1], (width+1)*size-1))
        print(m, "M verifier", len(band), "steps", sum(band),
              "end", band[-1], "bound/Q", peak(size, band[-1], 0)/Q)
    print("maximum combined miss probability", len(selected)/2**(BITS*ROWS))


def counts(lengths, gate):
    """Upper operation counts for the shared per-point powers in compare()."""
    low = min(lengths)
    # Positive 1..2^BITS has maximum bit length BITS+1 and popcount BITS.
    squares = ROWS*low + sum(BITS+length-low for length in lengths) + BITS
    products = 2*len(lengths)*ROWS*BITS
    # Binary powering of both sides of the terminal comparison.
    return squares+2*(gate.bit_length()-1), products+2*(gate.bit_count()-1)


def profiles():
    """Return matched stock and fast span prices in ms and stock square in s."""
    report = RACE/"cuda-389151821-crossover"/"report.json"
    assert digest(report) == REPORT_SHA256 and EXPONENT == BENCHMARK
    data = parse(json.loads(report.read_bytes())["trials"][0]["log"])
    for group in (range(8), range(4), range(4, 8), (0, 3, 5, 6), (1, 2, 4, 7)):
        stock, fast = (totals(data, i, projected=True, pairs=group) for i in (0, 1))
        selected = [block for j in group for block in data[1][0][VISIT*j:VISIT*(j+1)]]
        step = mean(row[0] for row in selected)/(1000*SPACING)
        yield "long" if len(group) == 8 else str(tuple(group)), stock, fast, step

    report = RACE/"cuda-389151821-direct"/"report.json"
    assert digest(report) == direct.REPORT_SHA256
    data = direct.parse(json.loads(report.read_bytes())["trials"][0]["log"])
    sections = [("short", slice(None))]
    sections.extend((f"third {i+1}", slice(8*i, 8*i+8)) for i in range(3))
    for name, subset in sections:
        stock = direct.price(data, 1, full=True, rows=(3,), selection=subset)
        fast = direct.price(data, 2, full=True, selection=subset)
        step = mean(row[0] for row in data[1][1][subset])/(1000*direct.CHUNK)
        yield name, stock, fast, step


def trial():
    lengths = gaps(BENCHMARK, 10)
    gate = gate_exponent(BENCHMARK)
    squares, products = counts(lengths, gate)
    print("gate, squares, products", gate, squares, products)
    print("extra pass bytes", len(lengths)*(4+4*((BENCHMARK+31)//32)))
    assert crt_safe(11 << 20, BENCHMARK)
    assert gate == 2097150 and max(lengths)-min(lengths) == 7
    assert fits(N, BENCHMARK, 8)
    extra_squares, extra_products = map(sum, zip(*(costs(span, SPACING) for span in lengths)))
    print("extra checks", extra_squares, extra_products)
    # One additional table pass per primary or checking square and two per
    # unequal product, plus headroom for materialization and restarts.
    passes = 1.05*BENCHMARK
    assert BENCHMARK+extra_squares+2*extra_products < passes
    # Main powers materialize once per block. Price every checking square
    # as a fresh entrance, even when several can run together. Each product
    # reads both inputs. The redo group reads the high plane for two lines.
    starts = sum((length-1)//SPACING + 1 for length in lengths)
    entrances = starts + extra_squares + 2*extra_products
    fused = sum(lengths) - starts
    assert sum(lengths) == BENCHMARK
    print("native fused passes and charged entrances", fused, entrances)
    for name, old, new, step in profiles():
        stock = len(lengths)*old/1000
        fast = len(lengths)*new/1000+UNIT_SECONDS
        odd = 10-((BENCHMARK-1) % 1024).bit_count()
        proof, replay = service(10, (lengths[0], 1013, odd), 0, step, .7898870833)
        replay += (UNIT_SECONDS-180)*11
        base = stock+proof+replay
        for multiplier in ((1, 2, 5, 10) if name in ("long", "short") else (1,)):
            # Two stock square prices per product. One additional second per
            # point read, plus five seconds for gate construction and setup.
            extra = multiplier*step*(squares+2*products) + len(lengths)+5
            audited = fast+proof+replay+extra
            print(name, f"rate factor {multiplier} audit s {extra:.2f} "
                  f"stock days {base/DAY:.5f} audited days {audited/DAY:.5f} "
                  f"saved {1-audited/base:.5%} throughput {base/audited:.5f} "
                  f"main saving {1-(fast+extra)/stock:.5%}")
            if name in ("long", "short") and multiplier == 1:
                for fallback in (0, .01, .05, .07):
                    total = audited+fallback*base
                    print("full rerun rate", fallback, f"serial days {total/DAY:.5f} "
                          f"saved {1-total/base:.5%}")
                table = audited + passes*N/320e9
                print("other recoding budget us", (base-table)*1e6/passes)
                for us in (0, 100, 300, 500):
                    recoded = table+passes*us/1e6
                    print("table plus us", us, f"days {recoded/DAY:.5f} "
                          f"saved {1-recoded/base:.5%} ratio {base/recoded:.5f}")
                # 1.5 table bytes plus 4 predecessor bytes per digit, or 8
                # with a cold strided read. The last row also allows repeat
                # packet loads and alignment waste. Keep the same µs unit.
                for entry_bytes in (5.5, 9.5, 16):
                    traffic = fused*(N + 2048) + entrances*entry_bytes*N
                    native = audited + traffic/320e9
                    print(name, "entrance bytes/digit", entry_bytes,
                          f"traffic ratio {traffic/(N*BENCHMARK):.6f} days {native/DAY:.5f}",
                          f"saved {1-native/base:.5%} ratio {base/native:.5f}",
                          f"break-even us {(base-native)*1e6/passes:.3f}",
                          f"saved at 300 us {1-(native+passes*.000300)/base:.5%}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("receipt replay requires assertions")
    coverage()
    trial()
