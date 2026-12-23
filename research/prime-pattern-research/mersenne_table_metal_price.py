"""Offline M4 sensitivity for one clean negative at p=389151821, including replay."""

from argparse import ArgumentParser
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from statistics import mean

from mersenne_checkpoint_audit import BENCHMARK, ROWS, gaps
from mersenne_checkpoint_price import UNIT_SECONDS, counts, crt_safe
from mersenne_crossover_t4 import LEADS, SPACING
from mersenne_direct_checks import costs, plan
from mersenne_proof_power import DAY, service
from mersenne_table_carry import N, fits


# Visit order from the step-30 pilot. Each row gives two squares, eight
# squares and one unequal product, all in milliseconds, including queue drain.
PILOT = (
    (8, ((51.134875, 208.453875, 52.338375), (52.037458, 206.739166, 40.769209))),
    (10, ((52.756875, 204.763708, 48.597958), (54.592667, 212.683667, 57.581959))),
    (11, ((60.193625, 230.003834, 57.059167), (59.711584, 223.424167, 52.143333))),
    (11, ((54.832541, 236.266542, 50.605125), (60.970083, 224.825250, 55.178917))),
    (10, ((54.351875, 204.032667, 54.553375), (56.479083, 208.333875, 44.630417))),
    (8, ((50.490375, 219.812958, 41.694375), (50.034792, 208.515209, 46.183750))),
)
POWER = 10
# Verified by mersenne_checkpoint_price.trial at this exponent.
GATE = 2_097_150


@dataclass(frozen=True)
class Work:
    squares: int
    chains: int
    products: int
    singles: int


@dataclass(frozen=True)
class Rates:
    middle: float
    entry_exit: float
    product: float

    def seconds(self, work):
        # E + (n-2)M + X for each positive-length chain. For a single
        # square this extrapolates E + X - M. Also price E + X below.
        ms = ((work.squares - 2*work.chains)*self.middle
              + work.chains*self.entry_exit + work.products*self.product)
        return ms/1000


def rates(records=None, pairs=range(len(LEADS))):
    """Optionally substitute steady_records(log, (8, 10)) for pilot square timings."""
    if records is not None:
        expected = {(j, size) for j in range(len(LEADS)) for size in (8, 10)}
        if records.keys() != expected or any(
                len(row) != 3 or not all(isfinite(t) and t > 0 for t in row)
                for row in records.values()):
            raise ValueError("expected all paired entry, twelve-square and exit times")
    result = {}
    for size in (8, 10, 11):
        rows = [row for plan_size, visit in PILOT if plan_size == size for row in visit]
        two, eight, product = map(mean, zip(*rows))
        middle = (eight-two)/6
        if records is not None and size != 11:
            entry, run, exit_time = map(mean, zip(*(records[j, size] for j in pairs)))
            middle = run/12
            two = entry + exit_time
        if not 0 < middle < two:
            raise ValueError("nonpositive middle or inferred one-square cost")
        result[size] = Rates(middle, two, product)
    return result


def schedule(lengths, triple):
    """Count the materializing calls in the direct driver on the power-10 schedule."""
    squares = sum(lengths)
    chains = products = singles = 0
    for length in lengths:
        blocks, rem = divmod(length-1, SPACING)
        first = rem+1
        assert blocks == 371 and 121 <= first <= 128
        chains += blocks+1
        updates = blocks-1
        if not triple:
            # J0 updates then two products and two pieces of the right power.
            squares += SPACING
            products += updates+2
            chains += 2
            continue

        extra, multiplies = costs(length, SPACING)
        squares += extra
        products += multiplies
        # J1 and J2 updates use one and two squares. Final row 2 uses
        # two on the left and two positive chains on the right.
        chains += 2*updates+3
        singles += updates
        for k in (0, 1):
            shift = first + k*blocks
            width, _, mul = plan(SPACING, k, shift)
            assert width == (341 if k else 512) and shift < SPACING-width
            assert 1 < (shift-k) % width < width-1
            # Each product closes a positive chain. The first doubling
            # uses one square, as does each set bit below the top. The
            # seed split adds no singleton. The final k squares stand alone.
            chains += mul+k
            singles += width.bit_count()+k
    return Work(squares, chains, products, singles)


def verification(lengths, stock):
    """Seconds for common proof, independent replay and the separate 11M audit."""
    assert BENCHMARK == 389_151_821 and crt_safe(11 << 20, BENCHMARK)
    assert fits(N, BENCHMARK, 8)
    odd = POWER - ((BENCHMARK-1) % (1 << POWER)).bit_count()
    geometry = lengths[0], len(lengths)-1-POWER, odd
    # Same proof, CPU replay and per-unit proxy as mersenne_checkpoint_price.
    proof, replay = service(POWER, geometry, 0, stock.middle/1000, .7898870833)
    replay += (UNIT_SECONDS-180)*(POWER+1)
    squares, products = counts(lengths, GATE)
    # Each row ends with one long power. Materialize all point and gate
    # squarings separately, and use pilot 11M products for both sides.
    singles = squares - ROWS*min(lengths)
    audit = Work(squares, ROWS+singles, products, singles)
    return proof, replay, stock.seconds(audit) + len(lengths) + 5


def paired_summary(records):
    """Compare totals with and without the two queue boundaries."""
    for name, elapsed in (("interior", lambda row: row[1]), ("full chain", sum)):
        stock, table = ([elapsed(records[j, size]) for j in range(len(LEADS))]
                        for size in (8, 10))
        wins = sum(y < x for x, y in zip(stock, table))
        omitted = [1 - (sum(table)-y)/(sum(stock)-x) for x, y in zip(stock, table)]
        print(f"{name} {sum(stock):.6f} vs {sum(table):.6f} ms, "
              f"saved {1-sum(table)/sum(stock):.5%}, wins {wins}/{len(stock)}, "
              f"omit one pair {min(omitted):.5%} to {max(omitted):.5%}")


def report(records=None):
    lengths = gaps(BENCHMARK, POWER)
    ordinary = schedule(lengths, False)
    triple = schedule(lengths, True)
    assert ordinary == Work(390_200_397, 382_976, 380_928, 0)
    assert triple == Work(393_434_189, 1_169_408, 1_165_312, 386_048)
    prices = rates(records)
    proof, replay, audit = verification(lengths, prices[11])
    common = proof + replay
    reference = prices[11].seconds(ordinary) + common
    print("ordinary", ordinary, "triple", triple)
    print(f"11M proof {proof:.3f} s, independent replay {replay:.3f} s, "
          f"external audit {audit:.3f} s, triple unit check {UNIT_SECONDS:.3f} s")
    for size, rate in prices.items():
        print(f"{size}M ms middle {rate.middle:.6f}, entry+exit {rate.entry_exit:.6f}, "
              f"one {rate.entry_exit-rate.middle:.6f}, product {rate.product:.6f}")
    print(f"11M ordinary pilot {reference/DAY:.5f} days")

    windows = [("pilot", range(len(LEADS)))]
    if records is not None:
        paired_summary(records)
        windows = [("all", range(8)), ("first", range(4)), ("last", range(4, 8)),
                   ("8M leads", (0, 3, 5, 6)), ("10M leads", (1, 2, 4, 7))]
    for label, indices in windows:
        prices = rates(records, indices)
        stock, table = prices[8], prices[10]
        base = stock.seconds(ordinary) + common
        print(f"{label} 8M ordinary {base/DAY:.5f} days, "
              f"10M middle saving {1-table.middle/stock.middle:.5%}")
        for name, work, gcd_seconds in (("triple", triple, UNIT_SECONDS), ("ordinary", ordinary, 0)):
            total = table.seconds(work) + common + audit + gcd_seconds
            margin = base-total
            print(f"  10M {name}+audit {total/DAY:.5f} days, "
                  f"saved {margin/base:.5%}, speedup {base/total:.6f}")
            if label in ("pilot", "all"):
                # Full additional 11M run after already paying all attempted costs.
                required = table.middle + margin*1000/(work.squares-2*work.chains)
                print(f"    break-even middle {required:.6f} ms, "
                      f"extra time budget {margin*1e6/BENCHMARK:.3f} us/step, "
                      f"11M rerun budget {margin/reference:.5%}")
                for risk in (.01, .05):
                    print(f"    {risk:.0%} full 11M rerun, saved {(margin-risk*reference)/base:.5%}")
                if work.singles:
                    print("    singles at two-square price, saved "
                          f"{(margin-work.singles*table.middle/1000)/base:.5%}")
        if records is None:
            # Challenge the pilot slope by amortizing the observed eight-square
            # chain over every square. Keep the 11M verification prices fixed.
            def flat_seconds(rate, work):
                average = (rate.entry_exit + 6*rate.middle)/8
                return (work.squares*average + work.products*rate.product)/1000

            flat_base = flat_seconds(stock, ordinary) + common
            for name, work, gcd_seconds in (("triple", triple, UNIT_SECONDS), ("ordinary", ordinary, 0)):
                total = flat_seconds(table, work) + common + audit + gcd_seconds
                print(f"pilot eight-square average, {name}+audit saved {1-total/flat_base:.5%}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("pricing checks require assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--steady-log", type=Path, help="complete worker log with GMP checks")
    args = parser.parse_args()
    if args.steady_log:
        from mersenne_table_metal import steady_records
        report(steady_records(args.steady_log.read_text(), (8, 10)))
    else:
        report()
