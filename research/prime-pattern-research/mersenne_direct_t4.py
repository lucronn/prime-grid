"""Matched resident CUDA checks at p=389151821, with a fresh GMP reference."""

from itertools import pairwise, permutations
from math import floor, log
from pathlib import Path
import re
from statistics import mean

from mersenne_geometric_t4 import PLANS, _positive
from mersenne_native_checked import CANDIDATE
from mersenne_native_interleave import TRANSFORMS, resident_driver, validate_warmups
from mersenne_proof_power import proof_points, service

EXPONENT = 389_151_821
REPORT_SHA256 = "42116c98c33c9a07296a23de3578c1b60f3f316d3bd0dd30d9ee3c8b9cc57395"
INITIAL = 30
FIRST = 128
SPACING = 1024
CHUNK = 256
GAPS = 6
END = INITIAL + FIRST + GAPS * SPACING
REGISTERS = ("seed-30.bin", "multiply-30.bin", "residue-6302.bin",
             "acc0-6302.bin", "acc1-6302.bin", "acc2-6302.bin")
CHECKS = ((0, 1, 2), (1, 2, 0), (2, 0, 1), (0, 2, 1))


def schedule():
    # Within each of the four chunk positions, visit every permutation once.
    orders = list(permutations(range(len(PLANS))))
    for gap in range(GAPS):
        for part in range(SPACING // CHUNK):
            yield orders[(gap + part) % len(orders)]


def direct_driver(source, src, *, crossover=False, winograd=False, eleven=False, lane=False, hybrid=False):
    def matrix(rows):
        return ",\n            ".join("{" + ", ".join(map(str, row)) + "}" for row in rows)

    # The old constructed inputs assume p=39N-11. Retain just the GMP routines.
    header = src / "mersenne_native_alias.hpp"
    text = header.read_text()
    header.write_text(text[text.index("mpz_class asInteger("):])
    source = source[:source.index("    // Regression only.")] + source[source.index("    static int run("):]
    old = f"constexpr unsigned exponent = {CANDIDATE};"
    if source.count(old) != 1:
        raise ValueError("unexpected driver exponent")
    driver = Path(__file__).with_suffix(".hpp").read_text()
    if lane:
        from mersenne_lane_integrated import EXPONENT as TARGET, lane_driver
        return lane_driver(source.replace(old, f"constexpr unsigned exponent = {TARGET};"), src, driver)
    source = source.replace(old, f"constexpr unsigned exponent = {EXPONENT};")
    if hybrid:
        from mersenne_table_hybrid import hybrid_driver
        return hybrid_driver(source, driver)
    if crossover:
        from mersenne_crossover_t4 import crossover_driver
        return crossover_driver(source, driver)
    if winograd:
        from mersenne_winograd_t4 import winograd_driver
        return winograd_driver(source, src, driver, matrix)
    if eleven:
        from mersenne_eleven_t4 import eleven_driver
        return eleven_driver(source, src, driver, matrix)
    driver = driver.replace("@ORDER@", matrix(schedule())).replace("@CHECKS@", matrix(CHECKS))
    return resident_driver(source, settings=PLANS, driver=driver)


def _warmup(warm, size):
    if f"FFT: {size}M {TRANSFORMS[f'{size}x1024']} " not in warm:
        raise ValueError("unexpected transform")
    expected = ["seed residue", "seed product", "GMP step 27", "GMP step 30", "GMP unequal product"]
    if [s[5:] for s in warm.splitlines() if s.startswith("PASS ")] != expected:
        raise ValueError("incomplete GMP comparison")


def parse(log, *, plans=PLANS, orders=None, checks_order=CHECKS, chunk=CHUNK):
    warm, marker, body = log.partition(f"DIRECT {EXPONENT} {INITIAL} {FIRST} {SPACING}\n")
    if not marker:
        raise ValueError("missing benchmark header")
    reference, = [s.split() for s in warm.splitlines() if s.startswith("GMP ")]
    if reference[:-1] != ["GMP", str(EXPONENT), "27", str(INITIAL)]:
        raise ValueError("incorrect GMP reference")
    _positive(float(reference[-1]))
    validate_warmups(warm, plans, check=_warmup)
    events = iter(s for s in body.splitlines() if s.startswith(
        ("FIRST ", "BLOCK ", "END ", "ROW ", "PASS ", "DIRECT ", "WARM ", "PLAN ")))

    def expect(line):
        if next(events, None) != line:
            raise ValueError("missing " + line)

    def record(tag, *indices, count):
        fields = next(events, "").split()
        prefix = [tag, *map(str, indices)]
        if fields[:-count] != prefix:
            raise ValueError("incorrect record for " + " ".join(prefix))
        return fields[-count:]

    def durations(tag, *indices, count):
        times = tuple(map(float, record(tag, *indices, count=count)))
        _positive(*times)
        return times

    starts = []
    blocks = [[] for _ in plans]
    reads = []
    checks = [[] for _ in plans]
    for i in range(len(plans)):
        expect("PASS dense seed")
        starts.append(durations("FIRST", i, count=3))
    for r, order in enumerate(schedule() if orders is None else orders):
        materialized = (r + 1) * chunk
        update = materialized % SPACING == 0 and materialized < GAPS * SPACING
        for i in order:
            main, single, extra, *freqs = record("BLOCK", r, i, count=8)
            times = float(main), float(single), float(extra)
            clocks = tuple(map(int, freqs))
            _positive(times[0], *clocks)
            if update:
                _positive(*times[1:])
            elif times[1:] != (0, 0):
                raise ValueError("unexpected accumulator work")
            blocks[i].append((*times, *clocks))
    for i in range(len(plans)):
        if i:
            for name in ("residue", "acc0", "acc1", "acc2"):
                expect("PASS " + name)
        read, = durations("END", i, END, count=1)
        reads.append(read)
    for row, order in enumerate(checks_order):
        for i in order:
            expect("PASS direct identity" if row < 2 else "PASS ordinary identity")
            checks[i].append(durations("ROW", i, row, count=2))
    if next(events, None) is not None:
        raise ValueError("extra measurement")
    return starts, blocks, reads, checks


def price(data, i, *, full, rows=(0, 1, 2), selection=None, chunk=CHUNK):
    """Return active milliseconds. Use row 3 for the ordinary single-check control."""
    starts, blocks, reads, checks = data
    first, one, additional = starts[i]
    samples = blocks[i]
    triple = len(rows) == 3
    if full:
        points = [0] + proof_points(EXPONENT, 10)
        lengths = [y - x for x, y in pairwise(points)]
        gaps = (lengths[0] - 1) // SPACING
        if any((length - 1) // SPACING != gaps for length in lengths):
            raise ValueError("gap count varies by span")
        first *= (mean(lengths) - gaps * SPACING) / FIRST
    else:
        gaps = GAPS
    main = mean(x[0] for x in (samples if selection is None else samples[selection])) / chunk
    update = mean(x[1] + (x[2] if triple else 0) for x in samples if x[1])
    verify = sum(sum(checks[i][k]) for k in rows)
    return (first + one + (additional if triple else 0) + gaps * SPACING * main
            + (gaps - 1) * update + reads[i] + verify)


def sensitivity(data):
    """Use the same fixed comparison prices while varying the measured main rate."""
    starts, blocks, reads, checks = data
    single, triple = 1, 2
    base = price(data, single, full=True, rows=(3,))
    new = price(data, triple, full=True)
    for index, samples in enumerate(blocks):
        clocks = [c for row in samples for c in row[3:7]]
        print(f"plan {index}, mean SM {mean(clocks):.2f} MHz, mean updates ms",
              *(f"{mean(x[k] for x in samples if x[k]):.4f}" for k in (1, 2)))
    for parts in (2, 3, 6):
        size = len(blocks[0]) // parts
        savings = []
        for j in range(parts):
            window = slice(size*j, size*(j+1))
            old = price(data, single, full=True, rows=(3,), selection=window)
            alternative = price(data, triple, full=True, selection=window)
            savings.append(1 - alternative/old)
        print("triple 10M vs ordinary separate 11M by main timing subset",
              *(f"{value:.4%}" for value in savings))

    rates = [mean(x[0] for x in rows) / CHUNK for rows in blocks]
    update = (mean(x[1] + x[2] for x in blocks[triple] if x[1])
              - mean(x[1] for x in blocks[single] if x[1]))
    fixed = (sum(starts[triple]) - sum(starts[single][:2]) + reads[triple] - reads[single]
             + sum(map(sum, checks[triple][:3])) - sum(checks[single][3]) - update)
    advantage = SPACING * (rates[single] - rates[triple]) - update
    if advantage > 0:
        gaps = max(1, floor(fixed / advantage) + 1)
        print(f"break-even model {fixed:.4f} ms fixed, {advantage:.4f} ms saved/gap, "
              f"first cheaper span at {gaps} gaps ({FIRST + gaps*SPACING} steps)")

    project_screen(base, new, rates[single])


def project_screen(base, new, ordinary_ms):
    """Convert paired span costs in ms into a clean negative screen with proof and replay."""
    # The previous Colab GCD price is only a proxy for this new operand.
    unit = 196.405363191
    ordinary = base * 1024 / 1000
    guarded = new * 1024 / 1000 + unit
    if ordinary > guarded:
        threshold = (EXPONENT / 1024) / log(ordinary / guarded)
        print(f"break-even mean main steps per full-span retry {threshold:.0f}")
    points = proof_points(EXPONENT, 10)
    odd = 10 - ((EXPONENT - 1) % 1024).bit_count()
    # Set main price to zero to use only the shared proof and replay terms.
    proof, replay = service(10, (points[0], 1013, odd), 0, ordinary_ms/1000, .7898870833)
    replay += (unit - 180)*11
    print(f"proof seconds {proof:.3f}, independent seconds {replay:.3f}")
    for name, common in (("native", proof), ("serial", proof + replay)):
        old, new = (ordinary + common) / 86400, (guarded + common) / 86400
        print(f"projected {name} days {old:.4f} vs {new:.4f}, saving {1-new/old:.4%}")


def verify_direct(report):
    trial, = report["trials"]
    if trial["mode"] != "direct" or trial["guard"] or trial["size"] != 11:
        raise ValueError("wrong comparison")
    digests = report["direct_hashes"]
    if (set(digests) != set(REGISTERS) or len(set(digests.values())) != len(REGISTERS)
            or not all(re.fullmatch("[0-9a-f]{64}", s) for s in digests.values())):
        raise ValueError("invalid canonical register digests")
    data = parse(trial["log"])
    print("PASS GMP reference and product on all three plans, full terminal, all three "
          "accumulators, six direct and six ordinary comparisons")
    for i, samples in enumerate(data[1]):
        step = mean(x[0] for x in samples) / CHUNK
        clocks = [c for x in samples for c in x[3:7]]
        print(f"plan {i}, main ms {step:.6f}, SM MHz {min(clocks)}-{max(clocks)}")
    for full in (False, True):
        for label, rows in (("ordinary", (3,)), ("direct", (0,)), ("triple", (0, 1, 2))):
            values = [price(data, i, full=full, rows=rows) / 1000 for i in range(len(PLANS))]
            print("projected" if full else "short", label, "seconds", *(f"{x:.4f}" for x in values),
                  f"layout saving {1-values[1]/values[0]:.4%}, 10M vs separate 11M "
                  f"{1-values[2]/values[1]:.4%}")
        print("triple 10M vs ordinary separate 11M",
              f"{1-price(data, 2, full=full)/price(data, 1, full=full, rows=(3,)):.4%}")
    sensitivity(data)
    return data
