"""Contiguous 11M single-check and 10M triple-check T4 runs beyond 38,016 advances."""

from pathlib import Path
import re
from statistics import mean

from mersenne_direct_t4 import (
    EXPONENT, FIRST, INITIAL, PLANS, SPACING, _positive, _warmup, project_screen,
)
from mersenne_native_interleave import resident_driver, validate_warmups

REPORT_SHA256 = "54d8e25ade3fa71a24044c8c2e878b84d8e2cc5ed96fe16fac547f36ff67abdb"
CONFIGS = PLANS[1:]
# Equal counts, sums and sums of squares of the visit indices in each lead order.
LEADS = (0, 1, 1, 0, 1, 0, 0, 1)
VISIT = 6
GAPS = len(LEADS) * VISIT
END = INITIAL + FIRST + GAPS * SPACING
EARLIER = {
    "seed-30.bin": "4c75b248cd57c811b29276eaf6a27cd500b119e893b2c07ee9f6d1cb4bf047d9",
    "multiply-30.bin": "b0c6177a5344ae5bb5a7bb3f8d7c99713a3a452ac035ff3d52e36dc00e944287",
    "residue-6302.bin": "5de81a3e8500599eef108ab251fcb9bf6fdb44c4ce7542b17462faf8794ab835",
}
REGISTERS = (*EARLIER, f"residue-{END}.bin", f"acc0-{END}.bin")


def crossover_driver(source, direct, *, configs=CONFIGS, visit=VISIT, controls=""):
    # Reuse the short-run reference, warmup and verification arithmetic byte for byte.
    gaps = len(LEADS)*visit
    end = INITIAL + FIRST + gaps*SPACING
    prefix = direct[:direct.index("    void start(")]
    prefix = prefix.replace("gaps = 6;", f"gaps = {gaps};").replace("endStep == 6302", f"endStep == {end}")
    methods = direct[direct.index("    void direct("):direct.index("    static int run(")]
    body = Path(__file__).with_suffix(".hpp").read_text()
    body = body.replace("visitGaps = 6;", f"visitGaps = {visit};")
    body = body.replace("gaps == 48 && endStep == 49310", f"gaps == {gaps} && endStep == {end}")
    body = body.replace("@DIRECT_METHODS@", methods).replace("@LEADS@", ", ".join(map(str, LEADS)))
    if controls:
        # An exact corrected plan uses the same ordinary check as the control.
        prefix += controls
        body = body.replace("const unsigned count = index ? 4 : 1;", "const unsigned count = 1;")
        body = body.replace("if (index) {", "if constexpr (false) {")
        start = body.index("        CheckedBlock{*cards[1], true}.verifyRow")
        stop = body.index("        return 0;", start)
        body = body[:start] + """        for (unsigned i : {1u, 0u})
            CheckedBlock{*cards[i], i != 0}.verifyRow(i, 3, products[i], terminal[i]);
""" + body[stop:]
        marker = '        std::printf("CROSSOVER '
        body = body.replace(marker, "        CheckedBlock{*cards[1], true}.laneControls(1);\n"+marker)
    return resident_driver(source, settings=configs, driver=prefix + body)


def parse(log, *, exponent=EXPONENT, configs=CONFIGS, visit=VISIT, ordinary_only=False):
    gaps = len(LEADS)*visit
    end = INITIAL + FIRST + gaps*SPACING
    warm, marker, body = log.partition(f"CROSSOVER {exponent} {INITIAL} {FIRST} {SPACING} {gaps}\n")
    if not marker:
        raise ValueError("missing crossover run")
    ref, = [line.split() for line in warm.splitlines() if line.startswith("GMP ")]
    if ref[:-1] != ["GMP", str(exponent), "27", str(INITIAL)]:
        raise ValueError("wrong reference")
    _positive(float(ref[-1]))
    validate_warmups(warm, configs, check=_warmup)
    events = iter(s for s in body.splitlines() if s.startswith(
        ("FIRST ", "BLOCK ", "VISIT ", "END ", "ROW ", "PASS ", "CROSSOVER ", "WARM ", "PLAN ")))

    def expect(line):
        if next(events, None) != line:
            raise ValueError("missing " + line)

    def fields(prefix, count):
        record = next(events, "").split()
        if record[:-count] != prefix.split():
            raise ValueError("missing " + prefix)
        return record[-count:]

    def times(prefix, count):
        values = tuple(map(float, fields(prefix, count)))
        _positive(*values)
        return values

    starts, reads = [], []
    blocks, visits, checks = [[], []], [[], []], [[], []]
    for i in range(2):
        expect("PASS dense seed")
        starts.append(times(f"FIRST {i}", 3))
    for pair, lead in enumerate(LEADS):
        for i in (lead, 1-lead):
            for gap in range(pair*visit, (pair+1)*visit):
                main, update, *freq = fields(f"BLOCK {gap} {i}", 11)
                main, update = float(main), float(update)
                clocks = tuple(map(int, freq))
                _positive(main, *clocks)
                if gap + 1 < gaps:
                    _positive(update)
                elif update != 0:
                    raise ValueError("extra final update")
                blocks[i].append((main, update, *clocks))
            elapsed, = times(f"VISIT {pair} {i}", 1)
            if elapsed + .001 < sum(x[0] + x[1] for x in blocks[i][-visit:]):
                raise ValueError("visit shorter than its measured components")
            visits[i].append(elapsed)
    for i in range(2):
        if i:
            for name in ("residue", "residue", "acc0"):
                expect("PASS " + name)
        read, = times(f"END {i} {end}", 1)
        reads.append(read)
    order = ((1, 3), (0, 3)) if ordinary_only else ((1, 0), (0, 3), (1, 1), (1, 2))
    for i, row in order:
        expect("PASS direct identity" if row < 2 else "PASS ordinary identity")
        checks[i].append(times(f"ROW {i} {row}", 2))
    if next(events, None) is not None:
        raise ValueError("unexpected measurement")
    return starts, blocks, visits, reads, checks


def totals(data, i, *, projected=False, pairs=range(len(LEADS)), exponent=EXPONENT, visit=VISIT,
           skip_checkpoint=False):
    """Measured active time from initialization through verification, in milliseconds."""
    starts, blocks, visits, reads, checks = data
    load, initial, copy = starts[i]
    fixed = copy + reads[i] + sum(map(sum, checks[i]))
    if not projected:
        return load + initial + fixed + sum(visits[i])
    # Match the 128-step start and use the same number of gaps in every proof span.
    gaps, first = divmod((exponent+1023)//1024, SPACING)
    if first != FIRST or first+2*gaps > SPACING:
        raise ValueError("different start or verification geometry")
    chosen = [r for j in pairs for r in blocks[i][j*visit:(j+1)*visit]]
    updates = sum(x[1] for x in chosen)
    per_gap = (sum(visits[i][j] for j in pairs) - updates) / len(chosen)
    # The last update of the first visit also copies the diagnostic checkpoint.
    # Its whole duration has already been subtracted from per_gap.
    per_update = mean(r[1] for j in pairs for k, r in enumerate(blocks[i][j*visit:(j+1)*visit])
                      if r[1] and not (skip_checkpoint and j == 0 and k == visit-1))
    mean_first = exponent/1024 - gaps*SPACING
    return load + initial*mean_first/FIRST + fixed + per_gap*gaps + per_update*(gaps-1)


def verify_crossover(report):
    trial, = report["trials"]
    if trial["mode"] != "crossover" or trial["size"] != 11 or trial["guard"]:
        raise ValueError("incorrect comparison")
    hashes = report["direct_hashes"]
    if (set(hashes) != set(REGISTERS) or len(set(hashes.values())) != len(REGISTERS)
            or not all(re.fullmatch("[0-9a-f]{64}", x) for x in hashes.values())
            or any(hashes[name] != value for name, value in EARLIER.items())):
        raise ValueError("GMP or archived checkpoint mismatch")
    data = parse(trial["log"])
    print("PASS GMP, historical step 6302, full step 49310 and J0, all four checks")
    summarize(data)
    return data


def summarize(data, *, skip_checkpoint=False):
    """Compare the single and triple schedules on the original crossover geometry."""
    starts, blocks, visits, reads, checks = data
    for i in range(2):
        clocks = [h for x in blocks[i] for h in x[2:10]]
        print(f"plan {i} main {mean(x[0] for x in blocks[i])/SPACING:.6f} ms/step, "
              f"updates {mean(x[1] for x in blocks[i] if x[1]):.4f} ms, "
              f"clocks {min(clocks)}-{max(clocks)} MHz, mean {mean(clocks):.1f} MHz")
        print("active s for setup, visits, terminal, checking",
              *(f"{v/1000:.4f}" for v in (sum(starts[i]), sum(visits[i]), reads[i], sum(map(sum, checks[i])))))
    for projected in (False, True):
        a, b = (totals(data, i, projected=projected, skip_checkpoint=skip_checkpoint)/1000 for i in range(2))
        print("projected mean proof span" if projected else "measured active 49,280 steps",
              f"{a:.5f} vs {b:.5f} s, saving {1-b/a:.5%}, speedup {a/b:.6f}")
    for order in (0, 1):
        pairs = [j for j, lead in enumerate(LEADS) if lead == order]
        a, b = (sum(visits[i][j] for j in pairs) for i in range(2))
        print(f"plan {order} first, paired visits saving {1-b/a:.5%}")
    print("visit savings", *(f"{1-b/a:.4%}" for a,b in zip(*visits, strict=True)))
    half = len(LEADS) // 2
    for group in (range(half), range(half, len(LEADS))):
        a, b = (totals(data, i, projected=True, pairs=group, skip_checkpoint=skip_checkpoint) for i in range(2))
        print(f"projected span using pairs {group.start+1}-{group.stop}, saving {1-b/a:.5%}")
    ordinary, triple = (totals(data, i, projected=True, skip_checkpoint=skip_checkpoint) for i in range(2))
    project_screen(ordinary, triple, mean(row[0] for row in blocks[0])/SPACING)
