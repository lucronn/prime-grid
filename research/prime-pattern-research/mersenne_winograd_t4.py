"""A paired T4 replay of the two 61-bit middle kernels at the same transform size."""

import json
from pathlib import Path
import re
from statistics import mean, median

from mersenne_direct_t4 import CHUNK, GAPS, PLANS, SPACING, REGISTERS, parse, price
from mersenne_direct_t4 import REPORT_SHA256 as REFERENCE_SHA256
from mersenne_guarded_replay import RACE, digest
from mersenne_native_build import _change
from mersenne_native_interleave import resident_driver
from mersenne_winograd import patch

REPORT_SHA256 = "0ccafc3fe22fecb1cc2a088ad6ced25a5da2e63fa48e627a20724f22bc937c8e"
CONFIGS = (PLANS[2], PLANS[2])
# Each eight-pair group balances order through quadratic drift in pair number.
LEADS = (0, 1, 1, 0, 1, 0, 0, 1) * 3
ORDERS = tuple((lead, 1-lead) for lead in LEADS)
CHECKS = ORDERS[:4]
REPEATS = 64


def stage_kernels(src):
    fft = src / "cl/fft5.cl"
    fft.write_text(patch(fft.read_text(), paired=True))
    middle_switch(src, "WINOGRAD5")


def middle_switch(src, toggle):
    """Set the per-plan flag for just the two 61-bit kernels and record their PTX."""
    gpu = src / "Gpu.cpp"
    # Keep the switch in the per-plan Args but out of the common cache key.
    insert = "  config.insert(args.flags.begin(), args.flags.end());"
    _change(gpu, insert, insert + f'\n  config.erase("{toggle}");')
    for direction in ("IN", "OUT"):
        flags = f"kernelDefines(K61) + numRegisters(MID{direction}61)"
        _change(gpu, flags, flags + f' + toDefine("{toggle}", args.value("{toggle}", 0))')

    # Report the compiler input switch and the actual PTX, before register limits.
    marker = "  // Cache the program before any register limit is applied to it"
    _change(src / "KernelCompiler.cpp", marker, r"""
  const string toggle = "-D@TOGGLE@=";
  if (auto pos = compileArgs.find(toggle); pos != string::npos) {
    string ptx = getBinary(program.get());
    if (auto end = ptx.find("\n// PRPLL-CUBIN\n"); end != string::npos) ptx.resize(end);
    if (ptx.empty()) throw std::runtime_error("missing PTX");
    std::printf("PTX %c %s %zu %016llx\n", compileArgs.at(pos + toggle.size()),
                kernelName.c_str(), ptx.size(), (unsigned long long) SHA3::hash(ptx)[0]);
  }
""".replace("@TOGGLE@", toggle) + marker)


def winograd_driver(source, src, driver, matrix):
    stage_kernels(src)
    if len(ORDERS)*CHUNK != GAPS*SPACING or CONFIGS[0] != (10, 0, 2, 1):
        raise ValueError("changed direct replay geometry")
    trial = driver.replace("@ORDER@", matrix(ORDERS)).replace("@CHECKS@", matrix(CHECKS))
    extra = Path(__file__).with_suffix(".hpp").read_text().replace("@REPEATS@", str(REPEATS))
    point = trial.index("    static int run(")
    trial = trial[:point] + extra + trial[point:]
    trial = trial.replace("prepare(plans[i], shared)", "prepare(plans[i], shared, i)")
    point = trial.rindex("        return 0;")
    trial = trial[:point] + "        isolated(cards, clocks, order);\n" + trial[point:]
    return variant_driver(source, trial, CONFIGS, 'flags.emplace_back("WINOGRAD5", std::to_string(variant));')


def variant_driver(source, trial, configs, flags):
    text = resident_driver(source, settings=configs, driver=trial)
    signature = "prepare(const Plan& plan, GpuCommon shared)"
    anchor = "        auto card = Gpu::make(exponent, shared, fft, flags);"
    if text.count(signature) != 1 or text.count(anchor) != 1:
        raise ValueError("unexpected resident driver")
    text = text.replace(signature, "prepare(const Plan& plan, GpuCommon shared, unsigned variant)")
    return text.replace(anchor, "        " + flags + "\n" + anchor)


def images(log):
    for index, warm in enumerate(log.split("WARM ")[1:]):
        for line in warm.splitlines():
            if line.startswith("PTX ") and line.split()[1] != str(index):
                raise ValueError("wrong compiled variant")
    rows = [row.split() for row in log.splitlines() if row.startswith("PTX ")]
    if len(rows) != 4:
        raise ValueError("missing PTX records")
    for name in ("fftMiddleInGF61", "fftMiddleOutGF61"):
        pair = [(flag, int(size), code) for _, flag, kernel, size, code in rows if kernel == name]
        if [flag for flag, size, code in pair] != ["0", "1"]:
            raise ValueError("missing device variants for " + name)
        if (len({code for _, _, code in pair}) != 2 or
                any(size < 1024 or not re.fullmatch("[0-9a-f]{16}", code) for _, size, code in pair)):
            raise ValueError("PTX comparison failed for " + name)
    kernels = [row.split() for row in log.splitlines() if row.startswith("KERNEL ")]
    for _, _, name, *resources in kernels[:9]:
        alternate, = [row[3:] for row in kernels[9:] if row[2] == name]
        if name in ("in61", "out61"):
            print(name, "registers local shared threads", *resources, "vs", *alternate)
        elif resources != alternate:
            raise ValueError("unrelated kernel resource change for " + name)


def isolated(log):
    events = iter(line.split() for line in log.splitlines() if line.startswith("ISOLATED "))
    for direction in (0, 1):
        costs = [[], []]
        clocks = [[], []]
        for j, order in enumerate(ORDERS):
            for i in order:
                row = next(events, [])
                if len(row) != 9 or row[1:5] != list(map(str, (direction, j, i, REPEATS))):
                    raise ValueError("wrong isolated kernel measurement")
                elapsed = float(row[5])
                samples = list(map(int, row[6:]))
                if not 0 < elapsed < 5000 or min(samples) <= 0:
                    raise ValueError("invalid isolated time or clock")
                costs[i].append(elapsed/REPEATS)
                clocks[i].extend(samples[:2])
        print("isolated", ("in61", "out61")[direction],
              "mean ms", *(f"{mean(x):.6f}" for x in costs),
              "SM MHz", *(f"{mean(x):.1f}" for x in clocks))
        paired_summary(costs)
    if next(events, None) is not None:
        raise ValueError("extra isolated measurement")


def paired_summary(costs):
    old, new = costs
    ratios = [1 - b/a for a, b in zip(old, new, strict=True)]
    print(f"saving {1-sum(new)/sum(old):.4%}, median {median(ratios):.4%}, "
          f"wins {sum(x > 0 for x in ratios)}/{len(ratios)}")
    for label, groups in (("eight-pair batches", [range(j, j+8) for j in (0, 8, 16)]),
                          ("by lead", [[j for j, k in enumerate(LEADS) if k == i] for i in (0, 1)])):
        values = [1 - sum(new[j] for j in group)/sum(old[j] for j in group) for group in groups]
        print(label, *(f"{x:.4%}" for x in values))


def full_price(data):
    """Charge the same proof and independent replay to each clean negative result."""
    from mersenne_crossover_t4 import REPORT_SHA256 as CROSSOVER_SHA256, parse as parse_crossover
    from mersenne_direct_t4 import EXPONENT
    from mersenne_proof_power import DAY, proof_points, service

    path = RACE / "cuda-389151821-crossover" / "report.json"
    if digest(path) != CROSSOVER_SHA256:
        raise ValueError("native proof price reference changed")
    log = json.loads(path.read_bytes())["trials"][0]["log"]
    control = parse_crossover(log)[1][0]
    native = mean(row[0] for row in control)/SPACING/1000
    gcd = 196.405363191
    counts = (proof_points(EXPONENT, 10)[0], 1013, 7)
    proof, cpu = service(10, counts, 0, native, .7898870833)
    common = proof + cpu + 11*(gcd-180) + gcd
    print(f"shared proof, replay and terminal GCD seconds {common:.4f}")
    for group in (slice(None), slice(0, 8), slice(8, 16), slice(16, 24)):
        days = [(1024*price(data, i, full=True, selection=group)/1000 + common)/DAY for i in (0, 1)]
        a, b = days
        label = "all" if group.start is None else f"{group.start+1}-{group.stop}"
        print(f"projected serial days {label} {a:.6f} vs {b:.6f}, saving {1-b/a:.4%}, speedup {a/b:.6f}")


def verify_winograd(report):
    trial, = report["trials"]
    if trial["mode"] != "direct" or trial["size"] != 10 or trial["guard"]:
        raise ValueError("incorrect Winograd comparison")
    earlier = RACE / "cuda-389151821-direct" / "report.json"
    if digest(earlier) != REFERENCE_SHA256:
        raise ValueError("earlier direct report changed")
    expected = json.loads(earlier.read_bytes())["direct_hashes"]
    if set(expected) != set(REGISTERS) or report["direct_hashes"] != expected:
        raise ValueError("historical register mismatch")
    log = trial["log"]
    data = parse(log, plans=CONFIGS, orders=ORDERS, checks_order=CHECKS)
    images(log)
    print("PASS live GMP, both PTX pairs, six archived registers, all eight identities")
    isolated(log)
    starts, blocks, reads, checks = data
    for i, samples in enumerate(blocks):
        clocks = [h for x in samples for h in x[3:7]]
        print(f"plan {i}, ms/step {mean(x[0] for x in samples)/CHUNK:.6f}, "
              f"SM MHz {mean(clocks):.1f} ({min(clocks)}-{max(clocks)}), "
              f"update ms {mean(x[1]+x[2] for x in samples if x[1]):.5f}")
        print("active ms setup terminal verification", sum(starts[i]), reads[i], sum(map(sum, checks[i][:3])))
    print("main comparisons")
    paired_summary([[x[0] for x in samples] for samples in blocks])
    for full in (False, True):
        a, b = (price(data, i, full=full)/1000 for i in range(2))
        print("projected span" if full else "measured triple",
              f"{a:.6f} vs {b:.6f} s, saving {1-b/a:.4%}, speedup {a/b:.6f}")
    full_price(data)
    return data
