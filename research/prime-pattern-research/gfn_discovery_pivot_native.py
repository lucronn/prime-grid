"""Generate and audit the first carry matrix and predecessor reductions on sm_75."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import re

import gfn_discovery_even_native as old
import gfn_discovery_parity_native as native


BASE = ("K", "even", "short")
CONTROLS = (*BASE, "even_plain", "short_plain")
ARMS = ("even_plain", "even_scaled", "even_pairs",
        "short_plain", "short_scaled", "short_pairs", "short_pre", "short_low", "short_mad")
PINS = {
    ("484", "short_mad"): "ce10b11678183218dee052597570de72c10c0629b5bbac472bff9f4fa28a2922",
    ("538", "short_mad"): "81ce3a245c6a76cdd9f64d4eab0e3d6d275fdcfa4902ccde7ac0781195b51434",
    ("484", "even_plain"): "ee2435602b92996338e45c827f0d627626dc38352cef5c14229279c745049376",
    ("484", "even_scaled"): "854d382ffbf17104dd1664920dc11ac6866b71fb59205c2da33fad679ffcfc0a",
    ("484", "even_pairs"): "7c3b5640d02f7d578f894b9eab6a90a9c0196b7b06f3e7455e32b5e23feca66d",
    ("484", "short_plain"): "bb19461d300265f94dbffee887e99eb470ca9c7ed281fc70952e5a11816b1450",
    ("484", "short_scaled"): "d6cec42fd7e26062b92dee935593f885eceae5e3988ee796fb96d84ce4a3d5e4",
    ("484", "short_pairs"): "22f3dc53fb4309787391fe8b4bac1951309f30a006507c0200c4a7d348e2a5f0",
    ("484", "short_pre"): "bc2032538b45ca959f41651a10d4fbb3581cfa0a0e008b25de3680daddafd2e6",
    ("484", "short_low"): "0913ceaba6514830a476014a02f5754c49cd4a5ba534ef1e2be60dd8bfb8572a",
    ("538", "even_plain"): "d6974c7be71e0a5c23e0640e969685e429c762ff6b6895d070224d610f251016",
    ("538", "even_scaled"): "bf0354a2d53e96ad2383e431f6f891c2ab887c30180b3dac1ff3b90272a7e5ce",
    ("538", "even_pairs"): "b42109b34f45086aacbdefa3e1108bbcda8be3d5436e22ed5d8c53cd4c72e867",
    ("538", "short_plain"): "8a7df742971607417096b6dc0013c5fc7681217745680ac9fc332b02be621de1",
    ("538", "short_scaled"): "4011c06d2bbba25ac932589daa7b52bd55f44379718ad6ab06d5c010ceb3ec01",
    ("538", "short_pairs"): "b447b954de0e23c97e29e4c691059dd691e21a71fc50a0dea0c44a56900f67f1",
    ("538", "short_pre"): "b893dda2facb481399857f16a9b5d277e1932e9fe1fc1e78bcb001e1b6f6c90e",
    ("538", "short_low"): "df23758cca84f8cbb15fc43b530dd8448d6c9ae600d74a2d0ae37ec171f3b91b",
}


def reduction(source, mode):
    """Use unsigned intermediates for every intentionally wrapping operation."""
    from gfn_five_sources import _replace

    if mode not in ("pre", "low", "mad"):
        return source
    old_dot = """        const W numerator = W(I(x.p[j])*plan.radix[j])+W(previous[j]);
        const S q = plan.q[5+j];
        S word = reduce(numerator,q);"""
    if mode in ("pre", "mad"):
        low = """        const U prepared = U(x.p[j])*(U(plan.radix[j])*inverse);
        const S z = S(prepared+U(previous[j])*inverse);"""
    else:
        low = """        const U sum = U(biased)+U(previous[j])-(1u<<31);
        const S z = S(sum*inverse);"""
    high = "        S word = S((biased+W(I(z)*(-q)))>>32);"
    if mode == "mad":
        high = """#if defined(__CUDA_ARCH__)
        S word;
        asm("{ .reg .b64 total; .reg .b32 unused; "
            "mad.wide.s32 total, %1, %2, %3; mov.b64 {unused,%0}, total; }"
            : "=r"(word) : "r"(z), "r"(-q), "l"(biased));
#else
"""+high+"\n#endif"
    return _replace(source, old_dot, """        const S q = plan.q[5+j];
        const U inverse = 2u-U(q);
        const W biased = W(I(x.p[j])*plan.radix[j])+(W(1)<<31);
"""+low+"\n"+high)


def implementation(p, k, arm):
    import gfn_discovery_even_one as one
    import gfn_discovery_parity_kernel as parity
    from gfn_discovery_carry_pivot import rescale
    from gfn_discovery_carry_pivot_work import header
    from gfn_discovery_even_pair import even_plan
    from gfn_five_sources import _replace

    family, mode = arm.split("_")
    assert arm in ARMS
    short = family == "short"
    plan = one.one_plan(p, 15) if short else even_plan(p)
    if mode != "plain":
        rescale(plan, tuple(2*x for x in k))
    conversion = "plain" if mode in ("plain", "scaled") else "pairs"
    source = header(plan, conversion, True)
    if short:
        # Replace just the first conversion in the proven single-dot header.
        start = "    First result;"
        end = "    // D_i has the parity"
        def first_part(text):
            return text[text.index(start):text.index(end)]
        original = one.carry(15)
        source = _replace(original, first_part(original), first_part(source))
    params = one.parameters if short else parity.parameters
    return plan, reduction(source, mode), "".join(params(plan, a) for a in (1, 3))


def constants_check(p, k):
    """Reprice the guard using the new k and the actual six fixed cofactors."""
    from fractions import Fraction as F

    import gfn_discovery_even_one as one
    from gfn_discovery_carry_pivot import certify, weights
    from gfn_discovery_parity_check import GUARD, LIMIT, N, R, dot, output_limit
    from gfn_discovery_parity_grid import PRIMES, VARIABLE

    words = {q: output_limit(q) for q in PRIMES}
    certify(p, k, words, even=True)
    plan = implementation(p, k, "short_pairs")[0]
    assert plan.divisor == 32768 and one.FRACTION_BITS[15] == 32
    u = max(words[q] for q in VARIABLE)
    v = []
    for q in p.fixed:
        first = (5*u*(q//2)+LIMIT*q)//R
        incoming = first+words[q]
        assert incoming < LIMIT and q*(2-q) % R == 1
        v.append((first*(q//2)+incoming+LIMIT*q)//R)
    for q, part, target, scale in plan.fields:
        assert (N//8*scale**2*part-R*target) % q == 0
    lift = GUARD+F(2*dot(weights(p), k)*(p.radix+1), p.s*p.t)
    residual = sum(F(a*b, q) for a, b, q in zip(plan.k, v, p.fixed, strict=True))
    alpha = int(plan.divisor*lift+residual)
    h = int(3*p.t*lift/p.radix)+2
    # The original one-dot proof prices the arithmetic at |alpha| <= M.
    assert alpha < plan.divisor and h <= 10_801_059
    assert sum(v)+plan.divisor+2*h < R
    print("d, lift, alpha, h, emission mass", p.d, float(lift), alpha, h, sum(v)+plan.divisor+2*h)


def stage(root, arms, write):
    import gfn_discovery_even_one as one
    import gfn_discovery_ordinary as ordinary
    import gfn_discovery_parity_kernel as parity
    from gfn_discovery_carry_pivot import search
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_ordinary_t4 import CONSTANTS
    from gfn_discovery_parity_dense import constants
    from gfn_discovery_parity_schedule import schedule, witness
    from gfn_dither_device import initializer

    with TemporaryDirectory() as tmp:
        with redirect_stdout(None):
            one.bounds(15)
            old.stage(Path(tmp), BASE, True)
        for p in (parity.plan(), ordinary.plan()):
            pairs, k, _, _ = search(p)
            assert pairs == 4
            constants_check(p, k)
            for arm in (*BASE, *arms):
                family = arm.partition("_")[0]
                folder = Path(tmp)/f"{p.d}_{family}"/"parity"
                data = {file.name: file.read_text() for file in folder.iterdir()}
                if arm in ARMS:
                    plan, carry, params = implementation(p, k, arm)
                    data[parity.kernel.CARRY] = carry
                    if arm.endswith("_plain"):
                        assert params == data[parity.kernel.PLAN]
                    else:
                        data[parity.kernel.PLAN] = params
                        # The witness has zero variable coordinates.
                        assert initializer(witness(plan)[0]) in data["parity_schedule.h"]
                        if p.d == 484:
                            assert schedule(plan) == data["parity_schedule.h"]
                            data["parity_constants.hpp"] = constants(plan)
                        else:
                            data[CONSTANTS] = ordinary.constants(p=plan)
                    changed = {name for name, text in data.items() if text != (folder/name).read_text()}
                    expected = {parity.kernel.CARRY}
                    if not arm.endswith("_plain"):
                        expected.update((parity.kernel.PLAN, "parity_constants.hpp" if p.d == 484 else CONSTANTS))
                    assert changed == expected
                target = root/f"{p.d}_{arm}"/"parity"
                if write:
                    target.mkdir(parents=True)
                for name, text in data.items():
                    if write:
                        (target/name).write_text(text)
                    assert (target/name).read_bytes() == text.encode()
                print(p.d, arm, "source", manifest(data))


def canonical(path):
    raw = path.read_bytes()
    pattern = rb"(_ZN62_GLOBAL__N__|_ZN60_INTERNAL_)([0-9a-f]{8})(?=_29_gfn_discovery_parity_trial_cu_)"
    normalized, count = re.subn(pattern, lambda m: m[1]+b"dd0ee5e9", raw)
    assert count == 12
    return sha256(normalized).hexdigest()


def inspect(folder, digest):
    """Trace each multiplier separately, including its own exit and grid poll."""
    from collections import Counter
    from struct import pack

    import gfn_discovery_parity_work as work
    from gfn_discovery_direct_paths import pipeline_metrics
    from gfn_discovery_shift_order import schedule as order, words
    from gfn_discovery_signed_traffic import protocol
    from gfn_discovery_torus_native import verify_digest

    with redirect_stdout(None):
        code, timing = native.inspect(folder, expected_digest=verify_digest(folder, digest))
        epochs = words((folder/"gfn_aligned_octet_dispatch.inc").read_text())
        order(epochs)
        middle, = [key for key in code if "middle" in key]
        transform = work.profile(code[middle], timing[middle])[:3]
    payload = b"".join(pack("<152I", *row, *([0]*10)) for row in zip(*epochs, strict=True))
    assert (folder/"square.cubin").read_bytes().count(payload) == 1
    counts = work.schedule(folder)
    trace = work.seam.move(work.seam.work.make_plan(10, True)[0])
    costs = pipeline_metrics(code, timing, False, "_ZN4ring8pipeline")
    columns = [work.paths(body, timing[name]) for name, body in code.items() if "columns" in name]
    assert len(columns) == 2
    profiles = {}
    for a in (1, 3):
        tag = f"ILi{a}"
        key, = [s for s in code if "pipeline"+tag in s]
        exit_key, = [s for s in code if "direct_exit5carry"+tag in s]
        exit_cost = work.paths(code[exit_key], timing[exit_key])
        routes = work.roles(code[key], False)
        for role in ("C", "seed", "skip"):
            ops = Counter(work.opcode(code[key][i]) for i in routes[role])
            assert ops["LDG.E.U8.SYS"] == 2+2*(role == "seed")
            assert ops["STG.E.U8.SYS"] == 1
        _, grid = protocol(code[key], timing[key])
        spacing, mask = timing[key][16]
        assert mask == 2 and spacing in (4, 5)
        assert grid == (548, 2211+32*(spacing-5), 71)
        rows = [costs[a, axis] for axis in work.AXES]
        assert all(row.keys() == counts.keys() for row in rows)
        table = {
            "middle": transform,
            "end": tuple(work.MIDDLE*(x+y)+z for x, y, z in zip(*columns, exit_cost, strict=True)),
            "sum": tuple(sum(counts[k]*v for k, v in row.items()) for row in rows),
            "peak": tuple(work.WIDTH*work.retimed(trace, row) for row in rows),
        }
        assert all(int(x) == x for row in table.values() for x in row)
        profiles[a] = table, grid
        print(folder.parent.name, a, "C", tuple(row["C"] for row in rows), "poll", grid)
    return profiles


def interval(profiles, bits, mode):
    from gfn_discovery_parity_work import MIDDLE

    # Each proper step includes the repeated transform and the grid protocol.
    # The last step uses two columns and a standalone exit.
    end, _ = profiles[3 if bits[-1] == "1" else 1]
    result = [x+MIDDLE*y for x, y in zip(end["end"], end["middle"], strict=True)]
    for bit, a in (("0", 1), ("1", 3)):
        count = bits[:-1].count(bit)
        table, grid = profiles[a]
        for i in range(3):
            cost = table[mode][i]+MIDDLE*table["middle"][i]+141*40*grid[i]
            result[i] += count*int(cost)
    return tuple(result)


def wait_range(trial, controls):
    """Intersect strict spacing + delay * waits inequalities for delay >= 0."""
    lower = Fraction(0)
    upper = None
    for _, spacing, waits in controls:
        slope = trial[2] - waits
        gap = spacing - trial[1]
        if slope < 0:
            lower = max(lower, Fraction(gap, slope))
        elif slope > 0:
            limit = Fraction(gap, slope)
            upper = limit if upper is None else min(upper, limit)
        elif gap <= 0:
            return None
    if upper is not None and lower >= upper:
        return None
    return lower, upper


def price_envelope(case, length, scores):
    """Optimize each linear trial against the pointwise best control."""
    from gfn_skip_compact_weights import dot, rays

    controls = [scores[key] for key in CONTROLS]
    # rays() works on maximum prices. Negation gives the minimum cones.
    directions = rays([tuple(-x for x in row) for row in controls])
    prices = {w: min(dot(row, w) for row in controls) for w in directions}
    assert min(prices.values()) > 0
    for arm, trial in scores.items():
        if arm in CONTROLS:
            continue
        gain, weights = max((1 - Fraction(dot(trial, w), best), w)
                            for w, best in prices.items())
        active = [key for key in CONTROLS if dot(scores[key], weights) == prices[weights]]
        span = wait_range(trial, controls)
        zero = trial[1] < min(row[1] for row in controls)
        assert not zero or (span and span[0] == 0)
        if span:
            low, high = span
            witness = low + 1 if high is None else (low + high) / 2
            w = (0, 1, witness)
            assert dot(trial, w) < min(dot(row, w) for row in controls)
        print(case, length, "best saving %", arm, round(100*float(gain), 9),
              gain, weights, active, "wait limits", span, "includes zero", zero)


def uniform_bound(case, profiles, shortest):
    """Bound any bit word with end fraction between zero and 1/shortest."""
    from gfn_skip_compact_weights import dot, rays

    # All six rows represent the same number of steps. The two no-exit
    # vertices are limits of the corresponding long constant words.
    corners = {}
    for name, profile in profiles.items():
        rows = []
        for bit in "01":
            end = interval(profile, bit, "sum")
            two = interval(profile, bit * 2, "sum")
            rows.append(tuple(shortest * (x - y) for x, y in zip(two, end, strict=True)))
            for last in "01":
                rows.append(interval(profile, bit * (shortest - 1) + last, "sum"))
        corners[name] = rows

    saving = {"484": 277, "538": 343}[case]
    scale = 100_000
    for name, trial in corners.items():
        if name in CONTROLS:
            continue
        # Lower-bound the trial's margin against each discounted control,
        # independently on each axis. Every actual mixture does at least as well.
        margins = []
        for control in CONTROLS:
            pairs = list(zip(trial, corners[control], strict=True))
            margins.append(tuple(min(scale*t[i] - (scale-saving)*c[i] for t, c in pairs)
                                 for i in range(3)))
        worst = min(Fraction(max(dot(row, w) for row in margins), scale*sum(w))
                    for w in rays(margins))
        print(case, "uniform bound", saving, "per 100000", name, "slack", float(worst))
        assert worst > 0


def audit(root, arms):
    from gfn_discovery import MIXED, PLAIN
    from gfn_discovery_carry_pivot import first
    from gfn_discovery_centered_native import BINARIES
    from gfn_discovery_continuous_t4 import exponent as second_bits
    from gfn_discovery_joint_reference import exponent as first_bits
    from gfn_discovery_parity_work import percent

    stage(root, arms, False)
    for case in old.CASES:
        profiles = {}
        for arm in (*BASE, *arms):
            folder = root/f"{case}_{arm}"/"parity"
            if arm == "K":
                digest = BINARIES[case, "skipped"]
            elif arm in BASE:
                digest = old.IMAGES[case, arm]
            else:
                digest = PINS[case, arm]
            profiles[arm] = inspect(folder, digest)
            if arm in BASE:
                with redirect_stdout(None):
                    parent = old.inspect(root, case, arm)
                for table, grid in profiles[arm].values():
                    assert grid == parent[1]
                    assert all(table[key] == parent[0][key] for key in table)
            report = (folder/"resource.txt").read_text()
            regs = sorted(int(x) for x in re.findall(r"\bREG:(\d+)", report))
            assert len(regs) == 8
            print(case, arm, "registers", regs)
        if set(arms) == set(ARMS):
            uniform_bound(case, profiles, PLAIN)
        prefix = first_bits(first()) if case == "484" else second_bits()
        for bits in ("0"*PLAIN, prefix[29:29+MIXED]):
            length = len(bits)
            print(case, "steps, triples, last", length, bits.count("1"), bits[-1])
            for mode in ("sum", "peak"):
                scores = {a: interval(profile, bits, mode) for a, profile in profiles.items()}
                for control in BASE:
                    assert scores[control] == old.interval(profiles[control][1], length, mode)
                if mode == "sum" and set(arms) == set(ARMS):
                    price_envelope(case, length, scores)
                for arm in arms:
                    family = arm.partition("_")[0]
                    target = scores[arm]
                    parents = ["K", family]
                    if arm.endswith("_pairs"):
                        parents.extend([family+"_plain", family+"_scaled"])
                    if arm in ("short_pre", "short_low", "short_mad"):
                        parents.append("short_pairs")
                    for control in parents:
                        if control not in scores or arm == control:
                            continue
                        reference = scores[control]
                        delta = tuple(x-y for x, y in zip(reference, target, strict=True))
                        cross = round(-delta[1]/delta[2], 5) if delta[2] and delta[1]*delta[2] < 0 else None
                        print(case, length, mode, arm, control, target, percent(reference, target), cross)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source, arithmetic and occupancy checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "pins", "audit"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--arms", choices=ARMS, nargs="+", default=ARMS)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action == "stage":
        stage(args.root, args.arms, True)
    elif args.action == "audit":
        audit(args.root, args.arms)
    else:
        for case in old.CASES:
            for arm in args.arms:
                trial = args.root/f"{case}_{arm}"
                if args.action == "build":
                    print("Building", case, arm)
                    native.build(trial, args.toolkit, arms=("parity",))
                else:
                    print(f'    ("{case}", "{arm}"): "{canonical(trial/"parity/square.cubin")}",')
