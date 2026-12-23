"""Measure complete Mersenne squares with the paired-frequency M61 stage."""

import argparse
import fcntl
from math import isfinite
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

from mersenne_guarded_replay import ARCHIVE, EXPONENT, check_host, run_worker
from mersenne_native_build import PRPLL, _change, build
from mersenne_native_guard import _patch_sections, _replace
from mersenne_native_probe import kernel_overrides
from mersenne_orbit import ORDER, subgroups
from mersenne_table_metal import prepare_steady, trial_source, verify_seeds


SOURCE = Path(__file__)


def patch_chain(src):
    """Enable only the additional 2048 x 5 x 512 table geometry in this build."""
    _change(src/"FFTConfig.h", "t == FFT3161 && m == 10",
            "t == FFT3161 && (m == 10 || m == 5)")
    _change(src/"Gpu.cpp", "W != 1024 || nW != 8", "(W != 1024 && W != 2048) || nW != 8")
    cl = src/"cl"
    _change(cl/"base.cl", "FFT_TYPE != 1 || MIDDLE != 10",
            "FFT_TYPE != 1 || (MIDDLE != 10 && MIDDLE != 5)")
    for file in (cl/"carryfused.cl", cl/"fftp.cl"):
        _change(file, "WIDTH != 1024 || NW != 8", "(WIDTH != 1024 && WIDTH != 2048) || NW != 8")
        _change(file, "line*256 + (x >> 9)*128 + (x & 127)",
                "line*(WIDTH/4) + (x / (WIDTH/2))*G_W + (x % G_W)")
        _change(file, "((x >> 7) & 3)", "((x / G_W) & 3)")
        _change(file, "((line & 1023) == 0)) & 1023", "(line % PFA_BH == 0)) & (WIDTH-1)")
        _change(file, "line-1 : 5119", "line-1 : BIG_HEIGHT-1")


def orbit_carry(body):
    start = body.index("// The \"carryFused\"")
    extras = SOURCE.with_name("mersenne_orbit_carry.cl").read_text()
    body = body[:start] + extras + "\n" + body[start:]
    for direction, arguments in (("read", "in61, u61"), ("write", "u61, out61")):
        stock = f"  {direction}CarryFusedLines({arguments}, gr, me, line, lowMe);"
        buffer = "in61" if direction == "read" else "out61"
        body = _replace(body, stock, f"""#if defined(ORBIT_CARRY)
  {direction}Orbit({buffer}, u61, lds61, line, me);
#else
{stock}
#endif""")
    return body


def compile_chain(folder):
    source = trial_source(folder)
    begin = source.index("    void steady(")
    end = source.index("\n};\n\nint run(", begin)
    source = source[:begin] + SOURCE.with_suffix(".hpp").read_text() + source[end:]
    cl = PRPLL / "src/cl"
    overrides = kernel_overrides()
    for name, text in overrides.items():
        overrides[name] = text.replace("PFA == 5 && MIDDLE == 10",
                                      "PFA == 5 && (MIDDLE == 10 || MIDDLE == 5)")
    overrides["tailutil.cl"] = subgroups((cl/"tailutil.cl").read_text(),
                                         ("reverse(local T2_GF61", "reverseLine(local T2_GF61"))
    tail = subgroups(overrides["tailsquare.cl"], ("pairSq(u32 N, GF61",))
    overrides["tailsquare.cl"] = tail + "\n" + SOURCE.with_name("mersenne_orbit.cl").read_text()
    overrides["carryfused.cl"] = _patch_sections((cl/"carryfused.cl").read_text(), [orbit_carry])
    return build(folder, source, overrides, table=True, orbit=True)


def parse(log, timed):
    visits = (0, 1, 2) if timed else (1,)
    expected = []
    evidence = []
    for visit in visits:
        name = "1:2K:5:512:101" if visit == 1 else "1:1K:10:512:101"
        evidence.extend([f"VISIT {visit} {name}", "TABLE_TRIAL 10485760 bytes verified",
                         "PASS width wrap, differing input and both sides of half",
                         "PASS GMP step 30", "PASS GMP unequal product"])
        if visit == 1:
            evidence.extend(["PASS GMP orbit warm"]*2)
            order = ORDER if timed else ORDER[:1]
            indices = [(i, (0,4,32)[j]) for i, group in enumerate(order) for j in group]
        else:
            indices = [(i, 0) for i in range(3)]
        for index, tile in indices:
            expected.append((visit, index, tile))
            evidence.extend(["PASS GMP orbit chain", "ORBIT"])
    actual = []
    measured = {}
    for line in log.splitlines():
        if line.startswith(("VISIT ", "TABLE_TRIAL ", "PASS ")):
            actual.append(line)
        elif line.startswith("ORBIT "):
            actual.append("ORBIT")
            _, visit, group, tile, entry, middle, exit_time = line.split()
            key = tuple(map(int, (visit, group, tile)))
            times = tuple(map(float, (entry, middle, exit_time)))
            if key in measured or not all(isfinite(t) and t > 0 for t in times):
                raise ValueError(line)
            measured[key] = times
    if list(measured) != expected or evidence != actual:
        raise ValueError("incomplete orbit measurements or missing check")
    return measured


def report(log):
    data = parse(log, True)
    for name, group in (("all", range(6)), ("first", range(3)), ("last", range(3,6))):
        old = [data[0 if i < 3 else 2, i%3, 0] for i in group]
        wide = [data[1, i, 0] for i in group]
        for tile in (0, 4, 32):
            new = [data[1, i, tile] for i in group]
            base, other, test = (mean(row[1] for row in rows)/12 for rows in (old, wide, new))
            print(f"{name} tile {tile}, old {base:.6f} vs {test:.6f} ms, "
                  f"interior saved {1-test/base:.4%} vs 1K, {1-test/other:.4%} vs 2K, "
                  f"all 14 saved {1-sum(map(sum,new))/sum(map(sum,old)):.4%} vs 1K")


def measure_chain(binary, folder, timed=False):
    check_host()
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        prepare_steady(binary, folder)
        check_host()
        log = run_worker([binary, "time" if timed else "check"], folder, limit=65)
        verify_seeds(folder, steady=True)
    (folder / ("chain.log" if timed else "chain-check.log")).write_text(log)
    print(log, end="")
    if timed:
        report(log)
    else:
        parse(log, False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--time", action="store_true")
    parser.add_argument("--log", type=Path)
    args = parser.parse_args()
    if args.log:
        report(args.log.read_text())
    else:
        with TemporaryDirectory() as temporary:
            folder = Path(temporary).resolve()
            measure_chain(compile_chain(folder), folder, timed=args.time)
