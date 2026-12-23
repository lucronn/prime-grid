"""Offline crossover of a stock 8M hybrid and the fixed-table 10M trial."""

import json
from pathlib import Path

from mersenne_crossover_t4 import (
    CONFIGS as CROSSOVER_CONFIGS, REGISTERS, REPORT_SHA256, crossover_driver, parse, summarize,
)
from mersenne_guarded_replay import RACE, digest
from mersenne_native_guard import _replace


CONFIGS = ((8, 0, 2, 0), CROSSOVER_CONFIGS[1])
UPLOAD = "TABLE_TRIAL 10485760 bytes verified"


def hybrid_driver(source, direct):
    """Keep the historical 10M plan, all visits and the four verification rows."""
    driver = crossover_driver(source, direct, configs=CONFIGS)
    driver = _replace(driver, """!fft.isPfa() ||
            fft.shape.fft_type != FFT3161""", """fft.WordSize != 8 ||
            fft.isPfa() != (plan.size == 10) ||
            fft.shape.fft_type != (plan.size == 8 ? FFT323161 : FFT3161)""")
    flags = '            flags.emplace_back("TAIL_TRIGS31", "0");'
    driver = _replace(driver, flags, flags + """
        } else {
            if (plan.size != 8 || fft.carry != CARRY_AUTO || fft.shape.needsLargeCarry(exponent) ||
                fft.shape.needsLargeCarry(exponent, true))
                throw std::runtime_error("unexpected hybrid carry");
            flags.emplace_back("TABMUL_CHAIN32", "1");
            flags.emplace_back("TAIL_TRIGS32", "0");
            flags.emplace_back("TAIL_KERNELS", "2");""")
    driver = _replace(driver, "        return card;", """        if (plan.size == 8 && (card->msplit ||
            card->args.value("TABMUL_CHAIN32", 0) != 1 || card->args.value("TAIL_TRIGS32", 2) != 0))
            throw std::runtime_error("unexpected hybrid options");
        return card;""")
    last = '        record("product61", gpu.ktailMulGF61);'
    return _replace(driver, last, last + """
        if (gpu.N == (8u << 20)) {
            record("in32", gpu.kfftMidIn);
            record("out32", gpu.kfftMidOut);
            record("square32", gpu.ktailSquare);
            record("product32", gpu.ktailMul);
        }""")


def read_hybrid(folder, report_sha256):
    """Read a pinned local worker report and check it against the archived 11M run."""
    folder = Path(folder)
    path = folder / "report.json"
    if digest(path) != report_sha256:
        raise ValueError("hybrid report changed")
    report = json.loads(path.read_bytes())
    if (report["source"] != digest(folder / "source.tar.gz")
            or report["worker"] != digest(folder / "mersenne_native_t4_worker.py")
            or not report["device"].startswith("Tesla T4, 7.5,")):
        raise ValueError("incorrect hybrid archive, worker or device")
    trial, = report["trials"]
    if trial["mode"] != "crossover" or trial["size"] != 8 or trial["guard"]:
        raise ValueError("incorrect hybrid comparison")
    earlier = RACE / "cuda-389151821-crossover" / "report.json"
    if digest(earlier) != REPORT_SHA256:
        raise ValueError("historical crossover report changed")
    expected = json.loads(earlier.read_bytes())["direct_hashes"]
    if set(expected) != set(REGISTERS) or report["direct_hashes"] != expected:
        raise ValueError("GMP, intermediate or terminal register mismatch")
    log = trial["log"]
    first, _, second = log.partition("WARM 1\n")
    options, = [line.split("config: ")[1].split() for line in first.splitlines() if "config: " in line]
    if not {"-DTABMUL_CHAIN32=1", "-DTAIL_TRIGS32=0", "-DTAIL_KERNELS=2"}.issubset(options):
        raise ValueError("missing hybrid calibration flags")
    uploads = [line for line in log.splitlines() if line.startswith("TABLE_TRIAL")]
    if uploads != [UPLOAD] or UPLOAD not in second.partition("PLAN ")[0].splitlines():
        raise ValueError("missing or misplaced 10M table readback")
    data = parse(log, configs=CONFIGS)
    kernels = [line for line in log.splitlines() if line.startswith("KERNEL ")]
    if len(kernels) != 13 + 9:
        raise ValueError("unexpected kernel outside the two warmups")
    print("PASS 8M hybrid vs 10M table, upload, GMP, all five archived registers and four identities")
    for line in kernels:
        print(line)
    summarize(data, skip_checkpoint=True)
    return data
