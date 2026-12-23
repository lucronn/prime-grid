"""Stage pinned GFN parity workers and replay their signed conversion and refresh."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from random import Random
import re
from struct import pack
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_floor_interval_preflight import ISOLATED
from gfn_pair_connected import COMPILER
from gfn_skip_bridge import digits, old, FIELDS, R, CASES
from gfn_skip_counts import instructions
from gfn_skip_interval_replay import parser
from gfn_skip_interval_t4 import gfn_t4


def fixtures(point, midpoint=False):
    """Ensure the exact floor is separated from all permitted projection errors."""
    rng = Random(202612211)
    shift, d, _ = CASES[point]
    radix = (d << shift)**4
    limit = radix + (radix >> 19) + 64002
    panel = digits(radix, rng, 4096)
    panel[-1] = limit
    for x in panel:
        while True:
            draw = rng.randrange(1 << 16)
            if midpoint:
                draw = (draw & 65532) | 2
            h, remainder = divmod((x << 16) + draw*radix, radix << 16)
            if radix < remainder < 65535*radix:
                break
        assert -2 <= h <= 1
        src = [x*pow(R, -2, q) % q for q in old.FIELDS]
        dst = [x*pow(R, -2, q) % q for q in FIELDS]
        residual = [(x-h*radix) % q for q in FIELDS]
        yield pack("<34IiI", *src, *dst, *residual, draw, h, x & 1)


def stage(root, reader=parser, file_count=67):
    for point in ("one", "four"):
        folder = root/point
        folder.mkdir()
        trial = reader.configuration(point)
        data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
        assert len(data) == len(trial.files) == file_count
        for name, body in data.items():
            (folder/name).write_text(body)
        result = run([sys.executable, "-I", "-B", "-S", "-c", ISOLATED, Path(trial.driver).stem],
                     cwd=folder, check=True, text=True, stdout=PIPE, timeout=10)
        build = trial.build("g++-13", False)
        assert json.loads(result.stdout) == [trial.identity, list(trial.files), build,
                                             trial.build("g++-13", True), trial.success, trial.window]
        (folder/"compile.json").write_text(json.dumps(build))
        bits = reader.check_sources(point, folder, gfn_t4.sources(folder, trial.files))
        assert len(bits)==3197 and bits[29:1613].count("1")=={"one":784, "four":796}[point]


def restart_checks(folder, flags, bits):
    """Exercise actual snapshot offsets and both phase schedules with tagged words."""
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        common = (folder/"gfn_pair_common.cuh").read_text()
        block = common[common.index("struct Block {"):common.index("double draw_table(")]
        (work/"block.h").write_text(block)
        soak = (folder/"gfn_warp_soak.cuh").read_text()
        soak = _replace(soak, "__global__ void compare_images", "void compare_images")
        soak = _replace(soak, "    compare_images<<<pair_transform::words/256,256>>>(actual,expected,alarm);",
                        """    for (blockIdx.x=0; blockIdx.x<pair_transform::words/256; ++blockIdx.x)
        for (threadIdx.x=0; threadIdx.x<256; ++threadIdx.x)
            compare_images(actual,expected,alarm);""")
        controls = (folder/"gfn_warp_variants.cuh").read_text()
        controls = controls[controls.index("void image_controls("):controls.index("void run()")]
        (work/"snapshots.h").write_text(soak+"\n"+controls)
        (work/"gfn_warp_sensor.cuh").write_text("")
        cross = (folder/"gfn_warp_cross.cuh").read_text()
        (work/"gfn_warp_cross.cuh").write_text(cross)
        binary = work/"check"
        run([*COMPILER, "-I", work, "-I", folder, *flags,
             Path(__file__).with_name("gfn_skip_restart.cpp"), "-o", binary], check=True, timeout=30)
        passed = run([binary], check=True, text=True, stdout=PIPE, timeout=5)
        records = [line for line in passed.stdout.splitlines()
                   if line.startswith(("SENSOR", "REPLAY", "INTERVAL", "MATCH"))]
        reverse = int(next(s.split("=")[1] for s in flags if s.startswith("-DDITHER_REVERSE=")))
        expected = []
        for cycle in range(12):
            for visit in range(2):
                phase = visit ^ (cycle & 1) ^ reverse
                count = 1537 if phase else 1584
                triples = 0 if phase else bits[29:1613].count("1")
                first = ((cycle if cycle<4 else cycle-4).bit_count() & 1) ^ phase ^ (1-reverse)
                expected.extend((f"SENSOR {cycle} {phase}", f"REPLAY {cycle} {phase} {count} {triples}",
                                 f"INTERVAL {first} {count} {count:.7f} {count:.7f}", f"MATCH {cycle} {phase}"))
        assert records == expected
        for fault, message in (("word_restore", "restore failed"), ("parity_restore", "restore failed"),
                               ("control_exit", "original exit mismatch"), ("reference", "revised value"),
                               ("word_exit", "revised exit mismatch"), ("parity_exit", "revised exit mismatch"),
                               ("wrong_bank", "revised exit mismatch")):
            result = run([binary, fault], text=True, capture_output=True, timeout=5)
            assert result.returncode==1 and result.stderr.strip()==message, (fault, result.stderr)
        print("48 restored inputs, 24 restored parity images, all seven restart faults detected")


def replay(root, reader=parser, midpoint=False):
    for point in ("one", "four"):
        folder = root/point
        trial = reader.configuration(point)
        bits = reader.check_sources(point, folder, gfn_t4.sources(folder, trial.files))
        flags = [s for s in trial.build("g++-13", False) if s.startswith("-D")]
        restart_checks(folder, flags, bits)
        binary = root/("host-"+point)
        source = Path(__file__).with_suffix(".cpp")
        run([*COMPILER, "-I", folder, *flags, source, "-o", binary], check=True, timeout=30)
        run([binary], input=b"".join(fixtures(point, midpoint)), check=True, timeout=45)


# Normalized instruction operands from the earlier original-ring worker
# and the independently disassembled parity builds, respectively.
BODY_DIGESTS = {
    "one": ("1e9925cbc53fc084581ac38fbaa93b41287270fa850130a72ab71fdfbc41cb4f",
            "b53168a8205aa9e5676dff2d8e2c6a988af3c8976345a37ea5f98d0b224b22f8"),
    "four": ("a7065fbabf0ea36447d9f3a54c467ac50c9fe038bf82eb6554a9bbac6e6c4f89",
             "9883da67b1bd3175437a86b0307c50b7afb53035d399669646c29a5c92465d9f"),
}


def compiled_groups(text, prefixes):
    """Extract five individual sm_75 bodies in the same order as the stand-alone builds."""
    header, *blocks = text.split("Function : ")
    selected = [b for b in blocks if b.startswith(prefixes)]
    parsed = instructions("Function : ".join([header, *selected]), False)
    words = [parsed[name] for name in sorted(parsed)]
    message = json.dumps(words, separators=(",", ":")).encode()
    return sha256(message).hexdigest(), sum(map(len, words))


def audit(root, reader=parser, row_kernels=None):
    for point, (control, candidate) in BODY_DIGESTS.items():
        folder = root/point
        trial = reader.configuration(point)
        reader.check_sources(point, folder, gfn_t4.sources(folder, trial.files))
        sass = (folder/"assembly.txt").read_text()
        original = compiled_groups(sass, ("_ZN4ring8pipeline", "_ZN14pair_transform10oct_detail"))
        revised = compiled_groups(sass, ("_ZN9skip_ring8pipeline", "_ZN14skip_transform6detail"))
        expected = (candidate, 9832) if row_kernels is None else row_kernels[point]
        assert original == (control, 11568) and revised == expected
        log = (folder/"full_compiler.txt").read_text()
        resource = (folder/"resources.txt").read_text()
        assert len(log) < 64000
        boundaries = ("11skip_bridge7convert", "12skip_refresh7refresh",
                      "11skip_export7convert", "11skip_export8validate")
        counts = []
        for prefix in [p for _, _, p in reader.KERNELS] + list(boundaries):
            block, = (s for s in log.split("Function properties for _ZN") if s.startswith(prefix))
            symbol, spills, registers = block.splitlines()[:3]
            assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in spills
            used = int(re.search(r"Used (\d+) registers", registers)[1])
            smem = re.findall(r"(\d+) bytes smem", registers)
            shared = int(smem[0]) if smem else 0
            match = re.search(rf"Function _ZN{symbol}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", resource)
            assert tuple(map(int, match.groups())) == (used, 0, shared, 0)
            counts.append(used)
        print(point, "matched sites", original[1], revised[1], "registers", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the interval and conversion checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "replay", "audit"))
    cli.add_argument("folder", type=Path)
    cli.add_argument("--slope", action="store_true", help="compact carry and 14-bit midpoints")
    args = cli.parse_args()
    if args.slope:
        from gfn_skip_slope_replay import ROW_KERNELS, parser as slope
        parameters = {"stage": (slope, 68), "replay": (slope, True), "audit": (slope, ROW_KERNELS)}
    else:
        parameters = {}
    actions = {"stage": stage, "replay": replay, "audit": audit}
    actions[args.action](args.folder, *parameters.get(args.action, ()))
