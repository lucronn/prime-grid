"""Time staged and fixed-field columns across checkpoints on the known d=484 composite."""

from argparse import ArgumentParser
from base64 import b64decode, b64encode
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import sys
from zlib import compress, decompress, crc32

import gfn_family_column_confirm as confirm
from gfn_family_column_confirm import first
import gfn_t4


DRIVER = Path(__file__).name
# In the two-arm harness K is the 142-round staged method, R the 130-round offset.
ORDERS = first.ORDERS
SEED = 20261222991


def schedules(data):
    """Use the old staged routine for K and the fixed-field routine for R."""
    from gfn_family_column_forty_native import DISPATCH, variant

    old = data[DISPATCH]
    prefix = old[:old.index("struct Column {")]
    staged = old[old.index("using folded_transform::Compact;"):]
    result = variant(data, "offset")
    dispatch = result[DISPATCH]
    offset = dispatch[dispatch.index("namespace resident {"):]
    result[DISPATCH] = prefix + staged + "\n" + offset
    return result


class Trial(confirm.Trial):
    name = "gfn-family-column-forty-connected"
    identity = dict(confirm.Trial.identity, calibration=name, order=list(ORDERS),
                    method="staged-offset", seed=SEED)
    driver = DRIVER
    files = (*confirm.Trial.files, DRIVER)
    success = "PASS COLUMN FORTY CONNECTED"

    @classmethod
    def payload(cls):
        from gfn_discovery_match_t4 import manifest, PREPARE
        from gfn_family_column_review import CONFIRM_MANIFEST
        from gfn_five_sources import _replace

        data = confirm.Trial.payload()
        gfn_t4.require(manifest(data) == CONFIRM_MANIFEST, "reference harness drift")
        data = schedules(data)
        for name in (DRIVER, cls.driver):
            data[name] = (gfn_t4.DIR/name).read_text()
        data[PREPARE] = _replace(data[PREPARE], "20261222741ULL", f"{cls.identity['seed']}ULL")
        unit = first.parent.UNIT
        old = ",".join(map(json.dumps, confirm.ORDERS))
        order = ",".join(map(json.dumps, cls.identity["order"]))
        data[unit] = _replace(data[unit], old, order)
        data[unit] = _replace(data[unit], confirm.Trial.success, cls.success)
        data[gfn_t4.DRIVER] = _replace(data[gfn_t4.DRIVER],
            "from gfn_family_column_connected import inspect_module",
            "from gfn_family_column_forty_connected import inspect_module")
        return data


IMAGE_SIZE = 265184
IMAGE_HASH = "d64fdc3952c01f4d0a882ba53edd6471ea29d3ba213866996c8b98dd31c45f87"


def check_module(image, folder):
    """Require the offline four-kernel module with the exact compiler path tag."""
    tag = f"{crc32((folder+'/'+first.ENTRY).encode()):08x}".encode()
    gfn_t4.require(len(image) == IMAGE_SIZE and image[3169:3177] == tag, "CUDA path tag")
    fixed = image[:3169] + b"00000000" + image[3177:]
    gfn_t4.require(sha256(fixed).hexdigest() == IMAGE_HASH, "CUDA code or constant drift")


def inspect_module(report, execute):
    execute("elf", ["cuobjdump", "--extract-elf", "all", "check"])
    images = (path.read_bytes() for path in gfn_t4.DIR.glob("*.cubin"))
    image, = [data for data in images if b".text._ZN8resident8pipeline" in data]
    check_module(image, str(gfn_t4.DIR))
    report.update(module=sha256(image).hexdigest(), cubin=b64encode(compress(image)).decode())


def inspect_native(folder, data):
    """Check against the independent short builds with two T4 disassemblers."""
    from gfn_family_column_forty_t4 import EXPECTED
    from gfn_family_column_pairs_audit import verify
    from gfn_family_column_review import check_image

    for name, source in data.items():
        if name.endswith((".inc", ".cuh", ".h")) and name != "gfn_discovery_match_prepare.cuh":
            assert (folder/name).read_bytes() == source.encode(), name
    assert (folder/first.ENTRY).read_bytes() == data[first.ENTRY].encode()
    root = "/var/tmp/long/484_offset"
    image = (folder/"square.cubin").read_bytes()
    digest = "f5c134a76fa1b89b95915fdef476b2e3dabcb280845b5481e15abd2536efd854"
    canonical = check_image(image, root, digest, expected_size=IMAGE_SIZE)
    assert sha256(canonical).hexdigest() == IMAGE_HASH
    check_module(image, root)
    for i in (0, 3169, 10240, 60000, 103001, 154021, 220203, len(image)-1):
        changed = image[:i]+bytes([image[i]^1])+image[i+1:]
        try:
            check_module(changed, root)
        except RuntimeError:
            continue
        raise AssertionError("Accepted corrupt device module")
    profiles, regs, _, _ = verify(folder, control_constant="38610000000000000000008000000000",
                                 resident_constant="0000008000000000")
    for key, profile in profiles.items():
        assert profile["digest"] == EXPECTED[key.replace("K", "D")]
        assert regs[key] == (60 if key[0] == "K" else 64)
    print("Native code and constants matched the short trial", regs, "8 mutations rejected")


def preflight(trial, data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    check_header(data[first.parent.HEADER])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, source in data.items():
            (folder/name).write_text(source)
        worker = f"""from {Path(trial.driver).stem} import Trial
from gfn_family_column_forty_connected import inspect_module
assert Trial.files == {trial.files!r} and Trial.identity == {trial.identity!r}
assert Trial.driver == {trial.driver!r} and Trial.window == 510
assert Trial.build("g++-13",True)=={trial.build("g++-13",True)!r}
assert Trial.build("g++",False)=={trial.build("g++",False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=16)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        (folder/"cooperative_groups.h").write_text(STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem", "/opt/homebrew/include"]
        kernels = {}
        for unit, count in ((first.parent.UNIT, 23), (first.ENTRY, 4)):
            run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
                 "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, unit],
                cwd=folder, check=True, timeout=40)
            entries = list(kernel_bodies(folder, f"#include <{unit}>\n", *flags))
            assert len(entries) == count
            for name, body, ops in entries:
                assert name not in kernels
                kernels[name] = body, ops
        # The warm-up parity ring and the timed columns use different final layers.
        for stem, count, loads, sync in (("11parity_ring", 2606, 1, 1),
                                          ("11folded_ring", 2590, 2, 2),
                                          ("8resident", 3396, 0, 2)):
            for a in (1, 3):
                prefix = f"_ZN{stem}8pipelineILi{a}EEE"
                (body, ops), = [value for key, value in kernels.items() if key.startswith(prefix)]
                print("PTX", stem, a, ops.total())
                assert ops.total() == count
                assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                assert ops["ld.const.b32"] == loads and ops["bar.sync"] == sync
                assert body.count("barrier.sync 1, 512;") == 2
                assert body.count("barrier.sync 2, 512;") == 1
                assert body.count("barrier.sync 3, 256;") == (stem == "8resident")


def reference():
    from gfn_family_column_review import receipt

    original, _ = receipt(first.Trial, confirm.ATTEMPT, confirm.ORIGINAL)
    with redirect_stdout(None):
        scored = first.assess(original)
        confirm.compare_audits(original, scored)
    assert scored[0]
    return original


def assess(trial, report, original):
    from gfn_discovery_resident_receipt import registers
    from gfn_discovery_signed_middle_receipt import SCORED, assess_rows, read
    from gfn_family_column_connected_recount import recount

    assert report["attempt"] != original["attempt"]
    expected = original["trial"].splitlines()[-6:-1]
    assert [int(line.split()[1]) for line in expected] == list(confirm.ENDS)
    required = [expected[0]]*2 + [line for line in expected[1:] for _ in range(4)]
    lines = report["trial"].splitlines()
    assert lines[-19:] == [*required, trial.success], "canonical residues or parity disagree"
    for factor in (1, 3):
        assert lines.count(f"KERNEL K {factor} 60 65536 1") == 1
        assert lines.count(f"KERNEL R {factor} 64 65536 1") == 1
    shortened = dict(report, trial="\n".join(lines[:-19]+[trial.success]))
    orders = tuple(trial.identity["order"])
    rows, boundaries, sensors, setup = read(shortened, orders=orders, success=trial.success,
        registers=registers, reference_end=confirm.REFERENCE_END)
    scored = assess_rows(rows, boundaries, sensors, setup, orders=orders)["R"]
    confirm.compare_audits(report, scored)
    with redirect_stdout(None):
        exact = recount(report)
    totals = {}
    for arm in "KR":
        gpu = sum(rows[r, arm][0] for r in SCORED)
        host = sum(rows[r, arm][1] for r in SCORED)
        totals[arm] = host + sum(sum(boundaries[r, arm]) for r in SCORED)
        print(arm, "GPU, host, inclusive ms", gpu, host, totals[arm])
    print("All 18 canonical states agree. Inclusive saving %", 100*(1-totals["R"]/totals["K"]))
    return (exact[0] and totals["R"] < totals["K"], *exact[1:])


def verify(trial, attempt, original):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from gfn_family_column_review import check_image
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    record, = ledger["history"]
    assert record["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
        data = trial.payload()
        check_header(data[first.parent.HEADER])
    assert report["attempt"] == attempt
    assert report["source"] == {name:sha256(body.encode()).hexdigest() for name, body in data.items()}
    assert report["elf_exit"] == 0 and "V13.0.88" in report["version"]
    image = decompress(b64decode(report["cubin"], validate=True))
    path = "/content/eff-mfaktc-band-"+record["notebook"]+"/quartic-trial"
    canonical = check_image(image, path, report["module"], expected_size=IMAGE_SIZE)
    assert sha256(canonical).hexdigest() == IMAGE_HASH
    print("Attempt, receipt, manifest", attempt, record["report_sha256"], manifest(data))
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], record["released"]-record["started"],
          len(record["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    return assess(trial, report, original)


def main(trial, previous=None):
    gfn_t4.require(__debug__, "enable verification assertions")
    if "--remote" in sys.argv or "--status" in sys.argv:
        return gfn_t4.main(trial, __doc__)
    from gfn_discovery_match_t4 import manifest
    from gfn_family_column_forty_price import evaluate_runs

    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--stage", type=Path)
    args = cli.parse_args()
    original = reference()
    samples = []
    if previous is not None:
        assert trial.identity["order"] == [s[::-1] for s in Trial.identity["order"]]
        assert trial.identity["seed"] != SEED
        samples.append(verify(Trial, previous, original))
        assert evaluate_runs(*samples), "first grant failed"
    attempt = args.verify
    if not attempt:
        data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
        digest = manifest(data)
        print("Manifest", digest)
        preflight(trial, data)
        if args.stage:
            inspect_native(args.stage, data)
        if not args.run:
            return
        from gfn_inverse_t4 import run_free
        gfn_t4.require(digest == args.run, "source drift since preflight")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        attempt = report["attempt"]
    assert attempt != previous
    samples.append(verify(trial, attempt, original))
    return evaluate_runs(*samples)


if __name__ == "__main__":
    main(Trial)

