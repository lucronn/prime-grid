"""Stage or supervise a free T4 comparison of parity, incumbent V and paired controls."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from textwrap import dedent

import gfn_discovery_parity_t4 as parity
import gfn_ring_sustained_t4 as sustained
import gfn_t4


DRIVER = Path(__file__).name
API = "gfn_discovery_match.h"
UNIT = "gfn_discovery_match_trial.cu"
PREPARE = "gfn_discovery_match_prepare.cuh"
EXTRA = (DRIVER, API, UNIT, "gfn_discovery_match_warm.h", "gfn_discovery_parity_restart.h")
SKIP = (gfn_t4.DRIVER, parity.SENSOR, parity.UNIT)
RENAMES = {name: name.replace("gfn_", "gfn_parity_") for name in
           ("gfn_ring_kernel.cuh", "gfn_pair_transform.cuh", "gfn_oriented.cuh", "gfn_dither_ntt.h")}


def manifest(data):
    hashes = {name: sha256(body.encode()).hexdigest() for name, body in data.items()}
    return sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()


def isolate(source):
    """Separate C++ symbols as well as filenames across the two CUDA units."""
    for name, replacement in RENAMES.items():
        source = source.replace(name, replacement)
    names = {"pair_transform": "parity_transform", "ring": "parity_ring",
             "oriented": "parity_oriented", "dither_ntt": "parity_ntt"}
    return re.sub(r"\b("+"|".join(names)+r")\b", lambda m: names[m[0]], source)


def prepare(source):
    """Keep the original oracle, witness, prefix and seven damage controls."""
    from gfn_five_sources import _replace

    before, timing = source.split("    GpuSensor sensor;")
    cleanup = timing[timing.index("    for (auto* p : draws)"):timing.index('    std::printf("CHAIN END')]
    before = _replace(before, '#include "gfn_warp_sensor.cuh"', "")
    # Keep the two snapshots and three arms alive until the last replay.
    start = before.index("    const auto restore = ")
    end = before.index("    const auto match = ", start)
    restore = dedent(before[start:end]).replace("const auto restore = [&]", "void restore").rstrip(";\n")
    before = before[:start]+before[end:]
    declarations = """
Bank* roots;
U* work;
U* alarm;
U* start[2];
uint8_t* start_bits[2];
uint16_t* draws[2];
Buffers arms[3];
"""
    for declaration in declarations.strip().splitlines():
        name = declaration.split()[1].rstrip(";")
        if "[" in name:
            before = _replace(before, "    "+declaration+"\n", "")
        else:
            before = _replace(before, "auto* "+name+" = allocate", name+" = allocate")
    before = _replace(before, "void trial() {", declarations+restore+"\n\nvoid prepare_warm() {")
    before = _replace(before, "    parity_segment::resources();", r"""    parity_segment::resources();
    for (int a : {1,3}) {
        auto kernel = a==1 ? ring::pipeline<1> : ring::pipeline<3>;
        cudaFuncAttributes attr{};
        check(cudaFuncGetAttributes(&attr,kernel));
        int active = 0;
        check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(
            &active,kernel,ring::block_threads,ring::shared_bytes));
        std::printf("PARITY KERNEL %d %d %d %d\n",a,attr.numRegs,int(ring::shared_bytes),active);
    }""")
    before = _replace(before, "        commit(phase);", r"""        commit(phase);
        std::vector<U> host(words);
        std::vector<uint8_t> bits(length);
        check(cudaMemcpy(host.data(),start[phase],bytes,cudaMemcpyDeviceToHost));
        check(cudaMemcpy(bits.data(),start_bits[phase],length,cudaMemcpyDeviceToHost));
        match_warm::check(host.data(),bits.data());
        std::printf("WARM %d %08X 2\n",phase,prefix);""")
    return before+"}\n\nvoid free_buffers() {\n"+cleanup+"}\n} // namespace\n"


def replay(source):
    """The untimed setup still checks the original octet and V independently."""
    from gfn_five_sources import _replace

    source = _replace(source, 'check_image(live_image(current),expected,boundary.alarm,"octet replay mismatch");',
                      """SoakImage primary{current.vector.input,current.paired.input,current.vector.input};
        check_image(primary,expected,boundary.alarm,"V replay mismatch");""")
    source = _replace(source, "current.duplicate.input,current.octet.input",
                      "current.duplicate.input,current.vector.input")
    source = _replace(source, "    check_all(start);",
                      "    check_all(start);\n    parity_match::begin(round,phase);")
    source = _replace(source, "measure(current.octet)", "parity_match::measure(part,count)")
    return _replace(source, "    check_all(finish);", "    check_all(finish);\n    parity_match::end();")


def configuration(point):
    original = sustained.configuration(point)
    additions = tuple(RENAMES.get(k, k) for k in parity.Trial.files if k not in SKIP)

    class Trial(original):
        name = "gfn-discovery-match-"+point
        driver = DRIVER
        files = (*original.files, *additions, *EXTRA, PREPARE)
        identity = dict(original.identity, calibration=name)
        success = "PASS DISCOVERY MATCH"

        @staticmethod
        def payload():
            from gfn_discovery_parity_native import MANIFESTS as native
            from gfn_five_sources import _replace
            from gfn_ring_sustained_replay import MANIFESTS

            data = original.payload()
            other = parity.Trial.payload()
            gfn_t4.require(manifest(data) in MANIFESTS[point] and manifest(other) == native["parity"],
                           "comparison source drift")
            gfn_t4.require(len(set(Trial.files)) == len(Trial.files), "duplicate trial source")
            for key, body in other.items():
                if key not in SKIP:
                    data[RENAMES.get(key, key)] = body if key.endswith(".py") else isolate(body)
            data[PREPARE] = isolate(prepare(other[parity.UNIT]))
            for key in EXTRA:
                data[key] = (gfn_t4.DIR/key).read_text()
            unit = "gfn_pair_trial.cu"
            data[unit] = f'#include "{API}"\n'+_replace(data[unit], original.success, Trial.success)
            cross = "gfn_warp_cross.cuh"
            data[cross] = replay(data[cross])
            soak = "gfn_warp_soak.cuh"
            data[soak] = _replace(data[soak], "    GpuSensor sensor;",
                                  "    parity_match::prepare();\n    GpuSensor sensor;")
            data[soak] = _replace(data[soak], "    check(cudaFree(storage));",
                                  "    parity_match::release();\n    check(cudaFree(storage));")
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = original.build(compiler, local_gmp)
            command.insert(command.index("gfn_pair_trial.cu"), "-I.")
            command.insert(command.index("gfn_pair_trial.cu")+1, UNIT)
            return command

    return Trial


def main():
    if not __debug__:
        raise RuntimeError("enable trial assertions")
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        return gfn_t4.main(configuration(POINT), __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("--point", choices=("four", "one"), required=True)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run", action="store_true")
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    trial = configuration(args.point)
    if args.status:
        sys.argv[1:] = ["--status"]
        return gfn_t4.main(trial, __doc__)
    if args.run:
        from gfn_discovery_match_receipt import MANIFESTS, verify
        from gfn_inverse_t4 import run_free

        data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
        gfn_t4.require(manifest(data) in MANIFESTS[args.point], "unregistered trial sources")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify(args.point, report["attempt"])
    if args.verify:
        from gfn_discovery_match_receipt import verify
        return verify(args.point, args.verify)
    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    print("Files", len(data), "manifest", manifest(data))


if __name__ == "__main__":
    main()
