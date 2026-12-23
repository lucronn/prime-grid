"""Integrate the eight-column cooperative boundary in the parity launch recorder."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_parity_launch as parity
from gfn_discovery_parity_extremes import setup
from gfn_discovery_resident import HEADER, payload
from gfn_five_sources import _replace


def segment():
    """Retain the exterior and middle launches and the two-plane handoff."""
    source = _replace(parity.segment(), "#include <gfn_ring_kernel.cuh>", f"#include <{HEADER}>")
    source = source.replace("ring::block_threads", "resident::rows")
    source = source.replace("ring::shared_bytes", "resident_bytes").replace("ring::", "resident::")
    source = _replace(source, "static_assert(resident::blocks == 40 && resident::rows == 1024",
                      """constexpr int resident_bytes = resident::shared_words*sizeof(resident::S);
static_assert(resident::blocks == 40 && resident::rows == 512""")
    source = _replace(source, "attr.numRegs > 64", "attr.numRegs > 128")
    source = _replace(source, "int count) {", "int count, bool cooperative = true) {")
    source = _replace(source, "    struct Region {", """    // The final carry is scalar. Only a second cooperative carry writes
    // the original input plane after the first swap. The staged pairs
    // occupy eight-byte slots in the work image.
    if (cooperative && count > 1 &&
        (reinterpret_cast<uintptr_t>(engine.work)%8 ||
         reinterpret_cast<uintptr_t>(engine.draws)%16 ||
         reinterpret_cast<uintptr_t>(engine.parity)%(count > 2 ? 8 : 4) ||
         reinterpret_cast<uintptr_t>(engine.next)%8))
        throw std::invalid_argument("misaligned resident buffer");
    struct Region {""")
    assert source.count("validate(engine, multipliers, count);") == 2
    return source.replace("validate(engine, multipliers, count);",
                          "validate(engine, multipliers, count, cooperative);")


ALIGNMENT = """
    const unsigned sample[] = {1, 3, 1};
    auto bad = image;
    const auto misaligned = [&](int count) {
        const auto before = bad;
        reject([&] { advance(bad, sample, count, true); });
        reject([&] { measure(bad, sample, count, true); });
        assert(bad.parity == before.parity && bad.next == before.next);
        validate(bad, sample, count, false);
        validate(bad, sample, 1, true);
    };
    bad.work = reinterpret_cast<unsigned*>(0x20000004u);
    misaligned(2);
    bad = image;
    bad.draws = reinterpret_cast<const uint16_t*>(0x40000008u);
    misaligned(2);
    bad = image;
    bad.next = reinterpret_cast<uint8_t*>(0x60000004u);
    misaligned(2);
    bad = image;
    bad.parity = reinterpret_cast<uint8_t*>(0x60000002u);
    misaligned(2);
    bad.parity = reinterpret_cast<uint8_t*>(0x60000004u);
    validate(bad, sample, 2, true);
    misaligned(3);
    assert(trace.empty() && transitions == 0);
"""


def recorder():
    """Check the dimensions and simulate shortages on each multiplier independently."""
    source = parity.recorder().replace("ring::pipeline", "resident::pipeline")
    source = source.replace("resident[", "capacity[")
    source = _replace(source, "1024, 1024", "512, 512")
    source = _replace(source, "b.x == 1024", "b.x == 512")
    source = _replace(source, "bool opted[7]", "int limited = -1, fault = 0;\nbool opted[7]")
    source = _replace(source, "a->numRegs = 64;", "a->numRegs = id >= 5 ? 128 : 64;")
    source = _replace(source, "    return 0;\n}\ntemplate<class F> int cudaOccupancy", """
    if (id == limited) {
        if (fault == 0) ++a->numRegs;
        if (fault == 1) a->localSizeBytes = 4;
        if (fault == 2) a->sharedSizeBytes = 4;
        if (fault == 3) --a->maxDynamicSharedSizeBytes;
    }
    return 0;
}
template<class F> int cudaOccupancy""")
    source = _replace(source, "    short_grid = true;", """    for (limited = 5; limited <= 6; ++limited)
        for (fault = 0; fault < 4; ++fault) reject(resources);
    limited = -1;
    short_grid = true;""")
    source = _replace(source, "bool fail_cooperative = false;", "int failed_role = -1;")
    source = _replace(source, "    fail_cooperative = true;", ALIGNMENT+"    failed_role = 5;")
    source = _replace(source, "    fail_cooperative = false;", "    failed_role = -1;")
    source = _replace(source, "if (fail_cooperative) return 1;", "if (id == failed_role) return 1;")
    source = _replace(source, "bits[66]", "bits[1584]")
    source = _replace(source, "32, 33, 64, 66}", "3, 32, 33, 64, 66, 1584}")
    return _replace(source, "    std::printf(\"Matched timed", """    // Fail the second boundary. The first accepted launch owns the output plane.
    trace.clear();
    auto partial = image;
    const int prior = transitions;
    failed_role = 6;
    reject([&] { advance(partial, sample, 3, true); });
    assert(trace == "FMaM" && transitions == prior+1);
    assert(partial.parity == planes[1] && partial.next == planes[0]);
    transitions = prior;
    failed_role = -1;
    std::printf("Matched timed""")


def check(folder):
    data = payload()
    data[parity.HEADER] = segment()
    setup(folder, data)
    with (folder/"cuda_runtime.h").open("a") as stream:
        stream.write(parity.shift.HOST)
    command = [parity.shift.CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
               "-nocudainc", "-nocudalib"]
    source = recorder()
    for flags in (["-fsyntax-only"], ["--cuda-host-only", "-c", "-o", "launch.o"]):
        run([*command, *flags, "-"], cwd=folder, input=source, text=True, check=True, timeout=30)
    run(["/usr/bin/clang++", "launch.o", "-o", "launch"], cwd=folder, check=True, timeout=20)
    run([folder/"launch"], cwd=folder, check=True, timeout=5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the launch checks")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
