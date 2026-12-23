"""Generate the parity-aware square loop and record its CUDA host launches."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_shift_launch as shift
from gfn_five_sources import _replace


HEADER = "gfn_discovery_parity_segment.cuh"


VALIDATE = r"""
inline void validate(const Buffers& engine, const unsigned* multipliers, int count) {
    if (!multipliers || count <= 0)
        throw std::invalid_argument("incomplete parity slice");
    struct Region { uintptr_t first, last; };
    const auto region = [](const auto* pointer, size_t elements) {
        const auto first = reinterpret_cast<uintptr_t>(pointer);
        const auto extent = elements*sizeof(*pointer)-1;
        if (!first || first % alignof(decltype(*pointer)) || first > UINTPTR_MAX-extent)
            throw std::invalid_argument("invalid parity buffer");
        return Region{first, first+extent};
    };
    const Region buffers[] = {
        region(engine.input, pair_transform::words),
        region(engine.work, pair_transform::words),
        region(engine.roots, pair_transform::fields),
        region(engine.draws, pair_transform::size),
        region(engine.parity, pair_transform::size),
        region(engine.next, pair_transform::size)
    };
    for (size_t i = 0; i < std::size(buffers); ++i)
        for (size_t j = 0; j < i; ++j)
            if (buffers[i].first <= buffers[j].last && buffers[j].first <= buffers[i].last)
                throw std::invalid_argument("overlapping parity buffers");
    for (int i = 0; i < count; ++i)
        if (multipliers[i] != 1 && multipliers[i] != 3)
            throw std::invalid_argument("unsupported parity multiplier");
}

"""


def segment():
    """Use the existing launch geometry and resource gates with two parity planes."""
    source = Path(__file__).with_name(shift.HEADER).read_text()
    source = source.replace("shift_segment", "parity_segment")
    source = _replace(source, "#include <stdexcept>", "#include <iterator>\n#include <stdexcept>\n#include <utility>")
    source = _replace(source, "    const uint16_t* draws;", """    const uint16_t* draws;
    // One byte per digit. Keep this owner across successive slices.
    uint8_t* parity;
    uint8_t* next;""")
    start = source.index("inline void validate(")
    end = source.index("// Both arms consume", start)
    source = source[:start]+VALIDATE+source[end:]
    assert source.count("Buffers engine,") == 3
    source = source.replace("Buffers engine,", "Buffers& engine,")
    source = _replace(source, "&engine.draws};", "&engine.draws, &engine.parity, &engine.next};")
    assert source.count("engine.draws, engine.input);") == 2
    source = source.replace("engine.draws, engine.input);",
                            "engine.draws, engine.input, engine.parity, engine.next);")
    return _replace(source, "        }\n    }\n}\n\ninline void advance", """        }
        // CUDA copies the pointer values on launch. All consumers use the same stream.
        std::swap(engine.parity, engine.next);
    }
}

inline void advance""")


PLANES = r"""
constexpr uintptr_t page = 0x50000000u;
constexpr size_t digits = pair_transform::size;
uint8_t* const planes[] = {reinterpret_cast<uint8_t*>(page), reinterpret_cast<uint8_t*>(page+digits)};
int transitions = 0, rejected = 0;
bool fail_cooperative = false;

void record_planes(const void* current, const void* next) {
    assert(current == planes[transitions%2] && next == planes[1-transitions%2]);
    ++transitions;
}
"""


CONTROLS = r"""
    // Invalid calls must fail before the first launch or ownership change.
    const auto invalid = [&](Buffers test) {
        for (bool fused : {false, true}) {
            const auto prior = test;
            reject([&] { measure(test, bits, 2, fused); });
            assert(test.parity == prior.parity && test.next == prior.next);
        }
    };
    for (auto member : {&Buffers::parity, &Buffers::next}) {
        auto test = image;
        test.*member = nullptr;
        invalid(test);
        for (uintptr_t address : {0x10000000u+sizeof(unsigned)*pair_transform::words-1,
                                  0x20000000u-digits+1, 0x30000000u+sizeof(Bank)*pair_transform::fields-1,
                                  0x40000000u+sizeof(uint16_t)*digits-1, UINTPTR_MAX-digits+2}) {
            test.*member = reinterpret_cast<uint8_t*>(address);
            invalid(test);
        }
    }
    auto alias = image;
    alias.next = alias.parity;
    invalid(alias);
    alias.next = reinterpret_cast<uint8_t*>(page+digits-1);
    invalid(alias);
    alias.next = reinterpret_cast<uint8_t*>(page-digits+1);
    invalid(alias);
    alias = image;
    alias.input = reinterpret_cast<unsigned*>(0x10000001u);
    invalid(alias);
    reject([&] { advance(image, nullptr, 2, true); });
    assert(trace.empty() && transitions == 0);
    fail_cooperative = true;
    reject([&] { advance(image, bits, 2, true); });
    fail_cooperative = false;
    assert(trace == "FM" && image.parity == planes[0] && image.next == planes[1]);
    trace.clear();
"""


HANDOFF = r"""
    // An odd prefix leaves the other plane current across two even slices.
    const int before = transitions;
    trace.clear();
    advance(image, bits, 33, true);
    assert(image.parity == planes[1]);
    const auto even_ms = measure(image, bits, 32, false);
    assert(even_ms == 33./32 && image.parity == planes[1]);
    advance(image, bits, 32, true);
    assert(image.parity == planes[1]);
    const auto odd_ms = measure(image, bits, 33, false);
    assert(odd_ms == 1. && image.parity == planes[0] && image.next == planes[1]);
    // Each measurement records start, end and synchronize markers.
    assert(transitions == before+130 && trace.size() == 394+6 && events == 0);
    std::puts("Connected 33/32/32/33 handoff, 394 launches, 130 parity transitions");
"""


def recorder():
    """Inspect actual launch arguments independently of the Buffers owner."""
    source = shift.RECORDER.replace(shift.HEADER, HEADER).replace("shift_segment", "parity_segment")
    source = _replace(source, "Buffers image{", PLANES+"\nBuffers image{")
    source = _replace(source, "(0x40000000u)};", "(0x40000000u), planes[0], planes[1]};")
    source = _replace(source, "assert(events == 0);", "assert(events == 0);\n        ++rejected;")
    source = _replace(source, "(id == 1 ? 2 : 3)", "(id >= 3 ? 5 : id == 1 ? 2 : 3)")
    source = _replace(source, "    args.clear();", """    if (id >= 3) record_planes(args[3], args[4]);
    args.clear();""")
    source = _replace(source, "    trace += id == 5", """    if (fail_cooperative) return 1;
    record_planes(*static_cast<uint8_t**>(a[3]), *static_cast<uint8_t**>(a[4]));
    trace += id == 5""")
    source = _replace(source, "    assert(trace.empty());", CONTROLS)
    source = _replace(source, "                advance(image, bits, n, fused);", """                const int start = transitions;
                advance(image, bits, n, fused);
                assert(transitions == start+n);
                assert(image.parity == planes[transitions%2] && image.next == planes[1-transitions%2]);""")
    source = _replace(source, "                ++trials;", """                assert(transitions == start+2*n);
                assert(image.parity == planes[transitions%2] && image.next == planes[1-transitions%2]);
                ++trials;""")
    source = _replace(source, "rejected controls 5", "parity transitions %d, rejected controls %d")
    return _replace(source, "trials, launches);", "trials, launches, transitions, rejected);\n"+HANDOFF)


def check(folder, data):
    for name, body in data.items():
        (folder/name).write_text(body)
    (folder/HEADER).write_text(segment())
    (folder/"cuda_runtime.h").write_text(shift.RUNTIME+shift.WARP+shift.EXTRA+shift.SHUFFLE+shift.HOST)
    (folder/"cooperative_groups.h").write_text(shift.STUB)
    command = [shift.CLANG, "-std=c++17", "-I", str(folder), "-x", "cuda",
               "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib"]
    source = recorder()
    run([*command, "-fsyntax-only", "-"], cwd=folder, input=source, text=True, check=True, timeout=30)
    run([*command, "--cuda-host-only", "-c", "-", "-o", "launch.o"], cwd=folder, input=source,
        text=True, check=True, timeout=30)
    run(["/usr/bin/clang++", "launch.o", "-o", "launch"], cwd=folder, check=True, timeout=20)
    run([folder/"launch"], cwd=folder, check=True, timeout=5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable parity launch checks")
    from gfn_discovery_parity_kernel import sources

    with TemporaryDirectory() as tmp:
        check(Path(tmp), sources())
