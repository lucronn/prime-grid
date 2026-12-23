"""Record all three middle paths with the SDK-free CUDA host runtime."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_shift_launch as launch
from gfn_five_sources import _replace


CASES = r"""
int main() {
    constexpr Path paths[] = {Path::original, Path::mixed, Path::padded};
    for (limited = 0; limited < 9; ++limited) reject(resources);
    limited = -1;
    for (bool& q : queried) q = false;
    resources();
    for (bool q : queried) assert(q);

    unsigned bits[66] = {1, 3};
    reject([&] { measure(image, bits, 2, static_cast<Path>(9)); });
    for (Path path : paths) {
        trace.clear();
        auto overlap = image;
        const auto offset = (pair_transform::words-1)*sizeof(unsigned);
        overlap.work = reinterpret_cast<unsigned*>(uintptr_t(image.input)+offset);
        reject([&] { measure(overlap, bits, 1, path); });
        reject([&] { measure(image, nullptr, 1, path); });
        reject([&] { measure(image, bits, 0, path); });
        reject([&] { measure(image, bits, 3, path); });
        assert(trace.empty() && !events);
        fail_launch = true;
        reject([&] { measure(image, bits, 2, path); });
        assert(trace == "[F");
        fail_launch = false;
        trace.clear();
        fail_cooperative = true;
        reject([&] { measure(image, bits, 2, path); });
        assert(trace.size() == 4 && trace.back() == 'a');
        fail_cooperative = false;
        for (float bad : {0.f, -1.f, INFINITY, NAN}) {
            duration = bad;
            reject([&] { measure(image, bits, 2, path); });
        }
        duration = 33.f;
    }
    assert(rejections == 40);
    created = elapsed = 0;
    for (int n : {1, 2, 28, 32, 33, 64, 66}) {
        for (int mode = 0; mode < 4; ++mode) {
            for (int i = 0; i < n; ++i)
                bits[i] = mode < 2 ? 1+2*mode : 1+2*((i+mode)%2);
            for (int arm = 0; arm < 3; ++arm) {
                std::string expected = "F";
                for (int i = 0; i < n; ++i) {
                    expected += "MRP"[arm];
                    if (i+1 < n) expected += bits[i] == 3 ? 'b' : 'a';
                    else expected += bits[i] == 3 ? "I3" : "I1";
                }
                trace.clear();
                advance(image, bits, n, paths[arm]);
                assert(trace == expected && !events && created == 2*trials && elapsed == trials);
                trace.clear();
                const double ms = measure(image, bits, n, paths[arm]);
                ++trials;
                assert(trace == "["+expected+"]!" && ms == 33./n && !events);
                assert(created == 2*trials && elapsed == trials);
                launches += 2*int(expected.size());
            }
        }
    }
    std::printf("Matched timed/untimed schedules %d, launches %d, events %d, rejected controls %d\n",
                trials, launches, created, rejections);
}
"""


def recorder():
    """Give each middle a distinct symbol while retaining the original argument checks."""
    source = launch.RECORDER.split("int main() {")[0]
    start = source.index("    reinterpret_cast<const void*>(ring::pipeline<3>)")
    end = source.index("std::string trace;")
    source = source[:start] + """
    reinterpret_cast<const void*>(ring::pipeline<3>),
    reinterpret_cast<const void*>(pair_transform::mixed::middle),
    reinterpret_cast<const void*>(pair_transform::padded::middle)
};
constexpr int lanes[] = {512, 256, 512, 256, 256, 1024, 1024, 256, 256};
constexpr int resident[] = {2, 3, 2, 2, 2, 1, 1, 3, 3};
bool opted[9] = {}, queried[9] = {}, fail_launch = false, fail_cooperative = false;
int events = 0, trials = 0, launches = 0, limited = -1, rejections = 0;
int created = 0, elapsed = 0;
float duration = 33.f;
""" + source[end:]
    source = _replace(source, "i < 7;", "i < 9;")
    source = _replace(source, "assert(events == 0);", "assert(events == 0); ++rejections;")
    source = _replace(source, "assert(id >= 5 && key", "assert((id == 5 || id == 6) && key")
    source = _replace(source, "assert(threads == lanes[id] && bytes == (id >= 5 ? 65536 : 0) && opted[id] == (id >= 5));",
                      """const bool pipeline = id == 5 || id == 6;
    assert(threads == lanes[id] && bytes == (pipeline ? 65536 : 0) && opted[id] == pipeline);""")
    source = _replace(source, "short_grid && id == 6 ? 0 : resident[id]", "resident[id] - (id == limited)")
    source = _replace(source, """const int id = role(kernel);
    assert(id < 5 && queried[id]);""", """const int symbol = role(kernel);
    const int id = symbol >= 7 ? 1 : symbol;
    assert(id < 5 && queried[symbol]);""")
    source = _replace(source, '"FMI13"[id]', '"FMI13abRP"[symbol]')
    source = _replace(source, "trace += id == 5 ? 'a' : 'b';\n    return 0;",
                      "trace += id == 5 ? 'a' : 'b';\n    return fail_cooperative;")
    source = _replace(source, "*event = reinterpret_cast", "++created;\n    *event = reinterpret_cast")
    return _replace(source, "*ms = 33.f;", "++elapsed;\n    *ms = duration;") + CASES


def check(data):
    """Compile the delivered header and observe the calls emitted by Clang."""
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        (folder/"cuda_runtime.h").write_text(launch.RUNTIME + launch.WARP + launch.EXTRA +
                                             launch.SHUFFLE + launch.HOST)
        (folder/"cooperative_groups.h").write_text(launch.STUB)
        command = [launch.CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
                   "-nocudainc", "-nocudalib", "--cuda-host-only", "-c", "-", "-o", "launch.o"]
        run(command, cwd=folder, input=recorder(), text=True, check=True, timeout=20)
        run(["/usr/bin/clang++", "launch.o", "-o", "launch"], cwd=folder, check=True, timeout=20)
        run([folder/"launch"], cwd=folder, check=True, timeout=5)


if __name__ == "__main__":
    from gfn_discovery_middle_trial import Trial

    check(Trial.payload())
