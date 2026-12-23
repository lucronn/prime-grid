"""Stage local readiness handoffs for the fixed-pitch GFN pipeline."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import gfn_skip_rotor as rotor
from gfn_five_sources import _replace
from gfn_skip_held import front, moved


ARMS = ("separate", "combined")
PIN = "62404e2c5cf173bf87150533a8c76be0f817e56daf991362b1098459f7119438"
COLUMN = "template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns"
MIDDLE = "__global__ void __launch_bounds__(256,3) middle"
PIPELINE = "template<int A>\n__global__ void __launch_bounds__(threads,2) pipeline"
HELPERS = """PAIR_INLINE U observe(const U* flag) {
    U generation;
    asm volatile("ld.acquire.gpu.global.u32 %0, [%1];"
                 : "=r"(generation) : "l"(__cvta_generic_to_global(flag)) : "memory");
    return generation;
}

PAIR_INLINE void publish(U* flag, U generation) {
    asm volatile("st.release.gpu.global.u32 [%0], %1;"
                 :: "l"(__cvta_generic_to_global(flag)), "r"(generation) : "memory");
}

template<int Count, int Stride>
PAIR_INLINE void await_group(const U* flags, U generation) {
    const int lane = threadIdx.x&31;
    static_assert(Count > 0 && Count <= 32 && (Count-1)*Stride < 32);
    for (;;) {
        const bool ready = lane >= Count || observe(flags+Stride*lane) >= generation;
        if (__all_sync(0xffffffffu,ready)) break;
    }
}

"""
RELEASE = """        // All input loads precede the transpose. Only the first 124
        // regular tiles have their slot reused by a later inverse.
        if (lane == 0 && tile < 124) publish(flag,U(tile+2));
"""
ACQUIRE = """        // Read the wide input before waiting for the narrow destination.
        // The held inverse uses tile -1 and its private fourth slot.
        if (lane == 0 && tile >= 3) {
            while (observe(flag) < U(tile-1)) {}
        }
"""


def layout(source):
    start = source.index(COLUMN)
    stop = source.index(MIDDLE, start)
    body = _replace(source[start:stop], "S* scratch) {", "S* scratch, U* flag, int tile) {")
    barrier = "        __syncthreads();\n"
    forward, inverse, end = body.split(barrier)
    body = forward+barrier+RELEASE+inverse+ACQUIRE+barrier+end
    return source[:start]+HELPERS+body+source[stop:]


def pipeline(arm, point, transform, header):
    assert arm in ARMS
    data = rotor.sources("flat", point)
    data[front.LAYOUT] = transform(data[front.LAYOUT])
    ring = data[front.RING].split(PIPELINE)[0]
    ring = _replace(ring, "constexpr int scratch_words = (slots+1)*fields*plane;",
                    """constexpr int slot_words = (slots+1)*fields*plane;
constexpr int scratch_words = slot_words+96;
static_assert(slot_words == 720896 && scratch_words == 720992);
constexpr bool combine_wait = """ + ("true" if arm == "combined" else "false") + ";")
    data[front.RING] = ring+header.read_text()
    return data


def sources(arm, point):
    return pipeline(arm, point, layout, Path(__file__).with_suffix(".cuh"))


def stage(root, arms=ARMS, generate=sources):
    for arm in arms:
        for point in moved.POINTS:
            data = generate(arm, point)
            folder = root/f"{arm}_{point}"
            folder.mkdir(parents=True)
            moved.stage(folder, data)
            print(folder.name, moved.fingerprint(data))


def native_digest(root, generate, arms=ARMS):
    """Bind the source, both disassemblies, resource usage and native bytes."""
    from gfn_skip_held_sass import boundary_counts
    from gfn_skip_scale_sass import EXIT

    pin = sha256()
    for arm in arms:
        for point in moved.POINTS:
            folder = root/f"{arm}_{point}"
            data = generate(arm, point)
            assert all((folder/name).read_bytes() == body.encode() for name, body in data.items())
            assert (folder/"exit.cu").read_text() == EXIT
            pin.update(moved.fingerprint(data).encode())
            for name in ("square.cubin", "exit.cubin"):
                pin.update(sha256((folder/name).read_bytes()).digest())
            _, _, exits = boundary_counts(folder)
            assert exits == {1: 158038725, 3: 158038725}
    return pin.hexdigest()


def check_files(root):
    assert native_digest(root, sources) == PIN
    print("Signal sources and native binaries", PIN)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if args.check:
        check_files(args.root)
    else:
        stage(args.root)
