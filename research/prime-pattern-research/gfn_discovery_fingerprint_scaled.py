"""Replay and time a scaled nine-level prefix against the frozen fingerprint arm."""

from argparse import ArgumentParser
from array import array
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_fingerprint_host import PRIMARY, compare, measure
from gfn_discovery_fingerprint_prefix import EXTRA, prefix
from gfn_discovery_fingerprint_preflight import BOUNDARIES, layout
from gfn_discovery_fingerprint_receipt import group
from gfn_discovery_fingerprint_t4 import HEADER, configuration, grid, windows
from gfn_discovery_grid_preflight import BUILTINS, HOST, RUNTIME, SERIAL_GATE, serial
from gfn_discovery_grid_reference import fold
from gfn_discovery_match_t4 import manifest
from gfn_five_sources import _replace


# Audit-only values. Starting at a Montgomery unit, raise 2 or its inverse
# to the absolute common shift. Never take this path in benchmark windows.
AUDIT = r"""
__device__ Digits correction(const Position& p, bool negative) {
    const Big unit = p.one.value();
    const Big half = (unit+((unit&1) ? p.q : 0)) >> 1;
    const Big twice = unit+unit;
    Digits base(negative ? half : (twice>=p.q ? twice-p.q : twice));
    Digits result = p.one;
    #pragma unroll 1
    for (W power=W(41340)<<18; power; power>>=1) {
        if (power&1) result = p.multiply(result,base);
        base = p.multiply(base,base);
    }
    return result;
}
"""

PREPARE = r"""    // Keep the 20- and 18-square ladders in separate warps.
    for (U lane=start; lane<126; lane+=step) {
        if (lane>=58 && lane<64) continue;
        const U i = lane<58 ? lane : lane-6;
        const bool spare = lane==125;
        Digits z = spare ? p.scale : grid.raw[multiplier==5][i];
        const U extra = U(spare);
        z = inverse_gate::square(z,p.modulus,0);
        z = inverse_gate::square(z,p.modulus,0);
        z = inverse_gate::square(z,p.modulus,extra);
        z = inverse_gate::square(z,p.modulus,extra);
        #pragma unroll 1
        for (U n=4; n<(lane<58 ? 20u : 18u); ++n)
            z = inverse_gate::square(z,p.modulus,0);
        const Big v = z.value();
        table.put(spare ? 340 : grid.slots[i],Digits(v>=p.q ? v-p.q : v));
    }
"""

# The archive's check count alone does not identify the false plant.
# Count its exact rejection separately, and test a compensating extra check.
REJECTION = r"""
    bool complete_plants() const {
        return hits==2 && checks>=3 && rejected==1;
    }
"""
NEGATIVE = r"""
    Output masked_false{};
    masked_false.hits = 2;
    masked_false.checks = 7;
    require(!masked_false.complete_plants(),"unrelated checks concealed a missed false plant");
    masked_false.rejected = 1;
    require(masked_false.complete_plants(),"rejected control was not counted");
    masked_false.rejected = 2;
    require(!masked_false.complete_plants(),"duplicate false plant");
"""


def extend_grid(data):
    """Append the new fields so every original offset is still valid."""
    layout(data[grid.TABLE])
    words = array("I", bytes.fromhex(data[grid.TABLE]))
    slots, stops, steps = prefix(words)
    assert EXTRA == 340 and slots == list(words[135:254])
    header = data[grid.HEADER]
    unit = data[grid.UNIT]
    old_bytes, old_hash = 4*len(words), fold(words)
    seeds = words[16:135]
    words.extend(stops)
    words.extend(steps)
    # Precompute the ordinary and synthetic ladders in radix 2^29.
    for m in (1, 5):
        for i, seed in enumerate(seeds):
            v = seed**2 << 22 if i < 58 else (m*seed//2)**8
            assert 0 < 3*v < 1 << 87
            words.extend((v >> j) & ((1 << 29)-1) for j in (0, 29, 58))
    data[grid.TABLE] = words.tobytes().hex()
    header = _replace(header, f"table_hash = {old_hash}ULL", f"table_hash = {fold(words)}ULL")
    data[grid.HEADER] = _replace(header, f"table_bytes = {old_bytes}", f"table_bytes = {4*len(words)}")
    fields = (f"\n    U next_stops[{len(stops)}], next_steps[{len(steps)}];"
              "\n    Digits raw[2][119];")
    marker = "unsigned char inside[side][stride];"
    data[grid.UNIT] = _replace(unit, marker, marker+fields)


def scaled(header):
    """Share the frozen insertion, lookup, pair scheduling and confirmation."""
    body = _replace(header, "namespace fingerprint {", "namespace scaled {\n"+AUDIT)
    body = _replace(body, "} // namespace fingerprint", "} // namespace scaled")
    begin = body.index("    for (U i=start; i<119;")
    end = body.index("    U first = 0;", begin)
    body = body[:begin]+PREPARE+body[end:]
    body = _replace(body, "level<levels", "level<9")
    body = _replace(body, "grid.stops[level]", "grid.next_stops[level]")
    body = _replace(body, "grid.steps[i]", "grid.next_steps[i]")
    body = _replace(body, "const Digits z = p.multiply(Digits(x),Digits(original));",
                    "const Digits key = p.multiply(Digits(x),Digits(original));\n"
                    "        const Digits z = p.multiply(key,correction(p,false));")
    return _replace(body, "const Big x = z.value(), u = inverse*p.one.value();",
                    "const Big x = p.multiply(z,correction(p,true)).value();\n"
                    "            const Big u = inverse*p.one.value();")


def paired(source):
    trial = configuration(0)
    data = ({name: (source/name).read_text() for name in trial.files}
            if source else trial.payload())
    if manifest(data) != PRIMARY:
        raise ValueError("Expected the frozen fingerprint primary")
    extend_grid(data)
    unit = _replace(data[grid.UNIT], "Print hits, checks, errors; };",
                    "Print hits, checks, errors, rejected;\n"+REJECTION+"};")
    unit = _replace(unit, "result.hits==2 && result.checks>=3", "result.complete_plants()")
    unit = _replace(unit, "if (arm) fingerprint::screen", "if (arm) scaled::screen")
    unit = _replace(unit, "else join<true>", "else fingerprint::screen")
    data[grid.UNIT] = _replace(unit, 'resources("cached",join<true>,threads);',
                              'resources("scaled",scaled::screen,threads);')
    hit = "if (at<capacity) records[at] = {k,i,j};\n                    }"
    checked = _replace(data[HEADER], hit, hit+" else if (plant && i==2) {\n"
                       "                        atomicAdd(&out->rejected,1ULL);\n"
                       "                    }")
    data[HEADER] = checked+"\n"+scaled(checked)
    return data


def preflight(folder, data, parse_group=group):
    """Compile the exact CUDA payload before switching to the single-lane replay."""
    for name, body in data.items():
        (folder/name).write_text(body)
    (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
    run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I.", "-x", "cuda",
         "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-include", "cuda_runtime.h",
         "-fsyntax-only", grid.UNIT], cwd=folder, check=True, timeout=30)
    gate = _replace(SERIAL_GATE, "if (arm) join<true>", "if (arm) scaled::screen")
    gate = _replace(gate, "else join<false>", "else fingerprint::screen")
    (folder/HEADER).write_text("#define FINGERPRINT_SERIAL\n"+data[HEADER])
    serial(folder, data, serial_gate=gate, parse_group=parse_group, setup=BOUNDARIES+NEGATIVE)
    print("Passed CUDA syntax and 14 pairs including 13 individual false rejections per arm")
    return gate


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, help="Frozen primary source archive")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--time", action="store_true", help="Time the five primary windows after checks")
    mode.add_argument("--replication", action="store_true", help="Time 16 fresh windows against both controls")
    args = cli.parse_args()
    data = paired(args.source)
    print("Paired payload", manifest(data))
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        gate = preflight(folder, data)
        if args.time:
            schedule = [item for item in windows(0) if item[0] in (71, 75, 79, 83)]
            assert len(schedule) == 5
            compare(measure(data, folder, schedule, dispatch=gate), schedule)
        if args.replication:
            schedule = windows(2)
            starts = sorted(k for index in range(3) for _, k, _ in windows(index))
            assert len(starts) == 48 and all(b-a >= grid.WIDTH for a, b in zip(starts, starts[1:]))
            print("Fingerprint versus scaled")
            compare(measure(data, folder, schedule, dispatch=gate), schedule)
            print("Cached versus scaled")
            cached = _replace(gate, "else fingerprint::screen", "else join<true>")
            compare(measure(data, folder, schedule, dispatch=cached), schedule)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all host checks")
    main()
