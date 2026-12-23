"""Compile the local exterior arithmetic and replay its lane exchanges on one CPU."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_parity_kernel import EXIT, ROOT, standalone
from gfn_family_local128_cost import FIELDS, ROWS, root_slot
from gfn_family_local128_native import inputs
from gfn_five_sources import _replace


def stage(folder):
    data = inputs("outer")
    header = data.pop("gfn_family_local128_exterior.cuh")
    data.pop("square.cu")
    data[EXIT] = standalone()
    for name, text in data.items():
        (folder/name).write_text(text)

    # Keep the device helpers, both standalone passes and the sidecar kernel.
    # The CPU harness drives the individual pipeline phases at their fences.
    header = _replace(header, "#include <cooperative_groups.h>", "")
    header = header[:header.index("// Launch cooperatively")] + header[header.index("// Standalone input"):]
    (folder/"exterior.hpp").write_text(header)

    host = (ROOT/"gfn_family_local128.cpp").read_text()
    reference = host[host.index("int offset("):host.index("using Roots =")]
    reference += host[host.index("int edge_slot("):host.index("// Buffer all lanes")]
    reference += host[host.index("int begin_strip("):host.index("struct Packed")]
    reference += host[host.index("struct Edge {"):host.index("struct Edges {")]
    slots = [root_slot(f, n) for f in range(FIELDS) for n in range(ROWS)]
    assert sorted(slots) == list(range(FIELDS*ROWS))
    reference += "constexpr int slot[] = {" + ",".join(map(str, slots)) + "};\n"
    (folder/"reference.hpp").write_text(reference)


def replay(folder):
    stage(folder)
    binary = folder/"exterior"
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=45)
    run([binary], check=True, timeout=30)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exterior checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
