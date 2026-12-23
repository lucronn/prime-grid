"""Build the checked block runner against the pinned Metal/CUDA sources."""
from pathlib import Path
import io
import os
import subprocess
import sys
import tarfile

root = Path(__file__).resolve().parent
os.chdir(root)
revision = "1f58cbc624bc8659f01ee556398bf164f32a500d"
dest = root / "checked-prpll"


def replace(path, old, new):
    target = dest / path
    content = target.read_text()
    if content.count(old) != 1:
        raise ValueError(f"expected a single match in {path}: {old}")
    target.write_text(content.replace(old, new))


if not dest.exists():
    archive = subprocess.check_output(["git", "-C", "metal-upstream", "archive", revision,
                                       "src", "Makefile", "genbundle.sh", "LICENSE"])
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        tar.extractall(dest, filter="data")
    replace("src/Gpu.h", "class Gpu {", "class Gpu {\n  friend struct CheckedBlock;")
    # Keep blit buffers alive until their commands finish. Only copy the
    # number of bytes supplied by the caller, even for a 4-byte status flag.
    metal = "src/metal/clwrap_metal.mm"
    replace(metal, "[mq commandBufferWithUnretainedReferences]", "[mq commandBuffer]")
    replace(metal, "newBufferWithBytes:ptr length:std::max<size_t>(size, 16)",
            "newBufferWithBytes:ptr length:size")
    replace(metal, "mb = [dev newBufferWithBytes:hostPtr length:allocSz options:MTLResourceStorageModeShared];",
            """mb = [dev newBufferWithLength:allocSz options:MTLResourceStorageModeShared];
        if (mb) memcpy([mb contents], hostPtr, size);""")
    # An asynchronous command error invalidates the entire uncommitted interval.
    replace(metal, "    for (auto& fn : cbs) fn();",
            "    if (st != CL_COMPLETE) std::_Exit(3);\n    for (auto& fn : cbs) fn();")
    replace(metal, "[cb waitUntilCompleted];",
            "[cb waitUntilCompleted];\n        if ([cb status] == MTLCommandBufferStatusError) std::_Exit(3);")
    (dest / "revision").write_text(revision)
if (dest / "revision").read_text() != revision:
    raise ValueError("different PRPLL source revision")
driver = (root / "checked-prpll.cpp").read_bytes()
if (dest / "src/main.cpp").read_bytes() != driver:
    (dest / "src/main.cpp").write_bytes(driver)
if sys.argv[1:] == ["--source-only"]:
    sys.exit(0)
subprocess.run(["nice", "-n", "16", "make", "-s", "-j2", "METAL=1", "VERSION=" + revision[:10],
                "CPPFLAGS=-Wno-uninitialized"], cwd=dest, check=True)
