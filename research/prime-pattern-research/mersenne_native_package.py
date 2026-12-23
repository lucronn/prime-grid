"""Export the two pinned PRPLL source trees for the checked CUDA comparison."""

from gzip import GzipFile
from hashlib import sha256
from pathlib import Path
import re
from shutil import copytree
import tarfile
from tempfile import TemporaryDirectory

from mersenne_guarded_replay import metal_source
from mersenne_native_build import PRPLL, REVISION, _change, patch_sources
from mersenne_native_checked import checked_source
from mersenne_native_probe import kernel_overrides


# Only the upstream CUDA build inputs, excluding the generated bundle and the
# ordinary PRPLL main, which is replaced by the fixed-size checked driver.
SOURCE_DIGEST = "2ae74de0e0b9dcb8913aeb9b23c7cd34a56ceb7dc3c32ddc9e4a776cf0b305e8"


def _stage_stock(folder: Path) -> None:
    files = {PRPLL / name for name in ("Makefile", "LICENSE", "genbundle.sh", "revision", "src/version.inc")}
    for pattern in ("src/*.h", "src/*.cpp", "src/cuda/*.h", "src/cuda/*.cuh",
                    "src/cuda/*.cpp", "src/cl/*.cl", "src/cl/gcd/*.cl"):
        files.update(path for path in PRPLL.glob(pattern) if path.name not in ("bundle.cpp", "main.cpp"))

    checksum = sha256()
    for source in sorted(files):
        relative = source.relative_to(PRPLL)
        data = source.read_bytes()
        checksum.update(relative.as_posix().encode() + b"\0" + sha256(data).digest())
        target = folder / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    if checksum.hexdigest() != SOURCE_DIGEST or (folder / "revision").read_text().strip() != REVISION:
        raise ValueError("Unexpected PRPLL CUDA source snapshot")

    makefile = folder / "Makefile"
    _change(makefile, "VERSION ?= $(notdir $(shell git describe --tags --long --dirty --always 2>/dev/null))",
            f"VERSION ?= {REVISION[:10]}")
    _change(makefile, "$(LIBPATH) $(OPENCL_LIBS)", "$(LIBPATH) $(OPENCL_LIBS) -lgmpxx -lgmp")


def _metadata(info: tarfile.TarInfo) -> tarfile.TarInfo:
    """Keep archive headers independent of the local account and build time."""
    info.uid = info.gid = info.mtime = 0
    info.uname = info.gname = ""
    info.mode = 0o755 if info.isdir() or info.name.endswith("/genbundle.sh") else 0o644
    return info


def layout_pointers(src: Path) -> None:
    """When 10M shares input and output, the local aliases must allow that too."""
    fields = {
        "tailsquare": ("TS", 12), "tailmul": ("TM", 12), "carryfused": ("CF", 14),
        "fftmiddlein": ("MI", 8), "fftmiddleout": ("MO", 8),
    }
    declaration = re.compile(r"^  C?P\(GF(?:31|61)\) (?:in|out)(?:31|61) = .*;", re.M)
    for name, (kind, count) in fields.items():
        path = src / "cl" / (name + ".cl")

        def local(match):
            original = match.group()
            shared = original.replace("P(GF", f"PA_{kind}(GF")
            return f"#if MIDDLE == 10 && INPLACE\n{shared}\n#else\n{original}\n#endif"

        updated, changed = declaration.subn(local, path.read_text())
        if changed != count:
            raise ValueError(f"Unexpected in-place declarations in {name}")
        path.write_text(updated)


def package(destination: Path, *, layout=False, interleave=False, geometric=False, direct=False,
            crossover=False, winograd=False, eleven=False, lane=False, table=False, hybrid=False) -> Path:
    """Create a reproducible .tar.gz, with make CUDA=1 in each extracted tree."""
    if not __debug__:
        raise RuntimeError("Pinned driver digest checks require assertions")
    if hybrid and not table:
        raise ValueError("The 8M hybrid control requires the table crossover")
    if table:
        if any((layout, interleave, geometric, direct, winograd, eleven, lane)):
            raise ValueError("The table trial requires the 389151821 crossover driver")
        crossover = True
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    original, _ = metal_source(9)
    with TemporaryDirectory(dir=destination.parent) as scratch:
        stage = Path(scratch)
        stock, guarded = stage / "stock", stage / "guarded"
        _stage_stock(stock)
        resident = interleave or geometric or direct or crossover or winograd or eleven or lane
        trees = (stock,) if resident else (stock, guarded)
        if not resident:
            copytree(stock, guarded)
            patch_sources(guarded / "src", kernel_overrides(guard=True), guard=True)
        if layout or resident:
            # The comparison build supports the ordinary 11M and also the
            # experimental 10M transform with the two checks disabled.
            patch_sources(stock / "src", kernel_overrides())
        for tree in trees:
            src = tree / "src"
            if layout or resident:
                layout_pointers(src)
            source = checked_source(src, original, guard=tree == guarded)
            if direct or crossover or winograd or eleven or lane:
                from mersenne_direct_t4 import direct_driver
                source = direct_driver(source, src, crossover=crossover, winograd=winograd, eleven=eleven,
                                       lane=lane, hybrid=hybrid)
                if table:
                    from mersenne_table_patch import patch_table
                    patch_table(src)
            elif geometric:
                from mersenne_geometric_t4 import geometric_driver
                source = geometric_driver(source)
            elif interleave:
                from mersenne_native_interleave import resident_driver
                source = resident_driver(source)
            (src / "main.cpp").write_text(source)

        pending = stage / "sources.tar.gz"
        with pending.open("wb") as stream, GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as gzip:
            with tarfile.open(fileobj=gzip, mode="w", format=tarfile.GNU_FORMAT) as archive:
                for tree in trees:
                    archive.add(tree, arcname=tree.name, filter=_metadata)
        pending.replace(destination)
    return destination
