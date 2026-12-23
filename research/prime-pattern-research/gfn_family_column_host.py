"""Stream synthetic tiles through the generated K and S column paths under UBSan."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_family_column import HEADER, TABLE, kernel, rounded, sources_for
from gfn_five_sources import _replace


def stage(folder):
    data = {mode: sources_for(mode) for mode in "KDS"}
    assert data["K"][rounded.LAYOUT] == data["D"][rounded.LAYOUT]
    assert data["K"][HEADER] == data["D"][HEADER]
    assert data["D"][TABLE] == data["S"][TABLE]
    for name in (kernel.RING, kernel.CARRY, kernel.PLAN, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        assert data["K"][name] == data["D"][name] == data["S"][name]
        if name != kernel.RING:
            (folder / name).write_text(data["K"][name])

    # Keep the generated host decoders, data layouts and tables. The ring's
    # actual thread-indexed carry helpers need a GPU, so use its types only.
    ring = data["K"][kernel.RING]
    types = ring[ring.index("namespace ring {"):ring.index("RING_STEP void put")]
    for mode, files in data.items():
        transform = "resident" if mode == "S" else "original"
        if mode != "D":
            layout = files[rounded.LAYOUT].replace("pair_transform", transform)
            (folder / f"{transform}.cuh").write_text(layout)
        (folder / f"{mode}.inc").write_text(files[TABLE])
        header = _replace(files[HEADER], "namespace ring {", types + "\nusing pair_transform::Bank;")
        header = _replace(header, TABLE, f"{mode}.inc")
        header = header.replace("namespace ring {", f"namespace dispatch_{mode} {{")
        (folder / f"{mode}.hpp").write_text(header.replace("pair_transform", transform))


def main(*, typed=False):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage(folder)
        if typed:
            from gfn_family_column_repeat import typed_copy
            header = folder/"resident.cuh"
            header.write_text(typed_copy(header.read_text()))
        output = folder / "columns"
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
             Path(__file__).with_suffix(".cpp"), "-o", output], check=True, timeout=60)
        run([output], check=True, timeout=90)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    from argparse import ArgumentParser
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--typed", action="store_true", help="check typed Root assignments")
    main(typed=cli.parse_args().typed)
