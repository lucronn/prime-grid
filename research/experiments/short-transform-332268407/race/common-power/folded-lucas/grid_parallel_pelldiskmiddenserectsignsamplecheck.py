"""Rebuild the paired sign grid independently and compare every packed byte."""

import resource
from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

SOURCE = Path(__file__).with_suffix(".cpp")
MASK = SOURCE.with_name(SOURCE.stem.removesuffix("check") + ".bits")
EXPECTED = "bf54372b5bc343ce1d2104173a273d5653163abcf1e1f3b9bf182e833a33ca0e"


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (13, 13))
    with TemporaryDirectory() as folder:
        program = str(Path(folder) / "independent")
        run(
            [
                "rtk",
                "proxy",
                "nice",
                "-n",
                "19",
                "clang++",
                "-std=c++20",
                "-O3",
                "-mcpu=native",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(SOURCE),
                "-o",
                program,
            ],
            check=True,
        )
        data = run(
            ["rtk", "proxy", "nice", "-n", "19", program],
            stdout=PIPE,
            check=True,
        ).stdout
    digest = sha256(data).hexdigest()
    live = int.from_bytes(data, "little").bit_count()
    removed = 2 * 1451 * 2819 - live
    print("Packed bytes, SHA-256", len(data), digest)
    print("Excluded and surviving signs", removed, live)
    if data != MASK.read_bytes() or digest != EXPECTED:
        raise ValueError("Independent scan disagrees with the saved mask")
    if (removed, live) != (4_614_027, 3_566_711):
        raise ValueError("Incorrect population")


if __name__ == "__main__":
    main()
