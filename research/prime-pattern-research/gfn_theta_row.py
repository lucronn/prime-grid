"""Exact full-board census to price the 22-reply policy."""

from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from structure import primes_through, progression_primes


def screened_board(xs, ys, guards, *options):
    inputs = " ".join(map(str, xs+ys+guards)).encode()
    with TemporaryDirectory() as work:
        binary = Path(work)/"row"
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
             "-isystem", "/opt/homebrew/include", "gfn_theta_row.cpp", "-o", binary], check=True)
        cells = run([binary, *options], input=inputs, stdout=PIPE, check=True).stdout
    assert len(cells) == len(xs)*len(ys) and cells.count(1)+cells.count(0) == len(cells)
    return cells


def census():
    xs = [p for p in primes_through(444557) if p >= 409237]
    ys = [a for a in range(96509, 104804, 2) if a % 3]
    guards = progression_primes(1 << 23, (1 << 40)-1)
    assert len(xs) == len(ys) == 2766 and len(guards) == 9748
    cells = screened_board(xs, ys, guards)
    digest = sha256(cells).hexdigest()
    assert cells.count(1) == 5394290
    assert digest == "e79661e453c32062a12ce30e2a1f81df9a59efa87fafb02c3284ba8812b00226"
    print("Live", cells.count(1), "digest", digest)
    return cells


if __name__ == "__main__":
    census()
