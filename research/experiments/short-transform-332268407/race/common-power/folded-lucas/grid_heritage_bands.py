"""Compile and compare four screens of the next octave of quartic divisors."""

from argparse import ArgumentParser
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import check_output, run
from tempfile import TemporaryDirectory


def children_cpu():
    usage = getrusage(RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def replay(pairs=None):
    source = Path(__file__).with_suffix(".cpp")
    # Share the unmodified strike and report functions with the baseline.
    kernels, marker, _ = source.with_name("grid_heritage_supply.cpp").read_text().partition("int main()")
    assert marker and "void strike(" in kernels and "void report(" in kernels
    with TemporaryDirectory() as folder:
        work = Path(folder)
        program = work / "bands"
        (work / "supply_kernels.hpp").write_text(kernels)
        start = children_cpu()
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic",
             "-I", work, source, "-o", program], check=True)
        print("Compiler CPU seconds", round(children_cpu()-start, 6))
        args = [program]
        if pairs is not None:
            args.append(pairs)
        output = check_output(args, text=True)
    print(output, end="")
    rows = [line.split() for line in output.splitlines() if line[0].isdigit()]
    assert rows[0][:3] == ["134217728", "1900565", "7189692"]
    assert rows[0][-2:] == ["482497654614514", "f7a53326048f14a7"]
    assert rows[1][:3] == ["268435456", "3657088", "6932549"]
    assert rows[1][-2:] == ["465255793382247", "76915a6afb8317aa"]
    assert "Raw pairs with 0/1/2 survivors 275169 106039 10145" in output
    assert "Removed 257143 duplicate strikes 4799" in output


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--pairs", type=Path,
                        help="Write q,v1,v2,live1,live2 for every raw pair to a new CSV")
    replay(parser.parse_args().pairs)
