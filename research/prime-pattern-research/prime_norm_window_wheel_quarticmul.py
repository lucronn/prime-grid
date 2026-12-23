"""Interleave complete 96-unit quartic channels and compare their output bytes."""

from argparse import ArgumentParser
from contextlib import ExitStack
from itertools import permutations
from pathlib import Path
from statistics import median
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory


SOURCE = Path(__file__).with_suffix(".cpp")
FLAGS = {"remainder": [], "fold": ["-DQUARTIC_FOLD"], "mont": ["-DQUARTIC_MONTGOMERY"]}
KERNELS = ("scaled10", "scaled7", "cyclic7")
WORDS = 6 << 18


def build(directory, field, name, sanitize):
    target = Path(directory)/f"{field}-{name}"
    switches = ["-std=c++17", "-Werror", "-Wall", "-Wextra", *FLAGS[name]]
    if field == 239:
        switches.append("-DQUARTIC_HOLDOUT")
    if sanitize:
        switches.extend(["-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all"])
    else:
        switches.append("-O3")
    run(["clang++", *switches, str(SOURCE), "-o", str(target)], check=True)
    print(name, run([str(target)], check=True, stdout=PIPE, text=True).stdout.strip())
    return target


def prepare(stack, path):
    proc = stack.enter_context(Popen([str(path), "--serve"], stdin=PIPE, stdout=PIPE))
    timing = proc.stdout.readline()
    if not timing:
        raise RuntimeError(f"{path} exited during preparation")
    print(path.name, "prepare wall and CPU seconds", timing.decode().strip())
    return proc


def channel(proc, kernel, seed, probes=False):
    proc.stdin.write(f"{kernel} {seed} {int(probes)}\n".encode())
    proc.stdin.flush()
    wall, cpu = map(float, proc.stdout.readline().split())
    data = proc.stdout.read(8*WORDS)
    if len(data) != 8*WORDS:
        raise RuntimeError(f"short channel from {proc.args} at {seed}")
    return (wall, cpu), data


def compare(rows, baseline, candidate, index):
    pairs = [(row[baseline][index], row[candidate][index]) for row in rows]
    wins = sum(a > b for a, b in pairs)
    before, after = map(sum, zip(*pairs, strict=True))
    saving = 1-after/before
    paired = median(1-b/a for a, b in pairs)
    print(baseline, candidate, ("wall", "cpu")[index], "wins, seconds, pooled, median",
          wins, f"{before:.6f}", f"{after:.6f}", f"{saving:.5%}", f"{paired:.5%}")
    return saving, paired


def timings(servers, field, seed, arithmetic=None):
    reducer_test = arithmetic is None
    names = tuple(servers) if reducer_test else KERNELS
    orders = list(permutations(names))
    if field == 239:
        orders.reverse()
    rows = []
    for offset, order in enumerate(orders):
        row = {}
        reference = None
        for name in order:
            proc = servers[name if reducer_test else arithmetic]
            kernel = 0 if reducer_test else KERNELS.index(name)
            row[name], data = channel(proc, kernel, seed+offset)
            if kernel != 2:
                if reference is None:
                    reference = data
                else:
                    assert data == reference
            del data
        rows.append(row)
        print("order", *(names.index(n) for n in order), "wall/cpu ms",
              *(f"{1000*row[n][0]:.4f}/{1000*row[n][1]:.4f}" for n in names))
    return rows


def close_servers(servers):
    for proc in servers.values():
        proc.stdin.close()
        assert proc.wait(timeout=10) == 0


def experiment(directory, sanitize):
    results = {}
    paths = {}
    for field in (1, 239):
        paths[field] = {name: build(directory, field, name, sanitize) for name in FLAGS}
        if sanitize:
            continue
        with ExitStack() as stack:
            servers = {name: prepare(stack, path) for name, path in paths[field].items()}
            seed = 20261220450+100*field
            for kernel in (2, 0):
                reference = None
                for name, proc in servers.items():
                    _, data = channel(proc, kernel, seed, probes=(name == "mont"))
                    if reference is None:
                        reference = data
                    else:
                        assert data == reference
                    del data
                del reference
            results[field] = timings(servers, field, seed+1)
            for name in ("fold", "mont"):
                for index in (0, 1):
                    compare(results[field], "remainder", name, index)
            close_servers(servers)
    if sanitize:
        return

    # Prefer a simpler fallback if the winner fails to replicate in the other field.
    winner = "remainder"
    for challenger in ("fold", "mont"):
        margins = [compare(rows, winner, challenger, 0) for rows in results.values()]
        if all(min(pair) > 0 for pair in margins):
            winner = challenger
    print("circuit comparison on", winner, *KERNELS)
    for field in paths:
        with ExitStack() as stack:
            proc = prepare(stack, paths[field][winner])
            seed = 20261220700+100*field
            for kernel in range(3):
                channel(proc, kernel, seed)
            servers = {winner: proc}
            rows = timings(servers, field, seed+1, winner)
            for name in KERNELS[1:]:
                for index in (0, 1):
                    compare(rows, KERNELS[0], name, index)
            close_servers(servers)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Output verification needs assertions")
    parser = ArgumentParser()
    parser.add_argument("--sanitize", action="store_true", help="instrument the small checks only")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="quartic-mul-") as folder:
        experiment(folder, args.sanitize)
