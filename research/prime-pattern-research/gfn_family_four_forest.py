"""Measure confirmation sharing in the released fourth-power grid."""

from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import gfn_family_four_even_census as census
from gfn_five_sources import _replace


FOREST = """
W full_keys[2*count];

struct Forest {
    // A negative parent encodes minus the size of a root.
    int parent[2*count];

    void reset() {
        std::fill_n(parent,2*count,-1);
    }

    U root(U i) const {
        while (parent[i]>=0) i = U(parent[i]);
        return i;
    }

    void connect(U a, U b) {
        if (parent[a]>parent[b]) std::swap(a,b);
        parent[a] += parent[b];
        parent[b] = int(a);
    }
};
"""


def generated():
    """Share the exact archived steps, including tags, candidate probes and output."""
    source = Path(census.host.__file__).with_suffix(".cpp").read_text()
    source = source[:source.index("// The driver supplies certified primes")]
    source = _replace(source, "struct Report {", FOREST+"\nstruct Report {\n    U skipped = 0;")
    source = _replace(source, "template<bool Audit, U Scale=20>", "template<bool Audit, U Scale, bool Link>")
    source = _replace(source, "    Table table;", """    Forest forest;
    if constexpr (Link) forest.reset();
    Table table;""")
    source = _replace(source, "                report.sample = digest(report.sample, i<count ? a : p.q-a);",
                      """                require(a>0 && a<p.q && p.q<(Big(1)<<40), "full key range");
                full_keys[i] = W(i<count ? a : p.q-a);""")
    source = _replace(source, """            if (confirm(p,Scale*fourth(graph.x[row]),fourth(graph.y[col]))) {""",
                      """            U a = 0, b = 0;
            if constexpr (Link) {
                a = forest.root(row);
                b = forest.root(count+col);
                if (a==b) ++report.skipped;
            }
            if ((Link && a==b) || confirm(p,Scale*fourth(graph.x[row]),fourth(graph.y[col]))) {
                if constexpr (Link) {
                    if (a!=b) forest.connect(a,b);
                }""")
    return source+"} // namespace\n"


def compare(lines, positions, reverse):
    label, n, hits, probes, checks, repeated, pairs, matched, largest = next(lines).split()
    assert label == "TOTAL" and int(n) == positions
    print("Primes, cells, probes, direct, repeated, same-axis pairs, matched classes, largest",
          n, hits, probes, checks, repeated, pairs, matched, largest)
    print("Inferred, share of probes, share of repeated keys", int(probes)-int(checks),
          1-int(checks)/int(probes), int(repeated)/(2*2675*positions))
    checksums = set()
    for flip in (reverse, not reverse):
        cpu = [0.0, 0.0]
        wall = [0.0, 0.0]
        for first in (0, 1, 1, 0):
            tag, arm, c, w, checksum = next(lines).split()
            assert tag == "TIME" and int(arm) == first ^ flip
            cpu[int(arm)] += float(c)
            wall[int(arm)] += float(w)
            checksums.add(checksum)
        print("Order", "BAAB" if flip else "ABBA", "CPU and wall pairs", *cpu, *wall,
              "savings", 1-cpu[1]/cpu[0], 1-wall[1]/wall[0])
    assert len(checksums) == 1
    return int(hits), int(probes)


def experiment(folder):
    census.host.prepare(folder)
    graph, x, y = census.host.build_graph(folder, even=True)
    assert len(set(x)) == len(set(y)) == 2675 and 0 < min(y) < max(y) < min(x) < max(x) < 2**20
    steps = census.family.STEP
    primes = [q for q in census.progression_primes(steps, 2**40-1) if q > 2**32]
    assert steps == 1 << 24 and all(census.strong_prime_check(q) for q in primes)
    payload = graph+"".join(f"{q//steps}\n" for q in primes).encode()
    (folder/"forest_join.hpp").write_text(generated())
    program = Path(__file__).with_suffix(".cpp")
    binary = folder/"forest"
    run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3", "-isystem", folder,
         program, "-o", binary], check=True, timeout=40)
    result = run([binary], input=payload, stdout=PIPE, stderr=PIPE, timeout=90)
    if result.returncode:
        raise RuntimeError(result.stderr.decode()[-800:])
    lines = iter(result.stderr.decode().splitlines())
    cells = probes = 0
    for bits, count in ((36, 289), (40, 4569)):
        hits, checks = compare(lines, count, bits == 40)
        cells += hits
        probes += checks
        digest = sha256(result.stdout[:12*cells]).hexdigest()
        assert digest == census.REFERENCE[bits][1]
        print("Cumulative hits, probes, digest", cells, probes, digest)
    assert next(lines, None) is None and cells == 1_505_438 and len(result.stdout) == 12*cells
    assert probes == 1_505_546


def ceiling():
    # Each prime with an x or y collision divides the difference of two D-th powers.
    side = 2675
    for bits in (40, 72, 80, 84):
        cap = sum(((20 << j)+1)//bits for j in range(23))
        budget = 2*comb(side, 2)*cap
        print("Bits, distinct primes per pair, all same-axis pairs, 1% break-even prime joins",
              bits, cap, budget, 100*budget//(2*side)+1)
        if bits == 40:
            for joins in (10**15, 10**16, 5*10**16):
                ratio = Fraction(budget, 2*side*joins)
                print("Prime joins, ceiling per key", joins, float(ratio))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all replay checks")
    ceiling()
    with TemporaryDirectory() as tmp:
        experiment(Path(tmp))
