"""Transfer saved GIMPS divisors to the two-axis grid using the source exponent."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectspot import survivors as initial
from proth_cm58wraplogarchive import mersenne

HERE = Path(__file__).resolve().parent
WITNESSES = Path(__file__).with_suffix(".gz")
LOW = 1 << 28
HIGH = 1 << 31
MULTIPLIER = 63
WITNESS_DIGEST = "6940e96665bf2feee6c19ec0eeb29ccb7a28b999e0f1666c72a2e11e453c330b"
FINAL = "e31025240cee3105108e60722e02fe33b78c03c533a8e91de4e3a48d16066df6"

# Reuse the established power progressions and packed coordinate convention.
NATIVE = r"""
#include "rectwheel.hpp"

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Mask grid(Side*Side/8);
    std::cin.read(reinterpret_cast<char*>(grid.data()), grid.size());
    assert(std::cin);
    std::array<Bucket,TableSize> buckets;
    std::array<uint16_t,Side> next;
    std::array<Word,Side> columns;
    std::array<Word,64> strides{};
    Wide visited=0;
    Word records=0, rejected=0;
    Word p, q;
    while (std::cin.read(reinterpret_cast<char*>(&p),4)) {
        std::cin.read(reinterpret_cast<char*>(&q),4);
        assert(std::cin && p>Side && (q-1)%(2*p)==0);
        ++records;
        Word k=(q-1)/(2*p);
        assert(k<strides.size() && power(2,p,q)==1);
        Word z=power(q-3,p,q), v=z, h=1;
        while (v!=1 && h<k) {
            v=Wide(v)*z%q;
            ++h;
        }
        assert(v==1 && k%h==0);
        if (h%2==0) {
            ++rejected;
            continue;
        }
        ++strides[h];
        Rule rule{q,1,h,p};
        Axis col=axis(rule,branches(rule),true), row=axis(rule,branches(rule),false);
        buckets.fill({0,0});
        visited+=progression(col,q,[&](Word i,Word key) {
            Bucket& bucket=buckets[key%TableSize];
            next[i]=bucket.link;
            bucket.link=i+1;
            bucket.tags|=Screen::tag(key);
            columns[i]=key;
        });
        visited+=progression(row,q,[&](Word j,Word key) {
            const auto& bucket=buckets[key%TableSize];
            if (!(bucket.tags & Screen::tag(key))) return;
            for (Word r=bucket.link;r;r=next[r-1]) {
                Word i=r-1;
                if (columns[i]!=key || !live(grid,i,j)) continue;
                std::cout<<i<<' '<<j<<' '<<p<<' '<<q<<'\n';
            }
        });
    }
    std::cerr<<"Records, even strides, entries, CPU seconds "
             <<records<<' '<<rejected<<' '<<visited<<' '<<seconds()<<'\n';
    for (Word h=1;h<strides.size();++h) {
        if (strides[h]) std::cerr<<h<<':'<<strides[h]<<' ';
    }
    std::cerr<<'\n';
}
"""


def catalog():
    """Restrict the archive before reducing any exponents."""
    parts = []
    for exponents, factors in mersenne(LOW):
        p = exponents.astype(np.uint64)
        selected = (
            (factors < HIGH) & (factors % 3 == 1) & (factors - 1 <= 2 * MULTIPLIER * p)
        )
        parts.append(np.column_stack((p[selected], factors[selected])))
    entries = np.vstack(parts).astype("<u4")
    assert len(entries) == 165189
    assert all(fmpz(p).is_prime() and fmpz(q).is_prime() for p, q in entries.tolist())
    k = (entries[:, 1] - 1) // (2 * entries[:, 0])
    print("Selected records", len(entries), sorted(Counter(k.tolist()).items()))
    return entries


def rebuild(rows):
    """Regenerate all target witnesses from the historical source file."""
    entries = catalog()
    with TemporaryDirectory() as temp:
        work = Path(temp)
        for name, tag in (("more", "rectcore"), ("wheel", "rectwheel")):
            text = (HERE / f"grid_parallel_pelldiskmiddenserect{name}.cpp").read_text()
            header, sep, _ = text.partition("int main(")
            assert sep
            (work / f"{tag}.hpp").write_text(header)
        binary = work / "reuse"
        run(
            [
                "rtk",
                "proxy",
                "clang++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-mcpu=native",
                "-I",
                work,
                "-x",
                "c++",
                "-",
                "-o",
                binary,
            ],
            input=NATIVE.encode(),
            check=True,
        )
        raw = b"".join(r.to_bytes(SIDE // 8, "little") for r in rows)
        result = run(
            ["rtk", "proxy", binary],
            input=raw + entries.tobytes(),
            capture_output=True,
            check=True,
        )
        print(result.stderr.decode())
        witnesses = [
            tuple(map(int, line.split())) for line in result.stdout.splitlines()
        ]
    archived = set(map(tuple, entries.tolist()))
    assert all((p, q) in archived for _, _, p, q in witnesses)
    assert len(witnesses) == len(set(witnesses))
    return b"".join(f"{i} {j} {p} {q}\n".encode() for i, j, p, q in sorted(witnesses))


def diagonal(rows, records):
    """Check the longest archived match by its linear band and independent powers."""
    p, q = 4_997_243, 329_818_039
    assert pow(2, p, q) == pow(-3, p, q) == 1
    assert pow(16, 482, q) == pow(81, 635, q) == 259_494_974
    inverse = pow(635, -1, p)
    points = {((2_862_537 - 482 * j) * inverse % p, j) for j in range(SIDE)}
    points = {(i, j) for i, j in points if i < SIDE}
    cols = {pow(2, A + 4 * i, q): i for i in range(SIDE)}
    direct = set()
    for j in range(SIDE):
        target = -pow(3, -B - 4 * j, q) % q
        if target in cols:
            direct.add((cols[target], j))
    assert len(cols) == SIDE and points == direct and len(points) == 13
    current = {(i, j) for i, j in points if rows[j] >> i & 1}
    saved = {(i, j) for i, j, _, divisor in records if divisor == q}
    assert saved == current and len(saved) == 5
    print("Diagonal live hits", sorted(saved))


def apply(rows, records):
    """Check each source and target separately, with no dependence on table matching."""
    hits = Counter()
    tags = Counter()
    live = rows.copy()
    entries = [tuple(map(int, line.split())) for line in records.splitlines()]
    diagonal(rows, entries)
    for i, j, p, q in entries:
        assert 0 <= i < SIDE and 0 <= j < SIDE and (rows[j] >> i) & 1
        assert LOW < q < HIGH and q % 3 == 1 and (q - 1) % (2 * p) == 0
        k = (q - 1) // (2 * p)
        assert 1 <= k <= MULTIPLIER
        assert fmpz(p).is_prime() and fmpz(q).is_prime() and pow(2, p, q) == 1
        assert (1 + pow(2, A + 4 * i, q) * pow(3, B + 4 * j, q)) % q == 0
        hits[q] += 1
        tags[k] += 1
        live[j] &= ~(1 << i)
    count = sum(row.bit_count() for row in live)
    multiplicity = Counter((i, j) for i, j, _, _ in entries)
    assert Counter(multiplicity.values()) == {1: 7407, 2: 12}
    print(
        "Witnesses, useful divisors, largest batch",
        sum(hits.values()),
        len(hits),
        hits.most_common(3),
    )
    print("By multiplier", sorted(tags.items()))
    print(
        "Remaining, branches",
        count,
        sum(row.bit_count() for j, row in enumerate(live) if (B + 4 * j) % 3),
    )
    print("Digests", sha256(records).hexdigest(), digest(live))
    print("First", records.splitlines()[0].decode())
    assert count == 5_768_625 and digest(live) == FINAL
    return live


def survivors(replay=False):
    """Check the saved witnesses, optionally rerunning the full archived projection."""
    rows = initial()
    records = decompress(WITNESSES.read_bytes())
    assert sha256(records).hexdigest() == WITNESS_DIGEST
    if replay:
        assert rebuild(rows) == records
    return apply(rows, records)


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    start = process_time()
    survivors(parser.parse_args().rebuild)
    print("Python CPU seconds", process_time() - start)
