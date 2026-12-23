"""Check the remaining GIMPS divisor records after the 28-bit grid sieve."""

import argparse
from collections import Counter
from gzip import decompress
from hashlib import sha256
from json import loads
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time
from zipfile import ZipFile

import gmpy2 as g
import numpy as np
from flint import ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectinherit import HIGH, LOW, MULTIPLIER
from grid_parallel_pelldiskmiddenserectshear import count
from grid_parallel_pelldiskmiddenserectshear import survivors as initial
from proth_cm58wraplogarchive import GIMPS, prime_index

WITNESSES = Path(__file__).with_suffix(".gz")
WITNESS_DIGEST = "7bb65706da02f88306d2ba77df7919760145421947a9a8fd44237d3b60b90d60"
FINAL = "8908f406c2691eb644ce0516621858a24e8aa9705feb3282840ba20233f01e5e"


def archive():
    """Decode all multiplier sizes, including entries beyond the 44-bit reader."""
    path = GIMPS / "factors.zip"
    info = loads((GIMPS / "audit.json").read_text())["archive"]
    assert sha256(path.read_bytes()).hexdigest() == info["sha256"]
    with ZipFile(path) as zipped:
        raw = zipped.read("FACTORS.CMP")
    commas = np.flatnonzero(np.frombuffer(raw, np.uint8) == ord(","))
    anchors = [raw.rfind(b"\n", 0, pos) + 1 for pos in commas]
    assert len(anchors) == info["verified_anchors"] == 793
    anchors.append(len(raw))
    alphabet = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
    steps = {c: i + 1 for i, c in enumerate(alphabet)}
    small = [p for p in range(3, isqrt(793 * 100_000) + 1, 2) if fmpz(p).is_prime()]
    records = 0
    for block, start in enumerate(anchors[:-1]):
        primes = prime_index(block * 100_000, (block + 1) * 100_000, small).tolist()
        lines = raw[start : anchors[block + 1]].splitlines()
        records += len(lines)
        anchor, lines[0] = lines[0].split(b",")
        rank = primes.index(int(anchor))
        for index, field in enumerate(lines):
            if index:
                # A blank record advances one prime and encodes a zero field.
                rank += steps[field[0]] if field else 1
                field = field[1:]
            p = primes[rank]
            value = int(field or b"0")
            increment = 2 if value % 2 else (3 if p % 4 == 1 else 1)
            k = 2 * value + increment
            q = 2 * p * k + 1
            if q > LOW and q % 3 == 1 and (q >= HIGH or k > MULTIPLIER):
                yield p, k, q
    assert records == info["records"] == 2_800_418 and p == 79_299_931


def rows_needed():
    """Reject impossible rows by the order of (-3)^p, before table construction."""
    allrows = 1
    for j in range(SIDE):
        allrows = g.lcm(allrows, B + 4 * j)
    hist = Counter()
    for p, k, q in archive():
        high = q >= 1 << 44
        hist["raw", high] += 1
        assert g.powmod(2, p, q) == 1
        z = g.powmod(-3, p, q)
        assert g.powmod(z, k, q) == 1
        h = int(g.gcd(k, allrows))
        if g.powmod(z, h, q) != 1:
            continue
        hist["possible", high] += 1
        for ell, _ in fmpz(h).factor():
            d = int(ell)
            while h % d == 0 and g.powmod(z, h // d, q) == 1:
                h //= d
        if h > B + 4 * (SIDE - 1):
            continue
        j0 = (-B * pow(4, -1, h)) % h
        if j0 >= SIDE:
            continue
        assert fmpz(q).is_prime()
        hist["match", high] += 1
        yield p, q, h, j0
    print("Records by step and at least 45 bits", hist)
    assert hist == {
        ("raw", False): 586025,
        ("raw", True): 455336,
        ("possible", False): 335344,
        ("possible", True): 107270,
        ("match", False): 287929,
        ("match", True): 4675,
    }


NATIVE = r"""
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <iostream>

using Wide = std::uint64_t;
using Double = unsigned __int128;
constexpr int N=8192, A=166096406, B=104795165;

Wide power(Wide x, Wide e, Wide q) {
    Wide y=1;
    while (e) {
        if (e&1) y=Double(y)*x%q;
        x=Double(x)*x%q;
        e>>=1;
    }
    return y;
}

struct Ratio {
    Wide r, scale, q;
    Ratio(Wide x, Wide modulus)
        : r(x), scale((Double(x)<<64)/modulus), q(modulus) {}
    Wide operator()(Wide x) const {
        Wide quotient=(Double(x)*scale)>>64;
        Wide y=x*r-q*quotient;
        return y>=q ? y-q : y;
    }
};

// Four progressions keep independent products in flight.
template<class Visit>
void walk(int length, Wide initial, Wide ratio, Wide q, Visit visit) {
    Ratio step(ratio,q);
    Wide a=initial, b=step(a), c=step(b), d=step(c);
    Wide square=step(ratio);
    Ratio jump(Double(square)*square%q,q);
    int i=0;
    for (;i+3<length;i+=4) {
        visit(i,a);
        visit(i+1,b);
        visit(i+2,c);
        visit(i+3,d);
        a=jump(a); b=jump(b); c=jump(c); d=jump(d);
    }
    if (i<length) visit(i,a);
    if (i+1<length) visit(i+1,b);
    if (i+2<length) visit(i+2,c);
}

struct Table {
    std::array<Wide,N> values;
    std::array<uint16_t,N> next;
    std::array<uint16_t,2*N> heads;
    int mask;
    void clear(int length) {
        int size=128;
        while (size<2*length) size*=2;
        mask=size-1;
        std::fill_n(heads.begin(),size,0);
    }
    void add(int i, Wide key) {
        auto& head=heads[key&mask];
        values[i]=key;
        next[i]=head;
        head=i+1;
    }
    template<class Visit>
    void find(Wide key, Visit visit) const {
        for (int link=heads[key&mask];link;link=next[link-1])
            if (values[link-1]==key) visit(link-1);
    }
};

struct Search {
    std::array<unsigned char,N*N/8> grid;
    Table table;
    Wide entries=0, previous=0, record=0, split=0, unfiltered=0;
    Wide p,q;
    int h,first;
    void hit(int i,int j) const {
        if (i>=N || !(grid[(N*j+i)/8]&(1<<(i%8)))) return;
        std::cout<<i<<' '<<j<<' '<<p<<' '<<q<<'\n';
    }
    void reference(int rows) {
        // 2^(A+4i) against (-3)^(-B-4j), using (-3)^(p*h)=1.
        table.clear(N);
        walk(N,power(2,A,q),16,q,[&](int i,Wide key) {
            if (h%3 || i%3!=1) table.add(i,key);
        });
        Wide period=p*h;
        Wide start=power(q-3,period-(B+4*first)%period,q);
        Wide step=power(q-3,period-(4*h)%period,q);
        walk(rows,start,step,q,[&](int r,Wide key) {
            table.find(key,[&](int i) {hit(i,first+h*r);});
        });
    }
    void grouped(int rows) {
        // W counts admissible offset classes, weighted by their row counts.
        int weight=0;
        int stride=h%3==0 ? 1 : 3;
        for (int t=0;t<std::min(stride,rows);++t) {
            int size=1+(rows-1-t)/stride;
            weight+=size*((B+4*(first+t*h))%3==0 ? 2 : 1);
        }
        int u=std::max(1,int(std::sqrt(double(N)/(3*weight))));
        auto cost=[weight](int k) {return (N+3*k-1)/(3*k)+weight*k;};
        if (cost(u+1)<cost(u)) ++u;
        int width=3*u;
        int length=(N+width-1)/width;
        entries+=cost(u);
        split+=u>1;
        table.clear(length);
        // 2^(-A-4*width*i) against (-3)^(B+4j)*16^offset.
        Wide start=power(2,p-A%p,q);
        Wide step=power(2,p-(4*width)%p,q);
        walk(length,start,step,q,[&](int i,Wide key) {table.add(i,key);});
        Wide base=power(q-3,B+4*first,q);
        Wide row_ratio=power(q-3,4*h,q);
        Ratio row_step(row_ratio,q);
        Wide group_ratio=stride==1 ? row_ratio : row_step(row_step(row_ratio));
        Ratio shift(16,q);
        Ratio triple(4096,q);
        for (int t=0;t<std::min(stride,rows);++t) {
            int row=first+t*h;
            int size=1+(rows-1-t)/stride;
            Wide seed=base;
            for (int r=0;r<3;++r) {
                if (((B+4*row)%3==0)!=(r==1)) {
                    Wide first_key=seed;
                    for (int offset=r;offset<width;offset+=3) {
                        walk(size,first_key,group_ratio,q,[&](int index,Wide key) {
                            table.find(key,[&](int i) {
                                hit(i*width+offset,row+index*h*stride);
                            });
                        });
                        first_key=triple(first_key);
                    }
                }
                seed=shift(seed);
            }
            base=row_step(base);
        }
    }
    void run(bool plain) {
        std::cin.read(reinterpret_cast<char*>(grid.data()),grid.size());
        assert(std::cin);
        std::array<Wide,4> fields;
        while (std::cin.read(reinterpret_cast<char*>(fields.data()),sizeof(fields))) {
            ++record;
            p=fields[0]; q=fields[1]; h=fields[2]; first=fields[3];
            assert(q<(Wide(1)<<60) && h>0 && first>=0 && first<N);
            assert((B+4*first)%h==0 && first<h && h%2);
            int rows=1+(N-1-first)/h;
            previous+=rows+(h%3==0 ? N-(N+1)/3 : N);
            unfiltered+=rows+N;
            if (plain) reference(rows);
            else grouped(rows);
        }
        std::cerr<<"Records, simple, branch-restricted, grouped, u>1, CPU "
                 <<record<<' '<<unfiltered<<' '<<previous<<' '<<entries<<' '
                 <<split<<' '<<double(std::clock())/CLOCKS_PER_SEC<<'\n';
    }
};

int main(int argc,char** argv) {
    assert(argc==2);
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    static Search search;
    search.run(argv[1][0]=='r');
}

"""


def rebuild(rows):
    """Reconstruct from the saved GIMPS records and compare the two table layouts."""
    # Every live label has exactly one exponent divisible by three. The split
    # lookup uses this fact to skip two of three offsets on some rows.
    assert (SIDE, A, B) == (8192, 166096406, 104795165)
    columns = sum(1 << i for i in range(SIDE) if (A + 4 * i) % 3 == 0)
    for j, row in enumerate(rows):
        allowed = columns if (B + 4 * j) % 3 else ~columns
        assert row & ~allowed == 0
    start = process_time()
    entries = np.array(list(rows_needed()), dtype="<u8")
    assert len(entries) == 292604 and int(entries[:, 1].max()).bit_length() == 59
    data = (
        b"".join(row.to_bytes(SIDE // 8, "little") for row in rows) + entries.tobytes()
    )
    print("Archive filtering CPU", process_time() - start)
    with TemporaryDirectory() as temp:
        binary = Path(temp) / "check"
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
                "-x",
                "c++",
                "-",
                "-o",
                binary,
            ],
            input=NATIVE.encode(),
            check=True,
        )

        def check(mode):
            result = run(
                ["rtk", "proxy", binary, mode],
                input=data,
                capture_output=True,
                check=False,
            )
            print(mode, result.stderr.decode())
            result.check_returncode()
            return sorted(
                tuple(map(int, line.split())) for line in result.stdout.splitlines()
            )

        found = check("grouped")
        assert len(found) == len(set(found))
        assert check("reference") == found
    return b"".join(f"{i} {j} {p} {q}\n".encode() for i, j, p, q in found)


def apply(rows, raw):
    """Clear only witnessed positions after directly checking both congruences."""
    live = rows.copy()
    fields = Counter()
    primes = Counter()
    by_bits = Counter()
    for line in raw.splitlines():
        i, j, p, q = map(int, line.split())
        assert 0 <= i < SIDE and 0 <= j < SIDE and (rows[j] >> i) & 1
        assert q > LOW and q % 6 == 1 and (q - 1) % (2 * p) == 0
        assert q >= HIGH or (q - 1) // (2 * p) > MULTIPLIER
        assert fmpz(p).is_prime() and fmpz(q).is_prime() and pow(2, p, q) == 1
        assert (1 + pow(2, A + 4 * i, q) * pow(3, B + 4 * j, q)) % q == 0
        fields[i, j] += 1
        primes[q] += 1
        by_bits[q.bit_length()] += 1
        live[j] &= ~(1 << i)
    print(
        "Records, deletions, primes, strongest",
        sum(fields.values()),
        len(fields),
        len(primes),
        primes.most_common(4),
    )
    print("Witness widths", sorted(by_bits.items()))
    print(
        "Remaining, 3|a, patch",
        count(live),
        sum(r.bit_count() for j, r in enumerate(live) if (B + 4 * j) % 3),
        sum((r & ((1 << 70) - 1)).bit_count() for r in live[:54]),
    )
    print("Hashes", sha256(raw).hexdigest(), digest(live))
    print("First, largest divisor", raw.splitlines()[0], max(primes))
    assert Counter(fields.values()) == {1: 2686, 2: 2}
    assert len(primes) == 2209 and primes[408630223] == 20
    assert count(live) == 5560602 and digest(live) == FINAL
    return live


def check_band(rows, raw):
    """Reconstruct the strongest band by direct powers, including inactive hits."""
    q, p = 408630223, 22679
    assert pow(2, p, q) == 1 and pow(-3, p, q) != 1 and pow(-3, 13 * p, q) == 1
    assert pow(16, 14837, q) == pow(2, -A, q) * pow(-3, -B - 4 * 8, q) % q
    assert pow(16, 11551, q) == pow(81, -13, q)
    columns = {pow(2, A + 4 * i, q): i for i in range(SIDE)}
    assert len(columns) == SIDE
    active = set()
    hits = 0
    for j in range(SIDE):
        col = columns.get(pow(-3, -B - 4 * j, q))
        if j % 13 != 8:
            assert col is None
            continue
        expected = (14837 + 11551 * ((j - 8) // 13)) % p
        assert col == (expected if expected < SIDE else None)
        if col is not None:
            hits += 1
            if rows[j] >> col & 1:
                active.add((col, j, p, q))
    saved = {tuple(map(int, line.split())) for line in raw.splitlines()}
    assert (
        hits == 226 and len(active) == 20 and active == {w for w in saved if w[3] == q}
    )
    print("Strongest band, raw, live", q, hits, len(active))


def survivors(replay=False):
    """Check the saved factors and optionally recompute both archive scans."""
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    rows = initial()
    raw = decompress(WITNESSES.read_bytes())
    assert sha256(raw).hexdigest() == WITNESS_DIGEST
    if replay:
        assert rebuild(rows) == raw
    check_band(rows, raw)
    return apply(rows, raw)


if __name__ == "__main__":
    ctx.threads = 1
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    survivors(parser.parse_args().rebuild)
