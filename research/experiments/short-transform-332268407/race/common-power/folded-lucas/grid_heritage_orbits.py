"""Check product classes against full orbits and optionally sieve through 2^40."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import legendre

from grid_heritage_density import D, FIRST, STOP, LIMIT, active, candidates, orbit
from grid_strip_holdout import small_primes


W = 273_992_304_024_574_539_740_328_983_693_440
Y = 1 << 17
SMALL = isqrt(STOP-1)


def panel():
    """Use the least possible small factor as a canonical representative."""
    small = np.zeros(STOP-FIRST, dtype=np.uint16)
    for b in range(SMALL, (FIRST-1)//Y, -1):
        lo = max(b, (FIRST+b-1)//b)
        hi = min(Y, (STOP-1)//b)
        if lo <= hi:
            small[b*lo-FIRST:b*hi-FIRST+1:b] = b
    live = np.ones(STOP-FIRST, dtype=bool)
    for q in candidates(D, LIMIT):
        if active(W, q):
            orbit(W, q, live)
    assert (np.count_nonzero(small), live.sum(), live[small != 0].sum()) == (
        4_730_535, 8_040_537, 4_534_498)
    return small, live


def support(mask):
    """Every prime divisor of an admitted factor pair is at most Y."""
    powers = {}
    for p in small_primes(Y):
        k = p
        while k < STOP and mask[(-FIRST) % k::k].any():
            powers[p] = k
            k *= p
    width = prod(powers.values()).bit_length()
    counts = len(powers), sum(p > SMALL for p in powers), sum(p > 65536 for p in powers)
    assert counts == (12251, 11342, 5709)
    print("primes in t, above sqrt(max), above 2^16, LCM bits", *counts, width)
    return width


def largest_factors(mask):
    """The last prime to visit each panel label is its largest prime divisor."""
    largest = np.zeros(STOP-FIRST, dtype=np.uint32)
    for p in small_primes(Y):
        largest[(-FIRST) % p::p] = p
    counts = np.bincount(largest[mask], minlength=Y+1)
    assert counts[0] == 0 and counts.sum() == mask.sum()
    totals = counts.cumsum()
    for bits in range(8, 18):
        print("largest prime <= 2^", bits, "survivors", totals[1 << bits])
    assert totals[1 << 15] == 2_831_226 and totals[1 << 16] == 3_246_681


def trials():
    """Two active primes per octave, selected before counting any strikes."""
    for bits in range(32, 40):
        count = 0
        for q in range((1 << bits)+1, 2 << bits, 2*D):
            if not fmpz(q).is_prime() or not active(W, q):
                continue
            c = -pow(W, -D, q) % q
            root = fmpz(c)
            for _ in range(22):
                root = root.sqrtmod(q)
            base = 2
            while legendre(base, q) != -1:
                base += 1
            step = pow(base, (q-1)//(2*D), q)
            assert pow(step, D, q) == q-1 and pow(int(root), 2*D, q) == c
            yield q, c, int(root), step
            count += 1
            if count == 2:
                break
        assert count == 2


NATIVE = r"""
#include "grid_affine_word_residues.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <iostream>
#include <vector>

using grid::Word;
using grid::Residues;
constexpr unsigned buckets = 1 << 14;
unsigned bucket(Word x) { return (x * 0x9e3779b97f4a7c15ULL) >> 50; }

struct Lookup {
    unsigned height, small, first, stop;
    std::vector<unsigned> factor, next, head;
    std::vector<Word> value, complement, prefix;
    Lookup(unsigned y, unsigned s, unsigned lo, unsigned hi)
        : height(y), small(s), first(lo), stop(hi), factor(y+1), next(s+1),
          head(buckets), value(y+1), complement(s+1), prefix(s+1) {
        for (unsigned p = 2; p*p <= y; ++p)
            if (!factor[p])
                for (unsigned a = p*p; a <= y; a += p) factor[a] = p;
    }

    void collect(const Residues& mod, Word target, std::vector<Word>& out) {
        value[1] = mod.one;
        for (unsigned a = 2; a <= height; ++a) {
            unsigned p = factor[a];
            if (p) {
                value[a] = mod.multiply(value[p], value[a/p]);
            } else {
                Word x = mod.multiply(a, mod.scale);
                for (int i = 0; i < 22; ++i) x = mod.multiply(x, x);
                value[a] = x;
            }
        }
        // One inversion gives the complementary keys for every small b.
        prefix[0] = mod.one;
        for (unsigned b = 1; b <= small; ++b)
            prefix[b] = mod.multiply(prefix[b-1], value[b]);
        Word suffix = mod.multiply(mod.multiply(target, mod.scale),
                                   mod.power(prefix[small], mod.p-2));
        for (unsigned b = small; b; --b) {
            complement[b] = mod.multiply(prefix[b-1], suffix);
            suffix = mod.multiply(suffix, value[b]);
        }
        std::fill(head.begin(), head.end(), 0);
        for (unsigned b = 1; b <= small; ++b) {
            unsigned key = bucket(complement[b]);
            next[b] = head[key];
            head[key] = b;
        }
        for (unsigned a = (first+small-1)/small; a <= height; ++a) {
            unsigned& top = head[bucket(value[a])];
            // Increasing a makes a*b >= stop permanent, even on a hash collision.
            while (top && a*top >= stop) top = next[top];
            for (unsigned b = top; b && a*b >= first; b = next[b])
                if (b <= a && complement[b] == value[a]) out.push_back(a*b);
        }
    }
};

void orbit(const Residues& mod, Word root, Word step, unsigned first, unsigned stop,
           std::vector<Word>& out) {
    std::array<Word, 2048> left;
    Word stride = mod.multiply(step, mod.scale);
    Word jump = mod.power(stride, left.size());
    left[0] = root;
    for (unsigned i = 1; i < left.size(); ++i) left[i] = mod.multiply(left[i-1], stride);
    Word offset = mod.one;
    for (unsigned j = 0; j < left.size(); ++j) {
        for (Word x : left) {
            Word t = mod.multiply(x, offset);
            if (t >= first && t < stop) out.push_back(t);
        }
        offset = mod.multiply(offset, jump);
    }
}

int main(int argc, char**) {
    unsigned height, small, first, stop;
    std::cin >> height >> small >> first >> stop;
    assert(Word(height)*small < Word(1) << 32);
    Lookup plan(height, small, first, stop);
    Word q, target, root, step;
    std::vector<Word> out;
    out.reserve(65536);
    if (argc == 2) {
        std::vector<std::uint16_t> witness(stop-first);
        unsigned index = 0;
        auto start = std::clock();
        while (std::cin >> q >> target) {
            ++index;
            assert(index <= 65535 && q > stop && q < (Word(1) << 40));
            out.clear();
            plan.collect(Residues(q), target, out);
            for (Word t : out)
                if (!witness[t-first]) witness[t-first] = index;
        }
        std::cerr << "Full lookup CPU seconds "
                  << double(std::clock()-start)/CLOCKS_PER_SEC << '\n';
        std::cout.write(reinterpret_cast<const char*>(witness.data()),
                        witness.size()*sizeof(witness[0]));
        return 0;
    }
    while (std::cin >> q >> target >> root >> step) {
        const Residues mod(q);
        for (bool join : {true, false}) {
            out.clear();
            auto start = std::clock();
            if (join) plan.collect(mod, target, out);
            else orbit(mod, root, step, first, stop, out);
            double seconds = double(std::clock()-start)/CLOCKS_PER_SEC;
            std::cout << q << ' ' << seconds;
            for (Word t : out) std::cout << ' ' << t;
            std::cout << '\n';
        }
    }
}
"""


def run_panel(binary, rows):
    params = f"{Y} {SMALL} {FIRST} {STOP}\n"
    params += "".join(" ".join(map(str, row)) + "\n" for row in rows)
    output = check_output([binary], text=True, input=params)
    lines = output.splitlines()
    assert len(lines) == 2*len(rows)
    for i, (q, c, _, _) in enumerate(rows):
        compressed, a, *left = lines[2*i].split()
        reference, b, *right = lines[2*i+1].split()
        assert int(compressed) == int(reference) == q
        yield q, c, float(a), float(b), list(map(int, left)), list(map(int, right))


def comparison(binary, small, live):
    joined_cpu = orbit_cpu = 0
    full_hits, subset_hits, representatives = set(), set(), set()
    for q, c, elapsed, other, raw, whole in run_panel(binary, list(trials())):
        joined_cpu += elapsed
        orbit_cpu += other
        assert len(set(whole)) == len(whole)
        assert all(pow(W*t*t, D, q) == q-1 for t in whole)
        assert set(raw) == {t for t in whole if small[t-FIRST]}
        active_hits = {t for t in whole if live[t-FIRST]}
        panel_hits = sorted(t for t in active_hits if small[t-FIRST])
        groups = Counter()
        for t in panel_hits:
            b = int(small[t-FIRST])
            a, residue = divmod(t, b)
            assert not residue and b <= a <= Y
            x, y = pow(a, 2*D, q), pow(b, 2*D, q)
            assert x*y % q == c
            key = min(x, y)
            if not groups[key]:
                representatives.add(t)
            groups[key] += 1
        full_hits.update(active_hits)
        subset_hits.update(panel_hits)
        print(q, len(raw), len(active_hits), len(panel_hits), len(groups), max(groups.values()))
    counts = len(full_hits), len(subset_hits), len(representatives)
    assert counts == (30459, 17015, 4589)
    print("live strikes, panel, first per class", *counts)
    print("CPU seconds, join and full orbit", joined_cpu, orbit_cpu)
    live[np.array(sorted(full_hits))-FIRST] = False
    assert support((small != 0) & live) == 195858


def complete(binary, small, live):
    eligible = candidates(D, 1 << 40)
    primes = [q for q in eligible if active(W, q)]
    assert len(eligible) == 19588 and len(primes) == 9762 and primes[29] < LIMIT < primes[30]
    params = f"{Y} {SMALL} {FIRST} {STOP}\n"
    params += "".join(f"{q} {-pow(W, -D, q) % q}\n" for q in primes)
    print("eligible, active through 2^40", len(eligible), len(primes))
    data = check_output([binary, "--full"], input=params.encode())
    witness = np.frombuffer(data, dtype=np.uint16)
    assert witness.size == STOP-FIRST and witness.max() <= len(primes)
    assert np.array_equal((witness > 0) & (witness <= 30), (small != 0) & ~live)
    assert not witness[small == 0].any()
    kept = (small != 0) & (witness == 0)
    counts = np.count_nonzero(witness), np.count_nonzero(witness > 30), kept.sum()
    digest = sha256(witness.astype("<u2", copy=False)).hexdigest()
    assert counts == (1_092_571, 896_534, 3_637_964)
    assert digest == "66c5a98c9a793dfc409680b5249caf50e6a7bcb941af193f5e916b1d9cbaa816"
    print("removed through 2^40, newly removed, survivors, SHA256 of first witness indices",
          *counts, digest)
    assert support(kept) == 195023
    # Direct modular substitution using Python integers, independent of the lookup.
    start = process_time()
    for i in np.flatnonzero(witness):
        q = primes[witness[i]-1]
        t = FIRST + int(i)
        assert pow(W*t*t, D, q) == q-1
    print("direct verification of all exclusions, CPU seconds", process_time()-start)
    rng = np.random.default_rng(2310)
    for mask in (kept, witness > 0):
        for i in rng.choice(np.flatnonzero(mask), 16, replace=False):
            t = FIRST + int(i)
            base = W*t*t
            first = next((q for q in eligible if pow(base, D, q) == q-1), 0)
            assert first == (primes[witness[i]-1] if witness[i] else 0)
    print("sampled first-divisor checks passed, 16 survivors and 16 excluded")
    largest_factors(kept)


def cpu():
    usage = getrusage(RUSAGE_CHILDREN)
    return process_time() + usage.ru_utime + usage.ru_stime


def replay():
    parser = ArgumentParser()
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    ctx.threads = 1
    start = cpu()
    assert 2*D == 1 << 22 and Y*SMALL < 1 << 32
    small, live = panel()
    assert support((small != 0) & live) == 195866
    folder = Path(__file__).resolve().parent
    with TemporaryDirectory() as work:
        binary = Path(work) / "classes"
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror",
             "-I", folder, "-x", "c++", "-", "-o", binary], input=NATIVE, text=True, check=True)
        comparison(binary, small, live.copy())
        if args.full:
            complete(binary, small, live)
    print("CPU seconds including build, screen and independent checks", cpu()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    replay()
