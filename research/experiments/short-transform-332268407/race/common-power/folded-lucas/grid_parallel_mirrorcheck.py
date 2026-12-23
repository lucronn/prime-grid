"""Use Prime Grid's actual pixels to screen both populations at full target size."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from math import sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_parallel_transfer import smooth_constant
from grid_strip_holdout import LAST, WIDTH, small_primes
from principal_factorial_screen import remainder_tree

START, STOP = 2_000_000, 4_000_000
M = 160_044_210
GAP = 2310


def pixels():
    # The centered viewer repeats each number. Use one positive copy per odd value.
    raw = viewer_sieve(LAST, """
        process.stdout.write(primeProgression(3999999, 1000000, 2).reverse());
    """)
    assert len(raw) == 1_000_000
    qs = (START+1+2*np.flatnonzero(np.frombuffer(raw, dtype=np.uint8))).tolist()
    assert qs == [p for p in small_primes(STOP) if p > START]
    assert len(qs) == 134_213
    # Require both pixels on the same displayed row, excluding wraparound.
    seen = set(qs)
    pairs = [(q, q+GAP) for q in qs if q+GAP in seen and (LAST-q)%WIDTH >= GAP]
    paired = {p for pair in pairs for p in pair}
    print("Viewer primes, pairs, unique paired pixels", len(qs), len(pairs), len(paired))
    return qs, paired


def gaussian_roots(q, r, h):
    """Solve 36d^2+(12-j)d+1=0 for j = ±r. Here h² = U."""
    u = h*h % q
    if q%4 == 3:
        # Both discriminants are negatives of squares. Check the zero exception.
        assert (1+288*u)%q
        return []
    ratio = int(fmpz(q-1).sqrtmod(q))*pow(h, -1, q) % q
    roots = set()
    inv = pow(72, -1, q)
    for j in (r, -r):
        gap = (1+12*u*j)*ratio % q
        assert (gap**2-j*(j-24)) % q == 0
        for sign in (1, -1):
            roots.add((j-12+sign*gap)*inv % q)
    return sorted(roots)


def make_schedule(qs):
    L = (fmpz.primorial_ui(START)//6)*smooth_constant()
    assert L.bit_length() == 3026094
    residues = remainder_tree(qs, L).tolist()
    tally = Counter()
    split = []
    lines = []
    for q, ell in zip(qs, residues, strict=True):
        h = pow(2, M//2, q)*ell % q
        u = h*h % q
        c = u*(1+144*u) % q
        assert c
        if pow(-c, (q-1)//2, q) != 1:
            tally[0,0] += 1
            continue
        root = int(fmpz(-pow(c, -1, q) % q).sqrtmod(q))
        root = min(root, q-root)
        assert (1+c*root*root)%q == 0
        roots = gaussian_roots(q, root, h)
        tally[2,len(roots)] += 1
        assert all((d*d+c*pow(6*d+1, 4, q)) % q == 0 for d in roots)
        split.append(q)
        lines.append(" ".join(map(str, (q, root, len(roots), *roots)))+"\n")
        if q == 2_024_501:
            assert root == 232_134
            print("Example pixel, roots", divmod(LAST-q, WIDTH)[::-1], root, q-root, roots)
    assert tally == {(0,0):67127, (2,0):33481, (2,4):33605}
    print("Joint root counts", tally)
    return "".join(lines).encode("ascii"), split


def check_schedule(qs, schedule):
    # Reconstruct L by one primorial per exponent instead of one power per prime.
    cap = fmpz(2**30-1)
    assert cap.root(12) == 5 and cap.root(13) == 4
    wheel = fmpz.primorial_ui(START)
    L = wheel//6
    for e in range(1, 13):
        L *= fmpz.primorial_ui(min(65536, int(cap.root(e))))//6
    # Form C once modulo the full trial primorial and split in reverse order.
    modulus = fmpz.primorial_ui(STOP)//wheel
    u = pow(fmpz(2), M, modulus)*L**2 % modulus
    cs = remainder_tree(qs[::-1], u*(1+144*u) % modulus)[::-1]
    lines = iter(schedule.splitlines())
    for q, residue in zip(qs, cs.tolist(), strict=True):
        target = -pow(residue, -1, q) % q
        if fmpz(target).jacobi(q) == -1:
            continue
        p, r, n, *ds = map(int, next(lines).split())
        assert p == q and r*r % q == target and len(ds) == n
        # Direct quadratic formula, including singular discriminants.
        roots = set()
        for j in (r, -r):
            disc = fmpz(j*(j-24) % q)
            if disc.jacobi(q) != -1:
                gap = int(disc.sqrtmod(q))
                for sign in (-1, 1):
                    roots.add((j-12+sign*gap)*pow(72, -1, q) % q)
        assert ds == sorted(roots)
    assert next(lines, None) is None
    print("All roots independently verified")


def compare(qs, paired, counts, condition):
    # Shuffle the same number of paired flags within a row and residue class.
    # The stricter comparison also preserves the exact modular root count.
    groups = defaultdict(list)
    for q in qs:
        key = ((LAST-q)//WIDTH, q%4, condition and q in counts)
        groups[key].append(q)
    observed = 0
    expected = variance = 0.
    for group in groups.values():
        n = len(group)
        k = sum(q in paired for q in group)
        values = [sum(counts.get(q, ())) for q in group]
        observed += sum(hit for q, hit in zip(group, values, strict=True) if q in paired)
        mean = sum(values)/n
        expected += k*mean
        if n > 1:
            variance += k*(n-k)*sum((v-mean)**2 for v in values)/(n*(n-1))
    assert observed == 16_495_838
    print("Condition on roots, groups, observed, reference, SD, standard units",
          condition, len(groups), observed, expected, sqrt(variance),
          (observed-expected)/sqrt(variance))


def run_check(audit):
    begin = process_time()
    qs, paired = pixels()
    schedule, split = make_schedule(qs)
    if audit:
        check_schedule(qs, schedule)
    assert sha256(schedule).hexdigest() == "53500999dab933141f01c379e681eb7edd4df2a9b90b7a1496879635eff10076"
    print("Schedule bytes, digest, Python CPU s", len(schedule), sha256(schedule).hexdigest(),
          round(process_time()-begin, 4))
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        source = Path(__file__).with_suffix(".cpp")
        if audit:
            source = source.with_name("grid_parallel_mirror_audit.cpp")
        native, records = folder/"mirror", folder/"schedule"
        records.write_bytes(schedule)
        run(["rtk","proxy","clang++","-O3","-std=c++17","-Wall","-Wextra",source,
             "-o",native], check=True)
        results = folder/"results"
        run(["rtk","proxy",native,records,results], check=True)
        amounts = [tuple(map(int, line.split())) for line in results.read_text().splitlines()]
        counts = dict(zip(split, amounts, strict=True))
        assert counts[2024501] == (680,10)
        assert tuple(map(sum, zip(*amounts))) == (32_386_854,314_912)
        digest = sha256(results.read_bytes()).hexdigest()
        print("Per-pixel counts digest", digest)
        assert digest == "ee7ba47706f48c6461a4256c985db45a13268909d6b3625b88084d7dca807a10"
        for condition in (False, True):
            compare(qs, paired, counts, condition)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    ctx.threads = 1
    parser = ArgumentParser()
    parser.add_argument("--audit", action="store_true", help="Use the independent prime-power sieve")
    run_check(parser.parse_args().audit)
