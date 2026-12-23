"""Verify signed root extraction and the half-length 391-seed join."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from random import Random
from struct import iter_unpack, pack, unpack_from
from subprocess import run
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz
import gmpy2 as mp

import gfn_complete_screen as complete
import gfn_group_seeds as grouped
from gfn_group_seeds import POWER, RADIX
from gfn_strided_mask import ALL, START, STEP, WIDTH


STOP = 13 << 56
HALF = POWER//2
ROOT = Path(__file__).resolve().parent


def gate(k):
    """Unreduced high-band Montgomery chain, including both sign recorders."""
    q = 1+k*STEP
    assert START <= k < STOP
    inverse = -pow(q, -1, RADIX)

    def square(value, bit=0):
        wide = (value*value) << bit
        result = (wide+q*((wide*inverse) % RADIX)) >> 87
        assert 0 < result < 2*q
        return result

    length = k.bit_length()-6
    prefix = 1+((k-1) >> length)
    x = 1 << (87-prefix)
    for j in reversed(range(length)):
        x = square(x, (-k >> j) & 1)
    assert x % q == int(mp.powmod(2, -k, q))*RADIX % q
    root = last = triggers = 0
    for j in range(1, 24):
        before = x
        x = square(before)
        if j <= 22 and x % STEP < 65536:
            root, last = before, j
            triggers += 1
    passed = x % q == RADIX % q
    assert passed == (int(mp.powmod(2, k*POWER, q)) == 1)
    if not passed:
        return False, 0, 0, triggers
    if root and (square(root)+RADIX) % q == 0:
        root %= q
        assert root == int(mp.powmod(2, -(k << (last-1)), q))*RADIX % q
        return True, root, last, triggers
    return True, 0, 0, triggers


def check_prime(k, root, last):
    q = 1+STEP*k
    assert fmpz(q).is_prime()
    base = int(mp.powmod(2, k, q))
    assert bool(root) == (base not in (1, q-1))
    assert (last >= 19) == (pow(base, 1 << 19, q) != 1)
    if root:
        assert root*root % q == -(RADIX**2) % q


def archived_windows(y):
    from gfn_inverse_gate import flat

    jobs = []
    for fresh in (False, True):
        windows, controls = complete.panels(y, fresh)
        for index, (flags, positions, _, _) in enumerate(windows):
            start = unpack_from("<Q", controls, index*32)[0]
            assert (flat(start, 1, WIDTH) == flags).all()
            result = {}
            for i in flags.nonzero()[0]:
                k = start+int(i)
                passed, root, last, _ = gate(k)
                if passed:
                    check_prime(k, root, last)
                    result[k] = (root, last)
            assert list(result) == positions
            full = [(k, root) for k, (root, _) in result.items() if root]
            short = sum(last >= 19 for _, last in result.values())
            jobs.append(full[0])
            print("Archive width, masked, accepted, full, short", (1+STEP*start).bit_length(),
                  int(flags.sum()), len(result), len(full), short)
    return jobs


def component(p, target):
    """Choose a primitive 2^24-th root with prescribed fourth-root orientation."""
    a = next(a for a in range(2, 512) if pow(a, (p-1)//2, p) == p-1)
    value = pow(a, (p-1)//STEP, p)
    if pow(value, HALF, p) != target % p:
        value = pow(value, -1, p)
    assert pow(value, HALF, p) == target % p
    return value


def composite():
    for odd in range(4097, 1 << 16, 2):
        m = odd*STEP
        p, r = m+1, 3*m+1
        if not (fmpz(p).is_prime() and fmpz(r).is_prime()):
            continue
        q = p*r
        k = (q-1)//STEP
        accepted, mont, last, _ = gate(k)
        if not (accepted and mont):
            continue
        assert mp.gcd(q, ALL) == 1
        root = mont*pow(RADIX, -1, q) % q
        a, b = component(p, root), component(r, -root)
        base = a+p*((b-a)*pow(p, -1, r) % r)
        assert pow(base, POWER, q) == q-1 and pow(base, HALF, q) not in (root, q-root)
        assert min(p, r) < 1 << 42
        print("Composite p, r, q, k, last, ordinary root, base", p, r, q, k, last, root, base)
        return
    raise AssertionError("missing mixed-sign CRT control")


def lower_rate(hits, target):
    n = 4096
    x, y = arb(hits)/n, arb(target)
    assert x > y
    kl = x*(x/y).log()
    if hits < n:
        kl += (1-x)*((1-x)/(1-y)).log()
    assert n*kl > arb(200).log()
    print("Rate lower endpoint, log tail exponent", target, (n*kl).str(10))


def uniform():
    rng = Random(2026122101137)
    wheel = mp.mpz(ALL)
    counts = Counter()
    proposed = masked = composites = extra = 0
    jobs = []
    passed = bytearray()
    fallback = None
    while len(passed) < 8*4096:
        k = rng.randrange(START, STOP)
        q = 1+k*STEP
        proposed += 1
        if mp.gcd(q, wheel) != 1:
            continue
        masked += 1
        accepted, root, last, triggers = gate(k)
        if not accepted:
            continue
        prime = bool(fmpz(q).is_prime())
        if prime:
            check_prime(k, root, last)
        else:
            composites += 1
        extra += max(0, triggers-1)
        counts[last] += 1
        index = len(passed)//8
        if len(jobs) < 6 and index >= 512*len(jobs) and prime and root:
            jobs.append((k, root))
        if fallback is None and prime and last < 19:
            fallback = (k, 0)
        passed += pack("<Q", k)
    assert fallback is not None and len(jobs) == 6
    short = sum(count for j, count in counts.items() if j >= 19)
    print("Uniform proposals, masked, passes, composite passes, extra triggers",
          proposed, masked, sum(counts.values()), composites, extra)
    print("Last rung and count", sorted(counts.items()))
    print("Uniform k SHA256", sha256(passed).hexdigest())
    print("Full and short", 4096-counts[0], short)
    lower_rate(4096-counts[0], ".998")
    lower_rate(short, ".91")
    return jobs+[fallback]


def host_source():
    """Specialize the measured host graph, retaining its inverse tables and caches."""
    source = (ROOT/"gfn_group_seeds.h").read_text()
    source = source[source.index("#include"):source.index("template<bool Diagonal, bool Audit=true>")]
    changes = (
        ("U wide = 0;", "U wide = 0;\n    bool folded = false;\n    Digits root;"),
        ("squares(Digits(x),23)", "squares(Digits(x),23-folded)"),
        ("squares(start,p == 2 ? 17 : 20)", "squares(start,(p == 2 ? 17 : 20)-folded)"),
        ("squares(Digits(Big(1) << 23),17)", "squares(Digits(Big(1) << 23),17-folded)"),
        ("cache[scale16] = squares(cache[half],2);",
         "cache[scale16] = squares(cache[half],2);\n"
         "        if (folded) cache[scale16] = multiply(root,cache[scale16]);"),
        ("Digits key(right ? position.q-value : value);",
         "const bool negate = folded ? (value & 1) : right;\n"
         "            Digits key(negate ? position.q-value : value);"),
    )
    for before, after in changes:
        assert source.count(before) == 1
        source = source.replace(before, after)
    return source+r"""
} // namespace grouped
#include <cstdio>
int main() {
    using namespace grouped;
    Plan plan;
    std::array<uint16_t,283076> table;
    assert(std::fread(&plan,sizeof(plan),1,stdin) == 1);
    assert(std::fread(table.data(),sizeof(table),1,stdin) == 1);
    W k;
    while (std::fread(&k,sizeof(k),1,stdin) == 1) {
        Join<true,true> job(k);
        Big mont;
        assert(std::fread(&mont,sizeof(mont),1,stdin) == 1);
        job.folded = mont != 0;
        job.root = Digits(mont);
        if (job.folded) {
            const Big z = job.multiply(job.root,job.root).value();
            assert(z+job.position.one.value() == job.position.q);
        }
        Keys keys;
        job.initialize(k,plan,table.data());
        job.output(plan.left,false,keys.data());
        job.expand(plan);
        job.output(plan.right,true,keys.data()+axes);
        assert(job.calls == (job.folded ? 14975u : 15364u));
        assert(std::fwrite(keys.data(),sizeof(Digits),keys.size(),stdout) == keys.size());
    }
    assert(std::feof(stdin));
}
"""


def reference(q, mont, x, right):
    base = 16*x if right else x
    exponent = -POWER if right else POWER
    original = int(mp.powmod(base, exponent, q))*RADIX % q
    if right:
        original = q-original
    if not mont:
        return original
    half = int(mp.powmod(base, exponent//2, q))*(mont if right else RADIX) % q
    assert half*half % q == original*RADIX % q
    return q-half if half & 1 else half


def join_check(k, mont, x, y, keys):
    q = 1+STEP*k
    assert keys == [reference(q, mont, v, right)
                    for right, axis in ((False, x), (True, y)) for v in axis]
    root = pow(next(a for a in range(2, 512) if pow(a, k*POWER, q) == q-1), k, q)
    scale = pow(16*y[0], -1, q)
    left = [root*scale % q, pow(root, -1, q)*scale % q, -root*scale % q]+x[3:]
    keys[:3] = [reference(q, mont, value, False) for value in left[:3]]
    assert keys[0] == keys[1] == keys[2] == keys[len(x)] != keys[3]
    tags = grouped.tags(k, keys)
    tags[3] = tags[len(x)]
    direct = lambda i, j: pow(16*left[i]*y[j], POWER, q) == q-1
    hits, count, checks, walked = grouped.walk(tags[:len(x)], tags[len(x):], direct, 128)
    assert count == 3 and set(hits) == {(0, 0), (1, 0), (2, 0)} and checks > count
    return count, checks, walked


def graph_checks(plan, jobs, left, right):
    payload = plan+b"".join(pack("<Q", k)+root.to_bytes(16, "little") for k, root in jobs)
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"folded"
        run(["clang++", "-std=c++17", "-O1", "-fsanitize=undefined",
             "-fno-sanitize-recover=all", "-I", ROOT, "-x", "c++", "-", "-o", binary],
            input=host_source().encode(), check=True, timeout=25)
        data = run([binary], input=payload, stdout=-1, check=True, timeout=15).stdout
    width = 4800*12
    assert len(data) == len(jobs)*width
    outcomes = []
    for index, (k, mont) in enumerate(jobs):
        block = data[index*width:(index+1)*width]
        keys = [a+(b << 29)+(c << 58) for a, b, c in iter_unpack("<III", block)]
        outcomes.append(join_check(k, mont, left, right, keys))
    print("Graph k", [k for k, _ in jobs])
    print("Graph keys, SHA256, hits, confirmations, walked", len(jobs)*4800,
          sha256(data).hexdigest(), *(sum(row) for row in zip(*outcomes)))


def prices():
    for rate in (arb(".998"), arb(".91"), arb(1)):
        delta = 390*rate-1
        fraction = delta/15364
        years = arb("1858.074102")*fraction
        print("Capture rate, modular calls saved, percentage, break-even per key, maximum years",
              *(v.str(12) for v in (rate, delta, 100*fraction, delta/(4800*rate), years)))
        for price in ("112524.691365", "113642.000729"):
            share = years/arb(price)
            print("Campaign base, percentage, speedup", price, (100*share).str(12),
                  (1/(1-share)).str(12))
    assert (390*arb(".998")-1)/15364 > arb(".024")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the cross-checks")
    with ctx.workprec(160):
        schedule, _, x, y = grouped.schedule()
        archived = archived_windows(y[0])
        composite()
        eligible = uniform()
        graph_checks(schedule, archived+eligible, x, y)
        prices()
