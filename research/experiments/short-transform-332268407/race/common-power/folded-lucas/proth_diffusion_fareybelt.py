"""One pair of common roots for split primes in a wide norm interval."""

from hashlib import sha256
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyfirst import CASES
from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U, independent, labels
from proth_diffusion_fareysample import SIEVE_HASH, new_roots, thin_primes


def rows(lo, hi):
    """All positive odd norms in (lo, hi], including nonprimitive rows."""
    if not 29 <= lo < hi <= 8*lo:
        raise ValueError("this interval requires 29 <= lo < hi <= 8*lo")
    for g in (1, 29):
        scale = 58//g
        for b in range(1, isqrt(hi//g)+1, 2):
            offset = g*b*b
            lower = isqrt(max(0, lo-offset)//scale)
            upper = isqrt((hi-offset)//scale)
            for c in range(lower+1, upper+1):
                yield g*b, c, offset+scale*c*c


def product_tree(lo, hi):
    """Multiply in Z[sqrt(-58)] and retain a tree of ordinary denominators."""
    roots = []
    leaves = []
    for a, c, d in rows(lo, hi):
        roots.append((fmpz(a), fmpz(c)))
        leaves.append(fmpz(d))
    tree = [leaves]
    while len(roots) > 1:
        children = tree[-1]
        parents = []
        reduced = []
        for i in range(1, len(roots), 2):
            a, b = roots[i-1]
            c, d = roots[i]
            reduced.append((a*c-58*b*d, a*d+b*c))
            parents.append(children[i-1]*children[i])
        if len(roots) % 2:
            parents.append(children[-1])
            reduced.append(roots[-1])
        tree.append(parents)
        roots = reduced
    a, c = roots[0] if roots else (fmpz(1), fmpz(0))
    return a, c, tree


def common_roots(lo, a, c, exponent, first):
    """Remove small factors and solve once over the entire surviving product."""
    norm = a*a+58*c*c
    modulus = norm
    part = modulus.gcd(fmpz.primorial_ui(lo))
    while part > 1:
        modulus //= part
        part = modulus.gcd(part*part)
    if modulus == 1:
        return norm, modulus, 0, 0
    scale = a*pow(fmpz(2), exponent, modulus) % modulus
    inverse = pow(6*scale, -1, modulus)
    plus = ((c-first*scale)*inverse) % modulus
    minus = ((-c-first*scale)*inverse) % modulus
    return norm, modulus, plus, minus


def recover(tree, level, index, modulus, plus, minus):
    """A zero remainder at a leaf identifies a prime without a primality test."""
    if not level:
        if not modulus:
            yield int(tree[0][index]), tuple(sorted((int(plus), int(minus))))
        return
    lower = tree[level-1]
    for child in range(2*index, min(2*index+2, len(lower))):
        d = lower[child]
        yield from recover(tree, level-1, child, modulus % d, plus % d, minus % d)


def combined(lo, hi, exponent, first, *, report=False):
    start = process_time()
    a, c, tree = product_tree(lo, hi)
    built = process_time()
    norm, modulus, plus, minus = common_roots(lo, a, c, exponent, first)
    solved = process_time()
    answers = []
    if tree[0]:
        # Even a single leaf must see the remainder of the modulus at its norm.
        residue = modulus % tree[-1][0]
        answers.extend(recover(tree, len(tree)-1, 0, residue, plus, minus))
    results = dict(answers)
    stop = process_time()
    assert len(results) == len(answers)
    if report:
        print("lo hi rows norm_bits product_bits primes", lo, hi, len(tree[0]),
              norm.bit_length(), modulus.bit_length(), len(results))
        print("CPU build, common roots, recovery, total", built-start, solved-built,
              stop-solved, stop-start)
    return results


def direct(lo, hi, exponent, first):
    """Independent control using individual primality tests and modular square roots."""
    results = {}
    for p in range(lo+1+lo%2, hi+1, 2):
        if not fmpz(p).is_prime():
            continue
        coeff = 58*pow(4, exponent, p) % p
        if pow(-coeff, (p-1)//2, p) != 1:
            continue
        root = int(fmpz(-pow(coeff, -1, p) % p).sqrtmod(p))
        inv = pow(6, -1, p)
        results[p] = tuple(sorted((x-first)*inv % p for x in (root, -root)))
    return results


def controls():
    count = primes = 0
    for lo in (29, 31, 59, 64, 163, 887, 4096):
        for hi in (lo+1, lo+2, lo+11, 2*lo, 8*lo):
            actual = combined(lo, hi, count, 1+6*count)
            assert actual == direct(lo, hi, count, 1+6*count)
            count += 1
            primes += len(actual)
    print("Control intervals and prime rows", count, primes)


def strike(live, entries):
    raw = 0
    for p, starts in entries.items():
        for t in starts:
            count = len(range(t, SIZE, p))
            raw += count
            live[t::p] = bytes(count)
    return raw


def previous():
    live = independent(SIEVE_HASH)
    extras = {p: labels(p, a, c, U, FIRST) for p, a, c in thin_primes()}
    assert min(extras) > 8*LIMIT
    extras.update({p: new_roots(p) for _, p in CASES})
    strike(live, extras)
    assert live.count(1) == 19_610_915
    return live


def experiment():
    start = process_time()
    live = previous()
    print("Original mask CPU", process_time()-start)
    before = live.count(1)
    all_results = {}
    for bits in (18, 19, 20):
        lo, hi = 1 << (bits-1), 1 << bits
        roots = combined(lo, hi, U, FIRST, report=True)
        all_results.update(roots)
        stamp = process_time()
        raw = strike(live, roots)
        after = live.count(1)
        print("Strike CPU including count, raw, new, left", process_time()-stamp,
              raw, before-after, after)
        before = after
    digest = sha256(live).hexdigest()
    print("Composite, unresolved, digest", SIZE-before, before, digest)
    del live
    start = process_time()
    merged = combined(LIMIT, 8*LIMIT, U, FIRST, report=True)
    assert merged == all_results
    print("Merged CPU with return and comparison", process_time()-start)
    start = process_time()
    control = direct(LIMIT, 8*LIMIT, U, FIRST)
    print("Direct roots CPU", process_time()-start)
    assert merged == control
    del merged, all_results
    # Reapply in ascending prime order and check each start in the original formula.
    live = previous()
    for p, starts in control.items():
        power = pow(2, 2*U+1, p)
        assert starts[0] < starts[1] < p
        for t in starts:
            assert (1+29*power*(FIRST+6*t)**2) % p == 0
    start = process_time()
    for p, starts in control.items():
        for t in starts:
            live[t::p] = bytes((SIZE-1-t)//p+1)
    count = live.count(1)
    print("Direct strike CPU including count, unresolved", process_time()-start, count)
    assert sha256(live).hexdigest() == digest
    print("Cost ratio in eligible test counts", 19_610_915/before)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    controls()
    experiment()
    print("Internal CPU", process_time()-begin)
