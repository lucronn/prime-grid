"""Joint binary and ternary parity of square complements, with inherited primes removed."""
from hashlib import sha256
from itertools import product
from math import isqrt, sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_mat

from grid_companion_powers import viewer_sieve
from grid_parallel_sqfamily import power
from grid_parallel_sqfold import SPLIT, lucas, read_tree, screen
from grid_parallel_sqphase import step
from grid_record_ternary_witness import noncube
from grid_strip_holdout import small_primes

PERIOD = {2: 3, 3: 126}
J = 3*2**26 + 3
BOUND = 192_114_379


def primitives(h):
    """Verify the return on differences between the three children of each cell."""
    q = 3**h
    values = range(1, q, 3)
    states = [w for w in product(values, repeat=3) if sum(x*x for x in w) % q == 0]
    index = {w: i for i, w in enumerate(states)}
    size = len(states)
    assert size == (q//3)**2
    edges = np.zeros((3, size, size), dtype=np.uint8)
    r = np.zeros_like(edges[0])
    for j, w in enumerate(states):
        for i in range(3):
            dest = tuple(x % q for x in step(w, i))
            edges[i, index[dest], j] = 1
        turn = tuple(x*(1+q//3) % q for x in w)
        r[index[turn], j] = 1
    moves = [nmod_mat(edge.tolist(), 2) for edge in edges]
    a = moves[0]+moves[1]+moves[2]
    r = nmod_mat(r.tolist(), 2)
    project = r + r**2
    assert a*r == r*a and r**3 == r**0 and project**2 == project
    period = PERIOD[h]
    assert a**period * project == project
    for p, _ in fmpz(period).factor():
        assert a**(period//int(p)) * project != project
    # A single degree-raising insertion at any step cancels over the period.
    u = project
    one_insertion = [0*project for _ in moves]
    for _ in range(126):
        one_insertion = [a*v+move*u for move, v in zip(moves, one_insertion)]
        u = a*u
    assert u == project and all(v == 0*project for v in one_insertion)
    print('Modulus, states, nontrivial rank, period', q, size, project.rank(), period)


def unsigned(value, modulus):
    r = value % modulus
    return np.minimum(r, modulus-r)


def cells(t, bits, h):
    """Use the same sign for both coordinates, chosen to make t = 1 mod 3."""
    signed = np.where(t % 3 == 1, t, -t)
    return (signed % (1 << bits))*3**h + signed % 3**h


def parity_indices(keys):
    unique, counts = np.unique(keys, return_counts=True)
    return unique[counts % 2 == 1]


def mark_positions(exe, e):
    return 1 + 2*np.flatnonzero(read_tree(exe, e))


def remove_cubes(source, earlier):
    """At e=27 the only lower class orders are inherited from e=9."""
    images = np.abs(2*earlier**3-3**10*earlier)
    assert len(np.unique(images)) == len(earlier) and np.isin(images, source).all()
    assert np.all(unsigned(images, 9) == 2)
    return np.setdiff1d(source, images, assume_unique=True)


def direct_marks(e, primes):
    """Independent small-sphere reference from divisor counts, one slot per odd t."""
    total = 2*3**e
    t = np.arange(1, isqrt(total)+1, 2, dtype=np.int64)
    residual = total-t*t
    pairs = np.ones(len(t), dtype=np.uint8)
    for p in primes:
        if p**3 > total:
            break
        if p <= 3 or fmpz(6).jacobi(p) == -1:
            continue
        root = int(fmpz(total % p).sqrtmod(p))
        for r in (root, p-root):
            idx = np.arange((r-1)*pow(2, -1, p) % p, len(t), p)
            exponent = 0
            while len(idx):
                exponent += 1
                residual[idx] //= p
                keep = residual[idx] % p == 0
                done = idx[~keep]
                pairs[done] = pairs[done]*(exponent+1) % 4
                idx = idx[keep]
    # Each remaining cofactor has at most two prime factors with multiplicity.
    # For an odd divisor count so far, require a prime. For 2 mod 4, require a square.
    valid = t % 3 != 0
    candidates = np.flatnonzero(valid & (pairs % 2 == 1))
    passed = [i for i in candidates if fmpz(int(residual[i])).is_prime()]
    idx = np.flatnonzero(valid & (pairs % 4 == 2))
    squares = idx[np.rint(np.sqrt(residual[idx])).astype(np.int64)**2 == residual[idx]]
    return t[np.union1d(np.asarray(passed, dtype=np.int64), squares)]


def representatives(fresh, primes):
    """Test the first positive representative of each guaranteed group."""
    size = int(fresh[-1])+1
    possible = np.ones(size, dtype=bool)
    for p in primes:
        if p <= 3 or fmpz(6).jacobi(p) == -1:
            continue
        square = p*p
        total = 2*pow(3, pow(3, J, p*(p-1)), square) % square
        a = int(fmpz(total % p).sqrtmod(p))
        for root in (a, p-a):
            t = np.arange(root, size, p, dtype=np.int64)
            possible[t[(total-t*t) % square != 0]] = False
        if p == 47:
            assert total-1 == 423
    assert int(possible[fresh].sum()) == 66_830 and not possible[1]
    print('First representatives excluded', int((~possible[fresh]).sum()))


def enormous(exe):
    bits = 28
    for e, j in ((27, J), (9, J-1)):
        assert pow(3, j, PERIOD[3] << (bits-1)) == e
    source, earlier = mark_positions(exe, 27), mark_positions(exe, 9)
    pixels = viewer_sieve(65_536, 'process.stdout.write(primeProgression(65535,32768,2).reverse());')
    primes = [2]+(2*np.flatnonzero(np.frombuffer(pixels, dtype=np.uint8))+1).tolist()
    assert primes == list(small_primes(65_536))
    assert np.array_equal(direct_marks(27, primes), source)
    assert np.array_equal(direct_marks(9, primes), earlier)
    fresh = remove_cubes(source, earlier)
    representatives(fresh, primes)
    assert isqrt(2*3**27) < 2**(bits-1)
    assert len(fresh) == len(parity_indices(cells(fresh, bits, 3))) == 157_282
    mask = np.zeros((isqrt(2*3**27)+1)//2, dtype=np.uint8)
    mask[fresh//2] = 1
    digest = sha256(np.packbits(mask, bitorder='little')).hexdigest()
    assert digest == '52dd7dfe1ce6d45c01fcce50b9972029cec538acecb37f8c3d8373c81a80e5e8'
    # a <= X for reduced forms of discriminant -4p
    x = (4*arb(10)**BOUND/3).sqrt()
    ratio = x*(1+x.log())/(2*arb(3)**J)
    assert ratio < 1
    print('Original marks, inherited, new, class-number ratio',
          len(source), len(earlier), len(fresh), float(ratio))
    keys = cells(fresh, bits, 3)
    traces, counts = np.unique(keys % 27, return_counts=True)
    print('New groups by signed trace modulo 27', list(zip(traces.tolist(), counts.tolist())))
    # A concrete check on the first mark. Repeated cubing preserves its prime.
    p = 2*3**27-1
    assert fmpz(p).is_prime() and fresh[0] == 1
    t, s = 1, 1
    for e in (27, 81, 243):
        assert t*t+p*s*s == 2*3**e and s % p
        t, s = 2*t**3-3**(e+1)*t, s*(2*t*t-3**e)
        assert unsigned(t, 9) == 2
    assert t*t+p*s*s == 2*3**729 and s % p
    print('First source prime and new-group address', p, 1)
    return fresh


def lift_trace(t, q, modulus):
    """Real part after the odd q-th power divided by 2^((q-1)/2), from height 27."""
    def multiply(left, right):
        x, y = left
        u, v = right
        return (x*u - (y*v % modulus)*n) % modulus, (x*v+y*u) % modulus

    assert modulus < 2**29 and q % 2
    n = (2*3**27-t*t) % modulus
    pair = (t % modulus, 1)
    base = ((t*t-3**27) % modulus, t % modulus)
    k = q//2
    while k:
        if k % 2:
            pair = multiply(pair, base)
        base = multiply(base, base)
        k //= 2
    return pair[0]


def inherited_control(fresh):
    for q, bits in ((8_257_537, 17), (8_716_289, 16)):
        assert fmpz(q).is_prime() and q % 24 != 5
        assert all((f*(q-1)) % (126 << (bits-1)) == 0 for f in (9, 27))
        modulus = 27 << bits
        base = cells(fresh, bits, 3)
        lifted = lift_trace(fresh, q, modulus)
        assert np.all(lifted % (1 << bits) == fresh % (1 << bits))
        # Independent expansion after dropping multiples of 3^27.
        assert np.all(lifted % 27 == fresh % 27 * np.array([
            pow((2*r*r) % 27, q//2, 27) for r in range(27)
        ])[fresh % 27] % 27)
        old = cells(lifted, bits, 3)
        new = parity_indices(np.concatenate((base, old)))
        print('Exponent, bits, odd after cubing correction, inherited, fresh, at 1 mod 27',
              q*27, bits, len(parity_indices(base)), len(parity_indices(old)),
              len(new), int((new % 27 == 1).sum()))
        assert (len(new) == 0) == (q == 8_257_537)


def check_periods():
    """Direct walk with binary sign retained and ternary phase normalized by the tree."""
    for h, bits in ((2, 5), (3, 3)):
        binary, q = 1 << bits, 3**h
        modulus = q*binary
        layer = {(1, 1, modulus-2)}
        start = 4
        period = PERIOD[h] << (bits-1 if h == 2 else bits-2)
        for m in range(1, start+period+1):
            new = set()
            for w in layer:
                for i in range(3):
                    key = tuple(n % modulus for n in step(w, i))
                    if key in new:
                        new.remove(key)
                    else:
                        new.add(key)
            layer = new
            if m in (start, start+period//2, start+period):
                hist = np.zeros((binary, q), dtype=np.uint8)
                for t, _, _ in layer:
                    assert t % 3 == 1
                    hist[t % binary, t % q] ^= 1
                if m == start:
                    initial = hist
                elif h == 3 and m == start+period//2:
                    assert not np.array_equal(hist, initial)
                elif m == start+period:
                    assert np.array_equal(hist, initial) and hist.any()
        print('Direct joint return at h, bits, depth difference', h, bits, period)


def choose(source, base, shift, h, bits, remove_five=False):
    """Project the full-sphere parity onto the much sparser Lucas strip."""
    assert shift % (PERIOD[h] << (bits-1 if h == 2 else bits-2)) == 0
    assert pow(3, shift, 1 << bits) == 1 and shift >= h
    edge = 2*(isqrt(2*3**base)//2)
    j = np.arange(-edge, edge+1, 2, dtype=np.int64)
    keys = cells(source, bits, h)
    if remove_five:
        # t + s sqrt(-5) = (1+sqrt(-5))(-2+sqrt(-5))^((e-1)/2)
        modulus = (1 << bits)*3**h
        a, b = power((-2, 1), (base-1)//2+shift, 5, modulus)
        keys = np.append(keys, cells(a-5*b, bits, h))
    odd = parity_indices(keys)
    targets = ((1+j) % (1 << bits))*3**h + 1
    return j, np.isin(targets, odd), targets, odd


def large_strip(exe, base):
    e = 231_211_008+base
    assert fmpz(e).is_prime() and e % 5
    shift, bits = (e-base)//2, 19
    source = mark_positions(exe, base)
    j, select, keys, odd = choose(source, base, shift, 3, bits, remove_five=True)
    total = 2*3**base
    assert 3**(base+3) > 4*total and shift > base+3
    lo = (2*shift*arb(3).log()+arb(total-int(j[-1])**2-1).log())/arb(10).log()
    hi = (2*shift*arb(3).log()+arb(total).log())/arb(10).log()
    assert lo > 100_000_000
    print('Practical exponent and log10 bounds', e, float(lo), float(hi))
    initial = screen(base, shift, j, 65_536)
    deep = screen(base, shift, j, 4_000_000)
    assert not np.any(deep & ~initial)
    print('Odd groups, odd at 1 mod 27', len(odd), np.count_nonzero(odd % 27 == 1))
    for cohort in (np.ones(len(j), dtype=bool), initial, deep):
        print('All, selected, distinct selected cells', int(cohort.sum()),
              int((cohort & select).sum()), len(np.unique(keys[cohort & select])))
    expected = (select & initial).sum()*deep.sum()/initial.sum()
    print('Compared with deeper uniform survival', float(expected),
          float((deep & select).sum()/expected))
    pending = j[deep]
    for q in SPLIT:
        y = pow(3, shift, q)
        n = (total%q*y*y-(1+y*(pending % q))**2) % q
        qualified = np.array([noncube(i, q) for i in range(q)])
        pending = pending[~qualified[n]]
        if not len(pending):
            break
    assert not len(pending)
    print('Witness coverage through', q, 'first selected survivors', j[deep & select][:5])
    print('Mask hash', sha256(np.packbits(deep, bitorder='little')).hexdigest())


def small_strips(exe, h, shifts):
    seen = chosen = hits = primes = 0
    expected = variance = 0.0
    for f in (11, 13, 15):
        source = mark_positions(exe, f)
        total = 2*3**f
        for shift in shifts:
            multiplier = shift//PERIOD[h]
            bits = (multiplier & -multiplier).bit_length() + int(h == 3)
            j, selected, _, _ = choose(source, f, shift, h, bits)
            eligible = screen(f, shift, j, 719)
            y = fmpz(3)**shift
            assert y > 4*total
            won = np.zeros(len(j), dtype=bool)
            for i in np.flatnonzero(eligible):
                n = total*y*y - (1+int(j[i])*y)**2
                if n.is_probable_prime():
                    assert lucas(n)
                    won[i] = True
            size, k = int(eligible.sum()), int((eligible & selected).sum())
            marked = int(won.sum())
            seen += size
            chosen += k
            hits += int((won & selected).sum())
            primes += marked
            expected += k*marked/size
            variance += k*(size-k)*marked*(size-marked)/(size*size*(size-1))
    print('h, labels, selected, primes, hits, expected, reference SD',
          h, seen, chosen, primes, hits, expected, sqrt(variance))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    for h in PERIOD:
        primitives(h)
    check_periods()
    with TemporaryDirectory() as folder:
        exe = Path(folder)/'sphere'
        run(['rtk', 'proxy', 'clang++', '-O3', '-std=c++17', 'grid_parallel_sqfold.cpp',
             '-o', exe], check=True)
        fresh = enormous(exe)
        inherited_control(fresh)
        for base in (19, 23):
            large_strip(exe, base)
        small_strips(exe, 2, range(48, 433, 48))
        small_strips(exe, 3, (504, 1008))
    print('Python CPU seconds', process_time()-start)
