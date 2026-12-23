"""Count prime centers on the powers-of-two grid with the ternary quadratic form."""
from collections import defaultdict
from ctypes import CDLL, c_int
from math import gcd, isqrt, prod
from pathlib import Path
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

from flint import ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_sphere_lucas import certify
from grid_translate_family import R, B, E, locate
from mersenne_grid_selection import GRID, LAST, WIDTH


def child(state, sign):
    u, y, z = state
    term = 2*sign*u
    return z, term-y, term+3*y


def parent(state):
    z, next_y, next_z = state
    y = (next_z-next_y)//4
    signed = (next_y+y)//2
    sign = 1 if signed % 4 == 1 else -1
    origin = (sign*signed, y, z)
    assert all(x % 4 == 1 for x in origin)
    assert child(origin, sign) == state
    return origin, sign


def tree(depth):
    if depth == 0:
        yield (1, 1, 1)
        return
    for point in tree(depth-1):
        for s in (-1, 1):
            yield child(point, s)


def literal(e):
    """Independent enumeration on small spheres using positive coordinates."""
    points = set()
    scale = 1 << e
    for x in range(2, isqrt(scale)+1, 4):
        for y in range(1, isqrt((scale-x*x)//3)+1, 2):
            rest = scale-x*x-3*y*y
            z = isqrt(rest)
            if z*z == rest and z:
                points.add(tuple(v if v % 4 == 1 else -v for v in (x//2, y, z)))
    return points


def viewer(e, zvalues, scale=1):
    """Check both displayed copies, once per distinct value, with the viewer's trial primes."""
    assert scale in (1, 3, 7, 13)
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    factor = source[source.index("function smallFactor("):source.index("function describe(")]
    raw = viewer_sieve(LAST, f"""
    const W={WIDTH}, C=(W-1)/2, both=true;
    {mapping}
    {factor}
    const results=[];
    for(let z=1; {scale}*z*z<2**{e}; z+=2) {{
        const value=2**{e}-{scale}*z*z;
        if(({scale}===1 && z%3===0) || ({scale}===7 && z%3!==0) || value>last) continue;
        const x=(last-value)%W, y=Math.floor((last-value)/W);
        if(numberAt(x,y)!==value || numberAt(2*C-x,2*C-y)!==value)
            throw Error("Wrong cell");
        results.push(smallFactor(value)===0 ? 1 : 0);
    }}
    process.stdout.write(Buffer.from(results));
    """)
    assert len(raw) == len(zvalues)
    return np.frombuffer(raw, np.uint8)


def slope_check():
    """Check suffix distances, all residue classes and continuation distinctions."""
    for m in range(1, 16):
        states = list(tree(m))
        modulus = 1 << (m+2)
        by_word = [(y*pow(u, -1, modulus)) % modulus for u, y, _ in states]
        assert sorted(by_word) == list(range(1, modulus, 4))
        for length in range(m):
            # Indices agreeing in their last length bits occupy one class.
            low = (1 << (length+2))-1
            step = 1 << length
            for i in range(step, len(states)):
                assert not (by_word[i] ^ by_word[i-step]) & low
        answers = set()
        for point in states:
            codes = tuple(child(child(point, s), t)[2] % (4*modulus)
                          for s in (-1, 1) for t in (-1, 1))
            answers.add(codes)
        assert len(answers) == 1 << m
    print("Distinct slopes and 2-step continuation vectors verified through", len(answers))


def inspect(e):
    m = (e-3)//2
    limit = isqrt(1 << e)
    entries = defaultdict(list)
    points = list(tree(m))
    assert len(set(points)) == len(points) == 1 << m
    if e <= 21:
        assert set(points) == literal(e)
    for u, y, z in points:
        assert u % 4 == y % 4 == z % 4 == 1
        assert 4*u*u+3*y*y+z*z == 1 << e and z % 3
        if m:
            parent((u, y, z))
        entries[abs(z)].append(gcd(u, y))
    counts = np.zeros((limit+1)//2, np.int32)
    prime = np.zeros(len(counts), np.uint8)
    for z in range(1, limit+1, 2):
        if z % 3 == 0:
            continue
        n = (1 << e)-z*z
        roots = entries.get(z, [])
        counts[z//2] = len(roots)
        factors = fmpz(n).factor()
        expected = prod(int(v+1) for p, v in factors if p % 3 == 1)
        if any(v % 2 and p % 3 == 2 for p, v in factors):
            expected = 0
        assert len(roots)*2 == expected
        assert (len(roots) % 2) == (prod(int(v+1) for p, v in factors) % 4 == 2)
        prime[z//2] = bool(fmpz(n).is_prime())
        assert bool(prime[z//2]) == (roots == [1])
    valid = [z for z in range(1, limit+1, 2) if z % 3]
    if e <= 29:
        shown = [z for z in valid if (1 << e)-z*z <= LAST]
        actual = viewer(e, shown)
        idx = np.array(shown)//2
        assert np.array_equal(actual, prime[idx])
        print("Grid, e, centers, hits, singles, prime", e, len(shown),
              int((counts[idx] % 2).sum()), int((counts[idx] == 1).sum()), int(actual.sum()))
    print("All, e, centers, leaves, hits, singles, prime", e, len(valid), len(points),
          int((counts % 2).sum()), int((counts == 1).sum()), int(prime.sum()))
    return (counts % 2).astype(np.uint8), prime


def compile_native(folder):
    library = Path(folder)/"sphere.dylib"
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-dynamiclib", "-Wall", "-Wextra",
         str(Path(__file__).with_suffix(".cpp")), "-o", str(library)], check=True)
    native = CDLL(str(library))
    array = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    native.dense.argtypes = [c_int, c_int, c_int, array]
    native.sparse.argtypes = [c_int, c_int, c_int, c_int, array]
    native.forward.argtypes = [c_int, c_int, array]
    native.dense.restype = native.sparse.restype = native.forward.restype = None
    return native


def measure(function, fixed, expected, repeats):
    times = [[] for _ in expected]
    for index in range(21):
        for step in range(len(times)):
            mode = (index+step) % len(times)
            target = expected[mode]
            result = np.full_like(target, 255)
            start = process_time_ns()
            for _ in range(repeats):
                function(*fixed, mode, result)
            stop = process_time_ns()
            assert np.array_equal(result, target)
            times[mode].append((stop-start)/(repeats*1000))
    return [round(median(samples), 3) for samples in times]


def sparse(native, r, b, raw, prime):
    limit = isqrt(2 << (2*b))
    wanted = np.zeros(2*limit+1, np.uint8)
    roots = np.zeros_like(wanted)
    total = 0
    for j in range(-limit, limit+1):
        z = 1 + j*(1 << r)
        if not j % 2 or not z % 3:
            continue
        total += 1
        wanted[j+limit] = prime[abs(z)//2]
        roots[j+limit] = raw[abs(z)//2]
        assert certify(r, b, j) == bool(wanted[j+limit])
    def read(residue, modulus):
        return int(roots[(limit+residue) % modulus::modulus].sum()) % 2

    selected = locate(read, b)
    if selected is not None:
        assert roots[limit+selected]
    times = measure(native.sparse, (r, b, limit), (wanted, wanted), 20)
    print("Sparse r, b, candidates, hits, primes, chosen, tree and Lucas us",
          r, b, total, int(roots.sum()), int(wanted.sum()), selected, times)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    slope_check()
    with TemporaryDirectory() as folder:
        native = compile_native(folder)
        for e in (15, 21, 23, 25, 27, 29, 31):
            raw, prime = inspect(e)
            limit = isqrt(1 << e)
            times = measure(native.dense, (e, limit), (raw, prime, prime),
                            max(1, 8000//limit))
            print("Dense e, tree parity, tree primes, three-base us", e, times)
            b = (e-5)//6
            sparse(native, (e-1)//2-b, b, raw, prime)
    m = (E-3)//2
    h = R+2
    assert m == R+B-1 and m-(h-4) == 28
    print("Prize depth, distinct-prefix exponent, steps left", m, h-4, m-(h-4))


if __name__ == "__main__":
    main()
