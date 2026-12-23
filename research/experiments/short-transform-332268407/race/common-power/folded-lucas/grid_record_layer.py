"""A full-size group of first-layer divisor parities on the shifted Prime Grid."""
from hashlib import sha256
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_extension import LIMIT, P, S, survivors
from grid_record_midpoints import C, GRID, WIDTH, viewer_rows
from proth_diffusion_fareycomplete import branch, normalize, section


def start(t, height):
    """T^(4^t) Y_height/Y_(t+1) in the earlier quadratic tower coordinates."""
    def y(level):
        return [(branch(level, 1), 1 << level)] + [
            (branch(i, 1), -(1 << i)) for i in range(3, level)
        ]

    terms = y(height) + [(key, -power) for key, power in y(t+1)]
    return frozenset([(4**t, normalize(terms))])


def section_control():
    """Independent symbolic extraction, without using the leading-weight recursion."""
    cases = 0
    for height in range(4, 10):
        answers = []
        for t in range(2, height-1):
            state = start(t, height)
            expected = (1 << (height-2)) - (1 << (t-1)) + 2*t
            for _ in range(expected):
                state = section(state)
            assert state == {(1, ())} and not section(state)
            answers.append(expected+1)
            cases += 1
        print("height, first vanishing sections", height, answers)
    print("Symbolic checks", cases)


def difference_power(k):
    """Subsets of set bits select all nonzero coefficients of (1+X)^k."""
    result = [0]
    while k:
        step = k & -k
        result += [i+step for i in result]
        k -= step
    return result


def kernel_control():
    # Recover all coefficients from the two arithmetic progressions of divisors.
    ceiling = 1 << 19
    flags = np.zeros(ceiling, np.uint8)
    for d in range(9, ceiling//7+1, 16):
        flags[7*d::16*d] ^= 1
    flags.reshape((-1, 32))[:, :31] = 0
    product = np.zeros_like(flags)
    bound = isqrt(ceiling-1)
    for z in range(1-16*((bound+1)//16), bound+1, 16):
        product[z*z:] ^= flags[:-z*z]
    assert np.array_equal(np.flatnonzero(product), np.arange(8, bound+1, 16)**2)
    print("K times Y4 through degree", ceiling-1, "nonzero coefficients", product.sum())


def bit(n):
    """Direct divisor parity with no coefficient algebra."""
    assert n % 32 == 31
    divisors = [1]
    for q, exponent in fmpz(n).factor():
        divisors = [d*int(q)**k for d in divisors for k in range(exponent+1)]
    return sum(d % 16 == 9 for d in divisors) % 2


def grouped(s, r, j):
    """Direct signed strips, using one representative from each opposite pair."""
    side = 1 << j
    size = side//16
    total = (r*r) << s
    bound = isqrt(total-1)
    values = np.zeros(size, np.uint8)
    for k in range(size):
        residue = pow(5, 4*k, side)
        first = residue-side*((bound+residue)//side)
        for z in range(first, bound+1, side):
            values[k] ^= bit(total-z*z)
    return values


def reduced():
    cases = positions = 0
    for s in (9, 13, 17, 21, 25):
        level = max(6, 2+(s-2).bit_length())
        for r in range(1, 16, 2):
            previous = None
            for j in (level, level+1, level+3):
                row = grouped(s, r, j)
                size = len(row)
                if previous is not None:
                    assert np.array_equal(np.bitwise_xor.reduce(row.reshape(-1, len(previous)), axis=0), previous)
                power = size-(s-1)//4
                expected = int(r % 8 in (1, 7))
                folded = np.zeros_like(row)
                for shift in difference_power(power):
                    folded ^= np.roll(row, -shift)
                assert np.all(folded == expected)
                # Repeated adjacent differences do not use the subset formula.
                diff = row.copy()
                for _ in range(power):
                    diff ^= np.roll(diff, -1)
                assert np.array_equal(diff, folded)
                previous = row
                positions += size
                cases += 1
    print("Small square endpoint tests and cyclic starting positions", cases, positions)


def viewer():
    """The first layer on square-indexed points of the two existing viewer rays."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    script = f"const W={WIDTH}, C={C}, both=true;\n" + mapping + """
    const ray=primeProgression(C*(W+1)-1,C,W+1).reverse();
    for (let i=0;i<64;i++){
        const r=2*i+1, k=r*r, n=k*(W+1)-1;
        if(numberAt(C+k-2,C+k)!==n || numberAt(C+2-k,C-k)!==n)
            throw Error("coordinate");
    }
    process.stdout.write(ray);
    """
    ray = viewer_rows(script)
    assert len(ray) == C
    counts = np.zeros((2, 2), int)
    for r in range(1, 128, 2):
        n = (r*r << 15)-1
        prime = ray[r*r-1]
        assert prime == fmpz(n).is_prime()
        layer = bit(n)
        assert not prime or layer == 0
        counts[prime, layer] += 1
    print("Viewer rows composite/prime and columns layer zero/one", counts.tolist())


def collision():
    """The same entire family of group answers can hide opposite central bits."""
    p, s = 29, 57
    factors = (1_644_350_613_070_663, 591_340_925_676_038_302_263_689)
    for a in (153, 225):
        assert 32*a*a << p <= 1 << s <= 1 << (2*p)
        r = a*((1 << p)-1)
        n = (r*r << s)-1
        assert r % 8 == 7
        assert fmpz(n).is_prime() == (a == 225)
        if a == 153:
            assert n == factors[0]*factors[1]
            assert all(fmpz(q).is_prime() and q > LIMIT for q in factors)
        assert bit(n) == (a == 153)
        print("Scaled a, n, aggregate, central bit", a, n, 1, bit(n))


def record():
    assert S % 4 == 1 and P > 3 and S+2*P == 332_192_811
    j = 29
    size = 1 << (j-4)
    power = size-(S-1)//4
    n = (1 << (j-2))+2-S
    assert n == 4*power+1 == 23_154_761
    # The first update from n=12 enters the four-state cycle.
    state = (0, 0, 0)
    for i in range(5):
        r, c, b = state
        state = ((r-1) % 4, c ^ b ^ int(r in (0, 3)), r % 2)
        if i == 0:
            first = state
        if i == 2:
            assert state == (1, 1, 0)
    assert state == first and (S-6) % 4 == 3
    for height in range(6, j):
        assert (1 << (height-2))+2-(height+1) >= 3
        assert (1 << (height-2)) % 4 == 0
    shifts = difference_power(power)
    offsets = [pow(5, 4*k, 1 << j) for k in shifts]
    assert len(set(offsets)) == len(shifts) == 256
    assert all(z % 32 == 1 for z in offsets)
    centers = survivors()
    active = (centers % 8 == 1) | (centers % 8 == 7)
    assert int(active.sum()) == 158_730 and len(centers) == 316_736
    print("Level, group exponent, group size, first offsets", j, power, len(shifts), offsets[:6])
    print("Parity one, parity zero", int(active.sum()), int((~active).sum()))
    print("SHA-256 active midpoints", sha256(centers[active]).hexdigest())
    print("Total disjoint odd groups", int(active.sum())*(size//len(shifts)))
    isolate = 166_096_436
    assert S+2*P+2*int(centers[-1]).bit_length() < 2*(isolate-1)
    print("Single-pixel level, log2 group size, log2 number of groups",
          isolate, isolate-j+power.bit_count(), j-4-power.bit_count())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    started = process_time()
    kernel_control()
    viewer()
    section_control()
    reduced()
    collision()
    record()
    print("CPU seconds", round(process_time()-started, 3))
