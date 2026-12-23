"""Two exact, disjoint partial sums at an accepted 100,000,001-digit label."""
from hashlib import sha256
from time import process_time

from flint import ctx, fmpz

from grid_affine_parity import WIDTH, locate, moments
from grid_affine_sign_bounds import (CUTOFF, FILE, MAX_B, MIN_R, N, PREFIX,
                                     PROOF_DIGEST, SIZE, W, WHEEL_PRIMES)
from grid_eisenstein_wheel import balanced, segments
from grid_radial_walk import saved_step
from grid_reciprocal_density import tree_product

LOW_SPLIT = 73_822_000
HIGH_SPLIT = 74_775_000
INDEX = 2310
C = 8720
FACTOR = 1+C*C


def parts():
    """Separate the split primes used in Y, the other fixed primes, and the free ones."""
    low, middle, high, inert, free_counts = [], [], [], [], []
    count = free = 0
    for block in segments(CUTOFF):
        block = block[block > 19]
        count += len(block)
        inert.append(tree_product(block[block % 4 == 3]))
        split = block[block % 4 == 1]
        low.append(tree_product(split[split <= LOW_SPLIT]))
        middle.append(tree_product(split[(split > LOW_SPLIT) & (split <= HIGH_SPLIT)]))
        tail = split[split > HIGH_SPLIT]
        free += len(tail)
        high.append(tree_product(tail))
        free_counts.append(tree_product(tail-1))
    assert count == WHEEL_PRIMES
    low, middle, high, inert = map(balanced, (low, middle, high, inert))
    assert low*middle*high*inert*W == fmpz.primorial_ui(CUTOFF)
    cardinality = balanced(free_counts)
    print("Free primes, free product bits, local point and local class bits",
          free, high.bit_length(), cardinality.bit_length(), cardinality.bit_length()-free)
    return low, middle, high, inert


def prefix():
    records = FILE.read_bytes()
    assert sha256(records).hexdigest() == PROOF_DIGEST
    return balanced([fmpz(int.from_bytes(records[i-64:i], "big"))
                     for i in range(SIZE, PREFIX*SIZE+1, SIZE)])


def planted_height(root, core, locked, other_split):
    """Choose an odd multiplier, enforcing exactly one copy of the planted divisor."""
    p = FACTOR
    assert p > CUTOFF and fmpz(p).is_prime() and C % 4 == 0
    target = C*pow(int(core % p), -1, p) % p
    t = 17*root//(16*core)+1
    t += (target-t) % p
    if t % 2 == 0:
        t += p
    core_mod = core % other_split
    for attempt in range(1, 513):
        # The small side of this gcd has only about two million bits.
        if locked.gcd(t) == 1:
            residue = core_mod*t % other_split
            if (residue*residue+1).gcd(other_split) == 1:
                y = core*t
                if (1+int(y % (p*p))**2) % (p*p):
                    print("Lifts tried, t bits, Y bits, Y mod p", attempt, t.bit_length(),
                          y.bit_length(), int(y % p))
                    return y, t
        t += 2*p
    raise ArithmeticError("No usable lift of the small divisor")


def experiment():
    low, middle, high, inert = parts()
    first_primes = prefix()
    d0 = first_primes*low
    d1 = middle*inert
    fixed = d0*d1
    root = fmpz(1) << (N//2)
    assert (fixed*high).bit_length() > MIN_R
    assert fixed*min(d0, d1) > 4*FACTOR*root
    print("D0, D1, D bits, isolation product bits, required bits",
          d0.bit_length(), d1.bit_length(), fixed.bit_length(),
          (fixed*min(d0, d1)).bit_length(), (4*FACTOR*root).bit_length())
    q = saved_step()
    core = W*q*low
    y, t = planted_height(root, core, d1, middle*high)
    assert 17*root < 16*y < 18*root and y % 4 == 2
    assert y % d0 == 0
    assert y.gcd(d1) == 1
    # The row fits: (4Wq)(1 + 2^26 B) < X/16, and n exceeds 9X/8.
    assert (4*W*q).bit_length()+MAX_B+27 < N-4 and INDEX < WIDTH
    assert y % FACTOR == C
    a = 1-C*C
    b = 2*C
    x2, rem_x = divmod(a+b*y, FACTOR)
    y2, rem_y = divmod(b-a*y, FACTOR)
    assert rem_x == rem_y == 0 and x2 > 1 and y2 > 0
    assert x2 % 2 == 1 and y2 % 4 == 2
    assert a*x2+b*y2 == FACTOR and b*x2-a*y2 == FACTOR*y
    assert x2 % FACTOR or y2 % FACTOR
    assert FACTOR*y2 % d0 == b
    assert d0 % 29 == 0 and y % 29 == 0 and y2 % 29 == 21
    n = y*y+1
    other_norm = x2*x2+y2*y2
    assert n == other_norm
    assert n % FACTOR == 0 and n % (FACTOR*FACTOR) != 0
    assert n > 9*(root*root//8) and n < 3*(root*root//2)
    print("Label bits, second pair bits, n mod p²", n.bit_length(),
          x2.bit_length(), y2.bit_length(), int(n % (FACTOR*FACTOR)))
    # Reconstruct the actual row from the lift. Only its placement is by design.
    wheel = low*middle*high*inert
    step = 4*W*q
    stride = first_primes*wheel**2
    base = 1+step//2
    start, rem = divmod(W*q*(low*t)**2-2, 4)
    assert rem == 0
    start -= INDEX*stride
    # K <= start < 2K follows from these slightly tighter inequalities.
    left = step*start
    assert root**2 <= left < 2*root**2
    first = base+left
    assert first.gcd(wheel) == 1
    distance = step*stride
    assert distance % FACTOR and FACTOR > WIDTH
    assert first+(WIDTH-1)*distance < 3*root**2
    positions = []
    for norm in (n, other_norm):
        index, residual = divmod(norm-first, distance)
        assert residual == 0 and 0 <= index < WIDTH
        positions.append(int(index))
    assert positions == [INDEX, INDEX]
    print("Start bits, step bits, positions", start.bit_length(), distance.bit_length(), positions)
    words = [moments([position]) for position in positions]
    assert words[0] == words[1] and locate(words[0], WIDTH) == [INDEX]
    assert moments(positions) == (0, 0, 0, 0)
    print("Contribution of each isolated part", words[0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    experiment()
    print("Single-thread CPU seconds", round(process_time()-started, 3))
