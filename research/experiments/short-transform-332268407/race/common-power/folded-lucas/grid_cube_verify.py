"""Independent cubic-pole reader by residue extraction and blocked scalar products."""
from hashlib import sha256
from pathlib import Path
from time import process_time

from flint import ctx, nmod_poly

SIZE = 8192
DEGREE = 7239
WIDTH = 2*SIZE-DEGREE
FOLDER = Path(__file__).parent


def exponential(length):
    """Integrate n*E_n = sum of E_{n-2^j} with enough bits to divide exactly."""
    # Each new coefficient can lose v_2(n) bits. Reserve v_2((length-1)!).
    maximum = length-1
    modulus = 1 << (1+maximum-maximum.bit_count())
    values = [1]
    for n in range(1, length):
        numerator = sum(values[n-(1 << j)] for j in range(n.bit_length()))
        scale = n & -n
        assert numerator % scale == 0
        modulus //= scale
        odd = n//scale
        values.append((numerator//scale)*pow(odd, -1, modulus) % modulus)
    assert modulus == 2
    return nmod_poly([x & 1 for x in values], 2)


def pack(poly):
    return int("".join(str(int(a)) for a in reversed(poly.coeffs())) or "0", 2)


def weights(data):
    """Read the eigenvalue and compute the linear form [W^WIDTH] tau U^D F(W²)."""
    assert len(data) == (WIDTH+7)//8
    packed = int.from_bytes(data, "little")
    assert packed & 1 and packed.bit_length() <= WIDTH
    unit = nmod_poly([(packed >> k) & 1 for k in range(WIDTH)], 2)
    power = unit.pow_trunc(DEGREE, WIDTH)
    tau = nmod_poly([], 2)
    for j in range(WIDTH.bit_length()):
        tau[1 << j] = 1
    product = power.mul_low(tau, WIDTH+1)
    return sum(int(product[WIDTH-2*i]) << i for i in range((WIDTH+1)//2))


def evaluate(data):
    """Pair the form with E(X)^k for all k using k=u+128v and Frobenius."""
    form = weights(data)
    length = (WIDTH+1)//2
    base = exponential(length)
    block = 128
    powers = []
    term = nmod_poly([1], 2)
    for _ in range(block):
        powers.append(pack(term))
        term = term.mul_low(base, length)
    answer = []
    for v in range(SIZE//block):
        shifted = 0
        for i in range((length+block-1)//block):
            if powers[v] >> i & 1:
                shifted ^= form >> (i*block)
        answer.extend((shifted & p).bit_count() & 1 for p in powers)
    return answer


def class_order(answer):
    """Enumerate z=1 mod 4 as powers of five, using a single lifted log constant."""
    # log(5)/4 mod SIZE equals (5^SIZE - 1)/(4 SIZE) at this precision.
    slope = (pow(5, SIZE, 4*SIZE*SIZE)-1)//(4*SIZE)
    assert slope & 1
    z = 1
    table = bytearray(SIZE//8)
    visited = set()
    for index in range(SIZE):
        offset = (z-1)//4
        visited.add(offset)
        table[offset//8] |= answer[slope*index % SIZE] << (offset % 8)
        z = 5*z % (4*SIZE)
    assert len(visited) == SIZE and z == 1
    return bytes(table)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    start = process_time()
    data = (FOLDER/"grid_cube_pole.bits").read_bytes()
    result = class_order(evaluate(data))
    expected = (FOLDER/"grid_cube_classes.bits").read_bytes()
    assert len(expected) == SIZE//8
    mismatch = sum((x ^ y).bit_count() for x, y in zip(result, expected))
    print("Input SHA-256", sha256(data).hexdigest())
    print("Output SHA-256", sha256(result).hexdigest())
    print("Classes, ones, offset zero, mismatches",
          SIZE, sum(x.bit_count() for x in result), result[0] & 1, mismatch)
    assert mismatch == 0
    print("CPU seconds", round(process_time()-start, 3))
