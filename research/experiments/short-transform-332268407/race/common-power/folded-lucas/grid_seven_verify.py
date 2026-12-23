"""Independent check of compressed comparisons with slopes and cyclic bit rotations."""
from time import process_time

from flint import ctx
import numpy as np

from grid_seven_rotation import literal
from grid_seven_search import label_root


def projected(size, first, second):
    """Compare two depths with the same columns using a packed log-coordinate row."""
    modulus = 4*size
    delta = 7*label_root(size.bit_length()+4) % (2*modulus)
    gamma = -(3+delta)//2 % modulus
    logs = {pow(5, i, modulus): i for i in range(size)}
    alpha = logs[gamma]
    mask = (1 << size)-1
    length = size//2+1

    def turn(row, shift):
        return ((row << shift) & mask) ^ (row >> (size-shift))

    def slope(n):
        return min(n % size, (-n) % size)

    def seed(m):
        state = [[0]*length for _ in range(3)]
        for x, y, z in literal(m):
            u = (y+delta*x)//2 % modulus
            color = next(i for i, value in enumerate((x, y, z)) if value % 3 == 0)
            position = slope(z//4*pow(u, -1, size))
            state[color][position] ^= 1 << logs[-u % modulus]
        return state

    inverse = pow(gamma, -1, size)
    direct = [slope(2*i*inverse) for i in range(length)]
    jumps = []
    for s in range(1-length, length):
        dest = slope((1-2*s)*inverse*pow(1+2*s, -1, size))
        shift = logs[gamma*(1+2*s)**2 % modulus]
        jumps.append((dest, shift))
    read = [logs[(1+4*i*i) % modulus] for i in range(length)]
    axis = logs[(5-delta)//2 % modulus]
    start = max(3, size.bit_length())
    assert start <= first < second
    previous, current = seed(start), seed(start+1)
    pattern = 0
    for m in range(start, second+1):
        if m in (first, second):
            for row, shift in zip(previous[0], read, strict=True):
                pattern ^= turn(row, shift)
        new = [[0]*length for _ in range(3)]
        for color in range(3):
            dest = new[(1, 0, 2)[color]]
            for i, row in enumerate(current[color]):
                if row:
                    dest[direct[i]] ^= turn(row, alpha)
            dest = new[(1, 2, 0)[color]]
            for i, row in enumerate(previous[color]):
                if row:
                    for index in (length-1+i, length-1-i):
                        position, shift = jumps[index]
                        dest[position] ^= turn(row, shift)
        # Both signed jumps coincide on the unique true axis. Restore its one child.
        new[0][slope(inverse)] ^= 1 << ((m*alpha+axis) % size)
        previous, current = current, new

    result = np.zeros(size, dtype=np.uint8)
    for power, index in logs.items():
        column = (-power*pow(delta, -1, modulus) % modulus)//4
        result[column] = (pattern >> index) & 1
    return result


def check():
    for size, first, last, expected in (
            (256, 195, 323, "0100101010010100101011000001101001111101100011100100000101001100"),
            (512, 459, 715, "1000101111010101101001101001110101001100110011110000100011101110")):
        bits = projected(size, first, last)
        assert "".join(map(str, bits)) == expected*(size//64)
        print("Reduced depth pair, comparison bits checked", first, last, len(bits))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check()
    print("CPU seconds", round(process_time()-start, 3))
