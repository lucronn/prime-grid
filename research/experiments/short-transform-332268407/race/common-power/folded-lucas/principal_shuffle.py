"""A single fifth coefficient and an integer bit for 5*2^m+1."""
from itertools import product
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat

from principal_window import FIRST


def counts(n):
    """Count visits to the first third of each cycle. Six cycles settle the test."""
    visited = bytearray(n)
    result = []
    for i in range(1, n):
        if visited[i]:
            continue
        w = 0
        x = i
        while not visited[x]:
            visited[x] = 1
            w += x <= n//3
            x = 3*x % n
        assert x == i
        result.append(w)
        if len(result) == 6:
            break
    return result


def determinant_bits(weights):
    # Truncated coefficients of the determinant modulo (2,z^6), and its value at z=2.
    series = 1
    integer = 1
    for w in weights:
        previous = series
        series = 0
        for j in range(1, 6):
            if (j & w) == j:
                series ^= previous << j
        series &= 63
        integer = integer*(pow(3, w, 64)-1) % 64
    return series, integer


def dense(n):
    """Build the whole matrix as a transpose of a 3 by K array, fixing its endpoints."""
    k = (n+1)//3
    matrix = fmpz_mat(n-1, n-1)
    for x in range(1, n):
        row, column = divmod(x, k)
        target = 3*column+row
        matrix[x-1, x-1] = 3 if row == 0 else 1
        matrix[x-1, target-1] = -1
    return int(matrix.det() % 64)


def direct_coefficient(n):
    """Compute the determinant via sparse elimination over F₂[z]/z^6."""
    # Substitution away from each closing edge uses only its unit coefficient 1.
    k = (n+1)//3
    successor = [3*(x % k)+x//k for x in range(n)]
    factor = [3 if x < k else 1 for x in range(n)]
    answer = 1
    for x in range(1, n):
        if not successor[x]:
            continue
        y = successor[x]
        while y != x:
            if factor[y] == 3:
                factor[x] = (factor[x] ^ (factor[x] << 1)) & 63
            successor[x] = successor[y]
            successor[y] = 0
            y = successor[x]
        closing = factor[x] ^ 1
        answer = multiply_truncated(answer, closing)
    return answer


def multiply_truncated(left, right):
    result = 0
    for i in range(6):
        if right & (1 << i):
            result ^= left << i
    return result & 63


def scaled():
    print("m, N, cycle counts in first third (capped at 6 cycles), binary, mod 64, ms, Proth us")
    for m in range(3, 20, 2):
        n = (5 << m)+1
        start = process_time()
        weights = counts(n)
        series, integer = determinant_bits(weights)
        elapsed = 1000*(process_time()-start)
        start = process_time()
        for _ in range(2000):
            proth = pow(3, (n-1)//2, n) == n-1
        proth_us = (process_time()-start)*1e6/2000
        assert bool(series & 32) == bool(integer & 32) == proth == bool(fmpz(n).is_prime())
        if n <= 641:
            assert integer == dense(n)
        if n <= 200_000:
            assert series == direct_coefficient(n)
        print(m, n, weights, series, integer, round(elapsed, 4), round(proth_us, 4))


def rank_witness(n, length, radix):
    """An identity minor in the high/low flattening of the first-return kernel."""
    power = 3**length
    assert radix >= power and n > 3*power*radix
    columns = set()
    rows = set()
    for digits in product((1, 2), repeat=length-1):
        code = 0
        for digit in digits:
            code = 3*code+digit
        x = (code*n//(power*radix)+1)*radix
        assert code*n < power*x and 3*power*x < (3*code+1)*n
        y = x
        for _ in range(length-1):
            y = 3*y % n
            assert 3*y > n
        y = 3*y % n
        assert 3*y < n and y == power*x-code*n
        rows.add((x//radix, y//radix))
        columns.add(y % radix)
    assert len(rows) == len(columns) == 1 << (length-1)


def rank_checks():
    tests = 0
    for m in range(7, 26, 2):
        n = 1+(5 << m)
        k = 1
        while n > 3*3**(k+1)*(1 << (3**(k+1)).bit_length()):
            k += 1
        for radix in (3**k, 1 << (3**k).bit_length()):
            rank_witness(n, k, radix)
            tests += 1
    k = 104_795_163
    with ctx.workprec(128):
        log3 = arb(3).log()/arb(2).log()
        log_n_lower = FIRST+arb(5).log()/arb(2).log()
        assert 166_096_403 < k*log3 < 166_096_404
        for log_radix in (k*log3, 166_096_404):
            assert log_n_lower > (k+1)*log3 + log_radix
    print("rank checks, target log2 lower bound", tests, k-1)


def interval_sizes():
    # Independent factor-order scan of the two surviving index sets.
    rows = [(15_167_584, 1_259_619_373_609_277), (15_168_224, 3_779_038_819_178_094)]
    lower = 0
    for count, index_sum in rows:
        low = count*(FIRST+2) + 2*index_sum
        lower += low
        print("dense product lower/upper bounds, decimal TB", low/8e12, (low+count)/8e12)
    assert lower == 20_154_653_658_379_414


if __name__ == "__main__":
    scaled()
    rank_checks()
    interval_sizes()
