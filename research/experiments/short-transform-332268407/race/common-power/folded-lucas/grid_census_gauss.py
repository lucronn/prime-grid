"""Check the oriented Gauss sum and two Mersenne screening rules."""
from math import comb, gcd
from statistics import median
from time import process_time, process_time_ns

from flint import ctx, fmpz

from grid_census_pole import advance, mersenne


def shifts():
    count = 0
    for b in range(2, 500):
        modulus = mersenne(b)
        for a in range(1, b):
            if gcd(a, b) == 1:
                sign = 1 if 2*pow(a, -1, b) <= b else -1
                assert mersenne(a).jacobi(modulus) == sign
                count += 1
    print("Coprime shift pairs", count)


def target(p, modulus):
    # A bit for each nonzero quadratic residue of the exponent.
    packed = bytearray((p+7)//8)
    for i in range(1, p//2+1):
        j = i*i % p
        packed[j//8] |= 1 << (j % 8)
    return fmpz((-1-2*int.from_bytes(packed, "little")) % modulus)


def gauss(p, modulus):
    value = sum(int(fmpz(i).jacobi(p)) << i for i in range(1, p)) % modulus
    h = p//2
    assert value*value % modulus == (-1)**h*p % modulus
    assert value.jacobi(modulus) == -1
    assert int(value).bit_count() == h+h % 2
    if p < 300:
        product = fmpz(1)
        for i in range(1, p, 2):
            product = product*((1 << i)-(1 << (p-i))) % modulus
        assert product == value
    return value


def powered_sum(p, modulus):
    exponent = (modulus-1)//2
    return sum(pow((fmpz(1) << i)+1, exponent, modulus) for i in range(p)) % modulus


def check_sum(p, modulus):
    predicted = (-1)**(p//2)
    assert sum(((fmpz(1) << i)+1).jacobi(modulus) for i in range(p)) == predicted
    actual = powered_sum(p, modulus)
    if p <= 13:
        exponent = int((modulus-1)//2)
        assert actual == p*sum(comb(exponent, i) for i in range(0, exponent+1, p)) % modulus
    if p == 11:
        assert actual == 22
    return actual == predicted % modulus


def local_exceptions():
    for p, q, residue in ((131, 263, 55), (179, 1433, 146)):
        modulus = mersenne(p)
        assert fmpz(q).is_prime() and modulus % q == 0
        b = int(target(p, modulus)) % q
        power = pow(p, 1 << (p-2), q)
        assert b == residue and power == q-b and b*b % q == -p % q
        print("Local failure p, q, target, power, sign", p, q, b, power, fmpz(b).jacobi(q))


def controls():
    labels = [p for p in range(3, 2001, 2) if fmpz(p).is_prime()]
    winners, euler_pass, signed_pass = [], [], []
    counts = [0, 0]
    for p in labels:
        modulus = mersenne(p)
        prime = bool(modulus.is_prime())
        assert (advance(fmpz(4), p-2, modulus) == 0) == prime
        b = target(p, modulus)
        assert b+gauss(p, modulus) == modulus
        power = pow(fmpz(p), 1 << (p-2), modulus)
        signed = power == b
        unsigned = power*power % modulus == (-1)**(p//2)*p % modulus
        assert unsigned == (pow(b, modulus-1, modulus) == 1)
        assert signed == (pow(b, (modulus-1)//2, modulus) == 1)
        if prime:
            assert signed and unsigned
            winners.append(p)
        else:
            if signed:
                signed_pass.append(p)
            if unsigned:
                euler_pass.append(p)
        if p <= 257:
            assert check_sum(p, modulus) == prime
            counts[int(prime)] += 1
    assert signed_pass == euler_pass == [11]
    print("All, primes, unsigned and signed composite passes", len(labels), winners, euler_pass, signed_pass)
    print("Powered sums through 257, composites and primes", counts)
    return labels


def timing(labels):
    def lucas(p, modulus):
        return advance(fmpz(4), p-2, modulus) == 0

    def signed(p, modulus):
        return pow(fmpz(p), 1 << (p-2), modulus) == target(p, modulus)

    def trace(p, modulus):
        return powered_sum(p, modulus) == (-1)**(p//2) % modulus

    for low, high, method in ((521, 1021, signed), (127, 181, trace)):
        cases = [(p, mersenne(p)) for p in labels if low <= p <= high]
        times = {lucas: [], method: []}
        expected = [lucas(*case) for case in cases]
        for run in range(6):
            for test in ((lucas, method) if run % 2 == 0 else (method, lucas)):
                start = process_time_ns()
                answers = [test(*case) for case in cases]
                times[test].append((process_time_ns()-start)/1e6)
                assert answers == expected
        direct, screened = median(times[lucas]), median(times[method])
        print(method.__name__, "cases, LL ms, screen ms, ratio", len(cases), direct, screened, screened/direct)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    shifts()
    local_exceptions()
    timing(controls())
    print("CPU seconds", process_time()-start)
