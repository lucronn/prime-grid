"""Verify the common-radix labels, the last squaring states and the cost bounds."""
from array import array
from hashlib import sha256
from math import gcd, lcm, prod
from pathlib import Path
from subprocess import run
from sys import byteorder
from tempfile import TemporaryDirectory

from flint import fmpz

from proth_binary_phase import Q, check_family, first_odd_x


def count():
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"radix"
        source = Path(__file__).with_suffix(".cpp")
        run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(source), "-o", str(exe)],
            check=True)
        result = run([str(exe)], check=True, capture_output=True)
    labels = array("I", result.stdout)
    assert labels.itemsize == 4
    assert (len(labels), sum(labels), labels[5_999_999], labels[-1]) == (
        11_665_336, 976_461_670_186_450, 79_305_961, 199_999_973)
    if byteorder == "big":
        labels.byteswap()
    digest = sha256(labels).hexdigest()
    assert digest == "8ee064a593836bbee0c68e9a172eb03ea85f32e317327bb66c0440b6171c7b42"
    print(result.stderr.decode().strip())
    print("Label digest", digest)


def polynomial(value, base):
    """Signed radix expansion of an integer as a polynomial at -base."""
    digits = []
    sign = -1 if value < 0 else 1
    value = abs(value)
    while value:
        value, digit = divmod(value, base)
        digits.append(sign*digit)
        sign = -sign
    return digits


def evaluate(digits, point):
    total = 0
    for digit in reversed(digits):
        total = total*point + digit
    return total


def verify_chain(radix, slopes, numbers, start, length, denominator):
    modulus = lcm(*numbers)
    assert gcd(modulus, denominator) == 1
    window = modulus.bit_length().bit_length()
    value = pow(2, start, modulus)
    individual = [pow(2, start, n) for n in numbers]
    heights = []
    exact = 0
    for step in range(length):
        a = (value*denominator + modulus//2) % modulus - modulus//2
        common = gcd(a, denominator)
        a, b = a//common, denominator//common
        digits = polynomial(a, radix**2)
        assert evaluate(digits, -radix**2) == a
        for s, n, expected in zip(slopes, numbers, individual):
            assert (evaluate(digits, 4*s*s) - b*expected) % n == 0
        height = max(abs(a), b)
        assert height > 1
        if step:
            determinant = prev_a**2*b - a*prev_b**2
            assert determinant % modulus == 0
            if determinant == 0:
                assert height == heights[-1]**2
                exact += 1
            else:
                assert 2*height*heights[-1]**2 >= modulus
        heights.append(height)
        prev_a, prev_b = a, b
        value = value**2 % modulus
        individual = [r*r % n for r, n in zip(individual, numbers)]
    for i in range(length-window+1):
        block = heights[i:i+window]
        assert 2*max(block)**3 >= modulus and 8*prod(block) >= modulus
    print("States, common bits, denominator bits, exact edges, windows",
          length, modulus.bit_length(), denominator.bit_length(), exact, length-window+1)
    return individual


def gaussian_chain(radix, slopes, numbers, exponent, trailing):
    """One exact Gaussian modular power supplies all quotient digits."""
    c, d = 1, 0
    projections = []
    for s, n in zip(slopes, numbers):
        t = 2*s
        v = (radix+1)//(1+t*t)
        real, imag = v-1, t*v
        assert real*real + imag*imag == n
        projection = t*pow(radix, -1, n) % n
        assert (real + imag*projection) % n == 0
        assert (projection**2 + 1) % n == 0
        projections.append(projection)
        c, d = c*real - d*imag, c*imag + d*real
    norm = c*c+d*d
    assert norm == prod(numbers)
    a, b = 2, 0
    heights = []
    digits = bin(exponent)[3:]
    assert digits.endswith('0'*trailing)
    for j, bit in enumerate(digits):
        if j >= len(digits)-trailing+1:
            heights.append(a*a+b*b)
        x = (a*a-b*b) << int(bit)
        y = (2*a*b) << int(bit)
        u = (x*c + y*d + norm//2)//norm
        v = (y*c - x*d + norm//2)//norm
        a, b = x-u*c+v*d, y-v*c-u*d
        assert 2*(a*a+b*b) <= norm
    least = lcm(*numbers)
    window = least.bit_length().bit_length()
    for j in range(len(heights)-window+1):
        block = heights[j:j+window]
        assert min(block) > 1 and 4*max(block)**3 >= least and 16*prod(block) >= least
    shared = (pow(2, exponent, Q)+1) % Q
    passed = []
    for s, n, r in zip(slopes, numbers, projections):
        residue = (a+b*r) % n
        quotient = (shared-1-residue)*pow(n, -1, Q) % Q
        assert quotient == pow(2, exponent, Q*n)//n
        if (quotient+1)*n % Q == shared:
            passed.append(s)
    print("Gaussian chain bits, modulus norm bits, tested windows, surviving labels",
          exponent.bit_length(), norm.bit_length(), len(heights)-window+1, passed)
    assert passed == [15]


def controls():
    m, k = 400, 187
    small = lcm(*range(1, 62, 2))
    slopes = [s for s in range(1, 122, 2)
              if small % (1+4*s*s) == 0 and pow(small, 7, s) == 0]
    assert slopes == [1, 3, 9, 15, 25, 121]
    x = first_odd_x(m, 32045*small**2, 1 << k)
    assert 1 << k <= x < 1 << (k+1)
    radix = 1 + (x << (m-1))
    w = (radix+1)//2
    numbers = [1 + (radix**2-1)//(1+4*s*s) for s in slopes]
    assert [s for s, n in zip(slopes, numbers) if fmpz(n).is_prime()] == [15]
    assert check_family([(1, s) for s in slopes], m, x, small) == (1, 5, 0)
    gaussian_chain(radix, slopes, numbers, x*w << (m-2), m-2)
    verify_chain(radix, slopes, numbers, 1, 50, 1)
    for denominator in (1, 3**190):
        final = verify_chain(radix, slopes, numbers, x*w, m-2, denominator)
        assert [s for s, n, r in zip(slopes, numbers, final) if r == n-1] == [15]
        assert all(gcd(r+1, n) == (n if s == 15 else 1)
                   for s, n, r in zip(slopes, numbers, final))


def bounds():
    count = 6_000_000
    m, k = 125_000_000, 41_096_440
    bound = 200_000_000
    width = 332_192_882
    assert (1+4*bound**2).bit_length() == 58
    lower = 2*(m+k)-2-58
    assert lower*30_102_999_566 > 100_000_000*10**11
    loss = 2*sum((bound-1)//i for i in range(1, 20))
    least = count*lower-loss
    assert 1 << 50 < least < count*width < 1 << 51
    assert (least-1)//(3*width) == 1_999_998
    assert (least-3)//width == 5_999_994
    gap = 2*(m+k)-2-2*65
    assert (gap << 21)*3 > count*width
    assert (least-2-3*128)//(3*(width-2)) == 1_999_998
    assert (least-4)//width == 5_999_994
    print("LCM loss cap, bits lower bound", loss, least)
    traffic = ((m-3)//51)*(least-4)
    for bandwidth in (10**12, 320*10**9):
        years = traffic/(8*bandwidth*31_557_600)
        print("Bytes/s, Gaussian and real polynomial write years", bandwidth, years, years/2)
    updates = count*(2*(m+k)-4)
    print("Independent updates, required rate", updates, updates/31_557_600)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    bounds()
    controls()
    count()
