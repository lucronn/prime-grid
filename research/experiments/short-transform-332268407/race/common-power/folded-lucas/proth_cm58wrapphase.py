"""Upper windows of two successive powers with some CRT components exposed."""

from hashlib import sha256
from itertools import product
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz
import numpy as np

from proth_cm58lowpart import alternate
from proth_cm58wrapguide import FIRST, M, MASK_HASH, SIZE, mask, primes, solve, symbols
from proth_cm58wraplcm import odd_exponent

CUTOFFS = (71_341, 169_657)
COUNT = 128


def witnesses(live):
    """Return index -> safe prime for the first COUNT distinct qualifying labels."""
    assert sha256(live).hexdigest() == MASK_HASH
    width = 1 << 22
    found = {}
    for start in range(10*SIZE, 11*SIZE, width):
        end = start+width
        ps = np.intersect1d(primes(start, end), 2*primes(start//2, end//2)+1,
                            assume_unique=True).astype(np.int64)
        ps = ps[symbols(2, ps) != symbols(29, ps)]
        indices = solve(ps, live)
        for p, i in zip(ps.tolist(), indices.tolist(), strict=True):
            if i < 0 or i in found:
                continue
            s = FIRST+6*i
            if any(q > CUTOFFS[0] for q, _ in fmpz(s).factor()):
                continue
            residue = (1+29*s*s*pow(2, M, p*p)) % (p*p)
            assert residue % p == 0
            if residue:
                found[i] = p
            if len(found) == COUNT:
                return found
    raise AssertionError("Insufficient witnesses in the stated band")


def verify(live, found):
    """Recheck primality, both roots, smoothness, multiplicity and power indices."""
    exponents = [odd_exponent(y) for y in CUTOFFS]
    assert [d.bit_length() for d in exponents] == [264771, 547541]
    assert len(found) == len(set(found.values())) == COUNT
    assert list(found.values()) == sorted(found.values())
    for i, p in found.items():
        assert live[i] and 10*SIZE < p < 11*SIZE
        q = (p-1)//2
        assert fmpz(p).is_prime() and fmpz(q).is_prime() and q > max(CUTOFFS)
        assert alternate(p) == [i]
        s = FIRST+6*i
        assert all(d % (29*s*s) == 0 and d % q != 0 for d in exponents)
        value = 1+58*(s*pow(2, (M-1)//2, p*p))**2
        assert gcd(value, p*p) == p
    rows = b"".join(i.to_bytes(4, "little")+p.to_bytes(4, "little")
                    for i, p in found.items())
    c = prod(found.values())
    assert 1 << (29*COUNT) < c < 1 << (30*COUNT)
    assert sha256(rows).hexdigest() == (
        "6221c2776b1cfaa9357be146013ffde57c0757315b730dd75c07fcbac8cda8d5")
    print("Index, witness in ascending witness order", list(found.items())[:3],
          list(found.items())[-1])
    print("Witness count, product bits, SHA-256", len(found), c.bit_length(),
          sha256(rows).hexdigest())


def sizes():
    for m in (2, 8):
        assert 2+30*COUNT < 2**12
        assert 2*COUNT < 2**(29//2+m)
        decay = COUNT*(29-2*m)//2
        error_bits = decay-12*m-2
        assert 29*COUNT > error_bits+1+m
        print("Safe block length, discrepancy bits", m, error_bits)
    minimum = 4_968_938*(M+28)
    maximum = 5_923_746*(M+63)
    assert 2+maximum < 2**52
    assert minimum*3//26-105 > 190_000_000_000_000


def local_checks():
    """Enumerate all Fourier coefficients on prime and prime-power toy blocks."""
    checked = 0
    for p, a in ((11, 2), (13, 2), (17, 2), (7, 3), (47, 1), (59, 1), (83, 1)):
        modulus = p**a
        units = [u for u in range(modulus) if u % p]
        axis = np.arange(modulus)
        common = np.gcd(np.gcd(axis, modulus)[:, None], axis[None, :])
        for d in (1, 29*5**2*7**2):
            if d % p == 0:
                continue
            for t in (0, 1, 7):
                exponent = d << t
                g = gcd(2*exponent, p-1)
                y = np.array([pow(3*u*u, exponent, modulus) for u in units])
                counts = np.zeros((modulus, modulus))
                np.add.at(counts, (y, y*y % modulus), 1)
                sizes = np.abs(np.fft.fft2(counts))/len(units)
                for b in range(1, a+1):
                    if b == 1:
                        bound = ((2*g-1)*p**0.5+1)/(p-1)
                    else:
                        bound = g*p**(b/2)/(p**b-p**(b-1))
                    sample = sizes[common == p**(a-b)]
                    assert np.max(sample) <= bound+1e-12
                    checked += len(sample)
    print("Nonconstant local Fourier coefficients", checked)


def eight_steps():
    """Check sums by enumeration for all nonempty subsets of eight positions."""
    checked = 0
    for p in (1019, 2027, 131267):
        assert fmpz(p).is_prime() and fmpz((p-1)//2).is_prime()
        u = np.arange(1, p)
        table = np.empty((8, len(u)), dtype=np.int64)
        table[0] = 3*u*u % p
        for j in range(1, len(table)):
            table[j] = table[j-1]**2 % p
        character = np.exp(2j*np.pi*np.arange(p)/p)
        for bits in product((0, 1), repeat=8):
            if not any(bits):
                continue
            length = max(j+1 for j, bit in enumerate(bits) if bit)
            value = character[np.array(bits) @ table % p].mean()
            assert abs(value) <= 2**length/p**0.5+1e-12
            checked += 1
    print("Eight-position sums", checked)


def reduced():
    """Exhaust a CRT block with a forced hit and three safe-prime coordinates."""
    b = 929
    c = 47*59*83
    a = b*c
    d = 29*5**2*7**2
    assert b == 1+29*2**5 and pow(3, (b-1)//2, b) == b-1
    u = 1+b*np.arange(c)
    u = u[np.gcd(u, c) == 1]
    assert len(u) == 46*58*82
    y = np.array([pow(3*v*v, d, a) for v in u.tolist()])
    for t in range(4):
        z = y*y % a
        assert np.all(y % b == pow(3, d << t, b))
        bins = np.bincount(8*(8*y//a)+8*z//a, minlength=64).reshape(8, 8)
        assert bins.sum() == len(u) and bins.min() > 0
        print("Toy step, box min/max, best predictions, trials", t, bins.min(),
              bins.max(), bins.max(axis=1).sum(), len(u))
        y = z
    assert np.all(np.gcd(y+1, a) == b)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    active = mask()
    verify(active, witnesses(active))
    sizes()
    local_checks()
    eight_steps()
    reduced()
    print("Total CPU", process_time()-start)
