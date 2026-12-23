"""Exact odd part of the generalized Fermat exponent, checked before streaming."""

from operator import index

from flint import fmpz
from gmpy2 import mpz


def _parameters(d, length):
    d, length = index(d), index(length)
    if d <= 1 or not d & 1:
        raise ValueError("expected an odd base greater than one")
    if length < 1 or length & (length-1):
        raise ValueError("expected a positive power-of-two length")
    return d, length


def check_odd(odd, d, length):
    """Compare every bit to a new calculation from the trusted base and length."""
    d, length = _parameters(d, length)
    if not isinstance(odd, (int, mpz)):
        raise TypeError("expected an integer exponent")
    # Use unequal factors in FLINT at every doubling. Calling fmpz.__pow__
    # could dispatch to the same GMP powering routine as the generator.
    reference = fmpz(d)
    while length > 1:
        reference = (reference-1)*(reference+1)+1
        length //= 2
    if odd != int(reference):
        raise ArithmeticError("odd exponent differs from the requested power")


def verified_odd(d, length):
    """Return d**length as an immutable mpz including the leading one."""
    d, length = _parameters(d, length)
    odd = mpz(d)**length
    check_odd(odd, d, length)
    return odd


def _test_changes():
    d, length = 91, 16
    odd = verified_odd(d, length)
    assert odd == d**length
    errors = [(odd, d+2, length), (odd, d, length//2), (odd, d, length*2),
              (odd, d+1, length), (odd, d, 0), (odd, d, length-1)]
    for bit in range(odd.bit_length()+1):
        errors.append((odd ^ (1 << bit), d, length))
    for args in errors:
        try:
            check_odd(*args)
        except (ArithmeticError, ValueError):
            continue
        raise AssertionError("accepted a modified power or mismatched parameters")
    print("Rejected changes", len(errors))


def _test_stream():
    """Compare the streaming bit slices with MSB-first byte reads at every alignment."""
    from hashlib import sha256

    length = 1 << 22
    odd = verified_odd(90_999_989, length)
    mixed = odd.bit_length()-1
    total = mixed+53*length-1
    assert (mixed, total) == (110_894_726, 333_192_837)
    assert odd[mixed-108:mixed+1] == 0x1193FAC3BC1E30B7540CE3E63831
    data = int(odd).to_bytes((mixed+8)//8, "big")
    first = 8*len(data)-mixed  # skip byte padding and the implicit leading one
    alignments = set()
    crossings = 0
    # An odd stride visits all byte alignments and straddles the zero suffix.
    for offset in range(0, total, 2047):
        width = min(2047, total-offset)
        high = mixed-offset
        low = high-width
        word = int(odd[max(0, low):high]) << max(0, -low) if high > 0 else 0
        start = first+offset
        end = start+width
        left, right = start//8, (end+7)//8
        raw = data[left:right].ljust(right-left, b"\0")
        expected = (int.from_bytes(raw, "big") >> (-end % 8)) & ((1 << width)-1)
        assert word == expected, offset
        if high > 0:
            alignments.add(start % 8)
            crossings += low < 0
    assert len(alignments) == 8 and crossings == 1
    print("Mixed bits", mixed, "zero bits", total-mixed, "SHA256", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run tests with assertions enabled")
    _test_changes()
    _test_stream()
