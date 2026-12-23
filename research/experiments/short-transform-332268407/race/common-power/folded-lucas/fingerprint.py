"""Verify the Lucas sign test and quantum message-size bounds."""

from collections import Counter
import json
from math import comb, isqrt
from pathlib import Path
import sys

from flint import arb, ctx

from product import trace
from quantum import walsh

HERE = Path(__file__).resolve().parent


def log2(x):
    return arb(x).log() / arb(2).log()


def lower_integer(value):
    return int(value.lower().floor().unique_fmpz())


def widths(h):
    """For 2^h <= p < 2^(h+1), avoiding all arithmetic at precision h."""
    loss = log2(36)
    shifts = 2 * lower_integer((h-96)/(2*(3-log2(3)/2)))
    assert 0 < shifts < 2**29 and shifts + 1 < h
    assert 128*(shifts+1)*shifts**2 < 2**96
    assert shifts*(3-log2(3)/2) < h-96
    error_entropy = log2(3) - arb(2)/3
    message = shifts*(1-error_entropy) - 1 - log2(shifts+1)
    return dict(residue_bits=h+1, shifts=shifts,
                arbitrary_addition_qubits=lower_integer(h-loss)+1,
                dyadic_multiplier_qubits=lower_integer(message)+1)


def sign_table(p):
    # Build the Legendre table by listing squares, including zero separately.
    symbol = [-1] * p
    symbol[0] = 0
    for r in range(1, p):
        symbol[r*r % p] = 1
    accepted = [trace(x, (p+1)//4, p) == 0 for x in range(p)]
    witness = []
    for x in range(p):
        a, b = symbol[(x-2) % p], symbol[(x+2) % p]
        assert accepted[x] == (a == 1 and b == -1)
        assert accepted[x] == accepted[-x]
        assert (a-b)*(2*accepted[x]-1) == abs(a-b)
        witness.append(a-b)
    assert sum(abs(t) for t in witness) == p+1
    assert sum(accepted) == (p+1)//4
    # Test the Gram identity for the full matrix of shifted characters.
    if p <= 257:
        for j in range(p):
            assert sum(v * symbol[(x+j) % p] for x, v in enumerate(symbol)) == (
                p-1 if j == 0 else -1)
    return symbol, accepted


def dyadic_patterns(p, length, symbol, accepted):
    """Count sign patterns and compare to the exact Walsh spectrum."""
    assert 2**(length-1) < p-1 and length % 2 == 0
    counts = [0] * 4**length
    outputs = Counter()
    for x in range(p):
        mask, word = 0, 0
        for j in range(length):
            z = x * 2**j % p
            a, b = symbol[(z-2) % p], symbol[(z+2) % p]
            if not a or not b:
                break
            mask = 4*mask + 2*(a == 1) + (b == 1)
            word = 2*word + accepted[z]
        else:
            counts[mask] += 1
            outputs[word] += 1
    n = p-2*length
    assert sum(counts) == n
    missing = counts.count(0)
    deviations = sum((len(counts)*c-n)**2 for c in counts)
    walsh(counts)
    assert counts[0] == n
    assert deviations == len(counts)*sum(v*v for v in counts[1:])
    # For a product of d distinct linear factors, the complete character
    # sum is bounded by (d-1)*sqrt(p). At most 2L terms were deleted.
    for index, value in enumerate(counts[1:], 1):
        excess = max(0, abs(value)-2*length)
        assert excess**2 <= (index.bit_count()-1)**2 * p
    assert missing * n*n <= deviations
    balanced = sum(word.bit_count() == length//2 for word in outputs)
    assert (comb(length, length//2)-balanced) * 3**(length//2) <= missing
    return dict(p=p, length=length, signs_missing=missing,
                balanced=balanced, possible=comb(length, length//2))


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first run")
    ctx.prec = 192
    primes = [p for p in range(7, 1024, 8)
              if all(p % i for i in range(2, isqrt(p)+1))]
    primes.extend([1279, 8191, 65519])
    assert all(all(p % d for d in range(2, isqrt(p)+1)) for p in primes)
    patterns = []
    for p in primes:
        symbol, accepted = sign_table(p)
        for length in (2, 4, 6):
            if p > 2**length and (p < 100 or p >= 1024):
                patterns.append(dyadic_patterns(p, length, symbol, accepted))

    # A composite with the expected signs at seed 4 but a nonzero Lucas result.
    n = 2047
    assert n == 23*89
    assert all(trace_value == expected for trace_value, expected in (
        (pow(2, 11, 23), 1), (pow(2, 44, 89), 1),
        (pow(6, 11, 23), 1), (pow(6, 44, 89), 88)))
    residue = trace(4, (n+1)//4, n)
    assert residue
    result = dict(moduli=len(primes), traces=sum(primes), patterns=patterns,
                  composite=n, composite_trace=residue,
                  resources=[widths(h) for h in (332192838, 337223772)])
    path = HERE / "fingerprint.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(len(primes), sum(primes), len(patterns), patterns[-1], residue, result["resources"])


if __name__ == "__main__":
    main()
