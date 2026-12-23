"""Check the single-series reductions by eigenvectors, powers and factorizations."""
from pathlib import Path
import json
import sys

from flint import ctx, fmpz, nmod_poly

from check import parities
from streams import Spectrum
from unit import Transfer


def read(name):
    return json.loads(Path(__file__).with_name(name).read_bytes())


def vector_check(op,j,sigma,f):
    """Check the left eigenvector equations using explicit multiplication by Q."""
    precision = len(f)
    values = f.copy()
    op.product(values)
    for degree in range(precision):
        scaled = 0
        for h in range(degree+1):
            if sigma>>h & 1:
                scaled ^= f[degree-h]
        assert f[degree]>>j & 1 == int(degree==0)
        # In column i, [v^degree]sigma*f_i matches [v^(degree+j-i)](Q*f)_{2i}.
        for i in range(max(1,degree+j-precision+1),degree+j+1):
            assert (scaled >> i & 1) == (values[degree+j-i] >> (2*i) & 1)
        assert scaled >> (degree+j+1) == 0


def bit(poly, degree):
    # Compare the residue directly to the sum over dyadic offsets.
    return sum(int(poly[degree-(1<<k)]) for k in range(degree.bit_length()))%2


def stream_check(sigma, j, precision):
    a = j & -j
    m = j//a
    modulus = 1 << precision.bit_length()
    root = sigma.pow_trunc(pow(-m,-1,modulus),precision)
    assert root.pow_trunc(m,precision).mul_low(sigma,precision) == nmod_poly([1],2)
    word = 0
    power = nmod_poly([1],2)
    for n in range(1,1+precision//a):
        power = power.mul_low(root,precision)
        word |= bit(power,n*a) << n
    return word


def check():
    ctx.threads = 1
    data = read("streams.json")
    size = data["size"]
    earlier = read("shift.json")
    known = read("unit.json")
    assert data["first_r"] == 9 and size == 1024
    direct = {}
    for k in range(4,size.bit_length()):
        d = 1<<k
        direct[d] = {r:1 for r in range(9,d,2) if k<=r-2}
    op = Spectrum(size)
    transfer = Transfer(size)
    vectors, coefficients, previous = [], 0, 0
    for j,item in enumerate(data["streams"],1):
        precision = size-9*j
        sigma,f = op.lift(j,precision)
        if j<=len(earlier["modes"]):
            assert sigma%(1<<earlier["precision"]) == int(earlier["modes"][j-1],16)
            previous += 1
        if j & (j-1)==0 or j in (3,5,31,48,73,96,100,113):
            vector_check(transfer,j,sigma,f)
            vectors.append(j)
        poly = nmod_poly([(sigma>>i)&1 for i in range(precision)],2)
        assert stream_check(poly,j,precision) == int(item,16)
        coefficients += precision//(j&-j)
        # Independently reconstruct each group's bit from the positive
        # powers before any reduction of the exponent modulo the period.
        for d,profile in direct.items():
            for r in profile:
                gap = d-j*r
                if gap<=0:
                    break
                profile[r] ^= bit(poly.pow_trunc(r,gap),gap)

    assert len(data["streams"]) == (size-1)//9
    for d,profile in direct.items():
        assert int(data["profiles"][str(d)],16) == sum(b<<r for r,b in profile.items())
    factorizations = comparisons = 0
    isolated = {}
    for r in range(9,30,2):
        bits = parities(r)
        factorizations += len(bits)
        for d,profile in direct.items():
            if r not in profile:
                continue
            expected = sum(b for t,b in bits.items() if (t-1)%(4*d)==0)%2
            assert expected == profile[r]
            comparisons += 1
            if d == 1<<((r-1)//2):
                assert expected == bits[1] == int(fmpz((1<<(r+2))-1).is_prime())
                isolated[str(r+2)] = expected
    unit_stream = int(data["streams"][0],16)
    matched = 0
    for row in known["stable"]:
        if row["gap"] <= size-9:
            assert row["zero"] == 1^(unit_stream>>row["gap"]&1)
            matched += 1
    return dict(stream_bits=coefficients,checked_vectors=vectors,earlier_units=previous,
                direct_powers=sum(map(len,direct.values())),factorizations=factorizations,
                factored_groups=comparisons,isolated=isolated,large_rows=matched)


if __name__ == "__main__":
    results = check()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as output:
            json.dump(results,output,indent=2)
            output.write("\n")
    assert results == json.loads(path.read_bytes())
    print(results)
