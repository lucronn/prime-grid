"""Reconstruct the logarithm in a cyclic ring and check the opposite eigenvector."""
from pathlib import Path
import json
import sys

from flint import arb, arb_mat, ctx, fmpz, nmod_poly

from check import changes, euler, parities, polynomial_product


def log_coefficients(bits):
    modulus = 1 << bits
    for i in range(1,bits+2):
        odd = i & -i
        yield (4**(i-1)//odd) * pow(i//odd,-1,modulus) % modulus


def cyclic_log(bits, r):
    # A^(2^(bits-2)) is the trace-one indicator on the Teichmüller roots.
    modulus = 1 << bits
    period = (1<<r)-1
    cyclotomic = nmod_poly([-1]+[0]*(period-1)+[1], modulus)
    trace = nmod_poly([int(i.bit_count()==1) for i in range(period)], modulus)
    for _ in range(bits-2):
        trace = (trace*trace) % cyclotomic
    c = nmod_poly([(period*int(value)**2)%modulus for value in trace],modulus)
    w = nmod_poly([],modulus)
    for coeff in reversed(list(log_coefficients(bits))):
        w = ((w+coeff)*c) % cyclotomic
    # r=15 separates all the short odd representatives for 11 bits.
    assert r > 2*(bits-4)
    result = {}
    reconstructed = [0]*period
    for n in range(1,1<<(bits-3),2):
        value = int(w[n])
        expected = n.bit_length()-1+3*(n.bit_count()-1)
        if value:
            assert (value & -value) == 1<<expected
            result[n] = value
        else:
            assert expected >= bits
        for j in range(r):
            e = (n<<j)%period
            reconstructed[e] = (reconstructed[e]+value)%modulus
    assert nmod_poly(reconstructed,modulus) == w
    return result


def right_vector(rho, size, weights):
    # Compute M*y = rho*y with y_1 = 1, reversing both the edge direction
    # and the order of multiplication. At order k only y_1 can enter anew.
    factors = []
    for b in range((2*size-1).bit_length()):
        for n,value in weights.items():
            cost = (1<<b)-n
            if value>>b & 1 and 0 <= cost < size:
                factors.append((cost,n))
    assert factors.pop(0) == (0,1)
    e = euler(1<<(2*size).bit_length())
    indices = [j for j in range(1,2*size+1) if e>>j & 1]
    history = [[] for _ in factors]
    vector = []
    for k in range(size):
        packed = 4 if k == 0 else 0
        for degree,prior in enumerate(vector):
            j = k+1-degree
            packed |= ((prior>>j)&1) << (2*j)
        result = packed
        for j in indices:
            result ^= packed >> j
        for (cost,n),inputs in zip(factors,history):
            inputs.append(result)
            for j in indices:
                if j*cost > k:
                    break
                result ^= inputs[k-j*cost] >> (j*n)
        for j in range(1,k+1):
            if rho >> j & 1:
                result ^= vector[k-j]
        assert result >> 1 & 1 == int(k==0)
        vector.append(result & ~1)


def verify_stable(data):
    gap = data["stable_precision"]
    bits = (2*gap-1).bit_length()
    weights = cyclic_log(bits,15)
    rho = int(data["rho"],16)
    right_vector(rho,gap,weights)
    d = 1 << (gap-1).bit_length()
    solve = changes(d)
    old = json.loads(Path(__file__).with_name("project.json").read_bytes())
    old_zero = {x["p"]:x["odd_in_zero_class"] for x in old if x["gap"] > 0}
    controls = []
    matches = 0
    odd = 0
    for row in data["stable"]:
        p = row["p"]
        g = row["gap"]
        r = p-2
        assert fmpz(p).is_prime() and g == data["classes"]-r and r >= g
        mask = (1<<g)-1
        power = 1
        for digit in bin(r)[2:]:
            power = polynomial_product(power,power,mask)
            if digit == "1":
                power = polynomial_product(power,rho,mask)
        # Solve in the cyclic basis 1,E,...,E^(d-1), without using residues.
        bit = 1 ^ (solve(power << (d-g)) & 1)
        assert row["zero"] == bit
        odd += bit
        if p in old_zero:
            assert bit == old_zero[p]
            matches += 1
        for k in range(1,301):
            q = 2*k*p+1
            if pow(2,p,q)==1 and fmpz(q).is_prime():
                controls.append(dict(p=p,factor=q,zero=bit))
                break
    assert matches == len(old_zero)
    return dict(rows=len(data["stable"]), odd=odd, old_matches=matches, factors=controls,
                odd_composites=sum(c["zero"] for c in controls), log_weights=weights,
                cyclic_coefficients=(1<<15)-1, eigenvector_precision=gap)


def verify_small(data):
    checked = {}
    for row in data["isolated"]:
        p = row["p"]
        d = row["classes"]
        r = p-2
        assert d == 1<<((r-1)//2)
        parity = parities(r)
        coefficients = list(log_coefficients(d.bit_length()-1))
        e = euler(d)
        mask = (1<<d)-1
        profile = 1
        for t,bit in parity.items():
            if not bit:
                continue
            c = (1-t)//4
            w = sum(u*c**j for j,u in enumerate(coefficients,1))%d
            term = 1
            for digit in bin(w)[2:]:
                term = polynomial_product(term,term,mask)
                if digit == "1":
                    term = polynomial_product(term,e,mask)
            profile ^= term
        assert profile == int(row["trace"],16) << r
        assert row["zero"] == parity[1] == int(fmpz((1<<p)-1).is_prime())
        checked[str(p)] = dict(factored=len(parity),series_bits=d,zero=parity[1])
    return checked


def count(bits):
    # Empty word, then append a 0 (cost 1) or a 1 (cost 4).
    matrix = arb_mat([[1,0,0,1,0],[1,0,0,0,0],[0,1,0,0,0],
                      [0,0,1,0,0],[1,0,0,1,1]])
    vector = arb_mat([[1],[0],[0],[0],[2]])
    return ((matrix**(bits-5))*vector)[4,0]


def main():
    ctx.prec = 160
    ctx.threads = 1
    data = json.loads(Path(__file__).with_name("unit.json").read_bytes())
    small = verify_small(data)
    large = verify_stable(data)
    assert count(11).unique_fmpz() == len(large["log_weights"])
    scales = {}
    for p in (332268407,337223773):
        h = (p-3)//2
        terms = count(h)
        floor = int((terms.log()/arb(2).log()).floor().unique_fmpz())
        scales[str(p)] = dict(h=h,log2_trace_count_floor=floor)
    result = json.loads(json.dumps(dict(small=small,large=large,scale=scales)))
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    print(small,large["rows"],large["odd"],len(large["factors"]),large["odd_composites"],scales)


if __name__ == "__main__":
    main()
