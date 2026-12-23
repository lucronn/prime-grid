"""Recover individual prime indices using only projected word counts and a short sieve."""
from math import isqrt
from pathlib import Path
import json
import sys

from orders import kernel, lift, primes_up_to
from verify import START, require


def projection(d, q):
    # Use modular states only. Equal states cancel before the next step.
    live = {START}
    for _ in range((d-1)//2):
        next_states = set()
        for a, b, c, w in live:
            low, high = (a-2*w)%q, (a+2*w)%q
            for cell in ((low, high, b, c), (high, low, b, c)):
                if cell in next_states:
                    next_states.remove(cell)
                else:
                    next_states.add(cell)
        live = next_states
    parity = [0]*q
    scale = pow(8, -1, q)
    for a, b, c, w in live:
        form = (a+b)**2 + 4*c*(a+b) - 4*c*c + 8*w*(a-b)
        parity[form*scale%q] ^= 1
    return parity


def indices(d):
    bound = isqrt(1 << (d+2))
    return range(-bound+(5+bound)%8, bound+1, 8)


def excluded(n, small):
    for q in small:
        if n%q:
            continue
        z = n
        exponent = 0
        while z%q == 0:
            z //= q
            exponent += 1
        if exponent%2 and (q%16 != 7 or exponent%4 != 1 or isqrt(z)**2 != z):
            return True
    return False


def add_equations(d, candidates, basis, q):
    stored = projection(d, q)
    e = d//3
    for x, bit in enumerate(projection(e, q)):
        stored[lift(x, e)%q] ^= bit
    for i, x in enumerate(candidates, 1):
        stored[x%q] |= 1 << i
    for row in stored:
        while row > 1:
            high = row.bit_length()-1
            if basis[high] == 0:
                basis[high] = row
                break
            row ^= basis[high]
        require(row != 1, "inconsistent residue parity")


def recover(d):
    top = 1 << (d+2)
    e = d//3
    known_old = {lift(x, e) for x in indices(e)}
    small = primes_up_to(31)
    candidates = [x for x in indices(d) if x not in known_old and not excluded(top-x*x, small)]
    basis = [0]*(len(candidates)+1)
    solved = 0
    first = None
    cursor = 1
    moduli = []
    for q in range(3, 201, 2):
        add_equations(d, candidates, basis, q)
        moduli.append(q)
        while cursor < len(basis) and basis[cursor]:
            # Only lower unknowns occur in this row.
            value = (basis[cursor] & 1) ^ ((basis[cursor] & solved).bit_count()%2)
            if value:
                solved |= 1 << cursor
                x = candidates[cursor-1]
                n = top-x*x
                if first is None and all(n%p for p in small):
                    first = dict(q=q, x=x, n=n)
            cursor += 1
        if cursor == len(basis):
            break
    require(cursor == len(basis), "insufficient moduli")
    identified = {x for i, x in enumerate(candidates, 1) if solved >> i & 1}

    # Separate check. Prime labels and full factorizations enter only after recovery.
    primes = primes_up_to(isqrt(top))
    full = {x: kernel(top-x*x, primes) for x in indices(d)}
    old = {kernel((1 << (e+2))-x*x, primes) for x in indices(e)}
    expected = {x for x, p in full.items() if p and p not in old}
    require(identified == expected, "a recovered hit was missed or spurious")
    prime_hits = sum(full[x] == top-x*x for x in identified)
    require(first is not None, "missing trial candidate")
    first["prime"] = first["n"] == full[first["x"]]
    return dict(d=d, indices=len(indices(d)), unknown=len(candidates), largest_q=q,
                total_residues=sum(moduli), recovered=len(identified),
                prime_hits=prime_hits, first_rough_hit=first)


if __name__ == "__main__":
    result = [recover(d) for d in (15, 21, 27)]
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    require(result == json.loads(path.read_bytes()), "results changed")
    print(result)
