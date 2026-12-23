"""Independent signed mod-nine row and dyadic cocycle checks, using tiny residues."""

from collections import defaultdict
from functools import lru_cache


SIGNS = (1, -1)


def log_table(R):
    """The modulus for odd inputs is 4R. Their squares live modulo 8R."""
    logs = {pow(9, i, 8*R): i for i in range(R)}
    assert len(logs) == R
    return {x: logs[x*x % (8*R)] for x in range(1, 4*R, 2)}


def check_projection():
    """Encode 1, xi and xi^2 by the two-bit vectors 1, 2 and 3."""
    def xi(x):
        return (0, 2, 3, 1)[x]

    def operators(f):
        P, D = {}, {}
        for r, b in f:
            P[r, b] = D[r, b] = 0
            for eps in SIGNS:
                t = (1-eps*r) % 3
                for eta in SIGNS:
                    value = f[t, (t+eps*eta*b) % 3]
                    for _ in range((t+1) % 3):
                        value = xi(value)
                    P[r, b] ^= value
                    if eps != eta:
                        D[r, b] ^= value
        return P, D

    mismatches = 0
    for i in range(3):
        for j in range(3):
            f = {(r, b): int(r == i and (j == 2 or b == j or b == 2))
                 for r in range(3) for b in range(3)}
            P, _ = operators(f)
            assert operators(P)[0] == P
            Q = {key: f[key] ^ P[key] for key in f}
            DQ = operators(Q)[1]
            if j != 2:
                assert operators(DQ)[0] == DQ
            else:
                mismatches += operators(DQ)[0] != DQ
    assert mismatches
    print("Zero-sum basis checks, excluded-direction failures", 6, mismatches)


def check_contraction():
    """Flip each coordinate bit and test both projective updates at R=64."""
    R = 64
    M = 4*R
    logs = log_table(R)
    rho = next(x for x in range(1, M, 2) if (x*x-3*x+4) % M == 0)
    beta = (rho-1)*pow(3, -1, M) % M
    alpha = rho*beta % M

    def data(X, S):
        inverse = pow(1+alpha*X+beta*S, -1, M)
        jump = logs[(1-2*alpha*X*inverse) % M]
        steps = []
        for delta in SIGNS:
            scale = pow(1-2*delta*X, -1, M)
            steps.append((S*scale % M, (4*scale-1) % M))
        return jump, steps

    states = {(X, S): data(X, S)
              for X in range(1, M, 4) for S in range(3, M, 8)}
    count = 0
    for (X, S), (jump, steps) in states.items():
        for j in range(5):
            for neighbor in ((X ^ (4 << j), S), (X, S ^ (8 << j))):
                jump1, steps1 = states[neighbor]
                assert (jump1-jump) % (4 << j) == 0
                for (x, s), (x1, s1) in zip(steps, steps1):
                    assert (x1-x) % (8 << j) == (s1-s) % (16 << j) == 0
                    count += 1
    print("Directed bit-flip contractions", count)


def direct(R):
    """Use unreduced triples and direct w, never a projective update."""
    M = 4*R
    logs = log_table(R)
    rho = next(x for x in range(1, M, 2) if (x*x-3*x+4) % M == 0)
    beta = (rho-1)*pow(3, -1, M) % M
    alpha = rho*beta % M
    assert logs[rho] % 2 == 0
    states = [(1, 3, 1, 0)]
    path_count = 0
    for k in range(1, 15):
        row = [0]*6
        first = [0]*4
        next_states = []
        for B, b, c, J in states:
            H = c+alpha*B+beta*b
            for delta in SIGNS:
                u = int(delta < 0)
                sign = J ^ (u*(k % 2))
                w = b+2*delta*B
                phi = ((w*w-1)//3) % 3
                L = logs[w % M]
                assert L % 2 == ((w*w-1)//8) % 2
                row[3*sign+phi] ^= 1 << L
                first[2*sign+L % 2] ^= (1, 2, 3)[phi]
                U, v, h = b, 3*c+2*delta*B, c-2*delta*B
                H1 = h+alpha*U+beta*v
                assert (H1-rho*(H-2*u*alpha*B)) % M == 0
                jump = logs[(1-2*alpha*B*pow(H, -1, M)) % M]
                assert jump % 2 == 1
                assert (logs[H1 % M]-logs[H % M]-logs[rho]-u*jump) % R == 0
                next_states.append((U, v, h, sign))
        states = next_states
        path_count += len(states)
        ell = k//2
        if k >= 2:
            for sign in (0, 1):
                for t in (0, 1):
                    if k % 2:
                        answer = sign*(1, 2, 3)[(1-ell-(-1)**t) % 3]
                    else:
                        answer = (1, 2, 3)[(sign-ell+(-1)**t) % 3]
                    assert first[2*sign+t] == answer
        yield tuple(row)
    print("Direct paths and scale identities", path_count)


def residue_rows(R, upper):
    """Carry a bitset for c^2 and raw ternary A, b/3, c at pair boundaries."""
    M = 4*R
    mask = (1 << R)-1
    logs = log_table(R)

    def shift(bits, exponent):
        return ((bits << exponent) & mask) ^ (bits >> (R-exponent))

    @lru_cache(None)
    def internal(X, S, delta):
        D = (1-2*delta*X) % M
        inverse = pow(D, -1, M)
        return S*inverse % M, (4*inverse-1) % M, logs[D]

    @lru_cache(None)
    def edges(X, S, A, B, C, J):
        odd, even, children = [], [], []
        Aphase = ((A*A-1)//3) % 3
        for eps in SIGNS:
            U, V, step = internal(X, S, eps)
            sign = J ^ int(eps < 0)
            w = 3*B+eps*A
            phi = ((w*w-1)//3) % 3
            assert phi == (Aphase-eps*B*A) % 3
            odd.append((3*sign+phi, logs[(S+2*eps*X) % M]))
            for eta in SIGNS:
                X1, S1, step2 = internal(U, V, eta)
                A1 = (2*eps*A+6*C) % 9
                C1 = (C-eps*A) % 3
                B1 = (C1-eta*B) % 3
                w = 3*C+eps*A+6*eta*B
                phi = ((w*w-1)//3) % 3
                assert phi == (Aphase+B1*A1-1) % 3
                even.append((3*sign+phi, (step+logs[(V+2*eta*U) % M]) % R))
                children.append(((X1, S1, A1, B1, C1, sign), (step+step2) % R))
        return odd, even, children

    states = {(1, 3, 2, 1, 1, 0): 1}
    rows = {}
    for k in range(1, upper+1, 2):
        odd, even = [0]*6, [0]*6
        future = defaultdict(int)
        for state, bits in states.items():
            one, two, children = edges(*state)
            for index, j in one:
                odd[index] ^= shift(bits, j)
            for index, j in two:
                even[index] ^= shift(bits, j)
            for child, j in children:
                future[child] ^= shift(bits, j)
        rows[k], rows[k+1] = tuple(odd), tuple(even)
        states = {s: bits for s, bits in future.items() if bits}
    return rows


def fourier(row, k, signed):
    result = []
    for J in (0, 1):
        a, b, c = (row[3*J+(j-k//2) % 3] for j in range(3))
        result.extend((a ^ c, b ^ c))
    if signed:
        return tuple(result)
    return result[0] ^ result[2], result[1] ^ result[3]


def scaled(poly, phase, exponent):
    """Two bits per z coefficient. Work through z^5 before dividing by z^2."""
    for _ in range(phase % 3):
        high = poly & 0xaaa
        poly = ((poly & 0x555) << 1) ^ high ^ (high >> 1)
    for bit in (1, 2, 4):
        if exponent & bit:
            poly ^= poly << (2*bit)
    return poly & 0xfff


def add(left, right):
    return tuple(x ^ y for x, y in zip(left, right))


def weighted(values):
    """Keep the root value and differences from the root, divided by z^2."""
    result = list(values[:9])
    for i in range(9, len(values)):
        change = values[i] ^ values[i % 9]
        assert change & 15 == 0
        result.append(change >> 4)
    for i in range(0, len(result), 3):
        assert result[i] ^ result[i+1] ^ result[i+2] == 0
    return tuple(value & 255 for value in result)


def divide_square(vector):
    assert all(value & 15 == 0 for value in vector)
    return tuple(value >> 4 for value in vector)


def low(vector):
    return tuple(value & 15 for value in vector)


def boundary_orbit(odd):
    """Return the exact orbit of the first two possible transient coefficients."""
    logs = log_table(8)
    states = [(1, 3), (1, 11), (5, 11)]
    edges, terminal, marked = [], [], []
    for X, S in states:
        # rho=7, alpha=14, beta=2 modulo 32
        base = logs[(1+14*X+2*S) % 32]
        for r in range(3):
            for v in range(3):
                row = []
                total = signed = 0
                for eps in SIGNS:
                    r1 = (1-eps*r) % 3
                    b, c = 3+2*eps*X, 1-2*eps*X
                    if odd:
                        exponent = logs[(S+2*eps*X) % 32]-base
                        term = scaled(1, -eps*v, exponent)
                        total ^= term
                        if eps < 0:
                            signed ^= term
                    for eta in SIGNS:
                        v1 = (r1+eps*eta*v) % 3
                        V, h = 3*c+2*eta*S, c-2*eta*S
                        phase = logs[(h+14*b+2*V) % 32]-base
                        target = (b*pow(h, -1, 8) % 8, V*pow(h, -1, 16) % 16)
                        index = 9*states.index(target)+3*r1+v1
                        row.append((index, r1+1, phase, eps < 0))
                        if not odd:
                            exponent = logs[(b+2*eta*S) % 32]-base
                            term = scaled(1, v1-1, exponent)
                            total ^= term
                            if eps < 0:
                                signed ^= term
                edges.append(row)
                terminal.append(total)
                marked.append(signed)

    def apply(vector, derivative=False):
        out = []
        for row in edges:
            value = 0
            for index, phase, exponent, negative in row:
                if not derivative or negative:
                    raw = vector[index % 9] ^ (vector[index] << 4)
                    value ^= scaled(raw, phase, exponent)
            out.append(value)
        return weighted(out)

    def advance(V):
        # C=M+M^3 modulo (z^4, t0*z^2).
        first = apply(V)
        change = apply(V, True)
        second = apply(first)
        delta = add(apply(change), apply(first, True))
        third = apply(second)
        last = add(apply(delta), apply(second, True))
        return divide_square(add(first, third)), low(add(change, last))

    F, T = weighted(terminal), weighted(marked)
    zero = (0,)*len(F)
    if odd:
        V, W = low(F), zero
    else:
        first = apply(F)
        change = add(apply(T), apply(F, True))
        V = divide_square(add(F, apply(first)))
        W = low(add(T, add(apply(change), apply(first, True))))

    seen, orbit = {}, []
    while (V, W) not in seen:
        seen[V, W] = len(seen)
        orbit.append((V[8], W[8]))
        new_V, BV = advance(V)
        GW, _ = advance(W)
        V, W = new_V, add(GW, BV)
        assert len(orbit) <= 256
    start = seen[V, W]
    print("Odd terminal, start, period, root orbit", odd, start, len(orbit)-start, orbit)
    return orbit, start


def check_boundary(rows, R, orbits):
    """Rebuild every Fourier cell from the two near-boundary coefficients."""
    for k, signed in ((R-2, False), (R-1, False), (R, True), (R+1, True)):
        odd = k % 2
        m = (k-1)//2
        orbit, start = orbits[odd]
        if m >= start:
            m = start+(m-start) % (len(orbit)-start)
        value = orbit[m][signed]
        # Restore the initial H^2 exponent (odd), ternary phase, and pair count.
        value = scaled(value, 2-odd, 1) & 15
        even_value = (value ^ (value >> 2)) & 3
        odd_value = value >> 2
        every_other = ((1 << R)-1)//3
        expected = tuple(every_other*(((even_value >> j) & 1)+2*((odd_value >> j) & 1))
                         for j in range(2))
        left = fourier(rows[k], k, signed)[-2:]
        right = fourier(rows[k+R], k+R, signed)[-2:]
        assert add(left, right) == expected


def main():
    check_projection()
    check_contraction()
    orbits = [boundary_orbit(False), boundary_orbit(True)]
    assert orbits[0] == ([(7, 0), (0, 12), (7, 12), (11, 12), (0, 12), (11, 0)], 0)
    assert orbits[1] == ([(13, 0), (8, 0), (8, 0), (0, 0)], 1)
    for R in (4, 8, 16, 32, 64):
        rows = residue_rows(R, 3*R+12)
        check_boundary(rows, R, orbits)
        if R == 64:
            for k, raw in enumerate(direct(R), 1):
                assert rows[k] == raw
        for signed in (False, True):
            last = 0
            for k in range(1, 2*R+13):
                if fourier(rows[k], k, signed) != fourier(rows[k+R], k+R, signed):
                    last = k
            h = R.bit_length()-1
            assert last == (R if signed else R-1-h % 2)
            print("R, signed, last failure, tested", R, signed, last, 2*R+12)


if __name__ == "__main__":
    main()
