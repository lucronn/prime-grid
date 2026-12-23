"""Read signed t mod 3**h on the ternary sphere via direction and unit phases."""
from functools import reduce
from operator import xor
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_parallel_sqbranch import LARGE_CLASSES, cells81, polynomials81
from grid_thirteen_bands import fractions, X
from grid_parallel_sqfamily import power


EXPONENTS = (209_592_651, 218_103_833, 536_870_879)


def step(w, i):
    signed = list(w)
    signed[i] = -signed[i]
    q = 2*sum(signed)
    return tuple(3*x-q for x in signed)


def words(m):
    layer = [(1,1,-2)]
    for _ in range(m):
        layer = [step(w, i) for w in layer for i in range(3)]
    return layer


def directions(h):
    assert h >= 2
    q = 3**h
    b = q//3
    units = {pow(4,k,q): k for k in range(b)}
    assert len(units) == b
    # Each residue 1 mod 3 has one square root 1 mod 3.
    root = {r*r%q:r for r in units}
    assert len(root) == b
    branches = [[] for _ in range(b)]
    for z in range(b):
        r = 1+3*z
        s = root[(-1-r*r)%q]
        for i in range(3):
            t,x,y = step((1,r,s),i)
            v = pow(t,-1,q)
            dst = (x*v%q-1)//3
            assert y*v%q == root[(-1-(x*v)**2)%q]
            assert dst%3 == 2-i
            branches[dst].append((z,units[t%q]))
    d = b//3
    blocks = [[] for _ in range(d)]
    for row in branches:
        assert len(row) == 3
        assert row[2][0] == row[1][0]+d == row[0][0]+2*d
        blocks[row[0][0]].append(row)
    for groups in blocks:
        # Within one triple of inputs the three outputs see the three Fourier rows.
        diff = {(j[1]-i[1])%b for i,j,k in groups}
        assert len(groups) == 3 and diff == {0,d,2*d}
        assert all((i[1]-2*j[1]+k[1])%b == 0 for i,j,k in groups)
    m = h//2
    initial = [0]*b
    for t,x,y in words(m):
        assert (t*t+x*x+y*y)%q == 0
        z = (x*pow(t,-1,q)%q-1)//3
        assert not initial[z]
        initial[z] = 1 << units[t%q]
    difference = initial.copy()
    for y,x,t in words(m):
        z = (x*pow(t,-1,q)%q-1)//3
        difference[z] ^= 1 << units[t%q]
    return branches, difference, units


def check_phase(h):
    """Simulate the primitive-character experiment and compare to integer leaf counts."""
    rows, _, units = directions(h)
    b = len(units)
    q = 3*b
    m = h+2
    start = h//2
    src, logs = np.array(rows).transpose(2,0,1)
    initial = np.zeros(b,dtype=np.complex128)
    modes = [k for k in range(b) if k%3]
    amplitude = 0j
    for k in modes:
        phases = np.exp((2j*np.pi/b)*((np.arange(b)*k)%b))
        initial.fill(0)
        for t,x,y in words(start):
            z = (x*pow(t,-1,q)%q-1)//3
            initial[z] += phases[units[t%q]]
        state = initial/np.sqrt(3**start)
        weights = phases[logs]/np.sqrt(3)
        for _ in range(m-start):
            state = (weights*state[src]).sum(axis=1)
            assert abs(np.vdot(state,state)-1) < 1e-12
        amplitude += state.sum()/np.sqrt(b)
    amplitude /= len(modes)
    counts = [0,0,0]
    for t,_,_ in words(m):
        if t%b == 1:
            counts[(t%q)//b] += 1
    expected = (2*counts[0]-counts[1]-counts[2])/(2*np.sqrt(3**m*b))
    assert abs(amplitude-expected) < 1e-12
    print("Phase check h, sibling counts, measurement probability",h,counts,
          round(abs(amplitude)**2,10))

    # Flatten the actual phase function into first and last h-1 letters.
    matrix = np.empty((b,b), dtype=np.complex128)
    phases = np.exp((2j*np.pi/b)*np.arange(b))
    for row,w in enumerate(words(h-1)):
        layer = [w]
        for _ in range(h-1):
            layer = [step(u,i) for u in layer for i in range(3)]
        matrix[row] = phases[[units[t%q] for t,_,_ in layer]]
    assert np.max(np.abs(matrix @ matrix.conj().T - b*np.eye(b))) < 1e-10


def size_bounds():
    height = 109_051_904
    depth = height+12
    log3 = arb(3).log()/arb(2).log()
    assert depth//2*log3 > 86_421_598
    assert 1+(2*depth+1)*log3 < 345_686_398
    assert 345_686_398+1 < 2**29
    assert 3*(2*arb(3)**25).sqrt()+2 < 2**22
    max_tau = (arb(345_686_398)/24 + arb(2)**24/(24*arb(2).log())
               + 29*(arb(3)/2)**24)
    assert max_tau < 16_000_000
    norm_bits = (depth+height-1)*log3/2
    assert norm_bits-16_000_000-22 > 156_843_165
    print("Rank log2, log2 normalization, divisor bound bits",
          float(depth//2*log3),float(norm_bits),float(max_tau))


def states(branches, initial):
    """Each integer stores parity for all powers of four in one direction."""
    b = len(initial)
    mask = (1 << b)-1
    source = initial
    while True:
        yield source
        target = []
        for ((p,i),(q,j),(r,k)) in branches:
            v = (source[p]<<i) ^ (source[q]<<j) ^ (source[r]<<k)
            target.append((v & mask) ^ (v>>b))
        source = target


def exceptional(e, units):
    """The projection with t even leaves the unique diagonal x=y."""
    q = 3*len(units)
    _, b = power((1,1),e,2,q)
    t = 2*b%q
    if t%3 == 2:
        t = q-t
    return 1 << units[t]


def check_words(h, units, seq):
    q = 3**h
    for m in range(h//2, min(10,h//2+len(seq))):
        layer = words(m)
        expected = 0
        for t,x,y in layer:
            expected ^= 1 << units[t%q]
        assert expected == seq[m-h//2] ^ exceptional(2*m+1,units)


def solve(h):
    start = process_time()
    rows, initial, units = directions(h)
    b = len(units)
    gen = states(rows, initial)
    bound = b*b//3
    samples = np.empty(2*bound+2, dtype=np.uint8)
    projected = []
    for k in range(len(samples)):
        a = next(gen)
        result = reduce(xor,a)
        projected.append(result)
        samples[k] = (result&7) | ((a[0]^a[1]^a[-1])&248)
    check_words(h, units, projected)

    # Candidate recurrence from scalar probes. Certify it on the entire vector.
    poly = X**0
    for j in range(8):
        f = fractions((samples>>j)&1)[0]
        if not j:
            scalar_order = f.degree()
        poly = poly*f//poly.gcd(f)
    assert poly.degree() <= bound
    residual = [0]*b
    verify = states(rows, initial)
    for v in poly:
        a = next(verify)
        if v:
            residual = list(map(xor,residual,a))
    assert not any(residual)

    # For this one coordinate include the known diagonal in the minimal order.
    diagonal = [exceptional(2*m+1,units)&1 for m in range(h//2,h//2+b)]
    assert sum(diagonal) == 1
    n = 2*(bound+b)+2
    while len(projected)<n:
        projected.append(reduce(xor,next(gen)))
    total = np.array([(r&1)^diagonal[i%b] for i,r in enumerate(projected)],dtype=np.uint8)
    total_order = fractions(total)[0].degree()
    print("Height, width, corrected scalar order, certified vector order, raw scalar order, CPU",
          h,b,scalar_order,poly.degree(),total_order,round(process_time()-start,4))
    answers = {}
    for e in EXPONENTS:
        m = e//2
        weights = X.pow_mod(m-h//2,poly)
        out = exceptional(e,units)
        for i, bit in enumerate(weights):
            if bit:
                out ^= projected[i]
        cells = {min(t,3*b-t) for t,k in units.items() if (out>>k)&1}
        assert len(cells)%2
        answers[e] = cells
        print(e, "odd cells, bits at 1, B-1, B+1",len(cells),
              [int(t in cells) for t in (1,b-1,b+1)])
    return answers


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    size_bounds()
    previous = None
    for h in range(2,7):
        if h <= 5:
            check_phase(h)
        answers = solve(h)
        if h == 3:
            assert answers == {209_592_651:{1,2,13}, 218_103_833:{5,8,13}, 536_870_879:{10}}
        if h == 4:
            independent = polynomials81()
            for e,cells in answers.items():
                bits = cells81(e, independent)
                assert cells == {t for t,flag in zip(LARGE_CLASSES,bits,strict=True) if flag}
        if h == 6:
            assert all(1 not in row for row in answers.values())
            assert answers[218_103_833] & {242,244} == {242}
        if previous:
            q = 3**(h-1)
            for e,cells in answers.items():
                coarse = set()
                for t in cells:
                    coarse.symmetric_difference_update([min(t%q,(-t)%q)])
                assert coarse == previous[e]
        previous = answers
