"""Construct two matrix outputs by reusing a common partial dot product."""
from collections import Counter
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_byte_fan_check import verify
from gfn_discovery_byte_offset import bounds
from gfn_discovery_byte_ports import advance
from gfn_discovery_byte_projection import physical_forward, root, staged
from gfn_discovery_parity_check import K, R, output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import carry, parameters, plan
from gfn_skip_layers import layers


def basis(q, unit):
    """Find the two orthogonal short relations on 1 and sqrt(-1)."""
    old, a = q, min(unit, q-unit)
    while a*a > q:
        old, a = a, old % a
    b = isqrt(q-a*a)
    assert a*a+b*b == q
    if (a+b*unit) % q:
        b = -b
    assert (a+b*unit) % q == 0 and (a*unit-b) % q == 0
    return a,b


def chunks(z, q, a, b):
    x = (z*a+q//2)//q
    y = (-z*b+q//2)//q
    left = z-a*x+b*y
    right = -b*x-a*y
    assert 2*max(abs(left),abs(right)) <= a+abs(b)
    return left, right


def coefficients(q, inverse):
    rho = root(q,16)
    unit = pow(rho,4,q)
    a,b = basis(q,unit)
    rows = staged(q,rho) if inverse else physical_forward(q,rho)
    common = (0,1,2,3) if inverse else (0,1,4,5)
    private = (4,5,6,7) if inverse else (2,3,6,7)
    panels = [[[] for _ in range(8)] for _ in range(6)]
    for t in range(4):
        even, odd = rows[2*t:2*t+2]
        # In the inverse -i is applied after decoding. The forward
        # keeps a negative sign on two subtrees until they are squared.
        scale = -unit if inverse else (-1 if t >= 2 else 1)
        for j in range(8):
            sign = 1 if j in common else -1
            assert (odd[j]-scale*sign*even[j]) % q == 0
        for panel, indices, sign in ((0,common,1),(2,private,1),(4,private,-1)):
            for j in indices:
                for r in range(4):
                    z = (sign*even[j]*256**r) % q
                    pair = chunks(z,q,a,b)
                    assert (pair[0]+unit*pair[1]) % q == z
                    for k, value in enumerate(pair):
                        high, low = divmod(value+128,256)
                        assert -128 <= high < 128
                        panels[panel+k][2*t].append(low-128)
                        panels[panel+k][2*t+1].append(high)
    return panels


def caps(q, inverse, panels):
    maximum = 0
    for t in range(4):
        for branch in (2,4):
            for k in (0,1):
                row = panels[k][2*t]+panels[k+branch][2*t]
                upper = panels[k][2*t+1]+panels[k+branch][2*t+1]
                packed = [x+256*y for x,y in zip(row,upper,strict=True)]
                # The extremes occur at the endpoints of the unsigned byte box.
                greatest = (sum(map(abs,packed))+abs(sum(packed)))//2
                maximum = max(maximum,255*greatest)
    decoded = advance(maximum,q)
    if inverse:
        final, limit = decoded, output_limit(q)
    else:
        final, limit = advance(advance(decoded,q),q), layers(q,False)[5]
    assert final <= limit < R//2
    return maximum,decoded,final,limit-final


def offset(q):
    assert 3*q < R
    pad, m, _ = bounds(q)
    shift = (3 if 5*q < R else 2)*q
    # When the upper boundary is R exactly, both terms are strictly
    # below q+pad. The worst fold is attained at most at q+pad-1.
    if m+shift >= R:
        assert shift==3*q and m+shift==R and pad==2*(K-q) and pad>(q+3)//4
        for d in range(-2,2):
            assert d*(K-q)+K <= q+pad
    assert m <= shift and m+shift <= R
    return shift


def audit():
    payload = []
    for inverse in (False,True):
        stats, limits = Counter(), []
        for q in PRIMES:
            weights = coefficients(q,inverse)
            limits.append(caps(q,inverse,weights))
            stats.update(verify(q,inverse,weights))
            payload.extend([q,pow(root(q,16),4,q),offset(q),output_limit(q),bounds(q)[0]])
            payload.extend(d for matrix in weights for col in matrix for d in col)
        print("Inverse" if inverse else "Forward",stats)
        print("Maximum chunk, decoded, final and minimum slack",
              *[max(c) for c in list(zip(*limits))[:3]],min(x[-1] for x in limits))
    print("Inverse shifts by multiplier", Counter(offset(q)//q for q in PRIMES))
    return payload


def connected(payload):
    from gfn_discovery_split_lanes import check_source
    from gfn_family_column_middle import sources

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, text in sources().items():
            (folder/name).write_text(text)
        p = plan()
        (folder/"gfn_discovery_direct_plan.h").write_text(parameters(p,1)+parameters(p,3))
        (folder/"gfn_discovery_direct_carry.cuh").write_text(carry())
        check_source(folder/"gfn_skipped_pair_transform.cuh")
        binary = folder/"fan"
        run(["clang++","-std=c++17","-O2","-DCOLUMN_KERNELS","-fsanitize=undefined",
             "-fno-sanitize-recover=all","-I",folder,"-isystem","/opt/homebrew/include",
             Path(__file__).with_suffix(".cpp"),"-o",binary],check=True)
        run([binary],input=" ".join(map(str,payload)),text=True,check=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable all checks")
    connected(audit())
