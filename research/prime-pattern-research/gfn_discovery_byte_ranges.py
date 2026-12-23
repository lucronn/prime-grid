"""Check scalar reconstruction bounds against the physical prime-test coefficients."""
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_byte_projection import BASE, FIELDS, centered, physical_forward, root, staged

SPAN = (1 << 32)-1


def low_only(q, rho, width):
    """Enumerate all candidate coefficients by successive modular preimages."""
    limits = [SPAN//n for n in (255,255,255,width)]
    low, high = np.array([-limits[3]], dtype=np.int64), np.array([limits[3]], dtype=np.int64)
    for i in (2, 1, 0):
        wraps = (BASE*limits[i]+limits[i+1])//q
        shifts = q*np.arange(-wraps, wraps+1)[:,None]
        first = np.maximum(-limits[i], (low+shifts+BASE-1)//BASE)
        last = np.minimum(limits[i], (high+shifts)//BASE)
        low, high = first[first <= last], last[first <= last]
    eligible = set()
    for a, b in zip(low, high, strict=True):
        for m in range(max(1,a),b+1):
            distances = [abs(int(centered(m*BASE**i,q))) for i in range(4)]
            if 255*sum(distances[:3])+width*distances[3] <= SPAN:
                eligible.add(m)
    for m in eligible:
        assert all(abs(centered(m*pow(rho,e,q),q)) not in eligible for e in range(1,8))
    return len(eligible)


def required(q, row, top, weight, n, h):
    """Verify the reported objective at its minimizer and the corner-path bound."""
    terms = [m*BASE**j % q for m in row for j in range(4)]
    costs = np.abs(centered(np.array(terms)[:,None]-np.arange(-128,129)*weight,q)).min(axis=1)
    spans = np.array([255,255,255,top]*8)
    score = int(costs @ spans)
    gaps = []
    for j,z in enumerate(terms):
        if j % 4 == 3:
            continue
        a = sorted(i*z % q for i in range(n+1))
        gaps.append(max(y-x for x,y in zip(a,a[1:]+[q],strict=True)))
    total = sum(sorted(gaps)[:h])
    e = (q+999)//1000
    # Twice the output bound must cover the linear spread after excursions
    # away from both extreme corners, plus the two circular gap adjustments.
    den = 255*h
    num = (den-2*n)*score+den*(q-2*e)-510*total
    assert den > 2*n
    return score, total, -(-num//(2*den))


def build(folder, stem):
    binary = folder/stem
    source = Path(__file__).with_name(stem+".cpp")
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", source,
         "-o", binary], check=True)
    return binary


def main():
    with TemporaryDirectory() as tmp:
        packed = build(Path(tmp), "gfn_discovery_byte_packed")
        data = "".join(f"{q} {root(q,16)}\n" for q in FIELDS)
        summary = check_output([packed], input=data, text=True).splitlines()
        print(summary[0])
        for q, line in zip(FIELDS,summary[1:],strict=True):
            field, *counts = map(int,line.split())
            assert field == q and len(counts) == 8 and all(counts)
            print("Packed, disjoint counts",line)
        binary = build(Path(tmp), "gfn_discovery_byte_onehigh")
        lines = iter(check_output([binary], text=True).splitlines())
    print(next(lines))
    for q in FIELDS:
        rho = root(q,16)
        head = next(lines).split()
        assert (int(head[1]),int(head[3])) == (q,rho)
        forward = physical_forward(q,rho)
        inverse = staged(q,rho)
        profiles = {"forward":forward[0], **{f"inv{i}":inverse[i] for i in range(4)}}
        def profile(row):
            return sorted(abs(centered(t,q)) for t in row)
        assert all(profile(row) == profile(forward[0]) for row in forward)
        assert all(profile(inverse[i]) == profile(inverse[j]) for i,j in enumerate((2,3,0,1),4))
        for name, row in profiles.items():
            for top in (0,15,31,63,127):
                words = next(lines).split()
                assert words[0] == name and int(words[2]) == top
                score,w,cap,n,h,gaps = map(int,words[4:15:2])
                assert required(q,row,top,w,n,h) == (score,gaps,cap)
                if name == "forward" and top >= 63:
                    print("q",q,"top",top,"D",score,"W",w,"cap",cap,"n,h,gaps",n,h,gaps)
                    if top == 127:
                        assert cap > 1 << 31
        print("Low only, eligible magnitudes for top widths 31 and 255",
              low_only(q,rho,31),low_only(q,rho,255))
    assert next(lines,None) is None


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
