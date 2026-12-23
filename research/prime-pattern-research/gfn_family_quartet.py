"""Fused scaled forward blocks on the two full physical parity square schedules."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_direct_short import nonsquare
from gfn_discovery_middle_reuse import variant
from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_check import N, R, output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import plan, rounded, sources
from gfn_discovery_parity_transform import host_source, panel
from gfn_family_quartet_bounds import ranges, weighted
from gfn_five_sources import _replace
from gfn_pair_connected import COMPILER


def centered(value, q):
    return (value+q//2) % q-q//2


def oriented(q, base):
    # Odd exponents in bit-reversed order. The physical table takes a
    # reciprocal independently on the first and second local levels.
    order = 4*base
    z = pow(nonsquare(q), (q-1)//order, q)
    assert pow(z, 2*base, q) == q-1
    width = base.bit_length()-1
    result = []
    for i in range(base):
        k = int(format(i, f"0{width}b")[::-1], 2)
        power = 1+2*k
        result.append(pow(z, -power if i & 2 else power, q))
    return np.array(result, dtype=np.int64)


def scale_search(q, base):
    w = oriented(q, base)
    u, v = oriented(q, 2*base).reshape(base, 2).T
    assert ((u*u+v*v) % q == 0).all()
    roots = np.array([np.ones_like(w), w, u, u*w % q, v, -v*w % q])

    def weight(coeff):
        a, b, c, d, e, f = np.abs(centered(coeff, q))
        return a+b+np.maximum(c+d, e+f)

    one, radix = (int((50*weight(k*roots) < 19*q).sum()) for k in (1, R % q))
    # Batch candidates but take the first success independently per group.
    remaining = np.arange(base)
    attempts = np.zeros(base, dtype=np.int64)
    for start in range(1, 32769, 32):
        alpha = np.arange(start, start+32)[:, None]
        small = 50*weight(roots[:, None, remaining]*alpha) < 19*q
        found = small.any(axis=0)
        attempts[remaining[found]] = start+small[:, found].argmax(axis=0)
        remaining = remaining[~found]
        if not len(remaining):
            break
    assert not len(remaining)
    mass = weight(roots*attempts)
    assert (50*mass < 19*q).all()
    return attempts, int(mass.max()), one, radix


def scales(mirror):
    maxima = []
    attempts = []
    controls = []
    lines = []
    for q in PRIMES:
        assert 3*q*50+32768*400 < 19*8*q
        row = [q]
        factors = np.ones(2, dtype=np.int64)
        for base in (2, 32, 512):
            alphas, mass, one, radix = scale_search(q, base)
            controls.append((one, radix))
            attempts.extend(alphas.tolist())
            maxima.append((Fraction(mass, q), q, base))
            row.extend(alphas.tolist())
            if base > 2:
                factors = np.repeat(factors, 16)
            factors = factors*alphas % q
        for product in factors.tolist():
            restore = centered(pow(R, 4+mirror, q)*pow(product, -1, q), q)
            assert (product*restore-R**(4+mirror)) % q == 0
            row.append(restore)
        lines.append(" ".join(map(str, row)))
    assert len(attempts) == 34944
    mass, q, base = max(maxima)
    print("Groups, total attempts, mean, median, max", len(attempts), sum(attempts),
          sum(attempts)/len(attempts), np.median(attempts), max(attempts))
    print("Pass with 1 and R", *np.sum(controls, axis=0),
          "max ratio, field, base", float(mass), q, base)
    return "\n".join(lines)+"\n"


def wrapping():
    margins = []
    peaks = []
    for q in PRIMES:
        bound = ranges(q)["restore"]
        h = q//2
        exact = Fraction(1, 2)+Fraction(bound, 2*R)
        low = Fraction(1, 2)+Fraction(h, 2*R)
        compressed = Fraction(1, 2)+Fraction(bound, R)*low
        margin = Fraction(R, 2*q)-exact-compressed
        assert margin > 0 and Fraction(R, 2*q) > low
        margins.append((margin, q))
        z = weighted(h, q)
        dot = max((i+1)*h*h+(7-i)*h*z for i in range(8))
        assert 2*h < R//2 and 2*dot+R//2*q < 1 << 63
        joined = (2*dot+R//2*q)//R
        assert joined < R//2
        peaks.append((2*dot, joined))
    margin, q = min(margins)
    print("Minimum wrapping margin, q", float(margin), q,
          "joined dot and output peaks", *np.max(peaks, axis=0))


def expand_bank(result, header):
    header = _replace(header, "    Root first[single_capacity];", """    Root first[17488];
    RootTwin scaled[512];
    RootTwin third[8192];
    Root spare[single_capacity-17488-2*(512+8192)];""")
    header = _replace(header, "    S back[deep];", "    S back[deep];\n    RootTwin extra[2*8192];")
    header = _replace(header, "sizeof(Bank)==2831232", "sizeof(Bank)==3093376")
    dispatch = "gfn_aligned_octet_dispatch.cuh"
    result[dispatch] = _replace(result[dispatch], "sizeof(Bank)==2831232", "sizeof(Bank)==3093376")
    return header


def fused(data, mirror=False):
    result = data.copy()
    header = result[rounded.LAYOUT]
    code = Path(__file__).with_suffix(".hpp").read_text()
    code = f"#define QUARTET_COMPACT {int(mirror)}\n"+code+"\n#undef QUARTET_COMPACT\n"
    if not mirror:
        header = expand_bank(result, header)
    marker = "inline void make_roots(Bank* bank, U q) {"
    header = _replace(header, marker,
                      "inline void setup_quartets(Bank*, U, const Root*);\n"+marker)
    start = header.index(marker)
    end = header.index("\n}", start)
    header = header[:end]+"    setup_quartets(bank,q,out.data());\n"+header[end:]
    header = _replace(header, "constexpr bool skip_forward = Base==1 || (Depth&1);",
                      "constexpr bool skip_forward = Base==1 || (Depth&1) || (Base<8192 && Depth==2);")
    marker = "template<bool Inverse, int Levels, int Base>\nPAIR_INLINE ColumnWords column_run"
    header = _replace(header, marker, code+"\n"+marker)
    header = _replace(header, "    static_assert(Levels==1 || Levels==4);", """
    static_assert(Levels==1 || Levels==4);
    if constexpr (Levels==4 && !Inverse) return quartet_run<Base>(x,q,w,start);""")
    result[rounded.LAYOUT] = header
    return result


def compact(data):
    return fused(data, mirror=True)


def physical_records():
    records = []
    for p in (plan(), second()):
        for q, denominator, target, scale in p.fields:
            expected = target*pow(denominator, -1, q) % q
            assert (scale**2*(N//8)-expected*R) % q == 0
            records.append((q, scale, expected, output_limit(q)))
    records.append(panel()[-1])
    assert records[-1][0] == min(PRIMES) and len(records) == 23
    return records


def replay(folder, data, shared, choices, records, mirror):
    for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(data[name])
    flags = [*COMPILER, "-I", folder, "-I", rounded.ROOT]
    binary = folder/"direct"
    run([*flags, "-DCHECK_QUARTET_INTEGERS", f"-DSHARED_D13={int(shared)}", f"-DPACKED_CASE={int(mirror)}",
         Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=90)
    run([binary], input=choices, text=True, check=True, timeout=120)
    if records:
        source = folder/"square.cpp"
        source.write_text(host_source(records))
        binary = folder/"square"
        run([*flags, source, "-o", binary], check=True, timeout=90)
        run([binary], check=True, timeout=180)
        print("Full coefficient checks", N*len(records))


def main():
    if not __debug__:
        raise RuntimeError("enable quartet checks")
    parser = ArgumentParser()
    parser.add_argument("--blocks", action="store_true", help="only the all-field direct checks")
    parser.add_argument("--mirror", action="store_true", help="restore at 13 with unit final multiplier")
    parser.add_argument("--chain", action="store_true", help="paired compact carry/restart checks")
    options = parser.parse_args()
    wrapping()
    base = sources()
    middle = variant(base, "shared_both")
    if options.chain:
        from gfn_discovery_parity_chain import replay as chain
        with TemporaryDirectory() as tmp:
            chain(Path(tmp), fused(middle, options.mirror))
        return
    choices = scales(options.mirror)
    records = [] if options.blocks else physical_records()
    layouts = [(True, middle)] if options.mirror else [(False, base), (True, middle)]
    for shared, data in layouts:
        with TemporaryDirectory() as tmp:
            replay(Path(tmp), fused(data, options.mirror), shared, choices, records, options.mirror)


if __name__ == "__main__":
    main()
