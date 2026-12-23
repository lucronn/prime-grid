"""Check the compact signed predecessor on the full-width connected parity square."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import gfn_skip_carry as carry
from gfn_five_sources import _replace
from gfn_skip_layers import CASES, FIELDS, Q, R, N, padded_host, rounded


D = (1 << 60)-29684*R
M = [Q//q for q in FIELDS]
CRT = [m*pow(m, -1, q) for m, q in zip(M, FIELDS, strict=True)]
UNSCALE = [R**5*pow(N//8, -1, q) % q for q in FIELDS]
WEIGHTS = [(R**6*pow(m*(N//8), -1, q)+q//2)%q-q//2
           for m, q in zip(M,FIELDS,strict=True)]


def nearest(x, y):
    return (2*x+y)//(2*y)


def scale(a, c):
    k = nearest((a*Q) << 77, D*c*c)
    assert 0 < k < R and (k >= R//2) == (a == 3)
    return k


# Compute the compact predecessor independently of the cooperative implementation.
# The ordinary signed reference supplies recovery, quotient, emission, the actual
# transform, refresh and the independent series check at every export.
PACK = """
S compact(const Lift& x) {
    constexpr I divisor = I(1)<<60;
    constexpr I denominator = divisor-29684LL*(I(1)<<32);
    I top = 0;
    U odd = x.diagonal;
    for (int j=0; j<fields; ++j) {
        const U q = oriented::primes[j];
        top += x.t[j]*((denominator+q/2)/q);
        odd ^= U(x.t[j]);
    }
    const S floor = S(top>>60);
    const S h = floor + S((U(floor)^odd)&1);
    assert(-h==x.t[11] && -7<=h && h<=7);
    const I packed = (top-h*denominator+(I(1)<<28))>>29;
    assert(-INT32_MAX<=packed && packed<=INT32_MAX);
    return S(packed);
}
"""

PROJECT = """
            constexpr U scale = Multiplier==1 ? ONE_SCALE : THREE_SCALE;
            const I prior = slopes[lane-1];
            const I term = ((i ? prior : -prior)*I(scale))>>18;
            // The original quotient applies the wrap after loading its high word.
            z[lane] = quotient<true,Multiplier>(weights[lane],{i ? term : -term,0},i,draws[i]);"""

REPORT = """
        for (U lane=2; lane<threads && start+lane-2<size; ++lane) {
            const U i = start+lane-2;
            const U pos = i%65536;
            if (pos>4 && pos<65531 && !(i>=250 && i<=258)) continue;
            std::cout << "sample " << Multiplier << ' ' << i << ' ' << draws[i]
                      << ' ' << weights[lane].diagonal << ' ' << slopes[lane]
                      << ' ' << z[lane].parity << ' ' << U(next[i]);
            for (int j=0; j<fields; ++j) std::cout << ' ' << S(state[j*size+i]);
            for (int j=0; j<fields; ++j) std::cout << ' ' << z[lane].z[j];
            for (int j=0; j<fields; ++j) std::cout << ' ' << S(output[j*size+i]);
            std::cout << '\\n';
        }"""


def fixture(generated):
    source = _replace(carry.connected(), """    for (auto& u : draws) u = uint16_t(rng());
    draws.front() = 0;
    draws.back() = 65535;""", """    for (auto& u : draws) u = uint16_t(4*(rng()>>18)+2);""")
    end = "next.data(),size,start+lane-2);"
    if generated:
        report = _replace(REPORT, " << slopes[lane]", " << slopes[lane].hi")
        return _replace(source, end, end+report)
    marker = "template<int Multiplier>\nvoid step("
    source = _replace(source, marker, PACK+marker)
    source = _replace(source, "std::array<Slope,threads> slopes;", "std::array<S,threads> slopes;")
    source = _replace(source, "slopes[lane] = lift<true,Multiplier>(state.data(),parity.data(),size,i,weights[lane]);",
                      "lift<true,Multiplier>(state.data(),parity.data(),size,i,weights[lane]);\n"
                      "            slopes[lane] = compact(weights[lane]);")
    source = _replace(source, """for (U lane=0; lane<threads; ++lane) {
            const U i = (start+lane-2)&(size-1);
            z[lane] = quotient<true,Multiplier>(weights[lane],slopes[lane ? lane-1 : 0],
                                                i,draws[i]);""",
                      """for (U lane=1; lane<threads; ++lane) {
            const U i = (start+lane-2)&(size-1);"""+PROJECT)
    return _replace(source, end, end+REPORT)


def recover(words, diagonal):
    """Use ordinary integer CRT and the known parity, independent of the packed slope."""
    residues = [(w*s) % q for w, s, q in zip(words, UNSCALE, FIELDS, strict=True)]
    value = sum(r*m for r, m in zip(residues, CRT, strict=True)) % Q
    if (value & 1) != diagonal:
        value -= Q
    assert 1000*abs(value) < 995*Q
    terms = []
    for w, weight, q in zip(words, WEIGHTS, FIELDS, strict=True):
        correction = (w*weight*pow(q,-1,R)+R//2)%R-R//2
        terms.append((w*weight-correction*q)//R)
    tail, remainder = divmod(value-sum(t*m for t,m in zip(terms,M,strict=True)), Q)
    assert remainder==0 and -7<=tail<=7
    return value, [*terms,tail]


def verify(lines, a, c):
    rows = {}
    for line in lines:
        if line.startswith(f"sample {a} "):
            i, draw, bit, slope, qbit, dbit, *words = map(int, line.split()[2:])
            assert len(words)==33 and i not in rows and draw%4==2
            value, terms = recover(words[:11], bit)
            packed = sum(t*nearest(D,q) for t,q in zip(terms[:11],FIELDS,strict=True))+terms[-1]*D
            assert nearest(packed, 1<<29) == slope
            rows[i] = (value, slope, draw, qbit, dbit, words[11:22], words[22:], terms)
    assert 0 in rows and N-1 in rows and len(rows)==329
    k = scale(a, c)
    divisor = 1 << 30
    quantized = {}
    max_error = sign_damage = shift_damage = signed_damage = 0
    # Rebuild the full signed integer quotient directly, bypassing the implementation's
    # paired rows and its splitting of each fractional term into two words.
    scaled = [a*m for m in (*M,Q)]
    whole = [nearest(v,c) for v in scaled]
    fraction = [nearest((v-w*c)<<54,c) for v,w in zip(scaled,whole,strict=True)]
    for i, (x, _, draw, qbit, _, zwords, _, terms) in rows.items():
        prior = (i-1)%N
        if prior not in rows:
            continue
        y, slope, *_ = rows[prior]
        sign = 1 if i else -1
        projected = (sign*slope*k) >> 18
        target = sign*a*y*divisor
        tolerance = 2*divisor*c*c
        error = abs(projected*c*c-target)
        assert error*65536 < tolerance
        max_error = max(error,max_error)
        sign_damage += abs(((-sign*slope*k)>>18)*c*c-target)*65536 >= tolerance
        shift_damage += abs(((sign*slope*k)>>17)*c*c-target)*65536 >= tolerance
        bad = (sign*slope*(k-R)) >> 18
        signed_damage += k>=R//2 and abs(bad*c*c-target)*65536 >= tolerance
        frac = sum(w*t for w,t in zip(fraction,terms,strict=True))
        z = sum(w*t for w,t in zip(whole,terms,strict=True))
        z += (frac+(projected<<24)+(draw<<38)) >> 54
        assert all((w*R-z)%q==0 for w,q in zip(zwords,FIELDS,strict=True))
        assert z%2==qbit
        # Bound the error inside the actual floor using exact rational units.
        remainder = (a*(c*x+sign*y)*65536 + (draw-65536*z)*c*c)
        assert -2*c*c < remainder < 65538*c*c
        quantized[i] = z
    checked = 0
    for i, z in quantized.items():
        prior = (i-1)%N
        if prior not in quantized:
            continue
        x, _, _, _, bit, _, words, _ = rows[i]
        digit = a*x-c*z+(quantized[prior] if i else -quantized[prior])
        assert abs(digit)<=c and digit%2==bit
        assert all(-q<w<q and (w*R**2-digit)%q==0 for w, q in zip(words,FIELDS,strict=True))
        checked += 1
    assert 0 in quantized and N-1 in quantized and checked==263
    assert len(quantized) == 296 and sign_damage and shift_damage
    assert signed_damage == (len(quantized) if a == 3 else 0)
    print("Multiplier, scale, projections, updates, max error, sign/shift/signed-K controls",
          a,k,len(quantized),checked,max_error/(divisor*c*c),sign_damage,shift_damage,signed_damage)


def main(generated):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        compiler = [*rounded.paired.COMPILER, "-I", folder, "-I", rounded.ROOT]
        carry.skip.stage(folder)
        host = folder/"square.cpp"
        host.write_text(padded_host(True, row=True))
        obj = folder/"square.o"
        run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=40)
        source = folder/"connected.cpp"
        source.write_text(fixture(generated))
        for point, (shift,d,_) in CASES.items():
            c = (d << shift)**4
            carry.stage(folder,d,shift)
            if generated:
                from gfn_skip_slope_kernel import converter, plan
                (folder/carry.carry.KERNEL).write_text(converter())
                (folder/carry.carry.PLAN).write_text(plan(d, shift))
            binary = folder/"connected"
            run([*compiler, f"-DPACKED_D={d}UL", f"-DGFN_BASE_SHIFT={shift}",
                 f"-DONE_SCALE={scale(1,c)}u", f"-DTHREE_SCALE={scale(3,c)}u",
                 "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
                 source, obj, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=40)
            lines = run([binary], stdout=PIPE, text=True, check=True, timeout=60).stdout.splitlines()
            print(point,lines[-1])
            for a in (3,1):
                verify(lines,a,c)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable connected slope checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--generated", action="store_true",
                        help="use the exact generated lift and quotient in place of the scalar reference")
    main(parser.parse_args().generated)
