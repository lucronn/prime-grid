"""Assemble the three-pass experiment with the same reduction and GMP controls."""
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
base = here.parent


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError("expected one occurrence of " + old)
    return text.replace(old, new)


def build():
    source = (base/"transform.metal").read_text()
    arithmetic = source[:source.index("// Eight 256-point columns")]
    checks = source[source.index("// Exercise cases"):]
    pieces = [arithmetic, (here/"fft.metal").read_text(), (here/"blocked.metal").read_text(), checks]
    (here/"transform.metal").write_text("\n".join(pieces))

    carry = (base/"carry.metal").read_text()
    # Signed CRT, carry propagation and parity are identical. Only the
    # addresses of the two-digit pairs in the global arrays change.
    edits = [
        ("uint2 a = pairs[d];", "uint pos = pairLocation(d);\n    uint2 a = pairs[pos];"),
        ("pairs[crtHalf + d]", "pairs[crtHalf + pos]"),
        ("pairs[2 * crtHalf + d]", "pairs[2 * crtHalf + pos]"),
        ("uint expected = uint(prior[d + (extra & crtHalf)]);",
         "uint j = d + (extra & crtHalf);\n    uint expected = uint(prior[2*pairLocation(j>>1)+(j&1)]);"),
        ("(next)[d] = digits;", "(next)[pos] = digits;"),
        ("pairs[d] = crtFixPair(pairs[d],", "uint pos = pairLocation(d);\n    pairs[pos] = crtFixPair(pairs[pos],"),
    ]
    for old, new in edits:
        carry = replace_once(carry,old,new)
    (here/"carry.metal").write_text(carry)

    host = (base/"measure.mm").read_text()
    edits = [
        ("first, second, residues", "first, residues"),
        ("transforms[3][5]", "transforms[3][3]"),
        ("step<5", "step<3"),
        ("step==2", "step==1"),
        ("        second = h.allocate(n*sizeof(Complex));\n", ""),
        ("std::memcpy(current.contents,digits.data(),current.length);",
         """auto data = static_cast<int64_t*>(current.contents);
        for (u32 d=0;d<n;++d)
            std::copy_n(&digits[2*d],2,data+2*pairLocation(d));"""),
        ("return values::asNumber(values::Digits(digits,digits+N));",
         """values::Digits output(N);
        for (u32 d=0;d<n;++d)
            std::copy_n(digits+2*pairLocation(d),2,&output[2*d]);
        return values::asNumber(output);"""),
        ("struct Square {", """u32 pairLocation(u32 d) {
    return ((d & 2040)<<11) | ((d>>11)<<3) | (d&7);
}

struct Square {"""),
        ("index<15", "index<9"),
        ("index/5, pass = index%5", "index/3, pass = index%3"),
        ("pass==2", "pass==1"),
        ("setBuffer:second", "setBuffer:first"),
        ("32772*32,128", "1024*512,512"),
        ("pass==3 ? second : first", "first"),
        ("pass==4 ? residues : pass==1 ? second : first", "pass==2 ? residues : first"),
        ("pass==4 ? plane", "pass==2 ? plane"),
        ("[pass>=3]", "[pass==2]"),
        ("index==15", "index==9"),
        ("i<17;++i", "i<11;++i"),
        ("i<17; ++i", "i<11; ++i"),
    ]
    for old, new in edits:
        host = replace_once(host,old,new)
    (here/"measure.mm").write_text(host)
    subprocess.run(["nice","-n","18","clang++","-O3","-std=c++20","-fobjc-arc","-Wall","-Wextra",
                    "-Werror","measure.mm","-I..","-isystem","/opt/homebrew/include","-L/opt/homebrew/lib",
                    "-lgmpxx","-lgmp","-framework","Metal","-framework","Foundation","-o","measure"],
                   cwd=here, check=True)


if __name__ == "__main__":
    build()
