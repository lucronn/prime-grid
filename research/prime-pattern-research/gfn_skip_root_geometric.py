"""Replay the scaled inverse on a perturbed geometric square in every physical field."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_skip_layers import FIELDS, HOST, padded_host, rounded
from gfn_skip_root_lift import sources


INPUT = """        // Encode the mathematical digits at the actual signed input scale R^-2.
        const W inverse = dither_ntt::detail::power(U((W(1)<<32)%q),q-2,q);
        const W input_scale = inverse*inverse%q;
        for (U& item : data) {
            item = U(item*input_scale%q);
            if (rng()&1) item -= q;
        }"""

CHECK = r"""            // A direct lift must reconstruct the coefficient after multiplication
            // by the product of the other fields, on both sides of the last butterfly.
            const auto out = oriented::I(S(data[i]));
            assert(4*std::abs(out)<=3*oriented::I(q));
            const W residue = W((out+q)%q);
            assert(residue*cofactor%q==W((coefficient%q+q)%q));
        }

        // Corrupt disjoint physical halves in a single replay. The lower scale
        // is four times too large and the upper fourth root has the wrong sign.
        const W lower = W(oriented::I(w->scaled.a.value)+q)%q;
        const W upper = W(oriented::I(w->scaled.b.value)+q)%q;
        w->scaled.a = oriented::encode(U(4*lower%q),q);
        w->scaled.b = oriented::encode(U(q-upper),q);
        replay(original.data(),w);
        int bad_scale = 0, bad_root = 0;
        for (int i=0; i<size; ++i) {
            const W clean = W(oriented::I(S(data[i]))+q)%q;
            const W damaged = W(oriented::I(S(original[i]))+q)%q;
            if (i<size/2) {
                assert(damaged==4*clean%q);
                bad_scale += damaged!=clean;
            } else {
                assert((damaged+clean)%q==0);
                bad_root += damaged!=clean;
            }
        }
        assert(bad_scale>0 && bad_root>0);
        std::cout << "q, checked, wrong scale, wrong root " << q << " " << size
                  << " " << bad_scale << " " << bad_root << std::endl;
    }
}
"""


def geometric(folder):
    headers = sources("root", "one")
    for name in (rounded.ARITHMETIC, rounded.LAYOUT, "gfn_dither_ntt.h"):
        (folder/name).write_text(headers[name])
    host = padded_host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    body = HOST[:HOST.index("            const W expected =")]
    body = _replace(body, "ACTIVE", "{" + ",".join(map(str, FIELDS)) + "}")
    body = _replace(body, "CHECK_SHIFT", "assert(w->first[0].quotient == -S(q));")
    body = _replace(body, "        for (U& item : data) if (rng()&1) item -= q;", INPUT)
    body = _replace(body, """        const W scale = W(length)*dither_ntt::detail::power(U((W(1)<<32)%q),q-2,q)%q;
        int bad_scale = 0;""", """        W cofactor = 1;
        for (U other : oriented::primes) if (other!=q) cofactor = cofactor*other%q;
        assert(cofactor!=0);""")
    src = folder/"geometric.cpp"
    src.write_text(host+body+CHECK)
    binary = folder/"geometric"
    run([*rounded.paired.COMPILER, "-I", folder, "-I", rounded.ROOT, src, "-o", binary],
        check=True, timeout=45)
    run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable geometric replay checks")
    with TemporaryDirectory() as tmp:
        geometric(Path(tmp))
