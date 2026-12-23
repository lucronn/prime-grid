"""Independent terminal octets anchored at degree four for the fourth-power grid."""

from textwrap import indent

from gfn_discovery_rotated_joint import END, START
from gfn_five_sources import _replace
from gfn_skip_layers import rounded


HALVES = """// Replace u[i] by P4-Pi for exclusive prefixes P. Each half of
// the octet is an independent four-term scan, with one fold per term.
PAIR_INLINE S anchor_four(S* x, S q) {
    S left = 0, right = 0;
    #pragma unroll
    for (int i=0; i<4; ++i) {
        left = nearest_word(x[3-i]+left,q);
        x[3-i] = left;
        const S next = nearest_word(x[4+i]+right,q);
        x[4+i] = -right;
        right = next;
    }
    return left+right;
}

"""


DOTS = START+"""    #pragma unroll
    for (int i=0; i<8; ++i) b[i] = 0;
    dot8<true>(x+8,w,q,b);
"""


FINISH = """    #pragma unroll
    for (int i=0; i<8; ++i) {
        x[i] = oriented::finish(a[i],q);
        x[i+8] = oriented::finish(b[i],q);
    }
"""


CORRECT = """    const auto correction = table->correction[start-deep];
    const S sx = anchor_four(x,q);
    const S sy = anchor_four(x+8,q);
    const S da = oriented::times(sx,expand(correction.plus,q),q);
    const S db = oriented::times(sy,expand(correction.minus,q),q);
    low = nearest_word(da+db-nearest_word(x[0]+x[8],q),q);
    high = nearest_word(da-db-nearest_word(x[0]-x[8],q),q);
"""


COMBINE = """    #pragma unroll
    for (int i=0; i<8; ++i) {
        const U p = U(x[i]), n = U(x[i+8]);
        x[i] = S(p+n+U(low));
        x[i+8] = S(p-n+U(high));
    }
"""


WIDE = DOTS+"""    if (q<=last_variable) {
        S low, high;
"""+indent(FINISH+CORRECT+COMBINE, "    ")+"""    } else {
        #pragma unroll
        for (int i=0; i<8; ++i) {
            x[i] = oriented::finish(a[i]+b[i],q);
            x[i+8] = oriented::finish(a[i]-b[i],q);
        }
    }
"""+END


NARROW = DOTS+FINISH+"""    S low = 0, high = 0;
    if (q<=last_variable) {
"""+indent(CORRECT, "    ")+"""    } else {
        #pragma unroll
        for (int i=8; i<16; ++i) x[i] = half_fold(x[i],-q);
    }
"""+COMBINE+END


def anchor(data, *, narrow=False):
    """Retain the linked bank ABI. Both signed dot products now start from zero."""
    header = data[rounded.LAYOUT]
    # The independent child sums supply P and N directly. Remove the half
    # factor used to reconstruct each from the previous P+N and P-N totals.
    header = _replace(header, "const W ratio = (q-v)*reciprocal%q*((q+1)/2)%q;",
                      "const W ratio = (q-v)*reciprocal%q;")
    start = header.index("PAIR_INLINE S relative_scan(")
    stop = header.index("PAIR_INLINE int column_lane", start)
    result = data.copy()
    result[rounded.LAYOUT] = header[:start]+HALVES+(NARROW if narrow else WIDE)+header[stop:]
    return result
