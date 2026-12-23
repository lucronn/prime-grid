"""Pack the repaired gauge transform's d13–17 roots in the shared B bank."""

from functools import cache

from gfn_five_sources import _replace


@cache
def switch_table() -> str:
    """Derive the fixed d14 exchanges from the integer range certificate."""
    from gfn_family_gauge_repair import (
        LIMIT, PRIMES, errors, incoming14, incoming16, permutation,
    )

    indices = permutation(-2)
    lines = ["    switch (q) {"]
    count = 0
    for q in PRIMES:
        err = errors(q)
        cap, swap = incoming14(q, err, incoming16(q, err), indices, mirror=True)
        assert cap.max() < LIMIT and (swap == swap[::-1]).all()
        nodes = swap.nonzero()[0]
        if len(nodes):
            lines.append(f"    case {q}u:")
            lines.extend(f"        exchange({g});" for g in nodes)
            lines.append("        break;")
            count += len(nodes)
    assert count == 98
    lines.append("    }")
    return "\n".join(lines)


BUILD = """    // Negating a d14 root exchanges its two child subtrees. The
    // exchanges are mirror-symmetric, so reversal still gives -1/t.
    const auto exchange = [&](int g) {
        const int node = 16384+g;
        powers[node] = q-powers[node];
        for (int width=1; width<=4; width*=2) {
            const int start = 2*width*node;
            for (int k=0; k<width; ++k) {
                const U tmp = powers[start+k];
                powers[start+k] = powers[start+width+k];
                powers[start+width+k] = tmp;
            }
        }
    };
    // D14_EXCHANGES
    const auto reciprocal = [&](int span, int j) {
        return q-powers[2*span-1-j];
    };
    for (int i=0; i<8192; ++i) {
        RootTwin* plane = bank->gauge+i;
        const U t = powers[8192+i];
        const U inv = reciprocal(8192,i);
        const U g = (i&1) ? t : inv;
        plane[0] = {oriented::encode((i&2) ? inv : t,q),
                    oriented::encode(U(W(g)*g%q),q)};
        plane[8192] = {oriented::encode(t,q),oriented::encode(inv,q)};

        const int j = 2*i;
        const Root t0 = oriented::encode(powers[16384+j],q);
        const Root t1 = oriented::encode(powers[16384+j+1],q);
        const Root inv0 = oriented::encode(reciprocal(16384,j),q);
        const Root inv1 = oriented::encode(reciprocal(16384,j+1),q);
        plane[2*8192] = {(j&2) ? inv0 : t0,(j&2) ? inv1 : t1};
        plane[3*8192] = {inv0,t1};

        const int k = 4*i;
        const Root right = oriented::encode(powers[32768+k+1],q);
        plane[4*8192] = {oriented::encode(powers[32768+k],q),right};
        plane[5*8192] = {oriented::encode(reciprocal(32768,k),q),right};

        const int m = 8*i;
        for (int a=0; a<2; ++a) {
            plane[(6+a)*8192] = {oriented::encode(powers[65536+m+a],q),
                                 oriented::encode(powers[65536+m+a+4],q)};
        }
        // The -2 stripe takes t^-5. Plane 11 occupies the space freed
        // before the small-base twins, preserving their original offsets.
        for (int a=0; a<4; ++a) {
            const int start = m+2*a;
            RootTwin& pair = a==3 ? bank->last_plane[i] : plane[(8+a)*8192];
            pair = {oriented::encode(power(reciprocal(65536,start),5,q),q),
                    oriented::encode(power(reciprocal(65536,start+1),5,q),q)};
        }
    }
    for (int i=0; i<deep; ++i) {
        const Root w = oriented::encode(powers[deep+i],q);
        bank->tail[i] = wrapping_root(w,q).quotient;
        bank->tail[deep+i] = w.quotient;
    }
"""


ACCESS = """PAIR_INLINE RootTwin gauge_pair(const Bank* table, int plane, int i) {
    return plane==11 ? table->last_plane[i] : table->gauge[plane*8192+i];
}

"""


def layout(source: str) -> str:
    """Replace the shared B bank and host setup, retaining its allocation size."""
    source = _replace(source, """// Each run for B has two single-root and seven double-root planes.
// Keep q, the base-one root, and the deep tables at their old byte offsets.""",
                      "// The final run uses twelve gauge planes and two terminal quotients.")
    source = _replace(source, "deep+short_inverse-14*root_rows;",
                      "deep+short_inverse-14*root_rows-2*8192;")
    source = _replace(source, """    RootTwin twins[7*root_rows];
    S tail[2*deep];
    S back[deep];""", """    RootTwin last_plane[8192];
    RootTwin twins[7*(root_rows-8192)];
    RootTwin gauge[11*8192];
    S tail[2*deep];""")
    marker = "        if (span == 2 || span == 16*base) base = span;"
    source = _replace(source, marker, "        if (span>=8192) continue;\n" + marker)
    source = _replace(source, "for (int b=2; b<deep; b*=16) {",
                      "for (int b=2; b<8192; b*=16) {")
    start = source.index("    for (int i=0; i<deep; ++i) {", source.index("bank->first[unit_slot]"))
    end = source.index("\n}", start)
    build = _replace(BUILD, "    // D14_EXCHANGES", switch_table())
    source = source[:start] + build + source[end:]
    source = _replace(source, """    static_assert(Base==deep);
    const S t = Back ? table->back[index-deep] : table->tail[index-deep];""",
                      """    static_assert(Base==deep && !Back);
    const S t = table->tail[index-deep];""")
    marker = "template<int Count>\nstruct LayerRoots"
    return _replace(source, marker, ACCESS + marker)
