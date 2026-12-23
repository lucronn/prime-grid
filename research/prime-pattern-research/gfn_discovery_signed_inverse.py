"""Fuse the local depth 3→2 and 1→0 inverse joins with a fixed sign convention."""


INVERSE = """
struct Joined {
    U sum;
    S delta;
};

// Return x+y-q and y-x, with both original floor products still pending.
PAIR_INLINE Joined corrected(S a, S b, Root root, S q, S nq) {
    const S offset = 1-(q>>1);
    const oriented::I bias = oriented::I(offset)*(oriented::I(1)<<32);
    const S j = (a>>30)+offset;
    const S h = S((oriented::I(b)*root.quotient+bias)>>32);
    const U x = U(a)+U(j)*U(nq);
    const U partial = U(b)*U(root.value)-x;
    const U delta = partial+U(h)*U(nq);
#if defined(__CUDA_ARCH__)
    const U sum = __funnelshift_l(U(nq),x,1)+delta;
#else
    const U sum = x+x+1u+delta;
#endif
    return {sum,S(delta)};
}

template<bool Subtract>
PAIR_INLINE U accumulate(U plain, S b, Root root, S q, S nq) {
    // For a negative multiplier the single half-tie changes direction.
    constexpr oriented::I rounding = (oriented::I(1)<<31)-int(Subtract);
    const S h = S((oriented::I(b)*root.quotient+rounding)>>32);
    const U product = U(b)*U(root.value);
    if constexpr (Subtract) return U(h)*U(q)-(product-plain);
    return U(h)*U(nq)+(product+plain);
}

struct Children {
    Joined left, right;
};

template<int Base>
PAIR_INLINE Children first_joins(S a, S b, S c, S d, S q, S nq, Root even, Root odd) {
    constexpr bool terminal = Base==8192;
    const U bias = terminal ? U(q) : 0;
    const S plain0 = S(U(a)+U(b)-bias);
    const S plain1 = S(U(c)+U(d)-bias);
    return {corrected(plain0,S(U(c)-U(d)),odd,q,nq),
            corrected(plain1,S(U(b)-U(a)),even,q,nq)};
}

template<bool Subtract>
PAIR_INLINE void next_joins(Joined even, Joined odd, S& a, S& b,
                            S& c, S& d, S q, S nq, Root u, Root v) {
    const U first = accumulate<Subtract>(even.sum,odd.delta,v,q,nq);
    const U second = accumulate<!Subtract>(odd.sum,even.delta,u,q,nq);
    a = S(first);
    b = S(second);
    c = S(even.sum+even.sum-first);
    d = S(second-odd.sum-odd.sum);
}

template<bool Subtract>
PAIR_INLINE void last_join(S& left, S& right, S q, S nq, Root child, Root parent) {
    const auto pair = corrected(Subtract ? left : right, Subtract ? right : left,
                                child,q,nq);
    left = S(pair.sum);
    right = S(accumulate<Subtract>(0,pair.delta,parent,q,nq));
}

template<int Base>
PAIR_INLINE ColumnWords reflected_inverse(ColumnWords x, S q, const Bank* w, int start) {
    const S nq = w->first[0].quotient;
    const auto outer = layer_roots<true,Base,3>(w,start);
    const auto child = layer_roots<true,Base,2>(w,start);
    const auto parent = layer_roots<true,Base,1>(w,start);
    const auto root = layer_roots<true,Base,0>(w,start).group[0];
"""


def fused_body():
    """At layer one store plain words before their partners in group zero."""
    code = []
    for group in range(4):
        words = ",".join(f"x.r{4*group+i}" for i in range(4))
        roots = f"outer.group[{2*group}],outer.group[{2*group+1}]"
        code.append(f"const auto pair{group} = first_joins<Base>({words},q,nq,{roots});")
    for group in (0, 1):
        first = 2*group
        for side, subtract, offset in (("left", "true", 0), ("right", "false", 1)):
            positions = (4, 6, 0, 2) if group else (0, 2, 4, 6)
            words = ",".join(f"x.r{8*group+i+offset}" for i in positions)
            roots = f"child.group[{first}],child.group[{first+1}]"
            code.append(f"next_joins<{subtract}>(pair{first}.{side},pair{first+1}.{side},"
                        f"{words},q,nq,{roots});")
    for i in range(8):
        child = 1 if i<4 else 0
        subtract = "true" if i<4 else "false"
        code.append(f"last_join<{subtract}>(x.r{i},x.r{i+8},q,nq,parent.group[{child}],root);")
    return "    "+"\n    ".join(code)+"\n    return x;\n}\n\n"


def layout(header, exact, middle_only=False):
    source = INVERSE
    if not exact:
        source = source.replace(")-int(Subtract);", ");")
    start = header.index("PAIR_INLINE U add_weighted(")
    end = header.index("template<bool Inverse, int Levels, int Base>\nPAIR_INLINE ColumnWords", start)
    # Columns use the original joins in the middle-only comparison.
    header = header[:end if middle_only else start]+source+fused_body()+header[end:]
    start = header.index("        x = layer3<Inverse,Base>(x,q,w,start);")
    if middle_only:
        return header[:start]+"        if constexpr (Base>=512) return reflected_inverse<Base>(x,q,w,start);\n"+header[start:]
    end = header.index("\n    }", start)
    assert "layer21" in header[start:end]
    return header[:start]+"        return reflected_inverse<Base>(x,q,w,start);"+header[end:]
