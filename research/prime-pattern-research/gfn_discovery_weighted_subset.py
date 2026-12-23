"""Fold only corrected outputs consumed on weighted arms of the next layer."""

R = 1 << 32
L = R // 2
K = R // 4
C = R // 16


ROOTS = """
    std::vector<U> powers(length);
    std::vector<int> order(length);
    order[1] = 0;
    for (int span=1; span<length; span*=2) {
        if (span == 2 || span == 16*base) base = span;
        const int width = span/base;
        for (int j=0; j<span; ++j) {
            // Mirror partners take the same flip.  Select its sign using
            // the ordinary forward node, which supplies both weights.
            const int label = order[span+j];
            bool flip = false;
            if (width==2 || width==8) {
                const int g = (j&2) ? span-1-j : j;
                const U w = natural[span+order[span+g]];
                const bool negative = ((W(w)<<32)%q)>q/2;
                flip = negative != (width==2 && (g&1));
            }
            const U w = natural[span+label];
            powers[span+j] = flip ? q-w : w;
            if (2*span<length) {
                order[2*(span+j)] = 2*label+int(flip);
                order[2*(span+j)+1] = 2*label+int(!flip);
            }
        }
"""


FORWARD = """
    else if constexpr (Base>1 && FeedsWeighted) {
        S& plain = (!direct && reverse) ? b : a;
        plain = fold(plain,nq);
        split(a,b,w,q,nq,!direct && reverse,true);
    } else if constexpr (Base>1 && (Depth&1)) {
        // At Depth 1 the effective error alternates. At Depth 3 the
        // preceding reverse split negates the second child of groups 2,3.
        constexpr bool minus = Depth==1 ? (Group&1) : ((Group&5)==5);
        constexpr oriented::I bias = minus ? 0x70000000LL : 0x90000000LL;
        split(a,b,w,q,nq,!direct && reverse,true,bias);
    } else split(a,b,w,q,nq,!direct && reverse,skip_forward);"""


def sites():
    """Two sibling groups agree on the reverse bit in the next split."""
    for depth in (0, 2):
        half = 8 >> depth
        for group in range(1 << depth):
            reverse_next = bool(group & 1)
            for offset in range(half):
                if (offset >= half // 2) != reverse_next:
                    yield depth, group, 2*half*group+offset


def layout(header):
    """Apply to the generated skipped layout, including its deep planes."""
    from gfn_five_sources import _replace

    begin = header.index("    std::vector<U> powers(length);")
    end = header.index("        if (span == 2 || span == 16*base)", begin)
    natural = header[begin:end].replace("powers", "natural")
    packing = header.index("        for (int j=0; j<span; ++j) {", end)
    header = header[:begin]+natural+"    }\n"+ROOTS+header[packing:]
    header = _replace(header, "S nq, bool reverse, bool skip) {",
                      "S nq, bool reverse, bool skip, oriented::I bias=0x80000000LL) {")
    header = _replace(header, "const S h = oriented::rounded_high(other,root.quotient);",
                      "const S h = S((oriented::I(other)*root.quotient+bias)>>32);")
    header = _replace(header, "int Depth, int Group>\nPAIR_INLINE void column_pair(",
                      "int Depth, int Group, bool FeedsWeighted=false>\nPAIR_INLINE void column_pair(")
    header = _replace(header, "    else split(a,b,w,q,nq,!direct && reverse,skip_forward);", FORWARD)
    for depth, group, i in sites():
        prefix = f"column_pair<Inverse,Base,{depth},{group}"
        header = _replace(header, f"{prefix}>(x.r{i},", f"{prefix},true>(x.r{i},")
    return header


def check_slots():
    """Read the two children back through the actual consuming pair order."""
    selected = set(sites())
    expected = set()
    for depth in (1, 3):
        half = 8 >> depth
        for group in range(1 << depth):
            reverse = bool(group & 2)
            for offset in range(half):
                first = 2*half*group+offset
                for position in (first, first+half):
                    weighted = (position == first) == reverse
                    producer = group // 2
                    left = position-(group & 1)*2*half
                    slot = (depth-1, producer, left)
                    if weighted:
                        expected.add(slot)
                    assert (slot in selected) == weighted
                    negated = bool(producer & 2) and position != left
                    assert negated == (depth == 3 and group in (5, 7))
    assert selected == expected and len(selected) == 8
    return 4*len(selected)


def envelope(q, bias):
    """The extra bias is signed according to the root residual and input interval."""
    h = q//2
    pad = max(q-K, 2*(K-q))
    for j in range(-2, 2):
        assert -pad <= j*(K-q) < j*(K-q)+K <= q+pad
    incoming = q+(q*L+q*h)//R
    peaks = [incoming]
    for _ in range(8):
        plain = q+pad+(incoming*h+R-1)//R
        weighted = q+pad+(incoming*h+q*L)//R
        # Up to sign the selected word b lies in [q-weighted, weighted].
        # Maximize |b*|e| - q*bias| at the corners 0 <= |e| <= h.
        residual = max(weighted*h-q*bias, (weighted-q)*h+q*bias, abs(q*bias))
        incoming = plain+(q*L+residual)//R
        peaks.extend((weighted, incoming))
    return peaks


def check_tree(q, peaks):
    """Build the tree by effective forward signs, independently of the C++ selector."""
    import numpy as np

    seed = next(i for i in range(2, q) if pow(i, (q-1)//2, q) == q-1)
    natural = np.ones(1 << 18, dtype=np.int64)
    order = np.array([0], dtype=np.int64)
    flips = positive = negative = broken = 0
    previous = None
    for d in range(18):
        n = 1 << d
        factor = pow(seed, (q-1)//(4*n), q)
        natural[n:2*n] = natural[:n]*factor % q
        assert np.all(order+order[::-1] == n-1)
        roots = natural[n+order]
        group = np.arange(n)
        flip = np.zeros(n, dtype=bool)
        if d and d%2 == 0:
            direct = d%4 == 2
            reflected = (group & 2) != 0
            effective = np.where(reflected, -roots[::-1] if direct else roots[::-1], roots)
            target = 1-2*(group & 1) if direct else 1
            residue = R*effective % q
            error = np.where(residue > q//2, residue-q, residue)
            flip = target*error < 0
            assert np.array_equal(flip, flip[::-1])
            flips += int(flip.sum())
            roots = np.where(flip, q-roots, roots)
            effective = np.where(reflected, -roots[::-1] if direct else roots[::-1], roots)
            effective = (effective+q//2) % q-q//2
            quotient = (R*effective+q//2)//q
            error = R*effective-q*quotient
            assert (target*error > 0).all() and (2*abs(error) < q).all()
            # Check both endpoints of the actual signed word interval.
            direction = 1 if direct else np.where((group & 5) == 5, -1, 1)
            sign = target*direction
            positive += int((sign > 0).sum())
            negative += int((sign < 0).sum())
            width = peaks[d-1]
            for endpoint in (q-width, width):
                b = direction*endpoint
                high = (b*quotient+L+sign*C)//R
                product = b*effective-q*high
                assert np.all(abs(product*R-b*error+q*sign*C) <= q*L)
        assert np.all(roots*roots[::-1] % q == q-1)
        if previous is not None:
            assert np.all(roots[::2]**2 % q == previous)
            assert np.all(roots[1::2]**2 % q == q-previous)
            # A sign flip without the corresponding exchange of descendants
            # would square to the negation of the intended parent.
            stale = natural[n+2*previous_order]
            broken += int(np.count_nonzero(stale**2 % q != previous))
        previous, previous_order = roots, order
        if d < 17:
            side = (np.arange(2*n) & 1) ^ np.repeat(flip, 2)
            order = np.repeat(2*order, 2)+side
    assert broken == flips and broken > 0
    return flips, positive, negative, broken


def check():
    from math import isqrt

    fields = [q for q in range(810_024_961, 1_103_626_242, 1 << 19)
              if all(q % i for i in range(3, isqrt(q)+1, 2))]
    assert len(fields) == 64
    print("Modified corrected splits per 16-word transform", check_slots())
    cases = []
    for q in fields:
        peaks = envelope(q, C)
        assert max(peaks) < L and 3*q < R
        cases.append((peaks, check_tree(q, peaks)))
    bounds = list(map(max, zip(*(p for p, _ in cases))))
    totals = list(map(sum, zip(*(counts for _, counts in cases))))
    assert totals[1]+totals[2] == len(fields)*sum(1 << d for d in range(2, 17, 2))
    assert max(bounds) == 2_143_678_931
    stale = [max(max(envelope(q, b)) for q in fields) for b in (0, -C)]
    assert min(stale) >= L
    print("All fields, forward depth ceilings", len(fields), *bounds)
    print("Flipped roots, positive and negative biases, stale children rejected", *totals)
    print("Missing and reversed bias envelope failures", *stale)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact range and root checks")
    check()
