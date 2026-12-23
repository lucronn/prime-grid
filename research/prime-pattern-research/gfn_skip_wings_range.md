# Signed bounds for the wing orientation

## Scope · December 21, 2026

The proposed logical exchanges preserve the [alternating signed
ranges](gfn_skip_layers.md#signed-range-certificate) in all eleven
fields. The proof requires each physical inverse pair to receive
its two logical children. A converged shuffle and a full-mask
fallback delivering the same words satisfy the same bound. Their
instruction counts and waits depend on the generated binary.

## Which pairs can change?

Take \(S_0(0)=0\). For global depths \(1\le r\le16\) start with
\(S_r(g)=g\bmod 2\).
At 3 and 4 only, XOR this bit with \(\lfloor g/2^{r-1}\rfloor\).
The [swapped join](gfn_oriented.md#signed-host-result) has outputs
\((w(x-y),x+y)\). Its two forward children must each scale their
ordinary split by their own inverse root. The two child roots
square to \(w,-w\), so the child square scales are \(1/w,-1/w\).
Applying the swapped join restores the ordinary sum and weighted
difference. Thus the forward flag is \(S_{r-1}(\lfloor g/2\rfloor)\).
The change reaches depth **five**, where 16 of 32 parent flags
toggle.

At either modified level the high bit agrees on \(2g,2g+1\).
Their swap flags differ, so every join above them still receives
one plain and one weighted output. This also holds between depths
one and zero. Across all 16 levels the count per field is
\(16\cdot2^{20}=16,777,216\) opposite-type pairs. The fixed
terminal still contributes \(2^{19}\) pairs of each like type at
depth 16.

## Arithmetic consequences

Use \(R=2^{32}, K=R/4,\ p=\max(q-K,2(K-q))\) and
\(e=M\lfloor q/2\rfloor/R\) for incoming magnitude M. Either
sign or a reciprocal root satisfies the same encoding error bound.
For a corrected layer the fold lies in \([-p,q+p]\), and the
floor product in \([-e,q+e]\). The sum minus q and either
difference are bounded by \(q+p+\lceil e\rceil\). For a skipped
layer the two magnitudes are M and \(\lfloor q/2+e\rfloor\).
Their sum bounds the next pair in either order. The exceptional
depth 16 uses \(q+2\lceil q/4\rceil\) as before. A pairing error
that brings two plain outputs together after depth three would
lose the signed certificate, since twice their envelope exceeds
the signed limit at every field.

| Quantity | Maximum magnitude |
| --- | ---: |
| Forward | 2,141,433,635 |
| Octet join | 1,770,330,202 |
| Inverse including final inputs | 2,141,433,607 |

At the external exchange let \(h=(\mathrm{lane}\gg4)\bmod 2\).
Use \((-1)^h w\) on the forward weighted input and exchange the
two child locations when h is one. Reverse the exchange on return.
The final [scaled roots](gfn_skip_root_lift.md#recovering-the-signed-coefficient)
are \(A,(-1)^hAw\). The sum keeps A. Reversing the difference
and changing the second root sign together gives the identical
integer product before rounding. For final input bound L the
root v gives

\[
 T(q,v)=\left\lfloor
 (qR/2+L|\operatorname{center}(Rv,q)|)/R
 \right\rfloor .
\]

Both signs of the second root give the original caps. The sum
of per-field maximum caps divided by their moduli is
7.13499474188637 and the predecessor dot bound is
8,225,340,375,561,660,076. The earlier 14-bit proof applies.

Negating a single input and negating the rounded output can
produce different signed words. Ten fields have a scaled
fourth-root half tie inside the final interval. At
\(q=1103626241,\ x=268435456\), the two products at
\(-x,x\) with the original scaled fourth root are
\(-550002351,-553623890\), summing to \(-q\). Their residues
are opposite. The encoded root and its rounded reciprocal both
negate exactly because q is odd.

The [logical replay](gfn_skip_wings_range.py) compared 22 signed
length-128 transforms with integer negacyclic squares, using
canonical scalar leaves and the physical final factors. All
2,816 output residues matched. A stale forward parent at five
and a stale final sign each broke 22 of 22 squares. Physical
register delivery and compiled fallback costs require separate
checks. Single-thread M4, 0.90 CPU and 1.03 elapsed seconds,
peak 74,104,832 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_wings_range.py
~~~
