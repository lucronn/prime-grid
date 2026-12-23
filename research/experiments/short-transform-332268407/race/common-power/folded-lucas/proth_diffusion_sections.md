# Simultaneous binary sections for the interval calculation

The new split evaluator took **1.23 milliseconds** at \(m=11\) in
one small comparison. The earlier recurrence took 292 milliseconds
and direct square counts took 0.22 milliseconds. The new evaluator
matches all 495 small interval answers tested. Its explicit table
would require at least \(2^{166096416}+1\) entries for the archive.
The measurements give no discovery speedup at prize size.
[Replay](proth_diffusion_sections.py)

## An exact identity through the first odd shift

Use the [scalar formula](proth_diffusion_scalar.md) over the binary
field. Write \(b=m-3,\ D=2^b,\ R=2^B,\ Z=ED\) with \(B\le b\).
The archive uses
\(b=332192804,\ B=166096416,\ E=2^{28},\ H=201326591\).
Set \(U_B=1,\ V_B=z\) and
\[
 U_{j-1}=U_j^2+t^{2^j-1}V_j^2,\qquad V_{j-1}=U_jV_j,\qquad
 V=V_0,\quad F=U_0+V,\quad G=V^2/F.
\]
Write \(C\) for keeping only monomials even in both \(z,t\)
and halving both indices. Thus \(C(N/F)=C(NF)/F\).
For \(1\le j\le B\) and \(0\le i<B\) one has
\[
 \boxed{C^j G=V U_j/F,\qquad
 C^{i+1}(t^{2^i}G)=t^{2^i} V V_{i+1}/F.}                       \tag{1}
\]
Also \(C(V/F)=V/F\) and \(C(t V/F)=0\).
Indeed \(U_j\) has only even \(z\) degrees and \(V_j\) only odd
ones. Initially \(C(V^2F)=V C(U_0)\). On multiplying \(VU_j\)
by \(F\), the \(U_0\) summand drops out by \(z\) parity. The
remaining even and shifted choices use \(C(U_j)=U_{j+1}\) and
\(C(tU_j)=t^{2^j}V_{j+1}\). The latter also handles \(i=0\).
At \(j=B\) the same argument uses \(U_B=1\).

### Which large shifts can be evaluated?

The desired series is \([z^E]C^b(S(t)G)\) with
\(S=\sum_{i\ge1,\ i\ {\rm odd}}t^{2^i}\).
The small mask for an interval is applied afterward. For \(B\le i<b\),
the contribution vanishes by (1) and the terminal identities.
For even \(b\) the terms with \(i\ge b\) give \(S(t)V/F\).
Since \(C_z(V/F)=V(z,t^2)/F(z,t^2)\) when \(C_z\) halves the
even \(z\) indices alone, its coefficient at any power of two \(E\)
is one. This follows by multiplying \(V\) by \(F\), retaining just
\(V^2\), and using \([z]V=1\).

In the original coordinate \(t=\Delta(q)=\sum_{x>0\ {\rm odd}}q^{x^2}\),
\(S(\Delta)=\sum_{x>0}q^{2x^2}\).
For \(h=2+3a\) these are precisely the [6,689 square
labels](proth_diffusion_seed.md) with \(a=2(x^2-1)/3,\ 3\nmid x\).
The trial bitmap retains 515 of these and the current eligible bitmap
retains zero. They still enter **unmasked** intervals.

Each shift separately counts representations of \(1+2^m h\)
with the even coordinate having 2-adic valuation \(d=(i+3)/2\).
Indeed the scalar replacement \(g_Z=A\bmod t^{HD+1}\) applies to
each summand, and restoring the eighth power and leading \(t\)
gives \(t^{1+2^{i+3}}\). The [coordinate calculation](proth_diffusion_swap.md)
at \(d\ge83048206\) shows that the only contributions away from
odd coordinate one are at
\[
 h\in\{32768,20480000,78675968,524288,8388608,134217728\}.
\]
Their \(i\) are the last four odd positions below \(B\), starting
at \(B-7\). Each cancels one square label. The replay checks the
819,844,441 possible triples in that calculation again.

Thus the entire part with \(i\ge B-7\) is available immediately.
For an endpoint \(r>0\) put \(x=\lfloor\sqrt{(3r-1)/2}\rfloor\).
Count \(x-\lfloor x/3\rfloor\) minus the number of listed
exceptions below \(3r\), with prefix count zero at \(r=0\).
Subtract endpoint counts and reduce modulo two.

| Interval of original labels | High contributions left | High XOR |
|---|---:|---:|
| First left probe \([0,18888415)\) | 3,544 | 0 |
| First right probe \([48202571,67108864)\) | 1,020 | 0 |
| Whole archive \([0,67108864)\) | 6,683 | 1 |

Both first probes use the [23-question schedule](proth_diffusion_filter.md).
Their **full** answers require the remaining 83,048,204 lower odd
positions before any individual exclusions. The high XOR alone
cannot classify a candidate.

## What happens on the next step

For \(j=i+1\ge2\) the first step beyond (1) gives
\[
 C^{j+1}(t^{2^{j-1}}G)=
     t^{2^{j-2}}\frac{V_j}{F}\,
                   C\left(\prod_{k=0}^{j} U_k\right).            \tag{2}
\]
Indeed only \(U_0\) in \(F\) survives and \(V=V_j\prod_{k=1}^j U_k\).
The inner section can use a two-entry state for the even and odd
parts of a product. For each \(k<B\), put
\(a=U_{k+1},\ c=t^{2^k-1} V_{k+1}\). Since \(U_k=a^2+tc^2\),
update the column by
\(\left(\begin{smallmatrix}a&tc\\ c&a\end{smallmatrix}\right)\),
starting at \((1,0)^T\), and take the first entry at the end.
All original \(z\) indices are even. Omit the factor \(U_B=1\).

The compact product can still have many relevant columns. For every
even \(0\le s<\min(R,2^{j+1})\), the numerator in (2) has exact
leading \(t\) order
\[
                 2^{j-2}+s^2/2\quad\text{at }z^{s+1}.            \tag{3}
\]
To prove this, the order in \([z^{2a}]U_k\) is
\(2^{k+1}a^2-a\), and in \([z^{2a+1}]V_k\) it is
\(2^{k+1}a(a+1)-a\) for available degrees. These follow from the
[triangular column orders](proth_diffusion_scalar.md) by using
a fresh tower of depth \(B-k\), substituting
\(t\mapsto t^{2^k},\ z\mapsto t^{(2^k-1)/2}z\), and scaling its
odd polynomial back by \(t^{-(2^k-1)/2}\).

The successive costs of raising the degree by two in \(U_k\)
are \(2\cdot2^k(2a-1)-1\), distinct across factors by the
valuation of \(2^k(2a-1)\). The unique cheapest \(s\) increments
across the product cost \(\sum_{l=1}^s(2l-1)=s^2\) in the given
range. Each \(z^{2a}\) column of \(U_k\) has all its \(t\) degrees
congruent to \(a\bmod2\) by the quadratic recursion. Thus odd
\(s\) columns disappear and even \(s\) columns start at \(s^2/2\)
after sectioning. Moving \(2a>0\) degrees to \(V_j\) would save
\(2a(s-a)\), strictly less than its cost \(2^{j+1}a(a+1)-a\).
This proves (3).

At \(j=110730934\), already \(s=0,2,\ldots,2^j\) all fit inside
the remaining rectangle for any positive height and weight here,
since \(3j+1\le b\). That gives at least \(2^{110730933}+1\)
columns for **one shifted numerator**. They may cancel against
other shifts or under subsequent operations. The count only
rules out materializing these columns directly.

## Keeping the entire calculation homogeneous

For \(x_j=V_j/U_j\) write \(C^j(SG)=U_j R_j(x_j,t)\).
Start with \(R_0(X,t)=S(t)X^2/(1+X)\). Split the even \(X\)
terms of \(R_{j-1}\) as \(A(X,t)^2+t B_1(X,t)^2\). Then
\[
 R_j(X,t)= A(Y,t)+t^{2^{j-1}} X B_1(Y,t),\qquad
 Y=\frac{X}{1+t^{2^j-1}X^2}.                                  \tag{4}
\]
Indeed \(x_{j-1}=Y(x_j)\) is odd in \(z\), so the odd terms
drop out and sectioning \(U_{j-1}\) gives (4).
This works through \(j=B\), when \(x_B=z,\ U_B=1\).

Let \(T_j(n,p)=[X^nt^p]R_j\). For \(n>0\), expanding
\(Y^a=X^a(1+t^{2^j-1}X^2)^{-a}\) gives
\[
 T_j(n,p)=
 \bigoplus_{\substack{0\le r<n\\r\,\&\,2(n-r-1)=0}}
 T_{j-1}\big(2(n-r),\,2p-(2^j-1)r\big).                       \tag{5}
\]
Negative indices give zero. Here \(r=2l+\epsilon\) with
\(\epsilon\) the incoming parity in \(t\). The coefficient
\(\binom{n-r+l-1}{l}\) is odd exactly when \(l\,\&\,(n-r-1)=0\).
The term \(a=0\) is absent since the series always has zero
constant in \(X\). This recovers the [power-sum recurrence](proth_diffusion_scalar.md)
with the \(t\) sections performed along the way.

### Computing the lower part once

Choose a split \(1\le k<B\). Formula (4) implies \(R_k\) can
be computed using just a fresh tower of depth \(k\).
Apply ordinary numerator sections to the low shifts \(i<k\).
By (1) all higher shifts have common numerator \(V\) at this depth.
Multiply the combined numerator by its denominator \(F_k\), keep
even \(X\) indices and split the \(t\) parities. Both results
have denominator \(F_k\) again. Stream their coefficients in \(X\)
by the same linear recurrence with one bit shift per nonconstant
monomial of \(F_k\). In the small kernel the temporary precision
\(4(2^k)^2+1\) suffices before adding the high shifts. Indeed the
tower degrees in \(t\) are bounded by
\(\sum_{j=1}^k2^{j-1}(2^j-1)<2(2^k)^2/3\), the starting low
numerator costs at most twice this plus \(2^{k-1}\), and each
section halves the product degree.

Run (5) on the upper levels only, combining all heights in a packed
bit vector. The request starts at \(n=E2^{b-B}\), after which
\(b-B\) further halvings in \(t\) give the final row. At the split
the largest \(X\) index after halving is \(E2^{b-k-1}\). The
implementation builds every entry up through that index. Since
\(k\le B-1\) and \(b+28=2B\), the real archive requires at least
\(2^B+1\) entries. A faster approach would need to extract the
requested columns directly, including their large \(t\) indices.

### Can a sparse lookup replace the lower table?

Even after cancelling identical requests from the **entire interval
mask**, equation (5) needs at least \(2^{166096402-k}\) distinct
formal column requests at any split \(1\le k<166096402\).
The corresponding \(t\) indices are also distinct. This counts
terms in the linear expression in \(T_k\), treating its entries
as independent. An identity specific to the actual \(R_k\) might
combine them further.

Let \(c=\lfloor b/2\rfloor\). For a nonempty interval ending
at height \(h\), the mask has constant coefficient one. Thus its
top request comes from \(u=h\), and all others have \(u<h\).
Unrolling (5) from the input \(u\) down to \(k\) gives
\[
 n_k=E2^{b-k}-\sum_{j>k}2^{j-k}r_j,\qquad
 p_k=\frac{uD-L}{2^k},\qquad
 L=\sum_{j>k}2^{j-1}(2^j-1)r_j.
\]
For \(u=h\), set all \(r_j=0\) above \(c\) and independently
choose \(r_j=0,1\) for \(k<j\le c\). Both choices always pass
the binary condition. The incoming columns are large enough
since the total subtraction at every stage is below \(2^{c+1-k}\)
at the split, with the analogous bound at earlier stages.
Furthermore \(L<2\cdot4^c/3<D\), so the entire path fits.

Each binary choice gives a different \(n_k\). Its cost \(L\)
is the **unique maximum** at this column. Indeed, any other
nonnegative digits giving the same subtraction can be converted
to binary by carrying. Every replacement of two units at \(j\)
by one at \(j+1\) increases \(L\) by \(4^j\). Hence the same
\(u\) cannot produce this pair twice. For a lower \(u\) the
required cost would be \(L-(h-u)D<0\), so even the other mask
coefficients cannot cancel it. The costs of binary choices are
distinct because each digit cost exceeds the sum of the earlier
ones.

At \(k=4\) the resulting expression already has at least
\(2^{166096398}\) terms. Balancing this count with the \(2^k\)
nonconstant columns in an explicit full \(F_k\) still leaves
at least \(2^{83048201}\) in the larger of the two. On 120 small
masked cuts the replay propagated all allowed choices with
cancellation and verified all 440 promised requests. The next
question is whether the **sum** can be evaluated using a common
identity for these particular coefficient values.

## Measurements and controls

Each row uses height 29, weight 32 and
\(B=\lfloor(b+6)/2\rfloor\). Timings are internal CPU seconds for
the common row before applying the interval masks. Direct counts
return the corresponding 30 coefficients in the original coordinate.
The split timings use medians of five runs through \(m=13\) and
single runs beyond. The other comparisons use one run each.

| \(m\) | Split \(k\) | Entries | Split CPU | Old numerator | Old power sum | Direct |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 3 | 65 | 0.000252 | 0.003925 | 0.004026 | 0.000092 |
| 9 | 3 | 129 | 0.000373 | 0.024450 | 0.015148 | 0.000058 |
| 10 | 3 | 257 | 0.000685 | 0.050312 | 0.063954 | 0.000096 |
| 11 | 3 | 513 | 0.001233 | 0.722815 | 0.292160 | 0.000218 |
| 12 | 3 | 1,025 | 0.003028 | | | 0.000189 |
| 13 | 3 | 2,049 | 0.010115 | | | 0.000382 |
| 14 | 4 | 2,049 | 0.021966 | | | 0.000430 |
| 15 | 4 | 4,097 | 0.089343 | | | 0.000440 |
| 16 | 4 | 8,193 | 0.275397 | | | 0.000613 |

Checks included 50 exact numerator identities, 74 leading orders,
495 intervals against integer counts, 16 alternative splits and
108 additional whole-row comparisons at several weights and depths.
An independent monomial-set implementation also matched all 50
identities. A control with mixed parity occurs at \(B=4,i=1\):
after the fourth section both \(z\) parities occur in the numerator.
Extending the initial single-parity rule blindly would lose terms.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_sections.py
~~~

On one low-priority Apple M4 thread the benchmark and archive
replay used 5.4273 internal CPU seconds, 9.09 elapsed seconds and
142,360,576 bytes peak resident memory. The subsequent masked-cut
check took 0.48 user CPU seconds including imports and 37,584,896
bytes peak resident memory. An earlier comparison with the old power sum
was stopped after 12.19 user CPU seconds. GPU and Colab use was zero.
