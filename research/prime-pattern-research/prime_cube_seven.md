# Seven independent vertices and a seven-eighths tag mask

## Uniform integer shifts · 2026-12-19

Use the [dyadic circle](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
with \(k=166096404,\ X=2^{2k},\ K=2^{k+449}\),
\(m=2^{k-2046}W\) for the odd wheel through 1129,
\(Y=\lfloor X/(256m)\rfloor\), and define
\[
     p=\frac{m}{\varphi(m)\log X},\quad
     N_e=A_0+m\left(a+\sum_{j=0}^{23}e_j\Delta_j\right).
\]
Before rounding take \(a\) and the 24 shifts independent
and uniform on the integer intervals \([0,K)\) and
\([0,Y)\), respectively. Under Dirichlet GRH any
\(1\le r\le7\) affinely independent tags have joint
prime probability in \((1\pm2^{-25})p^r\). This holds
conditionally on *any* values of the shifts outside a
choice of \(r-1\) independent columns with the intercept.
It also holds on any fixed subset of the tags.

To extend the [five-coordinate box proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbox.md),
write the vector of indices as \(b+M x\) with the
intercept column of \(M\) equal to one. Hadamard gives
\[
        1\le\delta=|\det M|\le r^{r/2}/2^{r-1}<15.
\]
The same upper bound holds for every cofactor. A binary
matrix of side at most six can be bordered with a column
of ones and a first row \((1,0,\ldots,0)\) to bring it
under this determinant estimate. Thus
\(\|M^{-1}\|_\infty\le 14r/\delta\le98\) in row-sum norm.
Every prime of \(\delta\le14\) divides \(m\). In each
box the image lattice therefore splits into
\(\delta^{r-1}\) residue vectors modulo \(\delta\),
with reduced coordinate classes of modulus \(m\delta\)
and totient \(\delta\varphi(m)\).

Take axis-aligned boxes of side \(H=2^{k+120}\).
Inset or expand the original parameter box by \(100H\)
on each face before mapping. Since \(Y\ge2^{k+448}\)
and \(K>Y\), the resulting relative volume errors are
at most
\[
       (1+200\cdot2^{-328})^7-1<1401\cdot2^{-328}.
\]
Outer coordinate endpoints are within \((X/2,X)\)
in label units, using \(mK<X/128,\ 24mY\le3X/32\)
and \(mH<2^{-336}X\). For one coordinate and one
residue the [two-endpoint prime count](quadratic_line_radius_strip_grh.md)
has absolute error below \(2^{29}\sqrt X\). Relative
to \(Hp/\delta\) this costs at most
\(14\cdot 2^{29+25-120}<2^{-62}\), since \(p>2^{-25}\).
The logarithmic integral contributes between one and
\(2k/(2k-1)<1+2^{-28}\) times that main term.

Counts multiply inside each box at a fixed residue
vector. Summation over the \(\delta^{r-1}\) vectors
leaves a factor \(1/\delta\), canceled by the volume
of the full image. The upper relative factor is below
\[
    (1+1401\cdot2^{-328})(1+2^{-28}+2^{-62})^7
                                       <1+2^{-25}.
\]
The corresponding lower exceeds \(1-2^{-25}\) by
the same estimates. This treats exact integer positions
even when \(\delta\nmid H\). Dependent tuples need
their own counts and charges.

## From a seventh-moment bound to a rounded search

Retain precisely the tags
\[
       \mathcal A=\{e:(e_0,e_1,e_2)\ne(1,1,1)\},
       \qquad n_*=7\cdot2^{21}=14680064 .
\]
If \(Z\) counts prime visits on the retained tags, the
degree-seven pointwise lower bound for one or two is
\[
 [1\le Z\le2]\ \ge\
 Z-\binom Z2+2\binom Z4-5\binom Z5+9\binom Z6-14\binom Z7 .
\]
The right side agrees through seven by binomial inversion.
At \(Z>7\) its value is \(Z(1-2Z)\binom{Z-3}5/6<0\)
by the alternating partial-sum identity. The independent
tuple estimate above applies to the corresponding parts
of the moments. Let \(L_*\) denote a lower bound for
the actual event under uniform shifts after all dependent
cases have been charged.

At any one shift, even one of the first three, the
retained tags still split into two *fixed* sets. Freezing
the other shifts, the two counts are functions of \(a\)
and \(a+\Delta_j\), respectively. Their sizes can differ.
The one-or-two event is the disjoint union of the same
three count rectangles
\[
          0\times\{1,2\},\quad\{1,2\}\times0,\quad1\times1 .
\]
The [real-frequency and Parseval transfer](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
therefore costs at most \(72\sqrt2\,2^{-42}\) over
the 24 replacements. Keep the original draw of all
24 distinct denominator primes and all 24 numerators.
The combined transfer, distinctness, sampler and distance
debit stays below \(2^{-35}\). The distance term alone
can use \(n_*2^{4096}/2^{k-2047}\).

If \(w_{\rm old}\) prior discoveries are excluded, subtract
\(n_* w_{\rm old}/K\). At fixed offsets each prior value has at
most one anchor per retained slot. This conservative
charge excludes every draw containing a prior hit. The
proof and alternate replay are needed on just **one**
eligible decoded prime, even when there are two. Under
the original assumed execution loss the primitive floor is
\[
                L_* -2^{-35}-.002002-n_* w_{\rm old}/K.   \tag{1}
\]

## Ordinary marks

The [cofactor count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
gives an ordinary debit below \((7/8)\cdot.000271463\)
by the per-slot union bound. The same proof allows
a sharper charge. In every false mark \(N=pf^2\) the
cofactor \(f>1\) is coprime to the entire wheel. Its
possible reciprocal-square mass over all positive integers
is exactly
\[
         E=\sum_{f>1,\ (f,2W)=1}f^{-2}
           =\frac{\pi^2}{6}\prod_{p\le1129}(1-p^{-2})-1 .
\]
Thus for the ordinary version subtract at most
\[
      n_*\left(\frac{m/\varphi(m)}{\log(X/2^{258})}E
                                        +2^{-127}\right) . \tag{2}
\]
The two-endpoint errors for \(f\le2^{128}\), the direct
large-\(f\) tail and the \(2^{-449}\) rounding term are
covered by the same \(2^{-127}\) allowance. Extending
the main reciprocal sum to infinity only increases the
bound. The finite product can be bounded with \(355/113\)
in place of \(\pi\).

For an analytic check, \(\theta(x)<1.017x\) and
\(\theta(1129)>1102\) as in the [rank sum](prime_trace_zero.md).
At \(b=1129\), integration of \(2/x^3\) gives
\[
       \sum_{p>b}p^{-2}
           \le\frac{2(1.017)/b-1102/b^2}{\log b}
           < .000134 .
\]
The sum of reciprocal squares of rough integers with
exactly \(j\) prime factors counted with multiplicity
is at most the \(j\)-th power of that prime sum. Hence
\(E<.000134/(1-.000134)\). Using \(m/\varphi(m)<12.59690\)
and \(\log2>.69314\) makes (2) **less than .000108**.

## The original decoder on the shorter mask

Use the same 48-bit field and generator \(\zeta\) of
order \(2^{24}+1\) from the [one-word decoder](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md).
Keep \(I(e)=\sum_j2^j e_j\). For two tags \(a,b\)
with sum \(s\), conjugation over the 24-bit field
gives \(\bar s=a^{-1}+b^{-1}=s/(ab)\), so they are
the roots of \(T^2+sT+s/\bar s\). The sum of two
distinct tags is nonzero and cannot be of norm one.
Otherwise \(a/b\) would have order three, impossible
in this group. A single nonzero norm-one word is
therefore interpreted as one tag.

Validate each recovered exponent \(I<2^{24}\) and
\(I\bmod8\ne7\), and reconstruct the original label
from its bits. The [circle formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
assigns \(+\!I(e)\) directly. No reversal or reindexing
is required. Use the same 4,097-entry baby-step budget.
Neither aliases from larger supports nor false marks
receive success credit in (1)–(2).

## Arithmetic of the mask

In the circle formula put
\(w_j=\zeta^{2^j}v^{u_j/8}\) and write \(x=w_0,\ y=w_1,\ z=w_2\).
Multiply the series by the
21 remaining binomials and call the result \(T\).
The retained product is
\[
   T\{(1+x)(1+y)(1+z)+xyz\}
    =T\{(1+y)(1+z)+x(1+z)+xy\}.
\]
The latter support consists of three disjoint faces
of dimensions 23, 22 and 21. Alternatively use the
following operations in the cyclic algebra,
\[
        A=T+xT,\qquad B=y^{-1}A,\qquad C=T+B,\qquad
        D=A+B+zC .
\]
The desired product is \(yD\), verified by expansion.
For its single coefficient absorb \(y\) by shifting the
requested index by \(-u_1/8\) and scaling the returned
field element by \(\zeta^2\). The three affected
bits use three monomial shifts and four additions of
full arrays, compared with three shifts and three
additions for the original binomials.

An explicit enumeration of tags or low triangular
matches saves exactly one eighth of the terms. The
latter still needs \(n_*2^{k-1}\) matches. A
[fixed-coordinate contraction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow.md)
already processes the full subset test at once, so
the extra tag predicate may save no such work. The
circle length, dense anchor and accepted description
of 166,101,533 bits all persist.

The [proof and replay proxy](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
prices one primary and one alternate path at 77.165–96.389
T4-days combined. With 75 reserve days and two additional
hours the acquisition budget is 16,720,764–18,381,740
T4 seconds, about **1.139–1.252 seconds per retained label**
including setup, memory traffic, decoding and retries.
These figures price a hypothetical reader. No reader at
this cost or hardware measurement follows from removing
the face.
