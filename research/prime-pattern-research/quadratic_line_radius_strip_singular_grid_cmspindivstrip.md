# A shortened divisor sum for normalized primitive differences

## Protocol · 2026-12-19

Seek an explicit producer for the [rounded differences](quadratic_line_radius_strip_singular_grid_cmspinzerochild.md)
at \(K=166490646,\ H=2K+3\), after the first 55,496,582
signed log digits. Test two exact formulas on every positive
\(N=2^H-z^2,\ z=1\bmod4\), counting positive primitive
representations of \(2u^2+5v^2=N\). First predict half a
squarefree character sum over all divisors, without explicitly
selecting the classes at five. Then use a hyperbola split on
each squared content divisor. Predict that only \(d<\sqrt N\)
is needed with a correction
\(\prod_{p\mid(d,N/d)}(1-\chi_{-40}(p))\), after imposing the
selection at five. Include all repeated prime powers.

At each parent use the alternating sign for the two children.
In the first formula predict absolute error at most \(2^{-56}\)
on the normalized increment after removing all
\(d\le2^{K-j-54}\). In the second try
\(d\le2^{K-j-84}\), retaining the correction above even for
composite intersections. Use exact arithmetic on the signed
parent progression for all squarefree subsets, with the real
endpoint for the shorter sum. Charge all surviving indices
and test whether this can meet the pooled time per increment.
Also try grouping corrections by the modulus \(dq\), where
\(q\) is the selected squarefree divisor of \((d,N/d)\), to
improve either bound.

Compare direct divisor counts to independent signed spins on
every label for \(K=3,\ldots,7\), then 8 through 11. Check
both child orientations via the actual signed logarithms
and the alternating progression. Test nontrivial cutoffs at
all heights, including endpoint truncation, negative differences,
repeated prime factors and both residues of \(2^H\bmod5\).
Include controls omitting the correction, omitting selection at
five from the short sum, and using unsigned counts for the
cancellation. Reject exact claims on the first discrepancy.
Use small integers, one low-priority core and no target powers.

## Two divisor formulas

Use \(\chi=\chi_{-40}\), \(H=2K+3\),
\(N=2^H-z^2>0,\ z=1\bmod4\). Let \(R(N)\) be the number of
positive coprime pairs \(2u^2+5v^2=N\). Since \(N=7\bmod8\)
and is prime to five, an exact expression is
\[
 R(N)=\frac12\sum_{d\mid N}\mu^2(d)\chi(d)
       =\frac12\prod_{p\mid N}(1+\chi(p)).                     \tag{1}
\]
Indeed the [primitive root count](quadratic_line_radius_strip_singular_grid_cmspintrialjoin.md)
gives this result for \(N\) nonsquare at five. Otherwise
\(\chi(N)=-1\), so one factor vanishes and no representation
exists. This uses the actual prime divisors only for the
identity. Scanning an index \(d\) below does not require
the factorization of \(N\).

A shorter version retains the selection
\(S(N)=[N\bmod5\in\{2,3\}]\):
\[
 R(N)= S(N)
 \sum_{\substack{d\mid N\\ d^2<N}}\chi(d)
       \prod_{p\mid\gcd(d,N/d)}(1-\chi(p)).                   \tag{2}
\]
To prove it, write \(\mu^2(b)=\sum_{q^2\mid b}\mu(q)\)
in (1). For \(q^2\mid N\) the quotient \(N/q^2\) is
again seven modulo eight and has the same selection at five.
On selected labels its character equals one, so complementary
divisors have the same character and there is no middle
square. Pair them and retain only \(e<\sqrt N/q\).
Putting \(d=qe\), the weight is
\(\chi(d)\mu(q)\chi(q)\) with \(q\mid d,\ dq\mid N\).
Summing over \(q\) gives (2). In particular a split prime
on both sides of the hyperbola kills that term.

## The alternating sum at a fixed parent

Fix a parent \(y\bmod 2^{j-1}\), \(1\le j\le K+1\).
The children are addressed by even and odd \(i\) in
\[
            z=z_0+2^{j+1}i,\qquad z_0=5^y\bmod2^{j+2}.
\]
Indeed \(5^{2^{j-1}}=1+2^{j+1}\bmod2^{j+2}\). With the
opposite child chosen, negate the whole answer. For
\(s=K-j\) the [required increment](quadratic_line_radius_strip_singular_grid_cmspinzerochild.md)
is therefore
\[
       \Delta_j=2^{-s-1}\sum_{z^2<2^H}(-1)^i R(N).
\]
A fixed odd modulus with all primes active, meaning
\(p=\pm1\bmod8\), has \(2^{\omega(d)}\) roots for \(d\mid N\)
by lifting and CRT. All other moduli have no roots here.
Along one root progression the signs alternate, since the
step in \(i\) is odd. Each clipped interval contributes zero
or one in absolute value. For (2), fix \(d,q\) before
summing. The root count for \(dq\) is still \(2^{\omega(d)}\)
since \(q\mid d\). Selection at five leaves three progressions
per root, still of odd step, and \(d^2<N\) cuts the signed
interval to \(z^2<2^H-d^2\). The resulting absolute bound is
\(3\cdot2^{\omega(d)}\). Empty progressions cost zero.

Explicitly, for a first congruence representative \(i_0\)
and positive odd step \(l\), set
\(r_d=\lfloor\sqrt{2^H-d^2-1}\rfloor\).
The first and last indices \(k\) in
\(-r_d\le z_0+2^{j+1}(i_0+lk)\le r_d\) are obtained
by a ceiling and a floor. Return zero for even length
and \((-1)^{i_0+k_{\rm first}}\) for odd length. This gives
an exact producer using individual CRT roots, subject
to the index count below.

### Guaranteed omissions before computing any roots

Let \(g=1*\chi_8\). It is nonnegative, equals \(\tau\)
on active support and has summatory function at most \(x\)
by the [periodic character bound](quadratic_line_radius_strip_singular_grid_cmspintail.md).
This gives three estimates on the active support:
\[
 \begin{split}
 \sum_{d\le X}2^{\omega(d)}&\le X,\\
 \sum_{\substack{dq\le B\\q\mid d,\ q\ {\rm squarefree}}}
                        2^{\omega(d)}&<2B,\\
 \sum_{d\le A}4^{\omega(d)}&\le A(1+\log A)\qquad(A\ge1).
 \end{split}                                                   \tag{3}
\]
For the middle estimate write \(d=qk\), bound the weight
by \(g(q)g(k)\) and sum first over \(k\). The cost is at most
\(B\sum g(q)/q^2\le\zeta(2)B\) by partial summation.
For the last estimate, \(4^{\omega(d)}\le(g*g)(d)\) on that
support, and \(\sum_{d\le A}g(d)/d\le1+\log A\).

* In (1) remove all \(d\le2^{s-54}\). The loss including
  the factor one half is at most \(2^{-s-2}2^{s-54}=2^{-56}\).
* In (2) one may remove all \(d\le2^{s-84}\) by the third
  estimate since \(1+K\log2<2^{27}\). Alternatively, after
  expanding the product, remove **both** \(dq\le B=2^{s-58}\)
  and \(d\le A=2^{s-86}\). Use the last two bounds in (3)
  even if these removed sets overlap. For \(A<1\) the
  second set is empty. The total loss is below
  \[
      3\cdot2^{-s-1}(2B+A\,2^{27})
           =\tfrac{15}{16}\,2^{-56}.
  \]
  This includes the real endpoint, both signs of \(z\) and
  every content correction. At the last levels the cutoffs
  fall below one and the requested contributions are exact.

The loss is in the normalized increment itself, hence also
in circular distance modulo four. It fits the earlier 54-bit
accumulator guarantee. This estimates a sum of signed counts.
Individual prime exclusions cannot be inferred from the
omitted terms.

### Sharper cuts after review

In the simultaneous rule increase \(A\) to \(2^{s-84}\)
and \(B\) to \(2^{s-56}\), keeping the term \(dq=1\)
when \(B=1\). These cutoffs also fit \(2^{-56}\).
In fact \(G_o(X)=\sum_{k\le X,\ k\ {\rm odd}} g(k)\)
is at most \((X+1)/2\), by summing the character over
each odd cofactor. The two root totals in (3) now obey
\[
 \sum_{dq\le B}2^{\omega(d)}
       \le BC_1/2+\sqrt B/2,\qquad
 \sum_{d\le A}4^{\omega(d)}\le A(1+\tfrac14\log A),
\]
with the same restrictions. For the first, write \(d=qk\)
as before and use \(G_o\) for the inner sum. Here
\(C_1=\prod_{p=\pm1\bmod8}(1+2/p^2)
\le\exp(4\zeta(2)/49)<1.144\), since both \(8i\pm1\)
are at least \(7i\). For the second, sum the convolution
on odd indices using
\(\sum_{u\le A,\ u\ {\rm odd}} g(u)/u\le1+\tfrac12\log A\),
from partial summation of \(G_o\).

If \(A\ge1\), then \(B\ge2^{28}\) and \(s\le110994063\).
In units of \(2^{-56}\) the loss is at most
\[
       .75(1.144+2^{-14})+
             1.5(1+.694\cdot110994063/4)/2^{28}<.967 .
\]
For \(A<1,\ B\ge64\), the first term alone with \(1/8\)
in place of \(2^{-14}\) is below .952. At \(B=2,4,8,16,32\)
the first root totals are \(1,1,3,3,9\), each at most
\(2B/3\). At \(B\le1\) the revised rule omits nothing.
An extra local improvement is possible. When the three
selected residues along a root progression are consecutive
modulo five, the alternating sum is at most one in absolute
value on every interval. The other placement can attain
three. A full ten terms always sum to zero.

### Regrouping the rest

With \(b=dq\) the surviving coefficient at \(b\mid N,\ b>B\)
in (2) is
\[
     S(N)\chi(b)
        \sum_{\substack{q^2\mid b\\ b/\sqrt N<q<b/A}}\mu(q).
\]
This uses \(\chi(q)^2=1\). If \(A^2<b<\sqrt N\) then
all \(q^2\mid b\) are included and the sum is
\(\mu^2(b)\). The same conclusion holds without the cut
on \(d\) when \(b<\sqrt N\). In particular on the common
zero parent \(z=1+2^{j+1}i\), at \(j\ge\lceil K/2\rceil+2\)
all positive labels have \(N>2^{2j}\).
To see this for \(j\le K\), if \((z-1)^2\ge2^H\)
then the excess is at least \(2^{2j+2}\), since \(H\)
is odd and both powers have that divisor. But the excess
is less than \(2|z|+1<2^{K+5/2}+1<2^{2j+2}\).
Thus \(2^H-(z-1)^2\ge2^{2j+2}\), giving the claim by
subtracting \(2z-1\). At \(j=K+1\) only \(z=1\) is possible.
This gives a uniform upper end \(b\le2^j\) for that
simplification.

## Size of the residual scan

For the actual \(K\), even the \(q=1\) portion of a direct
index scan is too large. Take odd
\(2^{K/2-1}\le x<2^{K/2}\) and \(d=x^2-2\).
Every prime of \(d\) is active, all these \(d\) lie below
\(2^K\) and exceed both simultaneous cutoffs for
\(j>55496582\). They give at least **\(2^{83245321}\)**
distinct admissible indices before checking the clipped
root progressions. This is a cost for individually visiting
the expanded indices. Grouping or summing them analytically
could avoid the scan. The bound gives no lower estimate on
the number of actual hits after clipping.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspindivstrip.py
~~~

The [checks](quadratic_line_radius_strip_singular_grid_cmspindivstrip.py)
matched 4,088 spin words and 5,781 signed labels at the
two height ranges. There were 368 nontrivial \(q\) incidences,
8,167 parent differences including 2,469 negative ones, and
804 CRT checks against direct enumeration. On the small
controls, dropping \(dq\le48\) or \(d\le12\) changed 5,625
integer differences. Omitting the correction changed 147
counts and dropping selection changed 1,653. All nine
unsigned first levels failed the alternating bound. The three
root sums at 4,096 were 1,029, 1,085 and 3,049. Independent
paper review checked the hyperbola change, CRT and omissions
and supplied the regrouping and sharper cutoffs. The second
pass certified the improved debit below .965656 for the
two-cut range and tested 400 signed partial periods.
Total cost **.47 M4 CPU seconds**, .50 summed wall, peak
RSS 23,986,176 bytes. No production sieves,
search labels, GPU, cloud or model training.
