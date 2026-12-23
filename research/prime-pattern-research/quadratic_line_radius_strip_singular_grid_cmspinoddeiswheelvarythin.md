# A smaller wheel and a larger common square factor

## Question · 2026-12-19

In the [pure dilation proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md)
reduce the wheel bound \(B\). This shortens both the CRT progression
and the quadratic coefficient in the minor-arc argument. Test
whether the resulting increase in the common power of two can
retain the 23-answer plan after paying for the lower prime rate and
the extra local pair factors. Use the same Dirichlet GRH input,
candidate size, exact marker and distance check. The grid of
smaller wheel cutoffs was compared on the deterministic lower
bound, with no prime labels or fitted probabilities.

## Permitted scales

Use the notation of the pure dilation proof and replace only
\(B,e_0,P\) and the number of groups. In particular
\[
 \begin{gathered}
 M=\prod_{5\le p\le B}p,\quad F=2^{e_0},\quad R=R_0/F,\quad
 L=6DF^2M,\quad T=R^2/M,\quad Q=L/\varphi(L),\\
 G=2^{\lfloor\log_2(T/2^{44})\rfloor},\quad
 Y=2^{\lfloor\log_2(R/(2^{251}M))\rfloor}.
 \end{gathered}
\]
The [directed wheel and local checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.md)
give the upper \(m\) on \(\log_2 M\) by adding prime bit
lengths, including two and three. The following choices are
sufficient. Write \(p_0=\log_2 P\) and
\(s=110000000-4e_0-2m-3p_0\).

| \(B\) | \(m\) | \(e_0\) | \(p_0\) | \(s\) | Groups |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,376,256 | 2,038,631 | 24,920,000 | 2,045,000 | 107,738 | 10 |
| \(2^{21}\) | 3,092,915 | 23,600,000 | 3,100,000 | 114,170 | 7 |
| \(2^{22}\) | 6,180,307 | 19,740,000 | 6,190,000 | 109,386 | 5 |
| \(2^{23}\) | 12,349,271 | 12,000,000 | 12,400,000 | 101,458 | 5 |

Use groups of lengths \(n=2^{22},2^{21},\ldots\) in decreasing
order to the indicated count. Each group still has even length,
with \(w_*=H/(2nF)+1\) odd, and the original endpoint proof
only uses \(n\le2^{22}\) and \(F<U=R_0/2^{250}\).
Thus the same root and dyadic children cover exactly all selected
positions and all candidates are in the same proof class.

Here \(G>2^{169611970}\), \(Y>2^{83000000}\), and
\(\log(LP)<2^{28}\) throughout. Consequently the unweighted
single-visit prime lower is still \(Q/\log X-2^{-1000}\).
The first three rows use the following changes to the pair proof.

* With \(p_0-m\ge6369\), the estimates for the minor arcs give
  \(q/Y^2<2^{504+m-p_0}\), \(C/q<2^{49+m-p_0}\),
  \(C/Y<2^{-76000000}\), where \(C=8|\delta|M\).
  Hence \(|W|<2^{-2800}Y\) there. Multiplication by the
  two prime sums costs at most \(2^{60}G\) in integrated
  absolute value before this factor.
* The squared error on the major arcs is bounded by
  \(2^{240}XP^3/T<2^{285-s}G\) because
  \(2\log_2 T-\log_2 X-3\log_2 P>s\).
  This also preserves the required prime-error savings
  after Cauchy. The periodic approximation to the quadratic
  sum costs at most \(2^9P\), negligible against \(Y\).
  The enlarged index interval still costs \(J/G<2^{-155}\).

## Pair factors beyond the wheel

For distinct signed indices \(i,j\), put
\(\delta=8(i-j)(2(i+j)+1)\).
In equation (7) of the pure dilation proof, for a squarefree
denominator \(q\) coprime to \(L\), each \(p\mid q\) now gives
Ramanujan average zero when \(p\nmid\delta\), or \(p-1\)
when \(p\mid\delta\). The latter follows since all \(p\)
arguments then vanish. Thus only divisors of
\[
                    D_\delta=\prod_{\substack{p\mid\delta\\p>B}}p
\]
can give a nonzero main term. Its arithmetic factor is
\(Q^2/\varphi(q)\) at each such \(q\), including one.
The analytic integral on its actual arc has absolute value
at most \(Y(G+J)\) by Plancherel. Summing over the divisors
costs the factor
\[
        \prod_{p\mid D_\delta}\left(1+\frac1{p-1}\right)
                      \le(1+1/B)^2 .
\]
Indeed \(|i-j|<2^{22}\), \(|2(i+j)+1|<2^{23}\), and each
of these integers has absolute value \(<B^2\). Each has
at most one prime factor above \(B\). The factor is one
at \(B=2^{23}\). This proves the joint upper
\[
 \Pr(N_i,N_j\ {\rm prime})\le(1+2^{-150})
       \left[\frac Q{\log(X/2^{27})}\right]^2
       \begin{cases} (1+1/B)^2,&B<2^{23},\\1,&B=2^{23}.\end{cases}
\]
The bracket endpoints used for pricing are rounded outwards.

## Charges and interpretation

For earlier discoveries the charge is at most
\(2^{23}w_{\rm old}/G\). The trace-four distance proof
continues to give a debit below \(2^{-1400000}\). In its
count use \(F^2 M<2^{52000000}\) and
\(G>Z/(2^{45}F^2M)\). In the ordinary false-mark bound
the cyclotomic errors and \(\sqrt X/G\) now sum to below
\(2^{-3000000}\) per position. The main charge over all
positions is at most
\[
             1.3\cdot10^{-7}\,\frac{2^{23}}B
                            < 8\cdot10^{-7} .
\]
The tail above \(u=2^{1000000}\) adds at most
\(2^{23-1000000}\) from the reciprocal square sum, already
allowing for the separate rounding error \(\sqrt X/G\).
The .002002 pricing debit permits .002 for the reader
and .000002 for the other charges combined, subject to
the stated prior-discovery and execution conditions.

The [rational price replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.py)
uses fresh \(k,t\) for each group, with arbitrary fixed
admissible CRT choices. The first three rows give floors
above .50009, .50280 and .50029 respectively after the
debit. Each is conditional on obtaining the complete
series answers at the stated error rate. At \(B=2^{20}\)
the corresponding bound stays below half even with all
groups. It is a failure of this lower certificate.

The root dilation in the first row is
\(2DF^2 w^2=2^{161330647}w^2\), with
\(w\) still a very large odd integer. Increasing \(e_0\)
to \(27,400,000\) in this same scheme would give
\(T/\sqrt X=2^{200000}/M\). For the wheels in the
table this makes the progression shorter than the
pointwise square-root error in the first-moment proof.
Changing the arc split alone cannot recover that bound.
This paper comparison ran no additional computations.
