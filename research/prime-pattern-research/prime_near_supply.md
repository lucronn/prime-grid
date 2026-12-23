# Finite sieve supply for the near-square scan through TF64

## Scope and inputs

Take the [near-square family](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
with \(k=166096404,\ H=2k,\ d=166094357\),
\[
 b_*=7\cdot2^{2045}+3,\qquad
 b_i=b_*+6(u+i),\qquad L_i=1+2^{d-1}b_i,\qquad N_i=L_i^2-2.
\]
Here \(u\) is uniform on the integers in \([0,2^{2040})\).
All scan lengths below fit the top eighth of the 2,048-bit
multiplier interval. Distinct positions have distinct labels.
For each integer \(50\le j\le64\), TF\(j\) removes every label
divisible by a prime through \(B=2^j\). Write \(X_j\) for the
number left among the first \(S\) positions of the scan.

There are no strikes at two or three. At primes \(p\ge5\) the
coefficient of \(u+i\) in \(L_i\) is a unit. The two forbidden
classes occur exactly at \(p=1,7\bmod8\), called active primes
below. All products and prime sums in the next display are over
these primes through \(2^j\). Put
\[
       P_j=\prod(1-2/p),\qquad M_j=\sum 2/p .
\]
The following bounds use the [stored TF26 census and short-scan
calculation](quadratic_line_radius_strip_singular_grid_shortscan.md)
and the same two explicit theorems on prime progressions. They
require no new enumeration of primes at these depths.

## Survival on a complete period

For all the stated depths,
\[
             \frac{2.995}{j}<P_j<\frac{2.999}{j},
                    \qquad M_j<3.                             \tag{1}
\]
The TF26 census gave \(M_{26}<2.090594\) and enclosed \(P_{26}\)
between \(265801708855961769/2^{61}\) and that quantity plus
\(1978665/2^{61}\). In particular \(.115273116<P_{26}<.115274\).

Write \(s=43\log2,\ t=j\log2\) with natural logarithms. The
per-class errors for \(\theta(x;8,a)\) about \(x/4\) used here
are \(2.072\sqrt x\) up to \(2^{43}\) on the relevant interval,
and \(x/(160\log x)\) from \(2^{43}\) onward.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.9](https://arxiv.org/pdf/1802.00085#page=8)
and [Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

By [partial summation with both endpoints](quadratic_line_external.md)
and two roots in each of two classes,
\[
 \left|M_j-M_{26}-\log(j/26)\right|\le
 \frac{12(2.072)}{8192\cdot26\log2}
 +\frac1{40}\left(\frac1s-\frac1t+
            \frac3{2s^2}+\frac1{2t^2}\right).
\]
The first term is below .000169. The second increases with \(t>1\)
and is below .000330 at \(j=64\). Also \(\log(64/26)<.901\).
The difference between \(-\log(P_j/P_{26})\) and \(M_j-M_{26}\)
is nonnegative and bounded by
\(\sum_{n>2^{26}}2/(n(n-2))<2/(2^{26}-2)\).
Thus \(jP_j/(26P_{26})\) lies between \(\exp(-.0005)\) and
\(\exp(.0005)\). Using \(1-x\le e^{-x}\) and
\(e^x\le1/(1-x)\) gives (1).

The progression theorems supply the numerical precision of (1).
The finite-period comparison below only needs bounds on \(P_j\)
and \(M_j\). The prime-density heuristic for the candidate labels
enters later.

## Finite starts and total supply

Use lower and upper Bonferroni orders **29 and 30**. Carrying the
TF45 orders 39 and 40 unchanged through TF64 would lose the
rounding estimate. For either one or two positions there are
at most four forbidden classes per active prime. Across every
intersection through order 30 the normalized rounding loss is
bounded by
\[
       \sum_{r=0}^{30}2^{66r-2040}<2^{-59}.                   \tag{2}
\]
Indeed even \(2^{64r}\) choices of primes times \(4^r\) classes
per choice fits this allowance. CRT gives exactly one progression
for each combination of local classes.

In a complete period the first omitted symmetric sum is at most
the corresponding power of the sum of local masses divided by
the factorial. For a single position use \(3^{30}/30!\) on the
lower side and \(3^{31}/31!\) on the upper side. For a pair use
\(6^{31}/31!\) on the upper side. Set
\[
      a=3^{30}/30!+2^{-59}<3\cdot10^{-18},\qquad
      b=6^{31}/31!+2^{-59},\qquad b+2a<1.62\cdot10^{-10}.
\]
The [complete-period two-root calculation](quadratic_line_radius_strip_singular_grid_shortscan.md)
gives second moment at most \(S^2P_j^2+S\). At each prime the
joint survival at displacement \(h\) has constant contribution
\(1-4/p\) and four ordered root-difference indicators with
weight \(1/p\), counting zero twice. Their nonnegative weights
sum to one. Multiplying across primes produces a mixture of
single residue indicators on \(h\), each having at most \(S/d+1\)
partners per position for modulus \(d\). The average reciprocal
modulus of the mixture is \(P_j^2\). This includes the diagonal.
Applying (2) yields
\[
   |\mathbb E X_j-SP_j|\le Sa,\qquad
   \operatorname{Var}X_j\le S+S^2(b+2a).                     \tag{3}
\]
In particular the variance is below 68 million for
\(S=2^{26}-1\) or \(2^{26}\), and below 94 million for
\(S=11\cdot2^{23}\).

The full top eighth has \(J=\lfloor2^{2045}/6\rfloor\) admissible
multipliers, since its first one is at offset three and
\(2^{2045}=2\bmod6\). This gives a deterministic count between
\(J(P_j-a)\) and \(J(P_j+a)\), using a longer interval than (2).
Through TF63 there are **more than \(2^{2038}\)** distinct
survivors. At TF64 there are **between \(.998\cdot2^{2038}\)
and \(2^{2038}\)**. The TF45 lower bound of \(2^{2038}\)
therefore needs adjustment at the last depth. A surviving label
still requires a primality proof.

## Two different prefix requirements

**Direct testing.** Adopt the [same conditional
model](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
of independent survivor trials with rate \(q_j=C/(P_j\log N)\),
\(3.6999<C<3.7003\) and \(2^{H-1}<N<2^H\). The singular constant
already includes the local factors. Charging the sieve once gives
the following bracket on the modeled count \(m_j\) for half odds,
\[
       \frac{129100000}j < m_j
                  \le \left\lceil\frac{129400000}j\right\rceil .
\]
Use \(q\le-\log(1-q)\le q/(1-q)\) and
\[
 \frac{2.995(H-1)(.69314)^2}{3.7003}>129100064,\qquad
 \frac{2.999H(.69315)^2}{3.6999}<129400000 .
\]
This part presumes the heuristic rate on the screened prefix.
The following probability statements concern the number of
available positions on the actual finite start law.

For either original scan length the mean exceeds the upper target
by more than 1,118,600 at every depth. By (3) the chance of a
shortfall at a specified depth is below **.000055**. Even using
the same raw interval for all depths, the TF64 mean exceeds
3,140,485 and the largest target is 2,588,000 at TF50. All
shallower survivor sets contain the TF64 set. Thus the chance
that **any** depth in the range lacks its prefix is below
\(68000000/552480^2<.000224\), without a union over depths.

Smaller strike bitmaps also work at a .001 shortfall budget.
For one prespecified depth use \(S=46\cdot2^{20}\), or 5.75 MiB.
The mean exceeds the corresponding trial cap by more than
235,340, so the risk is below \(49000000/235340^2<.00089\).
For simultaneous supply use \(S=58\cdot2^{20}\), or 7.25 MiB.
The TF64 mean then exceeds the TF50 trial cap by over 258,060,
giving a bound of \(62000000/258060^2<.00094\). Both variance
numerators follow from (3).

**Four million screened entries.** On the \(2^{26}\)-position
scan the TF50 mean exceeds 4,019,820. The one-sided variance
bound gives shortfall probability below
\(68000000/(68000000+19820^2)<.148\). At TF51 the mean is below
3,946,265, so the probability of *reaching* four million is
below \(68000000/53735^2<.024\), also at every deeper level.
At TF64 the mean is below 3,144,680 and this probability falls
below .000094.

For the four-million-entry reader one can instead take
\(S=11\cdot2^{23}\), an 11 MiB strike bitmap. The TF64 mean
then exceeds 4,318,167. A shortfall at any depth in the range
has probability below \(94000000/318160^2<.00093\).
The output list and tag arithmetic are separate costs. Extra
raw positions also cost generation, strikes and memory.

## Active prime counts for pricing

Let \(\pi_*(B)\) count active primes and \(t=\log B\). The same
theta estimates give the finite approximation
\[
 \left|\frac{\pi_*(B)}{B/(2t)}
          -\left(1+\frac1t+\frac2{t^2}+\frac6{t^3}\right)\right|
       <.00081 .                                             \tag{4}
\]
In particular the multiplier of \(B/(2t)\) lies between 1.022
and 1.032 over TF50 through TF64.

For details, write \(\theta_*(x)\) for the sum of logs of active
primes. On \([\sqrt B,B]\) its relative error about \(x/2\)
is below .0015, since \(8.288/\sqrt{2^{25}}<.0015\) through
the small-range estimate and \(1/(40\log x)<.0015\) on the
large range. At \(B\) the error is below \(1/(40t)<.000722\).
In the identity
\[
 \pi_*(B)=\theta_*(B)/t+
             \int_2^B\frac{\theta_*(x)}{x\log^2 x}\,dx
\]
the initial integral through \(\sqrt B\) costs at most \(\sqrt B\)
by the same identity there. For \(I_r=\int_{\sqrt B}^B dx/\log^r x\),
differentiating \(x/\log^r x\) gives
\(I_r\le B/(t^r(1-2r/t))\) for \(2r<t\). The relative error
on replacing the remaining integral by \(I_2/2\) is therefore
at most \(.0015/(t-4)<.000049\), in units of \(B/(2t)\).
Three integrations give
\[
 I_2=\left[x\left(\log^{-2}x+2\log^{-3}x+
                             6\log^{-4}x\right)\right]_{\sqrt B}^B
                                       +24 I_5 .
\]
The last term costs at most \(24/(t^4(1-10/t))<.000024\)
in the normalized count. The lower endpoint and the initial
integral together cost less than .000003. Summing proves (4).

These bounds price the number of moduli for a complete scan.
They provide no measured 50- to 64-bit root throughput or
training effect. No production sieve or primality tests were run.
