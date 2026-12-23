# A fixed trace-four progression with up to eight controlled moments

## Proposal · 2026-12-19

Keep the trace-four class, small-prime cutoff and odd-count
decoder of the [square-shift proposal](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryproofshift.md).
Replace the varying square by a multiple of the full wheel.
This admits one deterministic center and an arithmetic
progression estimate under Dirichlet GRH for every bin.
The tradeoff is the longer random coefficients and a large
odd factor in every shift. The question for acquisition is
whether a geometric mask or a low-degree polynomial mask
can be applied cheaply to the actual binary series.

The affine case reuses the idea in the December 18
[four unwrapped progressions](quadratic_line_radius_strip_stride.md)
study. That study used a power of three, a larger wheel,
a different parity series and a constrained starting
interval. Here the proof class is dyadic, each random
coefficient uses an exact power-of-two range, and
the same deterministic center serves all the requests.
The higher moments use the integer Vandermonde bins of
the square-shift proposal and the [even truncation
bound](quadratic_line_bch.md). No prime-tuple law or
independence of nearby prime flags is assumed.

## Center, candidates and random rows

Set
\[
\begin{gathered}
 K=166490646,\quad d=111490646,\quad D=2^d,\quad X=2^{2K},\\
 B=2^{23},\quad M=\prod_{5\le p\le B}p,\quad L=6DM,\qquad
 Q=L/\varphi(L)=\prod_{p\le B}(1-1/p)^{-1},\\
 U=2^{166500000},\qquad V=U/2^{1300}.
\end{gathered}
\]
The products run over primes. The [wheel
bound](quadratic_line_radius_strip_short_center.md)
gives \(M<2^{12349271}\), hence \(L<2^{123839920}\).
The [finite product check](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.py)
bounds \(28.39<Q<28.41\). It rounds the survival product
down at scale \(2^{96}\) after each prime, losing at
most one unit per multiplication since all factors
are below one.

Take the unique integer \(A\in[X/4-L,X/4)\) with
\[
               A=5D-1\bmod 6D,\qquad A=1\bmod M.
\]
The moduli are coprime. For \(0\le y<2^{164}U\), let
\(N(y)=A-Ly\). Since \(L(1+2^{164}U)<X/16\),
all candidates lie strictly between \(X/8\) and \(X/4\)
and exceed \(10^{99999999}\). Every one is a unit
modulo \(L\), congruent to \(7\bmod24\) and to
\(D-1\bmod 2D\). Here \(d\) is even, so \(D=1\bmod3\).

For \(k_0\in\{2,4,6,8\}\) use fresh independent
uniform integers \(b_0,\ldots,b_{k_0-1}\in[0,U)\)
in each row, with
\[
              y_i=\sum_{h=0}^{k_0-1} b_h i^h,
                       \qquad 0\le i<2^{23}.
\]
The constant term is \(b_0\) also at zero. The largest
power is below \(2^{161}\), so all rows fit the stated
range even for real coefficients in the same box.
Use the necessary prefix in each independent group
or split one row into consecutive groups. Retain
repeated values and all zero coefficients.

## A uniform bin estimate

Partition the entire \(y\)-range into half-open bins
of length \(V\). Take any integer \(1\le\Delta\le2^{644}\)
supported on primes below \(2^{23}\). Within any bin
and a residue \(y=r\bmod\Delta\), the \(H\) inputs
form a reduced progression of step \(m=L\Delta\).
Indeed \(\operatorname{rad}(m)=\operatorname{rad}(L)\),
so \(m/\varphi(m)=Q\). Also
\[
          H\ge V/\Delta-1\ge2^{166498056}-1 .
\]
Use an interval of length \(mH\) ending at the largest
input and open on the left. Its endpoints lie between
\(X/16\) and \(X\), even with the extra step.
Apply the [explicit cyclotomic GRH
estimate](quadratic_line_radius_strip_grh.md) at both
endpoints. In equation (39) the logarithms of both
endpoints and \(m\) are below \(2^{28}\), and the
endpoints exceed \(X/16\). Thus the combined count
error is below \(2^{90}\sqrt X\). The prime fraction
in this bin and class lies between
\[
       \frac{Q}{\log X}-\frac{2^{90}\sqrt X}{H}
       \quad\text{and}\quad
       \frac{Q}{\log(X/16)}+\frac{2^{90}\sqrt X}{H}.
\]
The error is below \(2^{-7300}\). In particular the
fraction lies strictly between \(1.2291\cdot10^{-7}\)
and \(1.2319\cdot10^{-7}\), using
\(.69314718<\log2<.69314719\).
These bounds hold simultaneously for every bin and
residue because the estimate is deterministic given GRH.

## Joint moments by subdivision

For \(1\le k\le k_0\) distinct indices \(i_1,\ldots,i_k\),
fix all \(b_h\) with \(h\ge k\). Write \(T\) for the
matrix \((i_j^h)_{j,h}\), \(0\le h<k\). The map of the
remaining coefficient box to the chosen coordinates
is affine with linear part \(T\), and
\[
       \Delta=|\det T|=\prod_{j<l}|i_l-i_j|
                    \le 2^{23\binom82}=2^{644}.
\]
All its prime factors are below \(2^{23}\). The
adjugate identity gives \(\Delta\mathbb Z^k\subseteq
T\mathbb Z^k\). The translated lattice therefore
consists of complete residue vectors modulo \(\Delta\).
In a full product bin of side \(V\), for each allowed
residue vector the coordinates vary independently
over their one-dimensional progressions. The fraction
with every coordinate prime is bounded by the \(k\)th
powers of the preceding endpoints. Summing over
residue vectors preserves those bounds. Coincident
outputs count in that product exactly as drawn.

By cofactors, \(\|T^{-1}\|_\infty\le8!\,2^{7\cdot161}
<2^{1143}\), where the norm is the maximum absolute
row sum. Two points in the same bin have inverse
images separated by at most \(2^{-157}U\) in maximum
norm. Every full bin meeting the image of the box
pulls back inside the box enlarged by \(2^{-156}U\)
on each face. Every integer coefficient point at
least \(2^{-156}U\) inside each face lies in a bin
wholly contained in the image. Counting integers
in the enlarged and shrunken boxes bounds the two
full-bin totals above and below by
\((1+2^{-140})U^k\) and \((1-2^{-140})U^k\),
respectively. In the upper count use all translated
lattice points of every touching bin. In the lower
count use only wholly contained bins.

Dividing by \(U^k\) proves, uniformly even after
conditioning on the higher coefficients,
\[
       a^k\le \Pr\bigl(N(y_{i_j})\text{ prime for all }j\bigr)
             \le b^k,\qquad
       a=1.229\cdot10^{-7},\quad b=1.232\cdot10^{-7}.       \tag{1}
\]
For just two positions \(i<j\) there is also a direct
proof. The fixed higher terms only translate the two
outputs by known integers. At each fixed
\(r=b_0+i b_1\), the feasible
slopes satisfy \(0\le b_1<U,\ 0\le r-i b_1<U\),
an integer interval. The second input runs through
one class of step \(L(j-i)\), with the same \(Q\).
Apply the absolute endpoint error on each such interval
and sum over the fewer than \((2^{23}+1)U\) possible
\(r\)'s for which the first input is prime. After
division by \(U^2\) the total error is below \(2^{-9000}\).
The interval lengths weight the first prime exactly by
its number of preimages, so its marginal follows by
fixing the slope and counting the \(U\) intercepts.

## False marks, distance and supply

Write \(\mathcal X(q)=q\prod_{m\ge1}(1-q^{24m})\).
The [ordinary mark](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
at each input is \([q^{N(y)}]\mathcal X(q)^7=
\tau(N(y))/2\bmod2\). Indeed Euler's pentagonal
identity and Jacobi's cube in characteristic two
give the positive \(4u^2+3v^2\) representation with
odd \(u,v\) and \(3\nmid u\), the last condition
automatic at these inputs. Every prime is marked.
A composite mark requires \(N(y)=p u^2\) for a prime
\(p\) and some \(u>1\), by the prime exponent formula
for the divisor count.

At any fixed slot condition on every coefficient
except \(b_0\). The \(U\) inputs form a unit
progression of step \(L\). For a possible cofactor
we need \((u,L)=1\), hence \(u>B\).
For \(u\le2^{1000000}\), \(p\) lies in one reduced
class modulo \(L\) in an interval of length \(LU/u^2\)
with lower endpoint above \(X/(16u^2)\). Applying the
same endpoint bound after dividing the endpoints
by \(u^2\) gives conditional probability at most
\[
       \frac{Q}{u^2\log(X/(16u^2))}
          +\frac{2^{90}\sqrt X}{uU}
       <\frac{1.3\cdot10^{-7}}{u^2}
          +\frac{2^{90}\sqrt X}{uU}.
\]
The errors sum to less than \(2^{-9000}\) by the
harmonic sum. For larger \(u\le\sqrt X\), counting
all multiples of \(u^2\) gives a combined upper
\(2^{-1000000}+\sqrt X/U\) by invertibility of \(L\).
Since \(\sum_{u>B}u^{-2}\le1/B\), the union over
at most \(2^{23}\) preassigned visits costs below
\(2\cdot10^{-7}\).

The [trace-four criterion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
uses \(c=(N+1)/D\) and requires distance
\(\|c\|_D>(c-1)/(D-1)\) from the nearest multiple
of \(D\). In the same conditional intercept sample,
\(c\) runs through the odd residues modulo \(D\)
in complete cycles. Its step is \(-6M\), of gcd
two with \(D\), and \(D/2\mid U\).
The forbidden distance is less than \(2X/D^2\), so
its probability is at most
\[
              \frac{4X/D^2+1}{D/2}<2^{-1490640}
\]
using \(2K-3d=-1490646\). The union costs below
\(2^{-1490600}\). On \(0\le y<U\) the same distance
bound together with (1) at index zero gives more
than \(2^{166499970}\) distinct proof-ready primes.
At each slot each known discovery excludes at most
one intercept, so \(w\) exclusions cost at most
\(2^{23}w/U\) over the schedule.

## Parity and acquisition

For \(n\) positions write \(W\) for the count of
prime visits with multiplicity. For each allowed
even \(k_0\), a lower bound on the odd probability is
\[
 f_n=\sum_{r=1}^{k_0}(-2)^{r-1}\binom nr
             \begin{cases}a^r,&r\text{ odd},\\
                            b^r,&r\text{ even}.\end{cases}       \tag{2}
\]
Indeed \(R_j(w)=\sum_{r=0}^j(-2)^r\binom wr-(-1)^w\)
has \(R_j(0)=0,\ R_0(w)\ge0\) and
\(R_j(w+1)-R_j(w)=-2R_{j-1}(w)\) for \(j\ge1\).
Induction gives \(R_j(w)\ge0\) for even \(j\) and
the opposite sign for odd \(j\). Apply the even
bound to \(W\) and use (1) term by term, summing
over subsets of indices.

Use independent groups of lengths \(2^{22},2^{21},\ldots\)
through the chosen cutoff. At the first odd reply,
query left halves until one marked slot remains.
This uses at most 23 answers including the initial
group replies. With total reader risk .002 and
.000002 for false marks, distance and other auxiliary
failures, a conditional discovery floor is
\[
          1-\prod_n(1-f_n)-.002002-2^{23}w/U .                \tag{3}
\]
Only the fresh row draws must be independent. Preassign
all groups before the first query for the union bounds.

Alternatively split **one** row into \(g\) consecutive
groups of lengths \(2^{22},\ldots,2^{23-g}\). For
each realization with a nonzero group-parity vector,
exactly half of its \(2^g\) subsets have odd combined
parity, by toggling one odd group. If the vector is zero,
none do. The lengths of these subsets, counting only
the included positions, are precisely
\(s\,2^{23-g}\) for \(0\le s<2^g\), each once.
Use (1) on arbitrary distinct indices of the whole row
and (2) on each subset. The resulting floor is
\[
     2^{1-g}\sum_{s=0}^{2^g-1} f_{s\,2^{23-g}}
                         -.002002-2^{23}w/U .                 \tag{4}
\]
The subsets enter the probability proof only. The
same decoder still uses at most 23 answers.

The [rational pricing routine](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.py)
evaluates (3) and (4) with mantissas 1.229 and 1.232,
zero center loss and the listed orders. Before known
exclusions the resulting bounds rounded down are

| Row choice | Degree | Groups | Discovery floor |
| --- | ---: | ---: | ---: |
| Independent | 1 | 5 | .5065429865 |
| Independent | 3 | 3 | .5134756374 |
| Single | 3 | 4 | .5095407460 |
| Single | 5 | 3 | .5119353781 |
| Single | 7 | 3 | .5136978549 |

Every requested interval \(I\) uses exactly
\[
              [q^A]\,\mathcal X(q)^7\sum_{i\in I}q^{Ly_i}
                                      \pmod2 .               \tag{5}
\]
For an affine row of length \(2^j\) beginning at \(i_0\)
the mask is
\(q^{Ly_{i_0}}\prod_{h=0}^{j-1}(1+q^{2^h L b_1})\).
This covers the zero slope as a finite polynomial.
Higher orders give degree \(3,5,7\) exponents,
respectively. Finite differences can generate the
shifts but still require paying for every consumed
address. Each fresh row uses exactly \(166500000 k_0\)
uniform random bits, versus \(110745073 k_0\) for
the square-shift rows before their center setup.
Charge the wheel product, CRT, shifts, all required
mask evaluations, validation, retries and decoding.
There is no training or learned ranking.

With 75 reserve days, two hours for setup and decoding
and the modeled 86.06894–109.21294 T4-days for the
deterministic proof and independent replay, the existing
allowance for acquisition, validation and retries is
15,612,801–17,612,443 T4 seconds. Both discovery floors
depend on obtaining (5) within that allowance and reader risk.
The time to do so is open. A decisive test would price
the complete geometric mask against the square-shift
mask on the same series, retaining both endpoints,
the full odd stride factor and exact zero-slope behavior.
The numerical floors use the companion pricing run.
This derivation required no additional arithmetic jobs.
