# Integer aliases of the two truncated unary factors

## Protocol · 2026-12-19

On the [681-grid wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
count every positive odd solution of
\(cu^2+c'v^2=N+k{R'}^2\) in the two individual
factor truncations for \((c,c')=(1,6),(4,3)\).
Keep all centered positions with either sign.
Treat holes at three separately and allow their
deletion before multiplication. Separate the
[exact high quotient](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md)
from all nonzero shifts. For the
[affine filters](quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover.md)
also require \(3\cdot2^{2h+1}\mid k\), \(0\le h\le13\).
Seek a rigorous one-sided bound on the mean, using
Dirichlet GRH and exact finite inequalities.
Compare to \(2^{20}\) matches per candidate per
alias as an engineering reference. Charge all
integer pairs before cancellation, including
common divisors and all rank gaps.

Try a short divisor prefix of the product of both
norms, a two-root upper sieve on the remainder
and an exponential weight for prefixes reaching
the cutoff. Check exponents \(.545\) through
\(.570\) at steps of .001 and the corresponding
sieve level. Optimize valid inequalities only.
Keep a conservative finite upper if the reference
is missed. Verify the arithmetic with upward
rounding and bound all omitted tails. Check the
finite progression and wheel factors, the
allowance for shared primes and the exponent
margin for interval errors.

On the three existing miniature laws
\((M,k_0,d,s)=(5,6,3,2),(7,6,3,2),(5,7,4,3)\)
compare low-residue enumeration with a separate
sum over signed shifts and full ideal counts.
Check every filtered count through \(h=s-1\),
including both individual truncations and all
nonzero admissible shifts. Look for changes when
removing either the selector at three or the upper
truncations. Test direct interval lengths against
the production summation formula on short powers
of two. Check the weighted prefix inequality on
small factored pairs, insisting on examples where
a partial inert valuation matters. Reject an exact
identity or a one-sided bound on its first failure.
Use only small low-priority local arithmetic.

## Result and normalization

Use \(K=166490646,\ d=111490646,\ D=2^d,\ q=2^{14}\),
\(B=2,\ H=q^2,\ R'=T'/q,\ X={T'}^2,\ U=2X\).
Let \(M,\delta\) and \(T'\) be as in the
[wheel count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md).
There are \(\delta X/(4DqB)\) equiprobable grids.
Write \(n=2y^2-x^2\) at a signed real position,
\(m=n+k{R'}^2\). For each of the two forms count
**integer pairs** with positive odd \(u,v\) satisfying
\[
             cu^2+c'v^2=m,\qquad cu^2<X,\quad c'v^2<X.
\]
These are exactly the two individual truncations.
Indeed \(cu^2<X+c\) and \(cu^2=c\bmod8\) with
\(c<8\) give \(cu^2<X\), and likewise for \(c'\).
The low match fixes \(m=n\bmod{R'}^2\). In the
affine version the modulus gains \(3\cdot2^{2h+1}\)
because the exponent difference is divided by
three and the low modulus gains \(2h+1\) bits.

Put
\[
    w_k=\frac1H\left(\min(H,2H-k)-\max(H/8,-k)\right)_+ .
\]
This is the length divided by \(X\) of the possible
\(n\)-interval after imposing \(X/8\le n<X\) and
\(0<m<2X\). The two separate caps can only reduce
the upper bound below. For each nonzero \(k\),
**under Dirichlet GRH**, the expected count on one
grid at the active positions \(3\nmid x\) is at most
\[
 \boxed{16480158344\, w_k\, [k\ne1\bmod3]} .                    \tag{1}
\]
If retaining the holes, add at most
\(16480158344\,w_k [k\ne0\bmod3]\).
These two upper bounds include all real boundaries
and both signs. In particular neither a factor of
two for the signs nor a count of rows is to be
applied again. The estimates sum without an
independence assumption.

The mean number of active positions per draw is
at least \(2021433/128\), by the same 256 uniform
[slices](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md)
as in the wheel calculation. In units of \(R'\),
put \(l=4096+24(256r+z)\) and \(u=l+24\) on
row \(r\), slice \(z\). On each sign use the lower
outer radius \(\lfloor\sqrt{\min(l^2,2l^2-H/8)}\rfloor\)
and upper inner radius \(1+\lfloor\sqrt{(2u^2-H)_+}\rfloor\).
Subtract the latter and one more from the former,
truncate at zero to give \(c_0\) guaranteed positions,
and retain at least \(\lfloor2c_0/3\rfloor\).
This gives an average of **less than 1,043,547**
pairs per active slot per unit \(w_k\), pooling
all slots over the grid population. It is a bound
on a ratio of totals, not a conditional bound at
any fixed address.

## From signed positions to two ideal counts

Let \(\chi_2=(8/\cdot)\), and use \(\chi=(-24/\cdot)\)
for \((1,6)\) or \((-3/\cdot)\) for \((4,3)\).
Put \(a_\eta(t)=\sum_{b\mid t}\eta(b)\), the
number of integral ideals of norm \(t\) in the
quadratic field. At a split prime power \(p^e\)
this is \(e+1\), at an inert prime power it is
one for even \(e\) and zero otherwise, and at
a ramified prime power it is one.

The real multiplicity is at most \(a_{\chi_2}(n)/2\).
The centered domain \(|x|<y\) is a fundamental
domain for positive norm-one units on norm \(-n\).
Conjugate ideals with representatives \((x,y)\)
and \((-x,y)\) contribute at most one sign with
\(x=1\bmod4\). The odd norm \(n=7\bmod8\)
is nonsquare, so there is no fixed ideal in
this pairing. Each position determines its own
start, row and signed index. This argument
includes positions with \(3\mid x\).

For the imaginary count all positive odd pairs
give at most \(a_\chi(m)/2\). In the field of
discriminant \(-24\), a pair gives four distinct
generators under the two coordinate signs, and
each principal ideal has two generators. For
discriminant \(-3\) the four elements
\(\pm2u\pm v\sqrt{-3}\) are one modulo two.
Among the six generators of an ideal coprime to
two exactly two are one modulo two, by reduction
of the units in the field of four elements. This
argument also applies at \(3\mid m\). Those powers
of three cost one in the imaginary ideal count.
Both forms miss the residue two modulo three.

Thus at active positions sum the product
\(a_{\chi_2}(n)a_\chi(m)/4\) on
\[
 n=D-1\bmod 2D,\qquad n=1\bmod3,\qquad (n,M)=1 .
\]
At a hole change the middle residue to two.
Since \({R'}^2=1\bmod3\), this explains both
exclusions in (1). For all nonempty overlaps
\(|k|<2H\). In particular the two norms are
simultaneously units at every wheel prime.

## A uniform bound on the progression

For either residue at three, let
\(\mathcal L=w_k X\,\varphi(M)/(6DM)\).
The bound used for the sum **before** the
factor \(1/4\) is
\[
       \sum_n a_{\chi_2}(n)a_\chi(m)
           \le C\,\mathcal L,\qquad C<2874432.887 .             \tag{2}
\]
It applies when \(k\ne0,\ w_k>0\). Here
\(w_k\ge1/H\), so the absolute interval errors
below may be absorbed uniformly. Dividing by the
grid count yields \(CqB\,\varphi(M)/(6M\delta)\)
times \(w_k\). The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryalias.py)
uses the unrounded upper on \(C\) and the upward
rounded wheel quotient
\(\varphi(M)/(M\delta)<1.049809558355\).

### A prefix and two-root sieve

Set \(\alpha=.563,\ \beta=.0505,\ Q=U^\alpha,\ Y=U^\beta\)
and \(j_0=3\). Ignore powers of two and three
in \(nm\), and sort the remaining prime factors
with their multiplicities, taking copies from
\(n\) first at a tie. Primes in this list exceed
1,024. Skip products with zero ideal count.
If the entire prefix through \(U^{1/j_0}\) fits
in \(Q\), take that prefix \(rs\) with \(r\mid n\)
and \(s\mid m\). The remaining factors contribute
at most \(2^{2j_0}\), since \(nm<U^2\).

Otherwise take the longest prefix \(rs\le Q\).
Its next prime \(p\) determines \(j\ge j_0\) by
\[
  U^{1/(j+1)}<p\le Z=U^{1/j},\qquad rs>Q/p .
\]
Every prefix prime is at most \(Z\). The remaining
product with two and three removed is less than
\(U^{2-\alpha}p\), with all factors at least \(p\).
Its number of factors with multiplicity is at most
\(b_j=\lceil(2-\alpha)(j+1)\rceil\). Hence the
remaining ideal multiplier is at most \(2^{b_j}\)
by submultiplicativity at split primes.

For a partly taken inert prime power of odd prefix
valuation, replace its zero prefix multiplier by
one. This can occur in at most one variable, at
the next prime \(p\) only. At least one of the
remaining factors then has inert type in that
variable and contributes no factor two, so the
exception uses \(2^{b_j-1}\). Primes dividing
\(k\) can instead use the unrestricted divisor
multipliers on the prefix with the full \(2^{b_j}\).
The other prefix terms use \(a_{\chi_2}(r)a_\chi(s)\).
For each band insert the upper weight
\[
    \exp[-t(\alpha j-1)](rs)^\theta,\qquad
       \theta=t/\log Z,\quad 0\le t\le2.8,
\]
which exceeds or equals one by the lower bound on \(rs\).

For the first case take \(Z=U^{1/j_0}\),
\(\theta=0\), \(W=\min(Y,Z)\). For bands through
\(j=1024\) take \(W=\min(Y,U^{1/(j+1)})\).
Fix \(r,s\) and each allowed class modulo \(6DM\).
The two divisibilities cost a density at most
\(1/[r,s]\) by CRT. At any prime \(p'\le W\)
outside \(6Mkrs\) the remainder must avoid
two distinct residue classes, since \(p'\nmid kR'\).
The upper sieve gives the main bound
\[
      \frac{\mathcal L}{[r,s]\,G(Y)},\qquad
      G(Y)=\sum_{l\le Y}\prod_{p'\mid l}\frac{2}{p'-2},
\]
with the sum over squarefree products of these
sieve primes. Indeed, majorize survival by
\((\sum_{l\mid nm}\lambda_l)^2\) for \(\lambda_1=1\)
on this support. With \(g(l)=2^{\omega(l)}/l\)
and \(h(l)=\prod_{p'\mid l}2/(p'-2)\), take
\[
   \lambda_l=\frac{\mu(l)h(l)}{g(l)G(Y)}
        \sum_{\substack{a\le Y/l\\(a,l)=1}}h(a).
\]
The sum has the same support restriction. Its
product with \(h(l)/g(l)=\sum_{b\mid l}h(b)\)
is at most \(G(Y)\), so \(|\lambda_l|\le1\).
Expanding the main term with
\(g([l,l'])=g(l)g(l')\sum_{a\mid(l,l')}1/h(a)\)
and applying Möbius inversion gives \(1/G(Y)\).
Each interval error costs at most \(2^{\omega([l,l'])}\)
per initial CRT class. Thus the error per prefix
is at most \(M Y^2(1+\log Y)^2\).

A lower bound with elementary constants is
\[
       G(Y)\ge \tfrac12\log^2W
                \prod_{p'\mid6Mkrs}(1-1/p')^2 .                 \tag{3}
\]
In \(\sum_{ab\le W}1/(ab)\ge\tfrac12\log^2W\)
first strip the excluded primes, bounding the
cost by the inverse product in (3). Compress
each remaining positive prime exponent to one.
The weight of its possible lifts is at most
\((1-1/p')^{-2}-1\le2/(p'-2)\), which proves (3).

For the interval errors use the original prefix
bound before inserting the exponential weight.
The sum of unrestricted divisor multipliers over
\(rs\le Q\) is at most \(Q(1+\log Q)^3\).
All cases through 1,024 cost in errors together
at most \(2^{1600}M QY^2(1+\log Q)^3(1+\log Y)^2\).
Here \(\alpha+2\beta=.664\), \(\log_2 M<47693\),
\(2K-2<\log_2 X<2K\) and \(\varphi(M)/M\ge1/M\).
Even with \(w_k=1/H\) the error is below
\(2^{-256}\mathcal L\).

### Euler factors and explicit constants

For the first case and \(j\le1024\), extend the
nonnegative prefix sum to all supported exponents.
Factor out \(\prod_{p\le Z}(1-1/p)^{-2}\)
from the inverse in (3) together with the
prefix sum. This product is at most
\((1.79\log Z)^2\) by the
[Rosser–Schoenfeld product bounds](https://doi.org/10.1215/ijm/1255631807).
Every prime of \(6Mk\) is below \(Z\).
At \(p\mid6M\) the remaining local factor is
one. At \(p\mid k\) outside \(6M\) it is bounded by
\[
  \sum_{l\ge0}(l+1)^3 p^{-l(1-2\theta)}
       =\frac{1+4v+v^2}{(1-v)^4},
       \qquad v=p^{-1+2\theta}.
\]
Indeed at \(l=\max(i,i')\) the sum of
\((i+1)(i'+1)\) is \((l+1)^3\). At most two
such primes occur as \(1025^3>2H\).
Since \(\theta<.000013\), \(v<1/1024\) and
their combined log cost is below .017.

At any other prime \(p\le Z\) the two prefix
exponents cannot both be positive. The local
factor, before the possible single inert exception,
is exactly
\[
      (1-1/p)^2+
       \sum_{e\ge1}\frac{a_{\chi_2}(p^e)+a_\chi(p^e)}
                                {p^{e(1-\theta)}} .
\]
Writing \(b(p)=\chi_2(p)+\chi(p)\), its logarithm
is bounded above by
\[
       \frac{b(p)}p+(2+b(p))\frac{p^\theta-1}p
                        +\frac8{p^{1.999}} .
\]
For the last term sum \(2(e+1)p^{-e(1-\theta)}\)
from \(e=2\) and add \(p^{-2}\). The total of
the last terms over \(p>1024\) is below .009.

Here are explicit bounds for the other two sums.
Under Dirichlet GRH the [progression estimate](quadratic_line_radius_strip_grh.md)
at modulus 24 bounds each unit-class prime-count
error at \(z\ge A=65536\) by \(\sqrt z\,B(z)\), where
\[
 B(z)=\frac{\log z}{8\pi}+\frac1{4\pi}+
          \frac6{\log z}+
          \left(\frac1{2\pi}+\frac3{\log z}\right)\log24
       \le 2.45+.04\log(z/A)\le .25\log z .
\]
Over the eight classes \(b\) has sum zero and
absolute sum eight. For \(1024<p\le A\) outside
the wheel, \(\chi_2(p)=-1\), so \(b(p)\le0\).
By partial summation beyond \(A\) the total of
\(b(p)/p\), allowing for the two excluded primes
of \(k\), is below
\[
   8\left(\frac{3\cdot2.45+.16}{\sqrt A}
                 +\frac{B(Z)}{\sqrt Z}\right)+\frac4{1024}<.24 .
\]

For the tilt use all primes above three since
the weights \(2+b(p)\) are nonnegative. Put
\(I(t)=\int_0^1(e^{tv}-1)\,dv/v\).
The sum of \((2+b(p))(p^\theta-1)/p\) is at
most \(2I(t)+.004\). Indeed up to \(A\) it is at
most \(8\theta A^\theta\log A<.0012\), using
\(\sum_{p\le z}\log p/p\le2\log z\) from
\(\sum_p\lfloor z/p\rfloor\log p\le\log(\lfloor z\rfloor!)\).
Above \(A\) partial summation with
\(f(z)=(z^\theta-1)/z\) gives main term at most
\(2\int_1^Z f(z)\,dz/\log z=2I(t)\).
Use \(f(z)\le\theta z^{\theta-1}\log z\) and
\(|f'(z)|\le\theta(1+\log z)z^{\theta-2}\).
The total class weight is 16. The error is below
\[
   4\theta\left(6+\int_0^\infty(u^2+u)e^{-.499u}\,du\right)
            <.0015,
\]
where each endpoint costs at most
\(\sup_{z\ge1}(\log z)^2z^{-.499}<3\) inside
the parentheses.

The exceptional terminal prime in a band is
larger than \(Z_-=U^{1/(j+1)}>2^{300000}\).
The extra prefix weight relative to the base
product, including the halved remainder, is at
most
\[
   \frac{e^t}{2}\sum_{Z_-<p\le Z}
      \frac{(2-b(p))/2}{p(1-p^{-2+2\theta})(1-1/p)^2}
           \le \frac{e^t}{2j}+.001 .
\]
Indeed \((2-b(p))/2\) counts the inert types.
The odd exponents form a geometric series, and
the base local factor is at least \((1-1/p)^2\).
For the sum with denominator \(p\) the same
partial summation at 24 gives main term
\(\log((j+1)/j)\le1/j\). Both its endpoint
and integral errors are below \(2^{-100}\)
using \(B(z)\le.25\log z\) at \(Z_-\) and above.
The other denominator corrections are smaller
still. The first case has no terminal exception.

### Finite sum and far tail

As \(2\cdot1.79^2 e^{.32}<9\), the first case
costs at most \(9\cdot2^{2j_0}/\min(1,\beta j_0)^2\)
in units of \(\mathcal L\). The band contributions
through 1,024 are bounded in the same units by
\[
   \frac{9\cdot2^{b_j}
           \exp(2I(t)-t(\alpha j-1))}
        {\min(\beta j,j/(j+1))^2}
             \left(1.001+\frac{e^t}{2j}\right).                 \tag{4}
\]
For \(65\le j\le1024\) use \(t=2.8\).
Then \(I(2.8)<8\) by its Taylor series and
\(2.8\alpha-(2-\alpha)\log2>.50\), so (4)
is at most \(e^{24-.50j}\).

For \(j>1024\) omit the sieve altogether. Since
\(rs\le Q\), even the shortest nonempty overlap
has at least one full period of \(6DM[r,s]\).
Thus the interval bound is \(2\mathcal L/[r,s]\).
In every nonempty band \(Z\ge1025\), so take
\(t=2.8\) and \(\theta<.405\). Without the
sieve factor, the ordinary local factor now has
constant term one. Its first-order log cost summed
over primes is at most
\[
     4\sum_{p\le Z}\frac1p+
        4(e^{2.8}-1)\sum_{p\le Z}\frac{\log p}{p\log Z}
        <84+124 .
\]
For the first inequality use the chord bound
for the exponential. For the second use
\(\sum_{p\le Z}1/p\le\log(1.82\log Z)<21\)
by the same product bounds and the factorial
estimate above. Higher powers cost less than
\(\sum_{l>1024}7l^{-1.19}<11\) in the logarithm.
For each of at most two primes dividing \(k\)
outside \(6M\) the local series with
\(v<1024^{-.19}\) is below eight. At all other
primes the single inert correction adds a factor
at most \(1+2e^{2.8}\cdot21/(1-1024^{-1.19})<800\).
Including the interval factor, \(2^{b_j}\) and
the exponential weight, each such band costs
less than \(e^{240-.50j}\). The two geometric
tails and all interval errors together cost less
than one in units of \(\mathcal L\).

The [code](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryalias.py)
adds this one to the first case and (4) through
\(j=64\). Float bisection merely selects a tilt
in \([0,2.8]\) rounded to a hundredth. Decimal
arithmetic rounds the upper evaluation toward
positive infinity, advancing each correctly
rounded exponential by one representable unit.
The first 48 terms of \(I(t)=\sum_{l\ge1}t^l/(l\,l!)\)
plus twice the next bound the full series.
The selected parameters give
\(C\le2874432.886069\) and a grid coefficient
below \(16480158344\), proving (1).

## Filter prices and replay

On active positions sum (1) over nonzero shifts,
unfiltered or with \(6\cdot4^h\mid k\).
The positive shifts have full overlap \(7/8\)
through \(H\), followed by \(15/8-k/H\) while
positive. Negative shifts have \(7/8\) through
absolute value \(H/8\), followed by \(1-|k|/H\).
The following are conservative ceilings on the
expected **off-target** count over 681 grids,
each valid for either form alone.

| Filter \(h\) | Mean upper | Cap with at most .001 loss |
|---|---:|---:|
| All active, no filter | \(3.515\cdot10^{21}\) | \(3.515\cdot10^{24}\) |
| 0 | \(8.787\cdot10^{20}\) | \(8.787\cdot10^{23}\) |
| 6 | \(2.146\cdot10^{17}\) | \(2.146\cdot10^{20}\) |
| 8 | \(1.340\cdot10^{16}\) | \(1.340\cdot10^{19}\) |
| 10 | \(8.282\cdot10^{14}\) | \(8.282\cdot10^{17}\) |
| 11 | \(1.996\cdot10^{14}\) | \(1.996\cdot10^{17}\) |
| 12 | \(4.209\cdot10^{13}\) | \(4.209\cdot10^{16}\) |
| 13 | \(4.209\cdot10^{12}\) | \(4.209\cdot10^{15}\) |

The unfiltered holes cost another upper of
\(3.515\cdot10^{21}\) if evaluated. At \(h=13\)
only \(k=3H/2\) remains, with overlap \(3/8\).
The caps use Markov's inequality, so include an
additional loss in any acquisition plan that
enforces one. Add the [zero-shift mean](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md)
before budgeting all pairs. At the last displayed
cap, the full 15,612,801–17,612,443 acquisition
seconds give only 3.71–4.18 ns per admitted
alias if the cap is reached. This conditional
price gives no lower bound on actual work.
The search for the occupied pairs, setup,
validation, retries and exact hits still consume
that same allowance. No production gain is credited.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryalias.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryalias.py)
matched 29,832 low-bucket and signed-shift counts
over 10,051 positions, including 5,022 negative
addresses and 3,347 holes in the initial population.
The two forms together gave 165,715 off-target
pairs at the holes before filtering. Ignoring the
caps would add 188,822 pairs at active positions.
Every exact miniature imaginary count was bounded
by the ideal sum, including at multiples of three.
The 95 overlap sums and 2,541 prefix checks passed.
There were 374 partial inert valuations requiring
the exception. One low-priority run used **.65
M4 CPU seconds**, .66 wall and 35,864,576 bytes
peak RSS. No target-scale powers, accelerator or
trained labels were used.

## Follow-up protocol · remove the last alias

At \(h=13\) try omitting one rectangle of the
factor product before the low lookup. Predict
that retaining only pairs with at least one
summand below \(X/2\) eliminates every nonzero
filtered shift. Test \(h=s-1\) on all three
miniature laws with both forms, over every
integer \(n=7\bmod24\) in the real norm interval
and then at the actual signed active positions.
Compare the unwrapped exact count to a single
residue lookup in the two retained rectangles.
Try restoring the omitted rectangle and dropping
each retained one separately. Require a failure
for all three controls, reject the proposal on
one discrepancy. Time the follow-up separately.

### Two rectangles, no off-target pair

At \(h=13\) the filtered norm modulus equals
\(6\cdot4^{13}{R'}^2=3X/2\). Split each input
by **its own summand** \(cu^2\) or \(c'v^2\)
below or above \(X/2\). With low and high parts
denoted by subscripts, retain
\[
                       U_{\rm low} V
                    + U_{\rm high} V_{\rm low}.
\]
The discarded high-high rectangle has sum at
least \(X\) and contains no exact match. Every
retained pair has sum strictly between zero
and \(3X/2\). Every requested norm is in the
same interval, so the residue test now implies
equality even before parity. In the divided
exponent of the [affine lookup](quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover.md)
the high period is **one**. All eligible \(n\)
are \(1\bmod3\), so terms with \(3\mid u\) can
also be dropped before the two multiplications.
No extra rank tag or per-position choice of
rectangle is needed. The last line of the table
therefore becomes zero for this version. The
cost is finding the contributing pairs in two
common products or their disjoint union.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryalias import rectangles; rectangles()'
~~~

The two-rectangle check passed 51,966 form and
norm combinations and all 13,408 active position
and form combinations. Restoring the high-high
rectangle changed 1,609 and 407 counts respectively.
Dropping the first retained product changed 26,905
and 7,571 counts, and dropping the second changed
9,392 and 2,414. This follow-up used .16 M4 CPU
seconds, .18 wall and 26,951,680 bytes peak RSS.
The two runs together used **.81 M4 CPU seconds**.
