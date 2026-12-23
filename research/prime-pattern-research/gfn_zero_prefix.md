# Constant terms on a binary prefix stream

## Protocol · December 21, 2026

The [positive-prefix theorem](gfn_four_ratios.md#all-positive-powers-from-an-ordinary-binary-chain)
covered sums of powers when all selected exponents
are positive. Add exponent zero. Initial independent
checks already found a split of
\(1-t^2-t^4-t^8\) and a direct ratio coincidence
on exponents \(0,1,2,4,9\). Check both, then look for
every remaining product relation, including those
that no pairwise comparison can detect.

For one stream \(0,1,x_2,\ldots,x_n\), form all
subsets of at least three terms and all signs,
normalizing the first sign to plus and shifting the
first power to zero. Record the original subset.
Use every six-positive-exponent binary stream,
\(x_{i+1}=2x_i+b_i,\ b_i\in\{0,1\}\). Start with
(1,2,4,8,16,32) and (1,2,4,9,18,36) as exploratory
cases. Hold the other 30 streams for checking the
candidate classification. Deduplicate across
streams before factoring, but compute the ranks
and all relations per stream. Include every
positive-only row in its own stream. Use no
candidate labels or target hardware.

* Remove reciprocal factors by polynomial gcd.
  Over the rationals factor each distinct reduced
  numerator. Record the unordered pairs of reciprocal
  irreducible factors with odd multiplicity. These
  are the complete square obstructions for the
  normalized product of each polynomial and its
  reversal in characteristic zero. Check the rank
  by binary elimination. Retain an example of each
  new type of dependence, including any involving
  at least three nontrivial observations.
* Test a counting proof for supports after swapping
  one factor with its conjugate reversal. Reduce
  modulo a prime above two. Compare all odd
  autocorrelation lags against \(\binom l2-2d\)
  for l terms and d exact doublings. Challenge
  the claim that the swapped support must have
  l terms by testing the count with and without
  the parity restriction. Check observed splits
  directly and seek a more general proof.
* Investigate direct and inverse ratio equalities
  independently of the factor count. Require an
  exact explanation for every relation before
  granting full simultaneous independence to a
  reduced set. Distinguish a formal square identity
  from a prime-specific rejection and test whether
  the new coincidences also hold on composites.

### Frozen predictions after the two pilots

The two pilots respectively had 980 and 1,006
independent rows of 1,044 in rational polynomial
arithmetic. A triple relation occurred three times
in the first. An independent test of six sign
streams included the all-doubling pilot and additional
support patterns. Those checks helped select the
conjecture. Treat the other 30 streams as a finite
theorem check, with no statistical significance claim.

Predict every parity relation by the following rule.
Separate geometric sums. Split
\(1-t^2-t^4-t^8\) into one binomial and two trinomials
when t belongs to the chosen field and its exponent
is integral. Classify all remaining factors by their
normalized ratio and its inverse. Take the parity
incidence on these labels. No other irreducible
sharing is predicted. Use signed rational phases
for comparison with integer factorization, then
repeat the prediction after admitting fourth roots
of unity into the factor field. For each individual
stream require exactly the same dependence witnesses
with the same input order across all three calculations.
Check a version omitting the split to measure what
pairwise deduplication misses.

Use evaluation at 17 with exact rational or Gaussian
coefficients for these small polynomials. Require
the predicted ratio classes to respect all previously
found direct and inverse identities, checking the
binomial multipliers by exact polynomial multiplication.
Check the exceptional split and the effect of
omitting its binomial on the first 256 survivors of
the shift-one 20-bit pilot from the
[additive study](gfn_additive_prefix.md). Take
\(t=3^H\bmod N\) at the mixed endpoint and retain
zero symbols exactly. Compare prime and composite
outcomes on these previously labeled rows. This
tests whether the identities themselves can exclude
a composite or merely reproduce an earlier value.

## A factor theorem at exact doubling

Let \(K_0=\mathbb Q(\mu_A)\) with A a power of
two divisible by four. Take a polynomial f with
constant one and all other nonzero coefficients in
\(\mu_A\). Its positive exponents satisfy
\(e_{j+1}\ge2e_j\). Write \(f^*\) for conjugate
reversal normalized to constant one. Normalize all
irreducible factors at zero as well.

**Theorem.** With at least four terms f has exactly
one irreducible factor over \(K_0\) differing from its
star, occurring once, with just the exception
\[
 1-t^2-t^4-t^8=(1+t^2)(1-t^2-t^3)(1-t^2+t^3),
 \qquad t=uX^j,\quad u\in\mu_A,\quad j\ge1.
\]
In this exception the two trinomials each have one
such factor, in different reversal classes. For
three terms the earlier
[trinomial proof](gfn_additive_prefix.md#why-reversal-gives-a-complete-test-for-three-terms)
applies. A geometric sum is already a binomial
quotient. A sum of positive powers alone is covered
by subtracting its first exponent, which gives
strict doubling of all remaining exponents.

### How many terms survive a factor swap

Write l for the number of terms and d for the
number of exact doublings between adjacent positive
exponents. All positive-to-positive differences are
distinct. A difference ending at q is at least the
previous exponent, and all earlier such differences
are strictly smaller. A difference can equal an
exponent from zero only for a pair \(a,2a\).
Hence exactly d distances occur twice, all others
once. With coefficients reduced above two, the
number of positive lags with odd multiplicity is
\[
                 \binom l2-2d>\binom{l-2}2
                 \qquad (d\le l-2).
\]

As in the earlier proof, swap an irreducible factor
with its unnormalized conjugate reversal. The new
polynomial has integral coefficients since the old
ones are integral and both endpoints are units.
The absolute value on the circle is preserved at
every embedding, as are all the autocorrelations.
In the dyadic integral power basis each coefficient's
mean square over embeddings is the sum of squares
of its integer coordinates. This follows from the
orthogonality of distinct powers below \(A/2\).
The total is l. Reduction above two replaces the
basis elements by one, so the binary support size
k is at most l and has the same parity as l. Since
k points give at most \(\binom k2\) odd positive
lags, the strict inequality forces \(k=l\).
Thus every occupied coefficient is a root of unity
and the actual support has exactly l points.
Normalize by the new constant, which preserves
these properties. Call the result g.

### A forest from the large lags

Work for now over \(\mathbb F_2\), where all the
phases become one. Let q be the degree, \(p=q/2\)
and \(P^\vee=P(X^{-1})\). Suppress midpoint terms
when p is not integral. Write
\[
 f=H+\epsilon X^p+X^q,\qquad
 g=A_0+\epsilon' X^p+X^q B_0^\vee.
\]
In the proof below abbreviate \(A_0,B_0\) to A,B.
These letters now denote binary polynomials. All
three polynomials H,A,B have constant one and
degree strictly less than p. Write
\(H=1+\sum_{i=1}^m X^{h_i}\), with
\(h_1<\cdots<h_m=x\). Here \(m\ge1\).
By comparing lags of \(ff^\vee=gg^\vee\) above p,
**AB agrees with H at every exponent below p**.

Use the exponents of A and B as two sets of vertices,
including a separate zero on each side. For each
target \(0,h_1,\ldots,h_m\), choose one edge whose
endpoints sum to that label. A cycle would give
an alternating signed sum of distinct labels equal
to zero. The largest positive label strictly exceeds
the sum of all the smaller ones by weak doubling.
Thus the graph is a forest. It has \(m+1\) edges
and \(m+2+\epsilon-\epsilon'\) vertices by the term
count. In particular \(\epsilon'\le\epsilon\).

If the two midpoint flags agree this is a tree.
The same tree argument applies later after an
isolated vertex is removed. Root it at the zero
edge. Labels strictly increase along every path
outwards. A first descent would give a local
maximum with endpoints bounded by two distinct
smaller labels whose sum is too small. Thus the
new vertex \(v_i\) introduced at label \(h_i\)
lies between \(h_i/2\) and \(h_i\), since its
parent is at most \(h_{i-1}\) or zero. In fact
\(v_i>h_i/2\). Equality would require a parent at
\(h_{i-1}=h_i/2\). The two singleton contributions
at that exponent cancel. All other earlier pairs
are too small and any later vertex is larger, so
the required coefficient there would vanish.
In particular the \(v_i\) increase strictly.

Two consequences will be used. If \(v_m=x\), say
on side A, then
\[
               (A+X^x)B=H+X^x.
\]
Indeed any pair of earlier positive vertices sums
to at most \(x/2+x/4<x\), and coefficients below
x are prescribed. If \(v_m<x\), the singleton at
\(v_m>x/2\) must cancel with an earlier pair as
it lies above every earlier target. Hence
\(v_m\le3x/4\), with parent at least \(x/4\).
A larger vertex on the parent's side would require
the parent to be exactly \(x/4\), and the cancelling
pair summing to \(3x/4\) would require both \(x/4\)
and \(x/2\) on that same side. This is impossible.
The parent is therefore maximal on its side.
The degree of AB is x and \(AB=H\).

### Equal midpoint flags

First suppose \(\epsilon=\epsilon'=0\). When
\(AB=H\), subtracting the two autocorrelations
gives
\[
                 (AA^\vee+1)(BB^\vee+1)=0.
\]
Thus one side is constant. Otherwise use
\(A=C+X^x,\ CB=H+X^x,\ y=q-x>x\).
The binary difference is
\[
 (CC^\vee+1)(BB^\vee+1)+
 X^x C^\vee(1+B^\vee)+X^y(1+B^\vee)
\]
plus the reversals of the last two summands.
For nonconstant B the largest lag \(y-b\), b
the first positive exponent of B, is unique.
It exceeds \(x-b\) and also \(\deg(CB)\le x/2\).
So B must be constant in this case too.

For \(\epsilon=\epsilon'=1\) we have \(x\le p/2\).
The two largest vertices sum to at most \(3x/2<p\),
so \(AB=H\). The difference becomes
\[
 (AA^\vee+1)(BB^\vee+1)
 +X^{-p}(A+1)(B+1)+X^p(A^\vee+1)(B^\vee+1)=0.
\]
The first product has no lag above x. If both A and
B are nonconstant the shifted terms reach at least
\(p-x\ge x\). To avoid a strictly larger lag,
\(p=2x\) and \((A+1)(B+1)\) must be a single
monomial. This forces two binomials. Their positive
exponents cannot coincide by strict vertex ordering,
and their sum would be a target less than twice
the larger one. Thus again one side is constant.
In both cases g has the support of f or its reversal.

### A missing midpoint

It remains to consider \(\epsilon=1,\epsilon'=0\),
so \(q=2p,\ x\le p/2\). If \(\deg AB<p\), then
\(AB=H\) and the difference is
\[
 (AA^\vee+1)(BB^\vee+1)+1+
      X^{-p}(H+1)+X^p(H^\vee+1)=0.
\]
The lag \(p-h_1\) is at least x and cannot exceed x.
Hence \(p=2x,\ h_1=x\) and \(H=1+X^x\).
There are two interior points, one on each side
since a constant side could not give the correct
term count. Thus \(A=B=1+X^{x/2}\). This is the
exceptional case.

Suppose instead \(\deg AB\ge p\). At most one vertex
can be larger than \(p/2\), since any such vertex
is isolated and the forest has just two components.
If both degrees were \(p/2\), the two singleton
contributions there would cancel. Neither vertex
is needed to represent any target, even if \(x=p/2\),
since then another pair is required at x. Choosing
that pair would create two isolated vertices in
addition to the component at zero. Thus there is
a unique isolated \(z>p/2\). Remove it, leaving a
tree with the correct coefficients through x.
Its largest vertex must equal x, since otherwise
the tree product has degree x and the singleton z
cannot cancel below p. In particular there is an
earlier positive vertex, so \(m\ge2\).

If z and x are on the same side, the singleton z
must cancel a term from x plus an opposite vertex,
so \(z\le3x/2\). The opposite degree is at most
\(x/2\). The degree requirement forces
\(x=p/2,\ z=3x/2\) and the opposite degree \(x/2\).
The first opposite positive power must be \(x/2\)
as well, since its sum with x would otherwise
precede z without cancellation. The tree formula
then makes the side containing x just \(1+X^x\)
before restoring z. In units \(x/2\) the supports
of f and g would be \(\{0,1,2,4,8\}\) and
\(\{0,2,3,7,8\}\), whose distance-two parities differ.

Otherwise let \(A=C+X^z,\ B=D+X^x\). Then
\(CD=H+X^x\) and
\[
            X^x(C+1)+X^z B=0\pmod{X^p}.
\]
Thus \(z=x+a\) where a is the first positive
exponent of C. Since \(a+\deg D<x\le p-x\)
by the earlier vertex bounds, comparison through
degree below p gives \(C+1=X^aD\). Consequently
\[
 A=1+X^a B,\qquad H=B+X^aB^2+X^{a+2x}.
\]
In \(gg^\vee\) the two \(BB^\vee\) terms cancel.
Using the displayed H to remove the common outer
lags, the remaining positive-lag identity is
\[
 X^a B+X^{2p-a-2x}
       =(HH^\vee)_{>0}+X^p(H^\vee+1).
\]
Write \(r=h_1\). The prospective top lags on the
left are \(x+a\) and \(2p-a-2x\), the latter at
least the former since \(a\le x/2,\ p\ge2x\).
Equality would cancel the two while the right
reaches \(p-r\ge x+a\). Thus \(2p-a-2x=p-r\),
giving \(x+a=p-x+r\). If \(m=2\), after removing
the top lag the right reaches at most \(p-x<x+a\).
If \(m\ge3\), it reaches \(p-h_2>x+a\), since
\(r+h_2<x\). This finishes the contradiction.

### Restoring phases

On the recovered original support, lag q fixes the
leading coefficient and lags \(q-x\) fix every
positive interior phase with \(x<p\). If present,
the midpoint phase is then fixed at lag \(p-x\)
using any such x, subtracting all the already known
contributions. The reflected case follows by star.
For the exceptional support let \(Y=X^{p/4}\) and
write
\[
 f=1+aY^2+bY^4+cY^8,\qquad
 g=1+uY+vY^7+cY^8.
\]
Lags 2,4,1 and 6 in these units give
\(b=-a^2,\ c=-a^4,\ v=-c/u,\ u^2=-a\).
This is exactly the asserted exception with \(t=uY\).

For every other support a swapped non-self-star
factor must give \(f^*\) after normalization,
since it cannot leave f fixed. All the remaining
factors together must be self-star. Applying this
to each occurrence, the imbalance between reversed
irreducible factors is that of a single occurrence,
hence only one is possible. At least one occurs
since the support with four or more terms cannot
equal its reflection. The exceptional factorization
is exact. Its trinomials have distinct ratios up
to reversal by the three-term classification.
This proves the theorem.

## Complete reduction without factoring high-degree polynomials

Work in the [marked comparison model](gfn_additive_prefix.md#a-common-comparison-model).
Grant arbitrary compatible old symbols on nonzero
real elements and binomials. Monomial symbols
are already fixed. After removing a first monomial,
geometric sums and the displayed split, assign
each remaining polynomial the ratio \(f/f^*\) up
to inversion, recording the orientation. Use sparse
cross multiplication to compare ratios exactly.
For two l-term sums this uses at most \(2l^2\)
monomials before collection, independently of
the ambient degree. Each exponent still needs its
full bit length to be read and compared.

Two polynomials have the same unoriented ratio
precisely when they have the same non-self-star
factor pair. Each ratio cancels all the self-star
factors and leaves the unique factor divided by
its normalized reversal. The direction matters
for higher symbols. For example if the ratios
are equal, at \(\eta\) the quotient z of the two
values satisfies \(z/\bar z=\lambda\), a known
root in \(\mu_M\) from the leading coefficients
and degrees. Divide z by \(1+\lambda\) to make it
real, or by \(\mathrm i\) when \(\lambda=-1\).
For inverse ratios use the product of values in
place of the quotient. Thus the remaining symbol
is supplied by the granted data. Discarding the
normalizer outright could change the answer.

Conversely any nonempty product taking one
representative per pair gives an ordinary normalized
product of \(ff^*\) with an odd irreducible
multiplicity. The [cyclic square lift](gfn_additive_prefix.md#lifting-a-cyclic-square)
and Kummer argument therefore permit arbitrary
independent F-th symbols on all representatives
provided that, for their lengths \(l_i\), count n
and maximum degree \(M/2^\Delta\),
\[
            129+\log_2 n+8\sum_i\log_2 l_i<\Delta .
\]
The displayed maximum degree is an upper bound.
The split adds two trinomials, so charge both if
new. Even for four-term input observations the
two replacement lengths have product nine. For
lengths up to \(2^{29}\) this is below the original
length cap, and there are at most twice as many
representatives as input rows. At the final
checkpoint \(\Delta=4194316\), even with the
extra bit for count, **18,078** input observations
fit since \(130+\log_2(18078)+232(18078)<4194316\).
This now covers a whole binary prefix sequence
with the optional constant one.

Given the old data, the remaining freedom in the
joint replies is exactly the image, modulo F,
of the integer incidence matrix of the oriented
representatives. For quadratic signs this reduces
to binary incidence. A row with a single pair
contributes one bit. A split row contributes the
sum of two bits. Full binary row rank gives arbitrary
replies even modulo the power of two F, since an
odd minor is invertible there. This conclusion
uses the variable-base comparison primes. The
fixed input \(N=B^L+1,\ y=3\) can have other laws.

### Examples checked exactly

The prime-researcher pilots found the following
reductions among constant and shifted supports.
In each case the extra factor is a binomial or
a geometric sum, hence a binomial quotient.
These identities illustrate the algorithm without
requiring a precomputed table of support patterns.

\[
\begin{aligned}
 1+t-t^4-t^9&=(1-t^4)(1+t+t^2)(1-t^2+t^3),\\
 1+t+t^2-t^5&=(1+t^2)(1+t-t^3),\\
 1-t-t^5&=(1-t+t^2)(1-t^2-t^3),\\
 1-t-t^3+t^6&=(1-t+t^2-t^3)(1-t^2-t^3),\\
 1+t+t^2+t^4+t^8&=(1+t+t^2+t^3+t^4)(1-t^3+t^4),\\
 1+t-et^2+et^4&=(1+t)(1-et^2+et^3).
\end{aligned}
\]
The last line was checked at both signs of e.
In the fifth line keeping just the first correction
in a quotient series gives a wrong answer at degree
six. The exact product check recovers the coincidence.
Another family at two doubling pairs uses
\((1-V)(1+U+UV)=1+U-V-UV^2\).
It relates a three-term expression with constant
one to a shifted four-term observation.

## Finite tests and cost

The [replay](gfn_zero_prefix.py) uses polynomial
gcd and integral factorization for the reference.
The prediction only evaluates the reduced cases by
their ratios at 17 using integer pairs for Gaussian
coordinates. For the seven-term limit a nonzero
cross difference has real and imaginary coefficients
bounded by 14. Its lowest nonzero coordinate cannot
vanish at 17 by reduction modulo 17 after removing
the lowest power. Thus these comparisons are exact
at the small degrees used. This evaluation would
be expensive at physical degree. The proof uses
sparse formal equality there.

For rational factors admit \(u^2=-a\) only when
\(a=-1\). In the dyadic calculation also admit
\(u=\mathrm i\) when \(a=1\). Gaussian phases
suffice for these signed inputs. The complete
binary elimination witnesses agreed in the fixed
input order for all three calculations. The two
pilots and the other 30 streams share some rows.
Ranks below are added per stream, with 25,768
distinct normalized polynomials factored in total.

| Streams | Rows | Binary rank | One-row relations | Two-row | Three-row | Missed without split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,2,4,8,16,32 | 1,044 | 980 | 10 | 51 | 3 | 3 |
| 1,2,4,9,18,36 | 1,044 | 1,006 | 8 | 30 | 0 | 0 |
| Remaining 30 | 31,320 | 30,786 | 142 | 383 | 9 | 9 |

The last 30 streams included 21,480 rows with
constant terms and 9,840 positive-only rows.
Individual ranks ranged from 1,000 to 1,044.
In 3,788 rows the odd-lag count by itself allowed
one fewer term. Parity ruled this out in each case.
The two predictions split nine and eighteen rows
respectively on those streams. The extra Gaussian
pairs introduced no additional relations there.
An independent signed pilot on weakly doubling
supports through degree 32 with at least four
terms and at least one doubling found just four
rational splits among 14,592 rows. A separate
ratio pilot found 102 distinct-support pairs on
six streams. An independent proof audit checked
the forest, the isolated vertex and the phases.

### Literal check

On the earlier 256 shift-one survivors with
\(B=14u,\ N=B^{16}+1\), the 20-bit sieve again
ended at \(u=355783\) and the order witnesses
proved 19 primes. With
\(H=(7u)^{16}/\operatorname{rad}(7u)\), take
\(t=3^H\bmod N\). All 256 exceptional splits
agreed as residues and Jacobi symbols, with zero
vanishing symbols. The same identity held on all
237 composites. Omitting \(1+t^2\) made the sign
wrong on **12 of 19 primes and 118 of 237 composites**.
At inputs where any factor is a nonunit the exact
Jacobi product law still holds. This identity
alone rejects no candidate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_zero_prefix.py
~~~

Parent M4 pilot and final replay used 6.57 CPU /
6.65 wall seconds, peak RSS 102,367,232 bytes.
Independent signed factorization used 1.45 CPU /
1.51 wall seconds, peak RSS 29,425,664 bytes,
exceeding its one-second pilot target. The other
independent arithmetic used .07 CPU / .12 wall
seconds. The proof audit required no numerical
work. No GPU, cloud or physical verdict.

Credited campaign saving 0%, speedup 1.0000×.
Retain the [conditional full costs](gfn_order_remainders.md)
including the 79-bit screen, proof, incident
recovery, independent replay and audit. The
comparison theorem permits a large range of
answers. It gives no enrichment estimate for
literal base three.
