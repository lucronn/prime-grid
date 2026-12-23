# The half theta polynomial at odd order

## Protocol · 2026-12-16

Use the [TF28 candidates](eta.md) and the
[quadratic root parity](quadratic_floor.md). Group
all the right-hand sides together in
\[
 Q_N(X)=\sum_{j=1}^{(N-1)/2}X^{j^2}
 \pmod{2,X^N-1},\qquad A_N=Q_N(X)+Q_N(X^{-1}).
\]
The requested scalar is the coefficient at one,
meaning \(X^1\), after cyclic reduction. Try to
recognize primes from the total support or a single
short evaluation of the folded polynomial.

* Prove or disprove that every nonzero supported
  index of \(Q_N\) has prime-power additive order,
  even when \(N\) has repeats. Determine the constant
  coefficient separately. Work out the exact dependence
  on the other prime factors in the square test on
  each remaining axis. For \(A_N\), test whether the
  support has size \(N-1\) on primes and less than
  \(2^{-26}N\) on every TF28 composite. Compute the
  **integer** overlap with its shift by one. Check
  the special case of just two primes both three
  modulo four with one even exponent. Seek deterministic
  extraction using a short shift or low-degree evaluation.
* At every root of order \(d\mid N\), lift to the
  integral group algebra for the complete quadratic
  Gauss sum, square there and then divide by four
  before reducing. Compare \(Q_N^2+Q_N\) and \(A_N\)
  on all orders. At primitive roots test whether the
  orientation is given by the Jacobi symbol. Try to
  recover the coefficient from the values without
  computing a divisor list, projector or full transform.
  Compare primitive sampling, low-order substitutions,
  multiplication with a geometric sum and Hasse
  derivatives at one. Charge any work lost in folding.
* On every odd \(3\le N<512\), use the literal half
  sums, independent prime-power counts and binary
  cyclotomic remainders. Check every coefficient, the
  support and overlap, all divisors and the exceptional
  square and repeated-factor cases. For the previous
  25 TF64 survivors from \(7\le n\le11\) odd,
  \(1\le k\le64,\ k=1\bmod3\), compare a direct
  coefficient scan, folded vector, support count,
  uniform and TF997. Use the same Lucas proofs and
  independent U replays. Record setup, arithmetic and
  extraction costs. Preserve the existing holdouts.
  Require a practical scalar evaluation to credit
  any change to the TF28 probability and cost model.

### Extension before the coefficient runs

The support formula for the twisted pair and its
values at roots already occur in [the quadratic
screen](quadratic.md). The new extraction target is
the Hasse expansion of the **folded** vector at one.
Write \(R=2^s\), \(F_c(T)=1/(1+(1+T)^c)\). For
\(N=-1\bmod R\), test whether derivatives through
order \(R-5\) recover the entire parity table of
\(p^j\bmod R\) up to sign, for primes \(p=3\bmod4\)
and \(1\le j\le v_p(N)\). Check orientation at
order one. Try the iterated substitution
\(1+T\mapsto(1+T)^5\) on \(F_1\). Seek a single
linear functional extracting the class of one and
measure the support of its weights in the derivative
and residue bases. For \(3\le s\le10\), check all
classes, the rank and pivots and the first difference
from the prime template on every raw wide-minus
position \(D/2<k<D\) odd, \(D=2^s,\ N=Dk-1\).
Test precision \(3\le t\le s\) on these inputs.
For the p-adic powers use the definition at all
odd inputs below 512 as independent checks.

Price the class-one scalar also on the earlier
[wide TF26 random block](cycle_bit.md), switching to
the minus sign. Count the chance of even one proper
prime power in this class by Brun–Titchmarsh,
including sieve density via short inclusion-exclusion.
Test \(s=34,35,36,40\) for a conditional discovery
chance over 50% after charging block, supply, proof,
independent replay and one extra day of setup.
Require a reproducible scalar evaluator before
giving search credit. All large-size calculations
use inequalities. Keep explicit arithmetic small.

### After the two small transforms

A cyclic inverse recovered the same class bit as the
Hasse calculation. Test whether its symmetric weights
also work on **leading** bits of \(x^2\bmod N\) on all
odd inputs below 512 for every \(3\le s\le10\),
including \(N\ne-1\bmod R\). Check the recursion for
the inverse and time the new leading-bit selector on
the 25 survivors at \(s=7\). Check whether a representation
by lower-resolution symmetric steps, individual signs,
the earlier four-sign functions and affine cancellations
is possible. Test the [rank argument](sign_rank.md)
for the resulting fixed grid.

Also price choosing up to \(c\) passing positions in
uniform random order for full proofs. Use \(s=30,c=4\)
on the \(10^8\) raw block and \(s=29,c=4\) on twice
the block. Bound loss from unproved positions using
only the expected number of spurious passes, including
a check on all counts up to 512. Count the wide
multiplier ladder explicitly. Compare that cost with
the earlier short-multiplier population.

## What survives the folding?

Suppose \(N=\prod p^e\) is odd. For the zero index,
\[
 [X^0]Q_N=\frac{\prod p^{\lfloor e/2\rfloor}-1}{2}\bmod2.
\]
Indeed this many pairs of nonzero opposite roots square
to zero. For a nonzero index \(r\), a nonzero coordinate
at \(p^e\) must have even valuation \(2a<e\) and square
unit part. It then has \(2p^a\) roots by lifting the two
simple unit roots. Each zero coordinate contributes an
odd number. Dividing the total by two leaves odd parity
exactly when there is one nonzero coordinate and it
has roots. In the notation
\[
 r=(N/p^j)u,\quad 1\le u<p^j,\quad p\nmid u ,
\]
this requires \(j=e-2a>0\) and
\((u(N/p^e)/p)=+1\), in Legendre notation.
This agrees with [the earlier twisted-list proof](quadratic.md).
For \(A_N\) take the entire indicated layer for
\(p=3\bmod4\) and nothing for the other primes.
The constant cancels.

The size of its support is
\[
 S=\sum_{\substack{p^e\parallel N\\p=3\bmod4}}
       \frac{p^{e+1}-p^{(e+1)\bmod2}}{p+1}.
\]
This follows by summing \(\varphi(p^{e-2a})\).
On a TF28 prime \(S=N-1\). On a TF28 composite with
\(t\ge2\) distinct prime factors,
\(S/N<t/(2^{28})^{t-1}\le2^{-27}\) using the
[exclusion of proper powers](dyadic.md).
Each nonzero supported index then exposes a proper gcd.
A random index would see an enormous density difference,
provided its coefficient could be evaluated cheaply.

For any unit shift, the **integer** overlap is
\(2S-N\) on powers of one prime three modulo four,
since all holes are multiples of that prime. With
two or more distinct primes it is two exactly for
two primes both three modulo four, including when
one has even exponent. A unit difference then forces
the two opposite coordinate assignments, one unique
pair per assignment by CRT. Each active coordinate
is a unit there. In all other cases the overlap is
zero. Binary cyclic autocorrelation gives just
\(A_N(X)A_N(X^{-1})=A_N^2=A_N\), since the support
is invariant under doubling.

### At an individual frequency

At a complex primitive \(d\)-th root \(\zeta\), \(d\mid N\),
let \(G=\sum_{j\bmod d}\zeta^{j^2}\). Before reduction
modulo two, the integral half sum satisfies
\(1+2Q_N(\zeta)=(N/d)G\). The quadratic Gauss identities
give \(G^2=(-1/d)d\) and \(G(\zeta^a)=(a/d)G\) for
units \(a\). Squaring first and dividing by four in
the integral ring gives
\[
 Q_N^2+Q_N=\frac{(N/d)^2(-1/d)d-1}{4}
       =[d=3,5\bmod8]\pmod2.
\]
Similarly \(Q_N(X^a)+Q_N(X)\) reduces to the Jacobi
sign bit \([(a/d)=-1]\), as the complete Gauss sum
itself reduces to one. In particular \(A_N=[d=3\bmod4]\).
These formulas include \(d=1\). At primitive order on
the target, \(A_N=1,\ Q_N\in\mathbb F_2\), with the
relative orientation fixed by the Jacobi symbol.
All primitive evaluations of \(A_N\) agree with the
prime template. Multiplication by the full geometric
sum gives zero since \(A_N(1)=0\). Finding a nontrivial
proper order already gives a divisor. Evaluating the
unfolded sum at unrelated roots changes the problem
because replacing \(X^j\) by \(X^{j\bmod N}\) changes
its value there.

## Recovering the classes of prime powers

Take \(R=2^s,\ s\ge3,\ N=-1\bmod R\) and \(L=R/4\).
Use one occurrence of \(d=p^j\) for every \(p=3\bmod4\)
and every \(1\le j\le e\). There are oddly many
occurrences since \(N=3\bmod4\). Write
\(G_d=\sum_{i=0}^{d-1}X^{iN/d}\). A layer of exact
order \(p^j\) is \(G_{p^j}+G_{p^{j-1}}\). Summing the
layers of the appropriate parity gives the polynomial
identity in canonical degrees
\[
 A_N+1=\sum_d G_d,\qquad
 G_d=\frac{1+X^N}{1+X^{N/d}}.
\]
Our one-bit target is
\[
 C_s(N)=\sum_d [d=\pm1\bmod R]\pmod2 .
\]
Primes on the minus interval pass with one.
At \(s=m,\ N=2^mk-1,\ 2^{m-1}<k<2^m\) odd this
is exact primality. Otherwise a proper qualifying
divisor or its complement is strictly between one
and \(2^m\), congruent to \(1\) or \(-1\) modulo
\(2^m\). The only possibility \(2^m-1\) would divide
\(k-1\). The minus interval contains no proper powers.

### Independent derivatives

Let \(X=1+T\) and \(F_c=1/(1+X^c)\). Multiplying
\(A_N+1\) by \(T/(1+X^N)\), a unit power series,
gives \(\sum_d T F_{N/d}\). Replacing an odd exponent
by another congruent modulo \(R\) preserves \(T F_c\)
through degree \(R-2\), by Frobenius and the simple
denominator zeros. Negating \(c\) adds \(T\). Normalize
each \(c\) to \(1\bmod4\) and express that representative
as \(5^i\bmod R\), \(i\bmod L\), using
\(v_2(5^{2^j}-1)=j+2\).

For \(\sigma:X\mapsto X^5\) and \(j\ge1\),
\[
 (1+\sigma)^j F_1
   =T^{4j-2}+T^{4j-1}+O(T^{4j}).
\]
For the first difference use \(\sigma T=T(1+T^3+T^4)\).
For subsequent differences the leading exponent
\(4j-2\) gains at least six places, the next exponent
gains three with the following coefficient one, and
all later exponents gain enough to miss these two
positions. These differences are unit triangular
combinations of \(F_{5^i},\ 0\le i\le j\).
After multiplying by \(T\), their leading positions
are \(0,3,7,\ldots,R-5\), plus the separate
orientation bit at one. Multiplying by a common unit
preserves the leading positions.

Thus the Hasse coefficients of the folded \(A_N\)
through degree **\(R-5\)** recover all \(L\) class
parities up to sign and the parity of the sign
corrections. The inverse of a class is a permutation,
so this also recovers the classes of \(d\).
For unrestricted class vectors the last position is
necessary even for \(C_s\). Summing all \(L\) columns
is the last difference since \(L\) is a power of two.
It changes the identity class, preserves total parity,
and vanishes below that position. This argument does
not require the dense vector to occur on the TF28 mask.

### A single weighted parity on either end of the residue

The next construction uses a weight table shared by
all positions. Put
\[
 h_i=5^i\bmod R,\quad b_i=\operatorname{bit}_s(5^i),
 \quad f_i=b_i+b_{i+1}
          =\lfloor5h_i/R\rfloor\bmod2 .
\]
Here bit zero is least significant. Since
\(5^L=1+R\bmod 2R\), \(b_{i+L}=b_i+1\) and
\(f\) has period \(L\) and odd weight. Hence
\(f(Z)=\sum_{i<L}f_i Z^i\) is invertible modulo
\(Z^L+1=(Z+1)^L\). Put \(w_i=[Z^{-i}]f^{-1}\)
in that cyclic ring. Then
\(\sum_i w_i f_{i+j}=[j=0\bmod L]\).
The inverse can be constructed by \(f^{L-1}\).
Alternatively folding \(f_s\) at half its period gives
\(f_{s-1}\): the two \(h\)'s differ by \(R/2\)
modulo \(R\) and the two floor parities sum to the
parity of \(\lfloor10(h\bmod R/2)/R\rfloor\).
Thus \(f_s^{-1}(Z)=f_s(Z) f_{s-1}^{-1}(Z^2)\)
in the corresponding rings, starting from size one.

Define the binary weights on \(0\le r<R\)
\[
 B(r)=\sum_{i<L}w_i([r<h_i]+[r<h_{i+1}]),\qquad
 W(r)=B(r)+B(R-1-r).
\]
Both endpoints of \(B\) and \(W\) are zero. For odd
\(d\), write \(d=\pm5^j\bmod R\). The signs of the
odd arguments in bit \(s\) disappear in a difference:
\[
 \lfloor h_i d/R\rfloor+\lfloor h_{i+1}d/R\rfloor
 = f_{i+j}+f_i\bmod2.
\]
Indeed replacing \(5^i\) by \(h_i\) costs \(b_i\);
changing the lift of \(d\) costs the same bit at both
indices. Negating a nonzero odd product flips its top
bit. The weighted difference is consequently
\(1+[d=\pm1\bmod R]\).

For \(N=-1\bmod R\) the count of terms of \(G_d\)
whose index modulo \(R\) is below \(h\) is
\(\lceil hd/R\rceil\). At residue \(r\), count
\(i<d\) with \(i=-rd\bmod R\) by the multiples of
\(R\) in \([rd,(r+1)d)\), then telescope. Differences
at two admissible \(h\)'s replace ceilings by floors.
As \(B(0)=0\), applying \(B\) to \(A_N\) gives
\(1+C_s(N)\). A pair of nonzero opposite residues
has low words \(r,R-1-r\); the zero square contributes
zero. Thus
\[
 \boxed{1+C_s(N)=
 \sum_{x=1}^{(N-1)/2} W((x^2\bmod N)\bmod R)
 =\sum_{x=1}^{(N-1)/2} W(\lfloor R(x^2\bmod N)/N\rfloor)
 \pmod2.}
\]

The **leading-word** formula on the right extends to
every odd \(N\), replacing one by \([N=3\bmod4]\).
To prove this, use the description of \(Q_N\).
When \(p=1\bmod4\), the nonzero supported indices pair
under negation and their symmetric weights cancel.
When \(p=3\bmod4\), each pair \(\pm u\bmod d\) of
units at a supported order \(d=p^j\) contributes once.
For each threshold \(h\), counting both members with
the one-sided weight below \(h/R\) gives
\(\lfloor hd/R\rfloor-\lfloor h(d/p)/R\rfloor\).
Summing the alternating layers includes every positive
power once. Any leftover \(p^0\) contributes zero.
Apply the weighted difference identity. This argument
requires no square root of \(R\) and works for odd \(s\)
as well as even \(s\).

## Two obstructions for the leading-word sum

Write \(K_s(t)=W(\lfloor R\{t\}\rfloor)\). It changes
between open cells, as is also implied by the auxiliary
prime comparisons below. The [comparison submatrix](sign_rank.md)
with \(q=R\le2^{40}\) applies. At \(m=166096404\)
even after summing the lowest 55 million index bits
there is a cut with rank at least \(2^{54781}\) for
every bit order or binary tree. This concerns an exact
linear representation before the final sum.

There is also a resolution obstruction. For \(s\ge4\)
no pointwise identity on the target half interval
can replace \(K_s(x^2/N)\) by a binary sum of

* constants, individual signs and the earlier
  [four-sign functions](quadratic.md) with fixed
  nonzero arguments,
* arbitrary symmetric step functions \(G(x^2/N)\)
  whose grid denominators have two-adic valuation
  below \(s\), and
* cancelling pairs of a common step function at
  \((Ax+B)^2/N\) and \((Cx+E)^2/N\), \(AC\ne0\).

Use the bounds from [the affine comparison](sign_rank.md):
all grid denominators, individual sign multipliers
including products, slopes and translations have magnitude
at most \(U=2^{20762049}\). They can be chosen after
seeing \(N\). Symmetry means \(G(t)=G(1-t)\) off breaks.

**Proof.** The [midpoint argument](sign_rank.md) gives
the corresponding identity of real step functions off
breaks, with the paired phases replaced by \(A^2t,C^2t\).
In detail the breaks have denominators at most \(U^3\).
At the midpoint between successive breaks approximate
\(t\) by \(x^2/N,\ x=\lfloor\sqrt{Nt}\rfloor\).
The affine errors are at most \(6U^2/\sqrt N<U^{-6}/2\).
Sum the resulting identity over \(t=j^2/l\) with
units \(j\bmod l\) modulo sign, for \(l=p,p^2\) and
sufficiently large auxiliary primes \(p=3\bmod4\).
The paired terms cancel by permutation.

For a symmetric step \(G\) put
\(H_G(d)=\sum_{0<r<d/2}G(r/d)\) modulo two. At the
prime the sum over \(j\) equals \(H_G(p)\); at the
prime square it equals \(H_G(p^2)+H_G(p)\), since
exactly one of each unit sign pair is a square.
Include the target among these symmetric steps.
Take a common even grid denominator \(q\), and choose
\(p=-1\bmod 2q\) by Dirichlet. For odd \(d\) coprime
to \(q\), shifting \(d\) by \(2q\) adds two grid points
to each lower cell, so \(H_G(p^2)=H_G(1)=0\).
Constants and four-sign functions also agree at
the two moduli by the [local formula](quadratic.md).
Each individual sign changes by one, since the
\(p\) lifts of each nonzero twisted square contain
\((p-1)/2\) plus its old sign above the midpoint.
Thus the number of individual signs must be even.
At primes they pair to give ordinary Jacobi bits
because twisting by a nonsquare exchanges the two
sign classes.

Now let \(q_0\) be a common even denominator of just
the lower-resolution steps, with \(v_2(q_0)<s\).
Use two pairs of primes, in residue classes
\((-1,-1+R/2)\) and \((3,3+R/2)\) modulo \(R\).
Require all of them to be one modulo the odd part
of \(q_0\) and all odd argument primes. CRT and
Dirichlet permit this. The Jacobi bits agree within
each pair, including at two. In each pair the change
in \(H_G\) equals the parity of the difference of
the primes divided by \(q_0\), times the sum of the
lower cell values. This is identical for the two
pairs. But the target at a prime three modulo four is
\(1+[p=-1\bmod R]\). It changes on exactly the first
pair, proving the obstruction. An algorithm acting
only on the total parity is outside this argument.

## Rigorous loss for a screened translate

Use \(D=2^m,\ m=166096404\), the earlier wide minus
interval \(N=Dk-1,\ D/2<k<D\) odd, and uniform starting
position for consecutive raw candidates with wrap.
Every number has [100 million digits](digit_sieve.md).
Set \(Y=2^{26},\ 29\le s\le40,\ R=2^s\).
For any one raw position the **joint** probability
of surviving TF26, being composite, and passing
\(C_s=1\) is below \(9.793/R\). This bound does not
condition on presumed prime odds.

Put \(T=2^{4096}\), \(\ell=\log2,\ r=m-s\).
A passed composite requires a proper prime power
\(p^j=\pm1\bmod R,\ p=3\bmod4\). For odd \(j\) this
requires \(p=-1\bmod R\) by invertibility of odd
powering. The [Brun–Titchmarsh calculation](cycle_bit.md)
can be refined here with the sieve itself.
Use the [interval bound of Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708)
as in that calculation.

**Small-sieve discrepancy.** For \(L_0\) consecutive
indices along a progression of step coprime to the
odd primes through \(Y\), at most \(V_* L_0+E\)
survive their one forbidden residue each, where
\[
 V_*=1/16+3^{65}/65!,\qquad E=2^{1670}.
\]
Indeed the [TF26 product](cf_sieve.md) lies between
0.062 and \(1/16\), hence the reciprocal prime sum
is below three. Use the Bonferroni upper bound at
order 64. Its error on the independent product is
at most the order-65 elementary sum. Each intersection
costs at most one rounding error by CRT and there
are fewer than \(2^{1670}\) terms. The same bound
applies to real interval lengths with one more unit
of discrepancy.

**Odd powers.** All the following costs are multiplied
by \(R\). For \(p\le D/T\), condition on \(p\mid N\)
and sieve its progression. The probability is at most
\(V_*/p+4(E+1)/D\). For the prime reciprocal sum count
\(R-1,2R-1\) directly, then use
\(\pi(t;R,-1)\le4t/(R\log(t/R))\) and partial summation
through \(D\). For \(D/T<p\le D\) just use \(1/p+4/D\).
The respective bounds apart from tiny discrepancies are
\[
 V_*\left(\frac{R}{R-1}+\frac{R}{2R-1}
     +4\log m+\frac4{r\ell}\right),\qquad
 \frac{20}{r\ell}+\frac{4\cdot4096}{r-4096}.
\]
In the second use \(\log(r/(r-4096))\le4096/(r-4096)\).

For \(p>D\) let \(d=N/p=1\bmod R,\ 1<d<D\).
For fixed \(d\), \(p=(D-1)d^{-1}\bmod 2D\)
lies in an interval of length \(D^2/(2d)\).
Brun–Titchmarsh divided by \(D/4\) gives
\(f(d)=4/(d\log(D/(4d)))\) through \(D/16\).
Thereafter use \(g(d)=1/d+4/D\). For \(d\le T\)
sum \(1/(aR)\) in place of \(1/(1+aR)\).
For \(T<d\le D/16\) and \(D/16<d<D\) the weights
decrease. The cofactor itself must survive TF26.
Partial summation of the sieve estimate on the
progression \(1+aR\) costs \(V_*/R\) times the
integral plus at most \((E+1)\) times the initial
weight in each interval. The scaled total is bounded by
\[
 \frac{4(1+4096\ell)}{(m-4098)\ell}
 +V_*\left(4\log\frac{m-4098}{2}+\log16+\frac{15}4\right)
\]
apart from the indicated errors.

**Even powers.** At \(j=2\), \(p=-1\bmod R/2\).
Through \(p\le D^{3/4}\), summing \(1/p^2+4/D\)
costs at most \(2/(R/2-1)^2+4D^{-1/4}\) before
scaling. Above this cutoff the cofactor \(N/p^2\)
is below \(\sqrt D\) and determines \(p^2\bmod D\),
with at most four possible \(p<D\). This costs
\(16/\sqrt D\). At \(j\ge4\) use \(p^4\mid N\),
\(Y<p<\sqrt D\), costing at most
\(1/(3Y^3)+4/\sqrt D\). All the discarded discrepancies
together after scaling are below \(2^{-100}\), since
\(R\le2^{40}\) and \(R(E+1)/T<2^{-2384}\).
The [rational bound](theta_price.py) is below 9.79236
including these errors.

## Proof budget and selection

Use \(b=1,2\) blocks of \(10^8\) raw positions as one
uniform translate. By [the variance bound](overlap.md)
and the tighter TF26 density the count is between
\(6.10b\) and \(6.35b\) million except with probability
at most \(0.000625/b+2^{-254}\). Each position has
a negative Jacobi witness among the first 128 odd
primes except with a combined allowance of
\(b10^8/2^{128}+2^{-254}\), since the surviving residues
are uniform nonzero classes in the primorial model.
Quadratic reciprocity only changes fixed signs on the
minus interval. Discard a wrap or the endpoint
\(k=D-1\) for the strict [Lucas size condition](dyadic.md).
The primorial approximation and all endpoint losses
together fit \(2^{-250}\). No independence among
the false passes is required.

Let \(Z\) count spurious passes. Then
\(\mathbb EZ<9.793 b10^8/R\). If there is at least one
prime, try up to \(c\) passing positions uniformly
without replacement. Even with just one prime the
chance of missing it is bounded by
\[
 \max(0,1-c/(Z+1))\le Z/(4c-2),
\]
because \((Z-2c+2)(Z-2c+1)\ge0\) for integer \(Z\).
Use the unconditional expectation to bound the loss
from this event. For a fixed first pass charge the
whole expectation instead.

Assume ordinary independent lower odds
\(1.78\cdot26/(2m)\) on the survivors and an unsearched
block. For sensitivity, let a common rate be equally
likely to be half and 1.5 times this mean, or zero and
twice it, with conditional independence. Reserve
75 days for operation, staging, interruptions, retries
and downtime plus one day for the mask and sieve.
The selector must include all remaining generation,
residue work, table handling, extraction and random
selection. A packed \(W\) needs 64 MiB at \(s=29\),
128 MiB at 30, 2 GiB at 34 and 128 GiB at 40 before
auxiliary storage. A device that cannot hold the
table would have to generate entries or pay transfer
costs. These setup and evaluation times are unmeasured.

The wide multiplier has \(m\) bits. Count \(3m+4\)
full products per [Lucas V proof](dyadic.py) and
\(4m+4\) for an independent [U replay](dyadic_check.py).
The former charges two products per multiplier bit
and a squaring tail, the latter three per bit and
a tail. Include small parameter arithmetic, modular
reduction and transform overhead in the assumed full
product rate. At 6.6899224 ms per product these paths
project to 38.58 and 51.44 days. The rate comes from
[historical Mersenne segments](LEDGER.md), with no
hardware validation on these operands. Uniform testing
at the stated lower rate needs 4,975,335 trials and
about **525,558 T4-years** through one replay before
overhead. The [TF28 short-multiplier model](eta.md)
remains 325,150 T4-years.

| \(s\) | Raw positions | Proof cap | Conditional floor, random order | Maximum selection seconds per survivor |
| ---: | ---: | ---: | ---: | ---: |
| 34 | 100 million | 1 | 54.3388% | 2.71070 |
| 35 | 100 million | 1 | 55.7638% | 2.71070 |
| 36 | 100 million | 1 | 56.4763% | 2.71070 |
| 40 | 100 million | 1 | 57.1442% | 2.71070 |
| 30 | 100 million | 4 | 50.6746% | 1.13581 |
| 29 | 200 million | 4 | 55.6375% | 0.56790 |

At 34 bits even fixed first-pass selection exceeds
51.4889%. The common-rate stress cases give 50.42%
and 37.95% for random order there, and 48.63% and
22.24% at 29 bits. At twice or three times operation
cost the one-proof schedule leaves 1.48579 or 0.26087
seconds. Four proofs would exceed one year at twice
the rate cost even with free selection. None of these
prices represents a working fast implementation.

## Reproduction

Use Python 3.14.6 on Apple M4, one low-priority
process at a time.

~~~sh
nice -n 15 python3 -B half_theta.py
nice -n 15 python3 -B theta_jet.py
nice -n 15 python3 -B theta_price.py
~~~

* [Literal half sums](half_theta.py) agreed with the
  independent root counts at all 65,535 indices in
  255 rings, including ten square inputs and 47 with
  repetitions. All 53,186 unit shifts had the predicted
  overlap. Nine mixed-exponent two-prime inputs three
  modulo four had overlap two. All 992 order checks
  and 3,978 twist comparisons passed by polynomial
  remainders.
* [The two transforms](theta_jet.py) agreed at all
  2,040 folds, including 127 literal masks with
  \(N=-1\bmod R\). The leading-word identity matched
  261,120 summands grouped into the 2,040 comparisons.
  At \(s=10\) the rank was 257, the jet coefficient
  mask had 137 ones, the inverse had 115 ones, and
  \(B,W\) had 500 and 468. This is a finite count,
  with no density extrapolation.
* The 510 raw wide-minus toy inputs had 94 primes.
  Every case was correct at full precision. Among
  composites 64 first differed at order one and 194
  at order three. At \(s=3,4,5,6,7\), the respective
  eligible counts were 510, 508, 504, 496 and 480.
  The class-one bit admitted 184, 78, 39, 12 and 7
  composites. The full signature admitted 158, 38,
  17, 6 and 3. At 8, 9 and 10 both had zero extra
  passes among 448, 384 and 256 eligible inputs.
  These small intervals have different factor limits
  from the priced population.
* In the 54-value deduplicated grid, all 19 primes
  among 25 TF64 survivors passed every method. TF997,
  direct coefficient, vector, support and the
  seven-bit leading mask all sent just these 19
  to the Lucas proof and U replay, a 1.316 test-count
  ratio. Times including setup were 0.106 ms uniform,
  0.181 ms TF997, 14.31 ms direct, 19.01 ms vector,
  38.18 ms support and 44.26 ms leading. These are
  reused arithmetic controls. The direct half list
  contained 449,895 terms. Test-count savings were
  overwhelmed by their construction.
* [The campaign calculation](theta_price.py) checked
  16,416 exact sampling losses in addition to the
  rational bounds. The three final runs used 0.24,
  0.35 and 0.12 s wall, 0.22, 0.32 and 0.09 s CPU
  and each less than 23 MiB peak RSS. A preliminary
  transform run cost a further 0.24 CPU seconds.
  No GPU or Colab use. The prime-researcher agent
  independently derived the pivot proof and checked
  the exceptional layers. A second agent independently
  checked the cyclic construction and the sieve bounds.
