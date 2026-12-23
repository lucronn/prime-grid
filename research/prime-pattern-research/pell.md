# Counting prime positions by a real quadratic norm

## Protocol · 2026-12-16

Use the exact [binary progression](dyadic.md), with
\(n=332192807,\ H=2^n,\ B=2^{27},\ N_k=Hk-1\).
On the same 8,054,743 ordinary TF27 survivors count
positive representations \(N_k=2y^2-x^2\) with
\(0<x<y\), optionally requiring \((x,y)=1\).
Seek a faster evaluation of the 56-bit weighted sum.
Keep the prior 20,632,910-second selection allowance and
require conditional success over 55% on the same model.
Do not charge a speedup until the complete calculation
fits and has been independently checked.

* Prove the counts by ideal factorization and the unit
  action in \(\mathbb Z[\sqrt2]\). Check every positive
  integer seven modulo eight below \(2^{18}\) by direct
  enumeration and trial factorization. Include odd prime
  powers and imprimitive examples outside the family.
  Compare the ordinary parity to \(\tau/2\), and the
  primitive parity to a prime-power test. Quantify the
  extra assumption needed to skip the gcd in the fixed
  target block. Test the ideal and orientation argument
  independently through modular roots of two on the small
  candidate pool.
* Set \(D=2^{n-3}\). Use the folded triangular permutation
  \(2u^2+u=b^2\bmod D,\ x=|4u+1|,\ y=2b\).
  Test the inverse by Newton lifting and an independent
  residue table. Compare ordinary and primitive sums to
  direct enumeration on the previous 512 positions,
  \(n=9,\ldots,16,\ k=1,\ldots,64\). Remove duplicate
  values in increasing exponent order before timing.
  Use exactly the prior TF64 pool, TF97 baseline, complete
  unitary inverse table, both Pell variants and the first
  order-65 decoded proposal. Count tests, primes, misses,
  selection time and independent Lucas replay. Reject
  identities on any mismatch. As a scaling check take
  \(n=17,19,21,23,25,\ B=64\) and compare to direct
  factorization. Keep the reserved exponent and multipliers
  from the binary ranking and the cyclotomic holdout closed.
* At odd \(n\) put \(D=Q^2\). Isolate the high digits
  of the folded inverse by affine lifting. Try counting
  hits with a Euclidean floor sum per low prefix. Test
  range counts and recovered points on the same odd
  exponents and \(B=64\). Charge all surviving prefixes
  and coordinates. Check slope multiplicities, high-word
  collisions and the rank obstruction on the unfiltered
  map, distinguishing the height and sieve restrictions.
* Test whether sparse binary expressions can **generate**
  a representation without enumerating the rows. Allow
  arbitrary signed shifts shared by the two numerators
  and a denominator. Try a characteristic-zero lift via
  exact coefficient cancellation, allowing collisions
  between nearby sums of shifts. Establish a concrete
  bound at 128-bit coefficients. Independently check
  the integer constraint and determinant argument on
  all nonempty supports through four shifts selected
  from \(0,1,3,7,15,31\), \(n=9,13,17,31,67\),
  and gap thresholds \(2,4,8\). Count actual surviving
  square multipliers by the existing exact TF27 sieve,
  along with ordinary survivors having \(k=1\bmod3\).
  Price restricting to the square subset on the common
  model. Avoid assigning it any empirical prime label.

All controls use theorem checks or exhaustive counts,
with no fit or tuning on a confirmation set. Run only
small local arithmetic and one updated low-priority sieve.

## An exact primitive cone

The ring \(\mathcal O=\mathbb Z[\sqrt2]\) is norm
Euclidean. Round the two coordinates of a quotient to
nearest integers. The absolute norm of the error is at
most \(1/2\). Thus every ideal is principal. The unit
\(\epsilon=1+\sqrt2\) has norm minus one and generates
the positive units in the first embedding: a unit with
first embedding strictly between 1 and \(\epsilon\) has
second embedding of magnitude below one. Its coefficient
of \(\sqrt2\) is a positive integer strictly below
\((\epsilon+1)/(2\sqrt2)<2\), hence one, and its rational
coefficient would have to be one or zero. Neither gives
an intervening unit.

Let \(N=7\bmod8\) be positive. For any integral ideal of
norm \(N\), choose a generator \(x+y\sqrt2\) of norm
\(-N\), positive at the first embedding. The remaining
freedom is multiplication by \(\epsilon^{2j}\). There
is a unique such generator with
\[
 \epsilon^{-1}< (x+y\sqrt2)/\sqrt N < \epsilon.
\]
The endpoints correspond to \(x=\pm y\), impossible
since \(N\) is nonsquare. These inequalities are
equivalent to \(-y<x<y,\ y>0\). Conjugating the ideal
replaces \(x\) by \(-x\) here. The case \(x=0\) would
make \(N\) even. Therefore the positive cone counts half
the ideals. If \(N=\prod p^{e_p}\), its count is
\[
 A(N)=\tfrac12
 \prod_{p=1,7\bmod8}(e_p+1)
 \prod_{p=3,5\bmod8}[2\mid e_p].
\]
A split prime has two prime ideals and its exponent may
be allocated between them. Inert primes contribute only
even exponents. For primitive points, inert primes are
forbidden and a whole split prime power must go to just
one side. Thus the primitive count is zero with any
inert prime and \(2^{\omega(N)-1}\) otherwise.

Since \((2/N)=1\), odd valuations at inert primes occur
in even numbers. If there is any, \(4\mid\tau(N)\).
Otherwise the inert factors in the divisor count are
odd. Hence \(A(N)\equiv\tau(N)/2\bmod2\).
The primitive count is odd exactly at odd powers of
primes seven modulo eight. Every \(N_k\) in the
specified progression is free of proper powers by the
[size argument](dyadic.md). Its primitive parity is
therefore **exactly its prime bit**.

A primitive point has \((y,N)=1\) and gives the two
roots \(\pm x/y\) of two modulo \(N\). Conversely the
map \(\sqrt2\mapsto r\bmod N\) for such a root has
kernel \((N,r-\sqrt2)\) of index \(N\). Its quotient
is cyclic so the ideal is primitive. The Euclidean gcd
computes a generator, which reduces to the same cone
by units and conjugation. The [independent control](pell_check.py)
builds **all** roots by Cipolla's algorithm at each prime,
lifting and CRT, then takes this gcd. That check uses
factorization as an oracle and earns no speed credit.

## Computing all carries in a row

Here \(x\) is odd and \(y\) even. Write \(y=2b\) and
\(x=2a+1=|4u+1|\), with \(a=2u\) or \(-2u-1\).
This parametrization is unique and
\[
 b^2-a(a+1)/2=b^2-u(2u+1)=Dk,\quad
 D=H/8,\qquad -b\le 2u<b .
\]
The cone forces \(4b^2<N\), so
\(1\le b\le\lfloor\sqrt{(HB-2)/4}\rfloor\).
The map \(u\mapsto 2u^2+u\) permutes residues modulo
every power of two since its difference quotient is odd.
The usual triangular residues on \(0\le a<D\) also
permute the range: the two factors of
\((a-c)(a+c+1)/2\) have opposite parity before division
and the even one cannot be a nonzero multiple of \(2D\).

For inversion take \(A=1+8b^2,\ z=1\). If
\(1-Az^2\) vanishes to precision \(j\ge3\), then
\(z'=z(3-Az^2)/2\) has precision at least \(2j-2\),
by expanding \(1-Az'^2\). Maintain \(z=1\bmod4\)
and stop at \(j=n\). Then \((Az-1)/4\bmod D\)
is the unique folded residue. Scan every integer lift
in the indicated interval and test \(k\le B\).

For odd \(n\) put \(D=Q^2\) and \(b=c+Qj\), \(0\le c<Q\).
Compute just one folded root \(F(c)\) per \(c\).
The exact affine continuation is
\[
 u=F(c)+Qsj+Dv,\qquad
 s=2c/(1+4F(c))\bmod Q .
\]
For \(L=2F(c)+2Qsj\), the number of integer lifts is
\[
 \left\lfloor\frac{b-1-L}{2D}\right\rfloor-
 \left\lfloor\frac{-b-1-L}{2D}\right\rfloor .
\]
Sum each affine floor over any prefix in \(j\) using
the Euclidean algorithm. Subtract whole multiples of
the modulus, then transpose the remaining lattice triangle.
Bisect prefixes with nonzero count and recover the lifts.
This counts the full cone up to the \(b\) bound. Some
points still have \(k>B\) and must be removed individually.
Test the gcd on the remaining points to get the exact bit.

At the target \(Q=2^{166096402}\). The direct upper
bound on \(b\) is \(2^{14}Q-1\). Sharing saves up to
14 bits in the number of inverse computations, with the
extra expense of floor sums and extracting the actual
points. Even one operation per low prefix is prohibitive.
The method is implemented only on the small cases.

## What information can the binary split discard?

For \(c\ne c'\) the two slopes differ with valuation
\(1+v_2(c-c')\), truncated at \(\log_2 Q\), by the
odd difference quotient for \(F\) and the factor four
in the denominator. Thus there are \(Q/2\) slopes,
each attained twice. Paired prefixes \(c,c+Q/2\),
\(0\le c<Q/2\), have inverse difference congruent to
\(Q(c+Q/4)/(1+2(F(c)+F(c+Q/2)))\bmod Q^2\).
It is divisible by \(Q\) but not by \(Q^2\). Their
high words \(h_c=\lfloor F(c)/Q\rfloor\) therefore differ.

Form the graph matrix with the lower digits of input
and output as rows, upper digits as columns, retaining
the actual input height and allowing all output values.
At \(j=0,1\) the rows are edges
\((h_c,h_c+s\bmod Q)\) of a simple bipartite graph
with \(Q\) distinct edges. At \(b=0\) one may formally
include the origin as in the controls, or omit that row
and lose at most one dimension. A spanning forest gives
independent rows for arbitrary nonzero weights by removing
leaves. If the forest has \(R\) edges, components with
\(v_i\ge2\) vertices satisfy
\(Q\le\sum v_i^2/4\le(R+1)^2/4\) with the origin.
The second inequality follows by combining components
of sizes \(a,b\) into size \(a+b-1\). Hence rank is
at least \(2^{83048202}-1\) including the origin.
This bound is for the inverse **before output clipping**.

For one slice alone fix \(h_c=h\), write \(F(c)=v+Qh\).
At the target, \(Q\) is a square. Dirichlet approximation
gives \(1\le\lambda\le\sqrt Q\) with
\(r=4\lambda h\bmod Q\) centered and \(|r|\le\sqrt Q\).
Let \(t=\lambda h\bmod Q\) be centered and
\(A=\lambda+Qr\). The folded congruence gives
\[
 \lambda(2v^2-c^2)+Av+Qt=Q^2 l,\qquad |l|\le5\sqrt Q ,
\]
\[
 (4\lambda v+A)^2-2(2\lambda c)^2
 = A^2+8\lambda(Q^2l-Qt).
\]
The absolute norm is below \(64Q^3\). For nonzero
norm the number of ideals is at most the divisor count,
bounded by \(2^{31211674}\) by allowing \(2^{16}\)
primes below \(2^{17}\) at 29 bits per exponent choice
and one bit per remaining prime factor with multiplicity.
Both embeddings have magnitude below \(16Q^{3/2}\)
and their product has magnitude at least one, giving
fewer than \(2^{30}\) generators per ideal by the unit
ratio. Norm zero gives at most one pair. Including the
possible \(l\)'s gives at least \(2^{51836493}\)
distinct high words at \(j=0\) with the origin. Neither
rank estimate forces a cost for the final scalar.

## A restriction on sparse solutions with denominators

Suppose \(x=U/W,\ y=V/W\) with \(W\ne0\). Let the three
sums use a union of \(t\le17\) powers of two at arbitrary
integer shifts \(a_i\) and coefficients of magnitude at
most \(2^{128}\). Normalize the least shift to zero.
Expand
\[
 U^2-2V^2-W^2+2^nkW^2=0 .
\]
The total absolute coefficient mass is at most
\(t^2(4+B)2^{256}<2^{292}\).
Keep exponent slots \(a_i+a_j+\delta n,\ \delta=0,1\)
including ties and any unused slots. At any gap of at
least 292 the lower sum is divisible by the first power
of the upper sum, yet has smaller magnitude. Hence each
component between large gaps sums to zero exactly.

Give the slots formal slopes \(b_i+b_j+\delta r\),
\(b_1=0\), and equate consecutive slopes within each
component. A row ignoring the \(r\) column is a sum of
two differences of coordinate vectors, with the first
column removed. Every minor of order \(j\) on those
columns has absolute value at most \(2^j\) by multilinearity
and total unimodularity of incidence matrices.
If \(r=0\) on the kernel, a row basis of size \(h\le t\)
has an invertible column minor including \(r\).
The adjugate row selecting \(r\) has entries bounded by
\(2^{h-1}\). Applied to the actual shifts, the row
errors are below 292. Since the determinant is a nonzero
integer this gives
\[
 n\le h 2^{h-1}\cdot291\le324206592,
\]
a contradiction. Thus choose integer slopes with \(r>0\).
Replacing \(2^{a_i}\) by \(2^{a_i}Z^{b_i}\) and
\(H\) by \(HZ^r\) gives a Laurent identity
\[
 (U+\sqrt2V)(U-\sqrt2V)=W^2(1-Hk Z^r).
\]
In the real field \(\mathbb Q(\sqrt2)\), no irreducible
factor of the squarefree binomial is fixed by conjugation,
since it would have even multiplicity on the left and
odd on the right. Taking one from every conjugate pair
gives a degree \(r/2\) factor. Its constant-to-leading
coefficient ratio is real and has magnitude
\((Hk)^{-1/2}\), by multiplying its complex roots.
Thus \(Hk\) is a rational square or twice a square.
The first is already excluded. Since \(n\) is odd,
the remaining possibility requires **square \(k\)**.

This argument allows a sparse denominator, arbitrary shift
gaps and overlapping products. It extends to 12 union
shifts with rational coefficients of numerator and
denominator height at most \(2^{128}\) by clearing at most
36 denominators. The gap then becomes 9,251 and the
exponent bound 227,328,000. The converse for ordinary
square \(k=s^2\) is immediate from \(x=1,\ y=s2^{(n-1)/2}\).
This point exists for composite and prime values alike.

## Results and discovery estimate

Run the [C sieve](dyadic_sieve.c) as in [the prior run](dyadic.md)
without options and use the following commands.

~~~sh
nice -n 15 python3 -B pell.py
nice -n 15 python3 -B pell_check.py
nice -n 15 python3 -B pell_rank.py
nice -n 15 python3 -B pell_sparse.py
~~~

The 32,768 integer census had 20,424 cone points, 16,559
primitive. Of 5,765 odd primitive counts, 5,760 were primes
and five were higher prime powers such as 343. Ordinary
counts gave 7,770 odd results. All 512 raw block comparisons,
3,273 Newton inverses and 582 independently reconstructed
modular roots agreed. The block counts were 348 ordinary
points and 291 primitive, with 35 ordinary false passes
before screening. The raw weighted primitive sums matched
the corrected unitary inverse sums.

After deduplication there were 77 TF64 survivors and 51
primes. Uniform testing and TF97 tested 77 and 70 inputs,
taking 0.00120 and 0.00123 seconds through independent
replay. The inverse, ordinary Pell and primitive Pell
methods each kept just the 51 primes for lift 1.510.
Times were 0.01829, 0.00483 and 0.00493 seconds.
First-position decoding took 0.00785 seconds and missed
all 51 in the eight over-capacity blocks. These are one-run
timings on an exhaustive control, with no sampling interval.

The [shared search](pell.py) matched the direct point
list at all nine odd exponents 9 through 25. At \(n=25\)
it handled 2,048 prefixes in place of 23,170 individual
values of \(b\), lifting 63 pairs and retaining 43 after
the bound on \(k\). It took 0.00827 seconds versus
0.03995 directly. The [digit controls](pell_rank.py)
checked 46,257 affine continuations including the origin,
4,088 norm identities and 2,794,148 slope differences.
All nine full binary matrices had rank \(Q\). The
[sparse checks](pell_sparse.py) compared 840 systems
using 4,605 adjacent and 8,008 all-close equations.
There were 671 positive-slope lifts, 169 forced-zero
certificates and 6,153 checked minors, 848 tight.
Independent reviews supplied the slope, rank and
sparse-denominator arguments.

The measured TF27 ordinary pool has 1,282 squares and
4,026,262 positions with \(k=1\bmod3\). Assigning the
same independent lower rate as the full pool solely
for sensitivity gives respective chances of any prime
of 0.01856% and 44.17%. At that model the square subset
alone needs 3,734-fold higher rate to reach 50% even
with all positions tested. The model does not verify
the odds in either restricted subset.

The exact primitive method retains the prior conditional
57.5166% through capacity, including the prior 49.53%
common-rate sensitivity. Dropping the gcd requires an
additional assumption in this fixed block. Suppose for
each \(p>B\) that the conditional probability of
\(p^2\mid N_k\) is at most \(1/[p(p-1)]\), as for \(H\)
uniform among units modulo \(p^2\). Bound by \(1/(p-1)^2\)
and sum the first term plus the integral tail in each
of eight residue classes modulo 30. Across all ordinary
survivors the union bound is
\(8054743\cdot8(B^{-2}+1/(30B))<0.016004\).
Subtracting gives 55.9162% under the two hypotheses.
No such estimate is needed for the primitive count.
The exact technique still exceeds the 20,632,910-second
allowance even at one prefix per femtosecond. The prior
uniform estimate of 337,193 T4-years including one
independent replay remains the comparison.

On Apple M4, Apple clang 21 and Python 3.14.6, the sieve
took 7.02 s wall, 4.82 CPU and 26,705,920 bytes peak
RSS. The four scripts used 0.26, 0.48, 0.63 and 0.21 CPU
seconds with peak RSS below 34 MiB. No GPU or Colab use.
