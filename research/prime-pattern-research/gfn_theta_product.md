# One coefficient of the normalized product

## Protocol before running · December 21, 2026

In the [even-index descent](gfn_theta_unique.md#a-route-to-one-coefficient)
use \(A=2^r,\ B=2A,\ E(z)=\prod_{m>0}(1+z^m)\). Work in
characteristic two. Test the isolated \(\Delta J_r\), and
also the same function multiplied by \(\Theta_B\), as occurs
at the first nontrivial step on a
[single monomial](gfn_theta_orbit.md#what-this-bound-prices).
An all-sections theta quotient and a single-coefficient
algorithm would avoid enumerating a full conjugate basis.
The final accounting must compare them to direct square
enumeration, including the terms carrying a denominator.

* Predict the identity
  \(\Delta J_r=z^{B/4}E(z)^{12}R(z,z^B)\),
  where \(R(x,y)=\theta(x;y^2)/\theta(xy;y^2)\) and
  \(\theta(u;q)=\prod_{n\ge0}(1+u q^n)(1+q^{n+1}/u)\).
  Verify by independent square, Euler and Lambert
  calculations for \(B=8,16,32,64,128\) through
  \(16B^2\) or 32,768, whichever is smaller. Verify the
  cancellation after multiplying by \(\Theta_B\).
* Check the general Kronecker formula below for every
  dyadic \(D\mid B,\ D\ge2\), every residue and 257 high
  coefficients where the truncation permits. Require
  exactly one identically zero residue when \(D=B\)
  and none at smaller D. Use separate Euler products for
  this check. Require a failure of the expression with
  the universal Euler multiplier removed.
* For \(4\le D\le B/2\) predict rank \(D/4\) on the two
  high indices of \(E^{12}R\), including the low carry on
  the second index. Check every low class using rows through
  \(2D\) and columns through \(B/2+1\). Also test \(D=B\)
  in class zero with rows and columns through \(2B\),
  predicting rank \(B/4-1\). Compare with and without the
  carry. For these checks use \(B=8,16,32,64\). Full rank
  of this intermediate representation does not settle the
  complexity of the scalar coefficient.
* Compare the proposed scalar triangular-residue calculation
  against literal coefficients in each of the five panels
  at all indices from zero through \(2B^2-1\) or 2,047,
  whichever is smaller. Also check shift analogues
  \(B=2^{2j-1},\ j=2,\ldots,4,\ M=X^2/(4B)\)
  for every positive enabled multiple X of \(2^{j+1}\)
  with \(M<2B^2\), retaining only integral M and indices
  in the first check's truncation. Test the paired formula
  separately on direct odd-square counts at \(N=4BM+1\).
  Measure work and include the size of the shared denominator
  table. Reject any numerical identity on one discrepancy.
  These are exact coefficient controls with no training,
  selection, holdout labels or physical prime assertions.

## Cancelling the denominator in the paired query

Let \(\Theta_A=\sum_{k\in\mathbb Z}z^{Ak^2+k}\), write
\(\partial=z\,d/dz\), and take \(A=2^r,\ B=2A,\ r\ge2\).
By the [level identity](gfn_theta_tower.md#a-recursion-at-every-level),
\[
 \Theta_B^2=(1+L_r)\Theta_A,\qquad
 (\Theta_B\Delta J_r)^2=\Theta_B^2\Delta W_r
                       =\Delta\,\partial\Theta_A .
\]
Putting \(k=2l-1\) in the odd part and using the Jacobi
identity \(\Delta=z E(z)^{24}\) gives
\[
 \Theta_B\Delta J_r
 = z^{B/4} E(z)^{12}\Phi_B,\quad
 E(z)^{12}=\sum_{t\ge0} z^{2t(t+1)},\quad
 \Phi_B=\sum_{l\in\mathbb Z} z^{B l(l-1)+l}.
\]
The triple product on \(\Phi_B,\Theta_B\) cancels
\(E(z^{2B})\), giving the proposed ratio
\(\Phi_B/\Theta_B=R(z,z^B)\).

Thus a coefficient at M in the paired query counts
\[
 N=4BM+1=(1+B(2l-1))^2+2B(2t+1)^2
\]
modulo two. Every admissible positive odd first leg has
a unique sign of this form, since its square is
\(1+2B\bmod4B\). For \(N=X^2+1\) the signed leg lies in
\((-X,X)\) and the allowed l form one interval. This
direct scan of length within one of \(X/B\) is the same
odd-square scan obtained by using the target congruence
first. It bypasses the denominator entirely.

## Every dyadic section as a theta quotient

The bilateral Lambert identity of Kronecker in the required
normalization is
\[
 \sum_{n\in\mathbb Z}\frac{u^n}{1-vq^n}
 =\frac{E(q)^2\theta(uv;q)}{\theta(u;q)\theta(v;q)}
\]
after reduction modulo two. Before reduction all products
use minus signs. To verify it over the complex numbers,
take \(|q|<|u|<1\) and compare both sides as functions of v.
They have matching simple poles at \(q^\mathbb Z\), since
\(\lim_{v\to1}\theta(v;q)/(1-v)=E(q)^2\) and both satisfy
\(f(qv)=u^{-1}f(v)\). Their difference is holomorphic on
the punctured plane. Every Laurent coefficient vanishes
by this functional equation. In the following monomial
specializations the negative powers are first moved to the
numerator so all expansions are locally finite integral
Laurent series. One may then reduce the coefficients.

Taking \(u=y/x,\ v=y,\ q=y^2\) gives
\[
 R(x,y)=E(y)^{-6}\sum_{n\in\mathbb Z}
                      \frac{x^{-n}y^n}{1+y^{2n+1}}.
\]
Here \(\theta(y;y^2)=E(y)^{-2}\) after reduction. Equivalently,
\[
 R(z,z^B)=E(z^B)^{-6}
 \sum_{n\ge0}\frac{z^{(B-1)n}+z^{(B+1)n+1}}
                    {1+z^{B(2n+1)}}.                         \tag{1}
\]

For dyadic \(D\mid B,\ D\ge2,\ 0\le c<D\), set
\(p=B/D,\ y=z^p\) and
\(R_c(z)=\sum_{i\ge0}[z^{Di+c}]R(z,z^B)\,z^i\).
The relevant bilateral indices are precisely \(n=Dl-c\).
Applying the same identity with
\(u=y^D/z,\ v=y^{1-2c},\ q=y^{2D}\) yields
\[
 \boxed{\displaystyle
 R_c(z)=
 y^{-c} E(y)^{4D-6}
 \frac{\theta(y^{D+1-2c}/z;y^{2D})}
 {\theta(y^D/z;y^{2D})\theta(y^{1-2c};y^{2D})}.}            \tag{2}
\]
All D sections share the first denominator, regardless of
D. Indeed \(y^D/z=z^{B-1}\) and \(y^{2D}=z^{2B}\).

For \(0<e<2B\), \(\theta(z^e;z^{2B})\) has constant
term one, while replacing e by \(-e\) multiplies by
\(z^{-e}\) in characteristic two. An exponent of zero
makes the product zero. In (2) the only such case is
\(D=B,\ c=B/2\) in the numerator. Hence this entire
section vanishes. All other leading orders are
\[
 v_c=\begin{cases}
       0&c=0,\\
       p(c-1)&1\le c\le D/2,\\
       p(D-c)-1&D/2<c<D .
      \end{cases}
\]
These sections remove arbitrarily many low bits in one
formula. They refer to the ratio R before multiplying by
the triangular series.

## Evaluating one isolated coefficient

For \([z^M]\Delta J_r\) put \(m=M-B/4\) and return zero
when \(m<0\). Assume \(M<2B^2\) and define
\(K=\lfloor m/(B-1)\rfloor\). Store
\(p_i=[y^i]E(y)^{-6}\) through K, once for a common cutoff.
By (1), each offset u is \(-n\) or \(n+1\) with
\(0\le n\le K\), and
\[
 m=2t(t+1)+u+B\big(n+(2n+1)a+i\big),\qquad t,a,i\ge0 .
\]
The nonnegative remaining block index is at most
\(\lfloor(m+K)/B\rfloor=K\). In particular \(u\equiv
m\bmod4\). Iterate just those u in \([-K,K+1]\), taking
\(n=\max(-u,u-1)\).

For each u the necessary triangular congruence is
\[
 \frac{t(t+1)}2\equiv\frac{m-u}4\bmod P,\qquad P=B/4.
\]
There is a unique solution \(t_0\) in \([0,P)\). Starting
at zero for modulus one, at each doubling \(p\to2p\) the
two prospective solutions \(t,2p-1-t\) have triangular
numbers differing by p modulo \(2p\). The two halves
therefore give the desired permutation inductively.
The period modulo P divides \(2P\). Since \(M<2B^2\)
forces \(t<B\), it suffices to check
\(t_0,2P-1-t_0,2P+t_0,4P-1-t_0\). Put
\(l=(m-u-2t(t+1))/B-n\) for each. Add the table entries
\(p_{l-(2n+1)a}\) with \(a\ge0\) until the index is negative.

This costs \(O((K+1)\log B)\) triangular lift steps on
integers with \(O(\log B)\) bits, and
\(O((K+1)\log(K+2))\) table accesses by the harmonic sum.
The table needs \(K+1\) bits before work space. Its
construction can use the generalized pentagonal formula
and binary polynomial inversion by doubling precision,
\(O(\log(K+2))\) polynomial products of size at most
\(K+1\). This is a direct scalar method for the isolated
function. The considerably shorter paired scan above
applies when the outside \(\Theta_B\) is present.

## Exact rank after identifying the two variables

For the product \(E(z)^{12}R(z,z^B)\) at a residue a
modulo D, consider the matrix on the two high indices
before summing on the requested diagonal. A low triangular
residue t is divisible by four and forces
\(c=(a-t)\bmod D\) in the ratio. The matrix is the sum of
the corresponding outer products of triangular section t
and ratio section c. To place the low carry in the column
index, multiply \(R_c\) by \(z^{[c>a]}\). The same ranks
below hold without that shift.

For \(4\le D\le B/2\) the rank is **exactly \(D/4\)** even
with rows through \(2D\) and columns through \(B/2+1\).
Indeed, the \(D/4\) triangular sections have private rows.
Take the triangular indices \(k=D/4,\ldots,D/2-1\). Their
exponents \(2k(k+1)\) run once over the allowed residues
by the permutation proof and reflection. The adjacent gaps
are at least D in both directions, so their high buckets
contain no other triangular exponent. On the ratio side the
required c all equal a modulo four. Their leading orders
above are distinct even with the carry. Inside either arm
the spacing is at least \(4p\). For a collision between
\(1\le c_1\le D/2<c_2\), the equation would require
\[
 p(D-c_2-c_1+1)=1+[c_1>a]-[c_2>a]\in\{0,1\}.
\]
Since \(p\ge2\), the left side would have to be zero,
impossible for \(c_1=c_2\bmod4\). If \(c=0\) occurs, its
zero order is unique among multiples of four. The same
argument with no carry uses one on the right. These
leading positions lie within the indicated column cutoff.

For \(D=B,\ a=0\), the exact rank is **\(B/4-1\)** through
rows and columns \(2B\). The absent section costs one.
The remaining nonzero multiples of four pair c and \(B-c\)
for \(0<c<B/2\). After the leading factor \(z^{c-1}\)
their units have the same numerator and common factors
by (2), with respective remaining denominators
\(\theta(z^{2c-1};z^{2B})\) and \(\theta(z^{2c+1};z^{2B})\).
Their sum therefore has order \(3c-2\), since the first
different factor is at \(2c-1\). Retain one member of
each pair and the sum. The two lists of orders \(c-1\)
and \(3c-2\) are distinct even modulo four between lists,
and all remain positive and distinct if the same carry
one is added. Section zero starts at zero. This proves
the rank by independence on both sides. Neither rank
bounds methods restricted to a single scalar.

## Physical size and replay

At the [shift-48 target](gfn_circle_large_shift.md#candidate-supply-and-proof)
take \(j=J=55532140,\ r=2j-2,\ B=2^{111064279}\).
Then \(M=X^2/(4B)\) is integral, \(2^{221128525}\le M<2B^2\).
The full dyadic divisor of \(M-B/4\) is \(D=2^{90262311}\).
The preceding matrix rank is \(2^{90262309}\), and its
finite rectangle fits below the high cutoff
\(\lfloor(M-B/4)/D\rfloor\). The isolated scalar table has
at least \(2^{110064246}\) bits. The paired scan still
requires at least \(2^{55032124}\) positions by the
interval length \(X/B\). This term alone illustrates the
cost of literal expansion. Cancellation between different
weights or another single-index formula could avoid it.

Run the [checker](gfn_theta_product.py) locally.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_product.py
~~~

The independent square and Lambert comparisons covered
87,045 indices. All 481 nonzero classes matched (2), and
all 481 rejected omission of the Euler multiplier. Five
classes vanished identically to the cutoff, exactly as
predicted. All 216 matrix ranks agreed. The 6,784 isolated
indices and 165 matched squares, including 34 marked
paired coefficients, used a combined 70,369 residue lifts
and 328,848 table probes. These include overlapping checks.
On one Apple M4 process with Python 3.14.6 the complete run
used .20 CPU seconds, .22 wall seconds and 18,137,088
bytes peak RSS. No GPU or cloud. Independent external
review of the section argument is pending.

There is zero additional campaign cost saving. The
[matched price](gfn_wave_valuation.md#results-at-the-two-matched-budgets)
is 112,812.853202 T4-years at .500088250031 modeled
discovery and proof probability, including retries and
independent replay. The shift-48 [stressed allowance](gfn_circle_large_shift.md#annual-performance-requirement)
is 6.295648 seconds per input. The next test should
use the common denominator in (2) to combine several
weighted terms before any high-index arithmetic.
