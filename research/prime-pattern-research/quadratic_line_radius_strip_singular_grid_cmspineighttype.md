# A binary center for eight factors and an eight-label obstruction

## Protocol · 2026-12-19

For the [four-bit ordered product](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md)
test two position actions. Predict that only one binary
multiplicity pattern contributes, and recover it independently
by translating the eight positions in \(\mathbb F_2^3\) and
applying a triangular group. Keep every allowed coincidence
of factors, both character choices, the signed parent and
selection at five. Check complete shells \(K=3,\ldots,6\)
then \(7,\ldots,10\). Use direct enumeration of the ordered
tuples through \(K=5\), the permutation orbit sizes and the
binomial product throughout. Test disallowing mergers,
removing the fourth power, and omitting the selector.
Reject an identity on any discrepancy.

Try to express the bit pointwise by a finite XOR of products
with at most three free ordered factors and arbitrary joint
periodic weights. Test a separating XOR of eight labels.
For an actual-shell witness prescribe \(w=5\bmod80\),
\(K=47,49,\ldots,55\), and possible extra prime powers
\(281,241^2,41^4\). Seek a common shell where the remaining
factor in each of the eight cases has a small prime certificate.
This is an existence test for an obstruction. Use one local
low-priority core.

## Position permutations

Write \(H=2K+3\), \(N=2^H-w^2>0\), \(w=1\bmod4\), and
\(S=[N\bmod5\in\{2,3\}]\). Then \(N=7\bmod8\).
Let \(\tau_8\) count ordered products of eight positive
integers including ones. A multiset of factors with distinct
values having multiplicities \(m_i\) has orbit size
\[
  B=\frac{8!}{\prod_i m_i!},\qquad
  v_2(B)=\sum_i s_2(m_i)-1
\]
by the binary digit-sum formula for factorials.
As \(N\) is nonsquare, some multiplicity is odd.
Expand the multiplicities into their binary powers.
A partition of 8 into powers of two containing a unit
requires at least four terms, with equality only at
\(4+2+1+1\). Pairing equal powers until one reaches 8
shows this immediately: the unit must undergo three
mergers to reach 8. The same proof at \(2^m\) gives
\(1,1,2,\ldots,2^{m-1}\) as the unique shortest pattern.

Thus \(8\mid B\) and the only orbits contributing to
\(\tau_8/8\bmod2\) have these four binary parts.
The values at multiplicities four and two may coincide
with one another or either single. The singles are distinct,
since each comes from its own odd multiplicity. Reading
the binary digits recovers the four values uniquely up
to swapping the singles. Therefore
\[
 \boxed{\displaystyle
 S\,\tau_8(N)/8\equiv S\!\!\sum_{a^4 b^2 c d=N,\ c<d}1\pmod2.}
\]
All variables are positive. Since \(cd=7\bmod8\) and every
prime factor of the label is \(1,7\bmod8\), either
\(c=1\bmod8\) or \(c=7\bmod8\) may replace \(c<d\).
This recovers the two unrestricted square dilations.

## A different action with a canonical center

Index the slots of an ordered factorization \(f\) by the
eight binary vectors \(v\). Set
\[
   B_4(f)=\bigoplus_{f(v)=3\bmod4} v.
\]
An odd number of slots occur in this sum. Translating the
array by \(t\) adds exactly \(t\) to the center. This gives
a unique centered representative \(B_4=0\) of every free
translation orbit, with \(\tau_8(N)/8\) representatives in
all. On selected labels the same argument works with
\(B_5\), the XOR over factors nonsquare modulo five.

The upper unitriangular group over \(\mathbb F_2\) preserves
the centered set and has order eight. Its nonfixed orbits
have even size. Its orbits on **positions** are
\[
 \{0\},\ \{e_1\},\ e_2+\langle e_1\rangle,\
 e_3+\langle e_1,e_2\rangle .
\]
The fixed arrays have values \(d,c,b,a\) on these orbits.
The last orbit has XOR zero, the two-element orbit has
XOR \(e_1\), and hence \(B_4=0\) precisely when
\(c=b\bmod4\). The singles have opposite signs modulo
four, so this selects one order. For \(B_5\) select the
singleton with the same quadratic character at five as
\(b\). These are two ways to orient the same surviving
multisets.

For the actual signed parent \(w=w_0+2^{j+1}i\), multiply
each surviving count by \(8S(-1)^i\) and sum modulo 16.
This equals the signed \(\tau_8\) sum. The sign disappears
at this modulus, while the progression and selector still
determine which labels enter. Only this bit is recovered.

## A limitation even for arbitrary periodic weights

Allow a finite XOR of terms of the form
\[
  T(N,w)=\sum_{d_1^{\lambda_1}\cdots d_t^{\lambda_t}=N}
       A(d_1,\ldots,d_t,N,w)\pmod2
\]
with fixed positive integer exponents, ordered positive
variables and any joint table of residues. On the witness
below all weights can depend arbitrarily on residues
modulo 40, and on the common height, parent, selection
and sign. Equality and inequality between variables in
the sense \(d_i=d_j\) or \(d_i\ne d_j\) are allowed by
merging exponents and expanding complements. Numerical
order tests such as \(d_i<d_j\) in general lie outside
this model.

Take primes \(q_1,q_2,q_4\) all one modulo 40 and eight labels
\[
      N_U=P_U\prod_{j\in U} q_j^j,\qquad U\subseteq\{1,2,4\},
      \qquad P_U\text{ prime},\quad P_U=7\bmod40 .
\]
The primes \(q_j\) are distinct. The target XOR is one:
the empty set gives a prime and every other label has
at least two prime exponents outside \(8\mathbb Z\).
To place \(P_U\), a term must have an exponent one.
Whichever slot receives it determines the whole residue
vector, because all \(q_j\) are one modulo 40. Thus
\[
   T(N_U,w_U)=C\prod_{j\in U}h(j),\qquad
   \sum_{i\ge0}h(i)x^i=\prod_a(1+x^{\lambda_a})^{-1}
                      \quad\text{over }\mathbb F_2,
\]
with \(C\) independent of \(U\). The XOR of this term
is \(C\prod_{j=1,2,4}(1+h(j))\).

* An odd number of unit exponents gives \(h(1)=1\).
* With two unit exponents, \(h(2)=1\) unless the
  remaining slots contain an odd number of twos.
* With two ones and a two the series is \(1/(1+x^4)\).
  A fourth slot of degree at least three can cancel
  \(h(4)=1\) only if its degree is four.
* Four ones also give \(h(4)=1\).

Every term of width at most three therefore vanishes in
this XOR, regardless of how many such terms are combined.
At width four only **\(1,1,2,4\)** can contribute.
On the full selected congruence class, for weights
depending on factor and label residues of any fixed finite
periods, choose \(P_U=7\) and the \(q_j\) one modulo the
common multiple of the periods and 40. Infinitely many
such primes exist by Dirichlet's theorem. This abstract
version concerns functions of \(N\) and its factors.

### Inside one actual signed shell

Here \(K=49,\ H=101,\ j=2,\ w_0=5\), and
\((q_1,q_2,q_4)=(281,241,41)\). Each \(w=5\bmod80\)
has positive progression sign. All eight labels are
selected, including the negative signed coordinate.

| \(U\) | \(w_U\) | \(P_U\) |
|---|---:|---:|
| empty | 1592262918128805 | 8401228670835682727 |
| 1 | -1592262916831035 | 14737307193973904767 |
| 2 | 1592262913267685 | 266675219748092167 |
| 4 | 1592252748533525 | 11460715854597736807 |
| 1,2 | 1592246771396165 | 3150553760788346207 |
| 1,4 | 1590906329932245 | 5438335777800597247 |
| 2,4 | 1188677336452645 | 6838451781615092647 |
| 1,2,4 | 1031907186940085 | 31884526350605087 |

The replay lifts the small roots in the progression and
uses recursive Lucas tests on the remaining factors.
For every prime \(p\mid n-1\) it checks a base \(a\) with
\(a^{n-1}=1\bmod n\) and
\(\gcd(a^{(n-1)/p}-1,n)=1\). Every prime divisor of \(n\)
therefore has multiplicative group order divisible by
\(n-1\), which proves primality. Trial division supplies
the small factors of \(n-1\) and the remaining factor,
if any, must itself be certified.

The obstruction concerns a single pointwise rule on
these eight labels. A method using cancellation across
the entire requested progression could still bypass it.

## Price and replay

An explicit scan remains too long. The scheduled
\(W=37{,}000{,}000\) start at index zero is selected and
has \(|w|<2^K\). Thus \(N>7\cdot2^{2K}\).
Even with \(a=c=1\), testing \(1\le b<2^K\) in the
single class \(b=1\bmod40\) requires more than \(2^{K-6}\)
indices before testing \(b^2\mid N\). These pass the
center orientation and fixed residue restrictions.
At a hypothetical \(10^{15}\) such checks per second,
the [two-layer budget](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md)
of 7.0209–8.0225 T4-days per answer buys fewer than
\(2^{70}\) checks. This prices a direct loop only.
There is no measured gain for the 24-answer schedule.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspineighttype.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspineighttype.py)
checked 8,692 multisets, 7,267 survivors, 4,384 ordered
tuples and 548 centered representatives. Both descriptions
matched at 2,885 labels, 1,731 selected, and all 4,072
signed parents. The five-character center changed the
orientation 1,123 times. Forbidding coincident values
changed 505 selected bits. Dropping the fourth power
changed two. Removing selection changed 313 bits.
The sign control changed 894 parent sums modulo 32
and none modulo 16. All 56 truncated local exponent
patterns and the eight certified labels matched.
The two runs used **.30 M4 CPU seconds**, .32 wall and
24,215,552 bytes peak RSS. No production powers, training,
accelerator or cloud. A next test would require a weight
that uses more than fixed residues or cancellation
between distinct labels.
