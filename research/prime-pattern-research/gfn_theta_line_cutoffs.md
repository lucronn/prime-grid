# Arbitrary combinations of radical cutoffs

## Protocol before testing · December 21, 2026

Allow separate binary weights for every slot and every
squarefree modulus in the [low radical sum](gfn_theta_line_radical.md).
Include arbitrary XORs of intervals at different cutoffs,
even those leaving just one composite modulus in the
top half. At each nonempty r maximal under divisibility,
use its largest prime p. Predict at least
\(\varphi(r/p)(\lceil p/h_r\rceil-1)\) primitive
frequencies, where \(h_r\) slots have odd weights at r.
Try to prove full column rank after collapsing the
constant columns at one. Test all combinations of
two slots on \(r=5,7,11,35,55\), including the
vanishing projection. Use a disjoint combination
of repeated odd prime factors across three moduli
for a larger check. Test why requiring maximality
is necessary, and compare a sparse surviving composite
and dense maximal sets. Reject if any rank bound fails.

If the only purpose of varying the cuts is to make
the unknown high contribution disappear algebraically,
test indistinguishability on formal inputs at fixed
small cut, using a prime and a product of two larger
primes with the same mod-three residue. Seek an example
among eligible small high-shift inputs. Restrict this
last control to the information in the short incidence
lists. No lower bound on the complete prime decision
is inferred. Keep to .5 local CPU seconds.

## Independence and a lower bound for every fixed filter

Use the [same range of starts](gfn_theta_line_signature.md#a-shorter-common-table)
and \(X=2^{222212},\ Y=2^{26},\ n=5420000\).
For each squarefree \(1<r\le X\) supported on primes
above Y, and each slot j, take a column
\[
          f_{r,j}(i)=[r\mid 1+F(w_0+6i)k_j].
\]
Take one extra constant for \(r=1\), since all slots
coincide there. The fixed multiplier F is supported
on the wheel. Each column is a single impulse per
period r, and for fixed r and every prime \(p\mid r\)
the slot classes are distinct modulo p. This uses
\(k_j=1+3j<Y\) and \((6F,p)=1\).

For arbitrary fixed binary coefficients let \(h_r\)
be the number of active slots at r. Call r maximal
if \(h_r>0\) and no larger active modulus is its
multiple. Write \(p\) for its largest prime and
\(m=r/p\). Then the homogeneous binary recurrence
order of the output as a function of i is at least
\[
 \sum_{\text{maximal }r>1}
        \varphi(m)\big(\lceil p/h_r\rceil-1\big).             \tag{1}
\]
In particular all these columns and the single
constant are linearly independent on the actual finite
start interval.

To prove (1), use CRT coordinates modulo m and p
and diagonalize shifts over a splitting field of
characteristic two. At any primitive frequency on
the m coordinate, each selected impulse acquires a
nonzero scalar and remains at its own distinct p
coordinate. This also covers \(m=1\). The p-vector
has h nonzeros with \(h=h_r<p\). A basis of shifts
must cover all p coordinates. The span therefore has
dimension at least \(\lceil p/h\rceil\), and its
dimension equals the number of nonzero frequencies
by the [shift argument](gfn_theta_line_shared.md#scalar-prefixes-and-the-limit-of-the-obstruction).
Discard the possible constant on p. The remaining
frequencies have exact order mp by coprimality.
No other active modulus can contribute at any one of
them because that would require a multiple of r.
Different maximal moduli have disjoint exact orders.
This proves the sum and its positivity in every
nonconstant case.

Every output has a common annihilator of degree
at most \(X(X+1)/2\) by multiplying the individual
period polynomials once per modulus. The available W
exceeds twice this degree. Both column independence
and the recurrence lower bound thus transfer to
the finite interval by propagation of zeros, as in
the [preceding finite proof](gfn_theta_line_shared.md#a-genuine-subfamily-with-many-independent-columns).
An affine intercept changes only the constant term.

If even one active modulus exceeds \(X/2\), it is
maximal. Each r has at most 8,546 prime factors,
so \(\varphi(m)/m\ge1-8546/Y>.99\).
Also \(h_r<2^{23}<p/8\), whence the factor involving
p is at least \(p/h_r-1>7p/(8h_r)\). Thus even a
single such modulus, including a composite, forces
order above \(2^{222187}\). This covers arbitrary
fixed XORs of low sums at several cuts and on different
intervals of slots. To lose a column entirely the
combined incidence weights must cancel at that
column, apart from the duplicate constants.

## What cancellation remains possible

Maximality matters. For the same slot with moduli
5 and 35, the primitive fifth frequencies cancel.
Over a period of 35 the class at five has seven
identical contributions at a fifth root, equal in
characteristic two to the single contribution from
the class at 35. The primitive 35th frequencies stay
present. A varying cutoff can cancel selected terms
just by visiting them twice. The rank calculation
neither restricts a nonlinear decision at one start
nor controls frequencies of the unknown high pairs.

A low list alone can also miss the prime bit. At
\(H=2^{16}\), the slots \(k=1,7\) give the prime
65,537 and \(458753=79\cdot5807\). Both are two
modulo three, with shift exceeding the square-root
requirement, and have just one as a divisor through
55. This small witness concerns observations of the
divisors alone, without using the known indices as
additional predictors. The full-size panel has yet
to yield any physical prime labels.

## Reproduction and next step

The [controls](gfn_theta_line_cutoffs.py) use exact
polynomial gcds at primitive roots, a separate direct
column elimination and selected Hankel ranks. In
combining contributions at an order dividing a period,
the repetition count in the common period is odd.
This lets the checker simply reduce the impulse
positions modulo that order before taking the gcd.

| Moduli | Slots | Masks | Rank with constant | Tight maximal terms | Vanished nonmaximal terms |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5, 7, 11, 35, 55 | 2 | 1,024 | 11 | 1,312 | 576 |
| 143, 187, 221 | 3 | 512 | 10 | 576 | 0 |

All 32 selected Hankel checks passed. Direct small
trial division confirmed the equal lists and the two
labels. Independent hand review confirmed the primitive
frequency argument and the single-constant qualification.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_cutoffs.py
~~~

M4 .08 CPU / .11 elapsed seconds, peak 18,563,072
bytes. No cloud, accelerator or physical prime tests.
The [annual budget](gfn_theta_line_signature.md#price-controls-and-scope)
requires a calculation at the one chosen start.
No campaign savings. Next test a complementary sum
that works directly on the common coefficients k,
charging any carry terms where the radical order and
the ordinary size order disagree.
