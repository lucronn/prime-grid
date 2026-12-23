# Limits on extracting parity from modular inverses

Put \(m=332192808\), \(X=2^m\), \(N_k=1+kX\). Unordered factor pairs
\(1\le r<s\) of a nonsquare \(N_k\) are counted by \(\tau(N_k)/2\).
Each pair has \(s\equiv r^{-1}\pmod X\). One approach to summing the
parity is to impose the inverse congruence in stages, compressing each
stage before imposing the remaining bits. The following bounds concern
two specific intermediate representations. They allow direct calculation
of the sum by another route or cancellation between different pairs.

## Rank of a partial inverse test

Fix any \(1\le k<2^{30}\) with \(k\equiv1\pmod6\). Define

\[
 \ell=8192,\quad h=256,\quad T=2^\ell,\quad t=2^{m/3-\ell},
 \quad Q=t^3=2^{m-24576},\quad B=2^{28},\quad b=m/3+10.
\]

Let \(F_k(r,s)\) be 1 precisely when the positive integers \(r,s\) meet
all of these tests.

* \(1<r<s\) and \(0\le rs-N_k<2^{m-h}\).
* \(rs\equiv1\pmod Q\) and \(rs\equiv2\pmod3\).
* Every prime divisor of \(rs\) exceeds \(B\).

The inverse constraint checks 332,168,232 low bits. The size test fixes
the leading quotient \(k\) and 256 additional bits of the gap. The
remaining 24,320 bits can still change the result of the final equality.

Build a matrix with entries \(F_k(r,s)\). Index the rows by the low
\(b\) bits of each coordinate and the columns by the two high parts.
The rank **exceeds \(2^{7825}\) over every field**, including the binary
field used for parity. In particular, an exact sum of products of a
function of the two low parts and a function of the two high parts needs
more than \(2^{7825}\) terms at this stage. This restriction concerns an
explicit separated representation. Symbolic evaluation, a different bit
order, or imposing the full equation before forming this matrix could
change the cost.

### Identity submatrix

Take integers \(a\equiv1\pmod6\) in the real interval

\[
 T k^{1/3}\le a<T(k+2^{-h})^{1/3}.
\]

The length exceeds \(2^{\ell-h-22}=2^{7914}\), since the derivative
of \(x^3\) on \([1,2^{10}]\) is bounded by \(3\cdot2^{20}<2^{22}\).
Define

\[
 r_a=1+ta,\qquad s_a=1-ta+t^2a^2,\qquad r_as_a=1+Q a^3.
\]

The interval gives the size test. Since \(m/3-\ell\) is even and
\(a\equiv1\pmod6\), the product is 2 modulo 3. Both coordinates are
odd, \(1<r_a<s_a\), and \(r_a<2^b\). Also \(s_a<2^{2b}<Q\). For
distinct \(a'>a\), the separation
\(s_{a'}-s_a=t(a'-a)(t(a'+a)-1)\ge t^2T>2^b\)
makes their high parts distinct.

Keep only the \(a\) passing the trial-prime test. Use the row for
\((r_a,s_a\bmod 2^b)\) and the column for
\((0,\lfloor s_a/2^b\rfloor)\) for each retained \(a\).
A mixed entry keeps \(r_a\) fixed and splices in another high part of
\(s\). This gives a different integer below \(2^{2b}<Q\).
Only \(s_a\) is the inverse of \(r_a\) in that range. All mixed entries
are therefore zero and all diagonal entries are one.

### How many diagonal entries survive trial division?

There are \(n>2^{7914}/6-1\) consecutive choices in the progression
\(a\equiv1\pmod6\). For each prime \(5\le p\le B\), the polynomial
\(1+Q a^3\) eliminates \(\rho_p\le3\) residue classes. For any subset
of such primes the Chinese remainder theorem gives the simultaneous
count to within \(\prod_p\rho_p\) of \(n\prod_p(\rho_p/p)\), with
products over that subset. The ideal surviving fraction satisfies

\[
 \prod_p(1-\rho_p/p)
 \ \ge\ \prod_{j=5}^{B}(1-3/j)
 \ =\ \frac{24}{B(B-1)(B-2)}>2^{-84}.
\]

Bonferroni inclusion-exclusion through subsets of size 255 gives a
lower bound. For ideal independent classes, the size-256 term bounds
the gap to the ideal product. It is at most
\((\sum_p\rho_p/p)^{256}/256!\), which is below \(2^{-190}\) because
\(\sum_p\rho_p/p\le3\sum_{j=5}^B1/j\le3\log(B/4)<55\).
The total integer rounding error in the truncated sum is bounded by
\(\sum_{j=0}^{255}(3B)^j<2^{7680}\). Thus more than

\[
 (2^{7914}/6-1)(2^{-84}-2^{-190})-2^{7680}>2^{7825}
\]

diagonal entries survive. This count applies to the partial congruence.
It gives no lower bound on the number of divisors of \(N_k\).

## Low-bit polynomial features of the exact inverse graph

Now impose \(rs=1+Xk\) exactly and let \(k\) vary with
\(k\equiv1\pmod6\), \(2^{30}<r<\sqrt X<s<X\). Consider testing the
window \(1\le k<K\) for any \(2^{27}\le K\le2^{30}\), before a sieve.
A pointwise test using only small residues of integer-valued rational
polynomials on this graph has a separate obstruction.

Let \(p=1073741971\), \(k_0=128280337\) and \(q=(1+Xk_0)/p\).
The residue \(X\bmod p=1027712821\) verifies exact division.
Here \(p>2^{30}\), \(k_0\equiv1\pmod6\), and
\(\sqrt X<q<X/2\). Write \(u=2^{m/3}\), \(e=m/6-66=55365402\).
For \(0\le a\le2^e\), put \(z=6a\). Then

\[
 \begin{aligned}
 r&=p+p^2u z,\\
 s&=q-u z+pu^2 z^2,\\
 rs&=1+X(k_0+pu k_0 z+p^3 z^3).
 \end{aligned}
\]

The bounds \(p<2^{31}\) and \(z<2^{e+3}\) give
\(p^2uz<\sqrt X/2\) and \(pu^2z^2<X/2\). Thus the whole curve stays
in the graph. Only \(a=0\) lies inside the desired window.

Let a feature be \(P(r,s,k)\bmod 2^v\), where \(P\) is a rational
polynomial of positive total degree \(d\) taking integer values on the
graph. On this curve its degree in \(a\) is at most \(3d\). If

\[
 v+\lfloor\log_2(3d)\rfloor\le e,
\]

the feature agrees at \(a=0\) and \(a=2^e\). Indeed, under this bound,
the consecutive integer values suffice to give integer coefficients
in the Newton basis \(\binom{a}{j}\), from successive finite differences.
For \(1\le j\le3d\),
\(v_2\binom{2^e}{j}=e-v_2(j)\ge v\) because
\(\binom{2^e-1}{j-1}\) is odd.
Consequently any combination of features meeting this inequality fails
to distinguish those endpoints. This argument allows direct comparisons
of the full carry and methods that use additional information.

## Checks

Run `rtk proxy nice -n 19 python3 -B check.py` in this directory.
The replay checks the full exponents and numerical inequalities using
small integers, constructs all 3,353 entries of three scaled matrices,
checks the identity pattern and computes the binary ranks 55, 18 and 2
by elimination. It also verifies the full-size factor witness by modular
arithmetic and the inverse curve on 257 small points.
[Replay code](check.py) · [Recorded results](result.json)
