# Direct inversion of the packed circle quartic

## Protocol before checking · December 21, 2026

Given \(N=1+Qw,\ Q=4^h,\ h\ge2\), use the
[two-color query](gfn_theta_strip.md#a-quartic-for-the-two-bits)
or the [periodic version](gfn_theta_period.md#periodic-quartic-and-a-necessary-size-for-collisions).
Normalize the quartic as \(V+\eta V^4=\Delta\) with
\(\Delta=\sum_{a>0,\ a\ {\rm odd}} z^{a^2}\). Seek the
one coefficient \([z^N]\Delta V\) by reversion, including
its differential. Check whether expanding only one
section of the inverse saves any of the component costs.
The alternate hypothesis is that a substitution which
retains the original inverse odd-square coefficients
must reproduce exactly the component weights.

* Independently invert \(\Delta\) and V through degree
  4,097, using \(\eta=1\), an order-five point of
  \(\mathbb F_{16}\) and a point of multiplicative order
  15. For the last point \(\eta^Q\) varies with h.
  With \(E(v)=v/V^{-1}(v)\), test
  \([v^{N-2}]E^N\) against the original marked square
  pairs for every \(1<N\equiv1\bmod16\) through 4,097.
  Require failures if the Jacobian is suppressed.
* For the same N test every \(Q=4^h\mid N-1,\ h\ge2\).
  Compare the single section \([v^{Qn-1}]E\) with
  the binary sections of \(W(u)=u/\Delta^{-1}(u)\).
  Require the correction at the last folded level
  and the twist of the field point by Q. Check every
  term in range, even for n not an odd square.
  Compare every contracted value at the chosen w with
  direct scalar counts, and compare the entire last
  section against a signed unary series.
* Independently verify the support of the negative
  binomial weights after direct substitution for every
  \(0\le k\le4095\) by Pascal recurrence. Require
  equality with the original circle weights term by
  term. Test omitting all terms above h, both on the
  range with a proved size cutoff and on a longer range
  with actual discrepancies. Measure the first possible
  nonzero degree of each binary section by a square
  congruence. Require at least one equality in the
  lower bound and report any systematic extra zeros.
  Price the work of an explicit universal table and
  the remaining single-index computation separately.
  No physical labels, training or speed credit for
  series identities.

## Reversion with its differential

Work over a field of characteristic two. Let \(Z=V^{-1}\)
and \(T=\Delta^{-1}\) denote compositional inverses.
In this note \(W(u)=u/T(u)\), \(E_\eta(v)=v/Z(v)\).
The odd squares are one modulo eight, so \(W\) has
support on multiples of eight. The defining identities
give
\[
 E_\eta(v)=\frac{W(v+\eta v^4)}{1+\eta v^3},
 \qquad zV'(z)=z\Delta'(z)=\Delta(z).
\]
Hence by the change of residue variable \(v=V(z)\),
\[
 [z^N]\Delta V=\operatorname{Res}_v v Z(v)^{-N}\,dv
               =[v^{N-2}] E_\eta(v)^N .
\]
Replacing \(dz/z\) by \(dv/v\) without the differential
factor introduces a spurious multiplier \(1+\eta v^3\).
For the periodic query with constant c, divide its series
by c to obtain V with \(\eta=c^3\), then multiply the
answer by c. Subtract the known endpoint in either version.

In the expansion of \(W^N\) take a term of degree \(8m\).
The substitution requires \(8m+3k=N-2\). Its multiplier
besides \(\eta^k\) is
\[
 \binom{8m-N}{k}=\binom{-3k-2}{k}
                 \equiv \binom{4k+1}{k}\pmod2 .
\]
Lucas's rule requires each set bit of k to be present in
\(4k+1\). An odd-position bit is impossible by descending
two places at a time. An even-position bit forces every
lower even bit. Precisely \(k=K_j=(4^j-1)/3\) occur,
including zero. The required degree is \(N-1-4^j\).
Using \(u=\Delta(z)\) and \(du/u=dz/z\),
\[
 [u^{N-1-4^j}]W(u)^N=[z^N]\Delta(z)^{1+4^j}.
\]
This reproduces every original circle bin with its original
weight \(\eta^{K_j}\).

## The one section needed at high valuation

Put \(Q=4^h,\ N=1+Qw,\ \theta=\eta^Q\). Define
\[
 C_{Q,j}(u)=\sum_{a\ge1}[u^{Qa-4^j}]W(u)\,u^{a-1},
 \qquad S(v)=\sum_{n\ge1}[v^{Qn-1}]E_\eta(v)\,v^{n-1}.
\]
Frobenius gives the desired scalar as
\([v^{w-1}]S(v)E_\theta(v)^w\). With \(y=v+\theta v^4\),
the exact section is
\[
 S(v)=\sum_{j=2}^{h-1}\eta^{K_j} C_{Q,j}(y)
       +\eta^{K_h}\frac{C_{Q,h}(y)}{1+\theta v^3}.
\]
To verify this, the section condition is \(8m+3k=Qn-1\).
Now the weight is \(\binom{8m-1}{k}\), congruent to
\(\binom{4k+1-Qn}{k}\) modulo two. The low \(2h\)
bits impose the same downward chain, giving
\(k=K_j+Q\ell\), \(0\le j\le h\). Since
\(8m=Qa-4^j\) with \(a=n-3\ell\), only \(j\ge2\)
survive and \(a\ge1\). The high part of \(8m-1\) is
\(a-1-[j=h]\). Its binomial coefficient at \(\ell\)
expands the power of \(1+\theta v^3\) in the displayed
formula, including top −1 at \(j=h,a=1\).
This argument also works for a negative top by taking
the low bits of its two-adic expansion.

For \(U_Q(\sum c_i z^i)=\sum c_{Qi}z^i\), each binary
section satisfies
\[
 \Delta(z) C_{Q,j}(\Delta(z))
       =U_Q\!\left(z^{-1}\Delta(z)^{1+4^j}\right).
\]
Indeed extract the coefficient of \(u^a\) on the right
in the coordinate \(u=\Delta(z)\). Pairing with
\(\Delta^{-a}\) in the constant term moves \(U_Q\)
onto this power as \(\Delta^{-Qa}\) by Frobenius.
Changing variables back to u gives
\([u^{Qa-4^j}]W\). The constant term is zero on both sides.

For \(j=h\), odd positive b with \(b^2\equiv1\bmod Q\)
are obtained exactly once as \(b=|1+Qk/2|\) for
\(k\in\mathbb Z\). Thus
\(C_{Q,h}(\Delta)=\Theta_{Q/4}=\sum_k z^{(Q/4)k^2+k}\).
For \(2\le j<h\) the underlying positive odd b and x
obey \(b^2+4^jx^2=1+Qa\), so
\(\nu_2(b^2-1)=2j\) and \(b\ge4^j/2-1\).
The unique minimal pair before imposing divisibility
by Q is \(b=4^j/2-1,\ x=1\). It gives \(Qa=4^{2j-1}\).
Consequently
\[
 \operatorname{ord} C_{Q,j}\ge
 \max(0,\lceil 4^{2j-1}/Q\rceil-1)
\]
with equality when \(2j-1\ge h\). Both division by
\(\Delta\) and its leading monomial reduce order by one.

## Extra zeros and the sharp tail cutoff

Two systematic zeros explain the first discrepancies
above the order bound at \(j=2\). For even \(h\ge4\),
\(1+4^h\) is an even fourth power plus one. Every prime
divisor is one modulo eight. The [Gaussian depth argument](gfn_circle_minimum.md#low-coefficients-at-split-primes-one-modulo-eight)
therefore eliminates bin two including its constant
coefficient here.

The linear coefficient vanishes for every \(h\ge2\).
The number \(2^m+1,\ m=2h+1\), cannot be a sum of
two squares. If the largest prime divisor p of m is
at least five, \((2^p+1)/3\) is three modulo four
and coprime to three, since \(\nu_3(2^p+1)=1\).
It has a prime divisor \(r\equiv3\bmod4\) of odd
multiplicity. The order of two modulo r is \(2p\),
so \(r>p\) and r does not divide m. The odd exponent
persists in \(2^m+1\) by lifting the exponent.
For \(m=3^s\ge9\) the same argument uses the factor
19 of \(2^9+1=3^3\cdot19\). The sum-of-two-squares
criterion excludes every representation. The first
two coefficients are unchanged by substituting \(\Delta\)
and multiplying by \(\Delta/z=1+O(z^8)\).

Independent review sharpened the preregistered omission
range. For odd w and \(j\ge h\), any contribution has
\[
 w=(Q/4)k^2+k+4^{j-h}x^2,\qquad k\in\mathbb Z,\quad
 x>0\text{ odd}.
\]
At \(j=h\) one needs k even, so every nonzero k requires
\(w\ge Q-1\). At \(j>h\) one needs k odd, giving
\(w\ge Q/4-1+4^{j-h}\). Thus all bins above h vanish
for odd \(w<Q/4+3\). Equality gives one omitted point
at \(j=h+1,k=-1,x=1\), proving sharpness for nonzero
\(\eta\). Below this cutoff the contribution at h is
exactly the square test on w.

## Checks and physical scale

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_inverse.py
~~~

The [checker](gfn_theta_inverse.py) built W by triangular
elimination and E by undoing a binary substitution, checking
the forward composition. It computed the ratios through
degree 4,096, equivalent to the inverses through 4,097.
Pascal recurrence through k of 4,095 gave only
0, 1, 5, 21, 85, 341 and 1,365. Direct square counts
agreed with 1,792 binary coefficients. All 346 unary
coefficients matched. The lower order bound was attained
in range at \((h,j)=(3,2),(4,3),(5,2),(5,3),(6,3)\).
At \((4,2)\) the first degree was two instead of the
bound zero. At \((6,2)\) only its zero constant term
was in range.

| Field point | 1 | 8 | 2 |
| --- | ---: | ---: | ---: |
| Multiplicative order | 1 | 5 | 15 |
| Direct quartic coefficients matched | 256 | 256 | 256 |
| Sections and contractions matched, each | 341 | 341 | 341 |
| Wrong differential failures | 86 | 113 | 129 |
| Missing last correction failures | 141 | 210 | 219 |
| Untwisted failures | 0 | 35 | 33 |
| Omission failures in 19 short cases | 0 | 0 | 0 |
| Omission failures in 152 longer cases | 45 | 47 | 49 |

The experiment used the original shorter cutoff \(w<Q/4-1\).
A separate mathematical review checked both identities,
the zeros and the strengthened cutoff. The local run used
.32 M4 CPU / .33 elapsed seconds, peak 19,267,584 bytes.
There were no GPU runs or physical labels.

On the [shift-48 strip](gfn_circle_large_shift.md#candidate-supply-and-proof)
\(h=100663296\), \(2^{166096403}\le X\) and
\(X^2<2^{333192839}\). The odd square \(w=X^2/Q\)
lies in \([2^{130866214},2^{131866247})\), well inside
the omission range. This leaves only the known endpoint
at h. A dense section through the target still costs
at least \(2^{130866214}\) positions even before contraction.
The single desired index could evade that table, but the
direct binomial expansion restores the old marked counts
term for term. Credit zero campaign saving. A remaining
question is whether cancellation across the surviving
lower j can be evaluated directly at the smooth power w.
