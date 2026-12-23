# Doubling the selected depth of a unary square coefficient

## Protocol · December 21, 2026

At \(X=2^h w\) for w odd and \(N=X^2+1\), write
\(T(z)=\sum_{n>0}z^{n^2}\), \(A=2^r\),
\(\Theta_A(z)=\sum_{k\in\mathbb Z} z^{Ak^2+k}\) and
\(M_r=X^2/(4A)\) whenever integral. Use binary coefficients.
For even \(r=2j-2\ge2\) and \(j\le h\), the
[unary series](gfn_circle_large_shift.md#clipping-and-a-unary-square-series)
at the target is \(H_r=[z^{M_r}]\Theta_A T\).

An exploratory count at h from 4 through 8 and odd w from
1 to 29 checked vanishing of the diagonal logarithmic derivative.
It also found nonzero entries above that diagonal. Before
testing the proposed cancellation, require the following
for every \(2\le r\le h-1\).

* The sum over all positive denominator classes
  \(d=1,-1\bmod 2^r\), including one, equals a count of
  divisors of N below its square root in a single class
  \(1\bmod2^{r+1}\), plus the doubled coefficient \(H_{2r}\),
  all modulo two. This is one coefficient of the product
  of \(\Theta_A\) with a restricted Lambert series.
* For each level \(r<s\le2r\), restricting the denominators
  to \(d\equiv2^s\pm1\bmod 2^{s+1}\) gives only the divisor
  contribution with \(\nu_2(d-1)=s\) on the N side. At
  \(s=r\) the contribution vanishes. Require a failure
  somewhere at \(s=2r+1\) if the divisor alone is used.
* Check the full recurrence with the complementary small
  levels, comparing to direct square counts at both target
  indices and ordinary trial divisors. Require examples where
  the complementary levels are needed. Check signed reflection
  orbits directly with both sign conventions and both fixed
  cases. Require at least one example in each case.
* Use \(h=3,\ldots,9\) and odd \(w=1,\ldots,15\), plus the
  distinct fourth-power examples \(X=B^2\) at multiples of
  four \(4\le B\le64\), and the eighth-power examples
  \(X=B^4\) at \(B=4,8\). Deduplicate X. Independently check
  the coefficient-level logarithmic derivative and doubling
  identities through degree 512 for A from four through 64
  in powers of two where the hypotheses hold.

These tests concern exact identities. No selection, prediction,
training or target labels enter this calculation. Charge at least
the remaining literal coefficient work against the annual budget.
The doubled coefficient alone is useful only if its other
summands can be supplied efficiently.

Before the controlled run, sharpen the exceptional prediction.
At \(s=2r+1\), add the odd-index portion of \(H_{2r}\) to
the divisor contribution. For the tail beginning at
\(s=2r+2\), including the unit denominator, add the even-index
portion. Check that the latter is \(H_{2r+2}\) for \(r\le h-2\).
For all positive multiples \(M=A R\) through degree 512,
replace \(N\) by \(4A^2R+1\) and use signed divisors.
When \(N\) is square, the total block also requires one extra
bit if its signed root congruent to \(1\bmod 2A^2\) is negative.
Require both signs of this correction and at least one genuinely
negative signed divisor in the series check. Any mismatch rejects
the corresponding identity.

## Two exact decompositions

All additions of counts below are modulo two. For \(r=2j-2\)
the target coefficient is \([z^N]T^{1+4^j}\). Each positive
odd \(b\) with \(b^2\equiv1\bmod4^j\) is uniquely
\(\lvert1+2^{2j-1}k\rvert\) when \(j\ge2\). Indeed, exactly
one of \(b-1,b+1\) is divisible by four, so it must absorb
at least \(2j-1\) powers of two in their product. Substitution
in \(b^2+4^jc^2=N\) gives \(Ak^2+k+c^2=M_r\).
The same definition of \(H_r\) also works at odd r as an
auxiliary coefficient.

Define
\[
 L_s=\sum_{\substack{d>0\\d\equiv2^s\pm1\bmod2^{s+1}}}
       \frac{z^d}{1+z^d},\qquad
 B_r=\frac z{1+z}+\sum_{s\ge r}L_s.
\]
Thus \(B_r\) includes all positive denominators congruent to
\(1\) or \(-1\bmod 2^r\). In \(B_2\) a coefficient counts odd
divisors, so \(B_2=T+T^2\) by pairing divisors of the odd part.
The Jacobi triple product for \(\Theta_A\) has factors at
\(2An\) and \((2n-1)A\pm1\) for all \(n>0\). Its logarithmic
derivative with \(D=z\,d/dz\) gives \(D\Theta_A=\Theta_A L_r\)
in characteristic two. The diagonal therefore vanishes at
even indices. The even powers in \(\Theta_A\) constitute
\(\Theta_{2A}^2\). For \(2\le r\le h-1\) this proves
\[
 H_r+H_{r+1}=[z^{M_r}]\Theta_A B_2.
\]

Let \(D_{\ge b}\) count \(0<d<\sqrt N\) dividing N with
\(d\equiv1\bmod2^b\). Use \(D_{=b}\) for the count with
exact valuation \(\nu_2(d-1)=b\), excluding one.
Then
\[
 [z^{M_r}]\Theta_A B_r=D_{\ge r+1}+H_{2r},
 \qquad
 H_r+H_{r+1}=D_{\ge r+1}+H_{2r}
           +\sum_{2\le s<r}[z^{M_r}]\Theta_A L_s.
\]
Here \(Y=X/(2A)\) is integral, \(M_r=AY^2\) and
\(M_{2r}=Y^2\).

## Signed reflection

For the upper block \(B_r\) represent each positive denominator
by the unique signed \(d=1+Am\) of that magnitude. An admissible
term has \(M_r=Ak^2+k+de\) with \(de>0\). Set
\[
 t=(k+e)/A,\quad u=k-At=-e,\quad v=k+At-m .
\]
The equation modulo A makes t integral. In these coordinates
the constraints are
\[
 uv=Y^2-A^2t^2-t,\qquad m=u-v+2At,\qquad -du>0.
\]
Conversely \(k=u+At,\ e=-u\) and the displayed m reconstruct
the term. A zero product would give \(N=(1+2A^2t)^2\),
impossible for positive X.

The reflection \((u,v)\mapsto(-v,-u)\) fixes m and changes the
positivity test to \(dv>0\). For \(uv<0\) it pairs admissible
terms except at \(u=-v\). There \(m=2k,\ d=1+2Ak\) and
\[
 4A(M_r-Ak^2-k)=N-d^2 .
\]
Equivalently \(d\mid N\) and \(|d|<\sqrt N\), since
\(\gcd(d,4A)=1\) and \(d^2\equiv N\bmod4A\). All positive
divisors of \(X^2+1\) are \(1\bmod4\) by the order of X
at each odd prime divisor. Hence negative d cannot occur
at these fixed points. This gives exactly \(D_{\ge r+1}\).

For \(uv>0\) precisely one member of each reflection orbit
is admissible. There are finitely many such orbits because t
is bounded and the positive product admits finitely many
divisor pairs. The swap \((u,v)\mapsto(v,u)\) commutes with
reflection and sends m to \(4At-m\). It pairs reflection
orbits except at \(u=v\), contributing one per positive
solution \(u^2=Y^2-A^2t^2-t\) at each t. This is \(H_{2r}\).

For the individual \(L_s\) with \(s\ge r\), the condition is
\(\nu_2(m)=s-r\). Swap preserves this through \(s=2r+1\).
The reflection fixed points have even m. The swap fixed points
have \(m=2At\), whose valuation is at least \(r+1\), with
equality precisely for odd t. Write \(E,O\) for the respective
even-t and odd-t contributions to \(H_{2r}\). Thus
\[
 [z^{M_r}]\Theta_A L_s=
 \begin{cases}
  0 & s=r,\\
  D_{=s} & r<s\le2r,\\
  D_{=2r+1}+O & s=2r+1.
 \end{cases}
\]
For the remaining block \(B_{2r+2}\) the condition \(4A\mid m\)
is swap-invariant and gives \(D_{\ge2r+2}+E\). For
\(r\le h-2\), Y is even. At even t the square equation
forces even u, then \(4\mid t\). Setting \(t=4t'\) and
\(u=2u'\) gives \(E=H_{2r+2}\). At the endpoint \(r=h-1\)
the original even and odd counts still apply.

## General-index control

For arbitrary \(M=AR\), \(R>0\), set \(N=4A^2 R+1\),
replace \(Y^2\) by R, and count signed divisors
\(d\equiv1\bmod2A,\ |d|<\sqrt N\) at reflection fixed
points. The swap contribution is \([z^R]\Theta_{A^2}T\).
If N is square, its unique signed root
\(P\equiv1\bmod2A^2\) has form \(1+2A^2t\).
At this t, \(uv=0\). The case \(u=0\) is inadmissible,
while \(v=0\) requires \(-u(Au+P)>0\). The open interval
between zero and \(-P/A\) contains \(2A|t|\) integers
for positive t and \(2A|t|-1\) for negative t.
The required correction to the full block is therefore
\([P<0]\).

## Checks and consequence

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_doubling.py`
with the [replay](gfn_theta_doubling.py). On an Apple M4
with Python 3.14.6 the controlled run used .37 CPU seconds,
.40 elapsed seconds and 17,334,272 bytes peak RSS. The
exploratory count used 1.24 CPU seconds, 1.26 elapsed seconds
and 16,629,760 bytes peak RSS. Both ran locally.

* The 66 distinct X supplied 262 rows, 1,063 interior levels,
  196 even descents and 147 direct circle checks. All matched.
  Among 188,405 reconstructed terms, 76,270 used negative d,
  345 were reflection fixed and 332 were swap fixed.
* The exception at \(s=2r+1\) mattered in 32 rows, first
  \((X,r)=(32,2)\). The combined small levels mattered in 99,
  first \((32,3)\).
* Separately, binary polynomials built with geometric multiples
  matched the derivatives through degree 512 for all five A
  and the generalized formula at all 248 positive applicable
  indices. These involved 53 negative trial divisors and
  five square roots, three with negative signed root.
  This is a second implementation of the coefficient check
  within one replay. Independent external review is pending.

At the [physical shifts](gfn_circle_large_shift.md#candidate-supply-and-proof),
each prime divisor is \(1\bmod2^{23}\). Up through \(r=22\)
the term \(D_{\ge r+1}\) is therefore \(\tau(N)/2\bmod2\),
the parity of the ordinary positive sum-of-two-squares count
with odd leg first. Indeed all prime factors split in the
Gaussian integers, giving \(4\tau(N)\) ordered signed
representations, with neither zero legs nor equal magnitudes.
This restates a required coefficient. The literal complementary
term at \(r=3\) already has \(2Y=X/8\) positions
\(k=-Y,\ldots,Y-1\), at least \(2^{166096400}\) for the
physical inputs. This count concerns the direct expansion
before any further cancellation.

The [stressed annual caps](gfn_circle_large_shift.md#annual-performance-requirement)
of 6.295648 and 4.524090 seconds per row include all auxiliary
coefficients and remaining verification costs at shifts 48
and 27 respectively. No gain is credited against the
[matched campaign](gfn_wave.md#projected-cost-at-matched-odds)
of 112,825.407822 T4-years at modeled probability .500088250031.
The next test needs a joint evaluation or cancellation of
the small levels and the outstanding divisor count. There is
no training, ranking, candidate rejection or proof from this
identity alone.

## Extended protocol after the first checks

Extend the circle definition to all depths via
\(S_j(N)=[z^N]T^{1+2^{j+2}}\), including when the
normalized index would be fractional. Before further testing,
predict that the same upper block gives \(D_{\ge r+1}+S_{2r}(N)\)
at all \(h\le r\le2h-2\). For \(r<s<2h-1\) expect the exact
divisor contribution alone, at \(s=2h-1\) expect the entire
extra \(S_{2r}(N)\), and beyond this level expect only the
tail divisor count in aggregate. Test all these depths on the
same 66 distinct X and require a nonzero exceptional correction.
Independently test each \(1\le M\le512\) for the five previous A
at \(N=4AM+1\), including the signed square correction and
both parities of M. Reject on any discrepancy.

## Extension to every integral starting index

For any \(M>0,\ N=4AM+1\), keep the signed convention in
the general-index control. Define \(D^\pm_{\ge r+1}\) by
counting signed \(d\equiv1\bmod 2A,\ |d|<\sqrt N,\ d\mid N\).
Let \(\epsilon=1\) precisely when N is square with negative
signed root congruent to \(1\bmod2A\). Then
\[
 [z^M]\Theta_A B_r=D^\pm_{\ge r+1}+S_{2r}(N)+\epsilon,\qquad
 [z^M]\Theta_A B_2=S_r(N)+S_{r+1}(N).
\]
For the second identity, both circle conditions force
\(b^2\equiv1\bmod4A\) for the odd leg b. Writing
\(b=|1+2Ak|\) leaves \(M=Ak^2+k+c^2\) or
\(M=Ak^2+k+2c^2\) respectively.

For the first, set \(\ell=k+e\equiv M\bmod A\) and
\(u=k-\ell,\ v=k+\ell-m\). The transformed constraints become
\[
 uv=(M-\ell)/A-\ell^2,\qquad m=u-v+2\ell,\qquad -du>0 .
\]
The same reflection argument gives the signed divisor term.
Swap sends m to \(4\ell-m\). Its fixed contribution is
\[
 N=(1+2A\ell)^2+(2A u)^2,\qquad u>0.
\]
Every solution counted by \(S_{2r}(N)\) gives exactly one
such \(\ell\), since its odd leg has a unique sign congruent
to \(1\bmod 2A\) and the equation forces \(\ell\equiv M\bmod A\).
When \(uv=0\), the signed root \(P=1+2A\ell\) leaves the
open interval with endpoints zero and \(-P/A\) as before.
Its parity is \(\epsilon\).

Now take \(N=X^2+1,\ h\le r\le2h-2\), and \(M=X^2/(4A)\).
Here \(\epsilon=0\), the divisor term has only positive signs
and \(\nu_2(\ell)=\nu_2(M)=2h-2-r<r\). Swap preserves exact
valuations of m strictly below \(\nu_2(4\ell)\), and the
fixed value \(2\ell\) has exact valuation \(2h-1-r\).
Therefore the diagonal at \(s=r\) is zero, each
\(r<s<2h-1\) supplies \(D_{=s}\), \(s=2h-1\) supplies
\(D_{=2h-1}+S_{2r}(N)\), and the entire \(B_{2h}\) tail
supplies \(D_{\ge2h}\). If \(2A>X\), the upper block is one.
In that regime \(M<A\) leaves only \(k=0\) with a positive
residual exponent, so \(S_r(N)=[r\ {\rm even}]\) directly.

The extended replay passed 328 further rows and 801 additional
interior levels. The exceptional contribution appeared in
eight rows, first \((X,r)=(72,3)\). All 2,560 general indices
matched, including 30 negative and 28 positive signed roots.
The full replay with these checks took .36 M4 CPU seconds,
.38 elapsed seconds and 17,416,192 bytes peak RSS. All three
runs combined used 1.97 CPU seconds and 2.04 elapsed seconds.
The extended block still leaves the small levels and the
divisor term in the nontrivial range.
