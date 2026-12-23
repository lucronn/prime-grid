# A smaller four-hit bound for binary affine draws

## Protocol · 2026-12-18

For the [binary affine schedule](quadratic_line_affine_moments.md)
test whether the [positive Walsh majorant](quadratic_line_walsh.md)
forces the actual parallelogram probability \(\alpha\)
below \(.746\,\eta p^3\) with \(\eta=.000028\).
Use the same prime fraction \(2^{23}p\in[1.10,1.30]\).
Keep the full debit for composite flags and the
existing six-scan caps and proof prices. Require fewer
slots on the balanced half-odds bound before crediting
a gain in sample count.

* Bound the span of Walsh modes of magnitude at least
  \(.08p\) by testing 1,700 independent characters.
  Project to that span and normalize into the unit
  interval. Maximize the fourth moment by compressing
  pairs along binary directions, including fractional
  inputs. Charge the entire remaining spectrum.
* Check every set on four bits under every nonzero
  direction and every vector of weights \(0,1/2,1\)
  on three bits. Compare the complete parallelogram
  law on three bits with fourth powers of the Walsh
  coefficients. Test a missing common hyperplane,
  rounding down fractional mass and omitting the
  small modes. Require actual failures of these shortcuts.
* Use rational arithmetic and the existing six-moment
  code for the combined bound. Check both sides of each
  balanced integer crossing with count ceilings and
  with exact Gray-prefix counts. Compare six million
  slots. Use one low-priority CPU thread, small arrays,
  no target powers, GPU, cloud or new predictive labels.

## The energy bound

Use normalized Walsh coefficients on the binary index
space. Let \(f\) be the true prime indicator with mean
\(p\), and use the [Selberg majorant](quadratic_line_walsh.md)
\(\nu\ge f\) satisfying
\[
 |\widehat\nu(\gamma)-\mu 1_{\gamma=0}|
 \le\epsilon\mu,\qquad \epsilon=2^{-1800},\qquad
 \mu=1/G<.000027895 .
\]
For \(b_\gamma=|\widehat f(\gamma)|/p\) and any
set \(T\) of at most \(2^{1701}\) modes,
\[
    \sum_T b_\gamma^2\le\mu(1+|T|\epsilon)/p<\eta/p .
\]
Indeed let \(h\) be the projection of \(f\) onto \(T\).
Then \((Efh)^2\le p E\nu h^2\), while the Walsh
one-norm of \(h^2\) is at most
\(\|\widehat h\|_1^2\le |T|Eh^2\). Use \(Efh=Eh^2\).

Put \(\rho=.08\) and let \(V\) span the modes with
\(b_\gamma\ge\rho\). If there were 1,700 independent
ones, choose their signs so each signed character \(X_j\)
has mean at least \(\rho\) on primes. The nonnegative
product \(P=\prod(1+\rho X_j)\) has uniform mean one
and Walsh one-norm at most \(2^{1700}\). Hence
\[
 E_{f=1} P\le E\nu P/p<\eta/p,\qquad
 E_{f=1}\log P\ge1700\rho^2/2.
\]
The second inequality uses
\(((1+\rho)\log(1+\rho)+(1-\rho)\log(1-\rho))/2
\ge\rho^2/2\) by two derivatives. Jensen contradicts
the first bound, since \(e^{5.44}>\eta/p\) even
at the low mean. Thus \(\dim V<1700\).

Let \(g\) be the conditional mean of \(f\) given
the characters of \(V\). The same projection of
\(\nu\) is bounded pointwise by
\(\mu(1+2^{1700}\epsilon)<\eta\). Thus
\(0\le g/\eta\le1\), with mean \(q=p/\eta\).

### Compression at fixed mass

The fourth Walsh moment of an indicator is the number
of ordered zero-XOR quadruples divided by the cube
of the space size. Fix a nonzero binary direction \(d\).
In each pair \(\{x,x+d\}\) containing one occupied
point, place it on the side with the highest active
bit of \(d\) zero. For four ordered pairs in the
quotient summing to zero, an empty pair gives zero.
A double pair permits exactly one completion for
any choice in the other three. With only singletons
the new choices sum to zero, since their XOR lies in
\(\{0,d\}\) and has that bit zero. This works with
repetitions. Each nontrivial move decreases the sum
of the occupied integers. If any smaller vacancy
precedes an occupied point, their XOR supplies a
move. Hence the initial interval maximizes the moment.

For fractional weights append \(k\) dummy bits and
occupy \(\lceil 2^k g(x)/\eta\rceil\) of their values
over each \(x\). Projection onto the original modes
only removes fourth powers. Its weights tend to
\(g/\eta\). Apply the indicator result and take the
limit. Write \(t=256q-1\in(.198,.417)\).
At this density the initial interval is a subspace
of size \(M\) and a fraction \(t\) of the next
coset, up to the rounding just described. With zero,
two or four points in the latter coset the respective
counts are bounded by \(M^3,6t^2M^3,t^3M^3\).
Consequently
\[
 \sum_{\gamma\in V}\widehat f(\gamma)^4
 \le \eta p^3\frac{1+6t^2+t^3}{(1+t)^3}
 <.744\,\eta p^3 .
\]
The derivative has sign \(-1+4t-t^2\), so the two
endpoint checks suffice.

Use the projection bound on the union of \(V\)
and the modes with \(b_\gamma\ge2^{-40}\).
The latter have cardinality at most \(2^{80}/p<2^{104}\)
by Parseval. Off \(V\), use \(b^4\le\rho^2 b^2\).
Deduct at least \(\sum_V b^4\) from the second-moment
budget, since \(b\le1\). The discarded small modes
cost at most \(2^{-80}/p\) in fourth powers of \(b\).
Thus the four-hit probability satisfies
\[
 \alpha=\sum_\gamma\widehat f(\gamma)^4
 \le p^3\big[\eta(\rho^2+(1-\rho^2).744)+2^{-80}\big]
 <\mathbf{.746}\,\eta p^3 .
\]

## Effect on the six-scan floor

The [three centered losses](quadratic_line_affine_moments.md)
can all be multiplied by .746. Indeed
\(\Delta_4=\alpha-p^4\) bounds
\(\Delta_6=\sum_{\gamma\ne0}\widehat f(\gamma)^6\)
after multiplication by \(p^2\). For
\(r(d)=E_x f(x)f(x+d)-p^2\), the Walsh coefficients
of \(r^2\) are nonnegative and sum to \((p-p^2)^2\).
Replacing \(f(x+d)\) by \(\nu(x+d)\) against the
weight \(f(x)r(d)^2\) gives
\[
 E r^3\le (\widehat\nu(0)p-p^2)\Delta_4+
          \mu\epsilon p^3
 \le \mu p\Delta_4+\mu\epsilon p^3
 <.746\,\eta^2p^4 .
\]
Here \(p>\mu\epsilon\) and the gap \(\eta-\mu\)
absorbs the last term. Use the same lower mean 1.10
and the full .000387 per \(2^{23}\) false-mark debit.

| Counts | 5,844,826 slots | 5,844,827 slots | 6,000,000 slots |
| --- | ---: | ---: | ---: |
| Simple ceilings | .499999967599 | .500000017295 | .507604363381 |
| Exact prefixes | .499999976192 | .500000025888 | .507604369620 |

Both balanced bounds save one position. The lengths
are 1,873,838, 1,873,837, 1,048,576, 524,288,
262,144 and 262,144. The analytic compression needs
no runtime spectrum. The [same traffic and proof model](quadratic_line_affine_moments.md)
charges 1,282,099,848 seed bytes, 182.79 TB total
traffic, two deterministic proof paths, 75 reserve
days and 1 ms per slot. This leaves 8.914–10.369
days per parity. Affordable acquisition remains open.

Run [the replay](quadratic_line_energy.py) in the
[single-core environment](quadratic_line_supply.md).
All 131,072 three-bit set and triple combinations
matched the spectrum. The 983,040 directional tests
gave 245,520 strict increases. Reversing one singleton
outside the common hyperplane dropped a count from
64 to 40. All 6,561 fractional inputs passed, with
1,864 failures after rounding the mass down. Dropping
small modes lost six units of unnormalized fourth
power in the five-point example. The M4 run took
.41 CPU seconds, .47 wall seconds and 61,095,936
bytes peak RSS. The independent earlier threshold
calculation took .06 CPU seconds.
