# Joint digit observations near both ends of a mixed power

## Protocol · December 22, 2026

The [transition-triple calculation](gfn_discovery_prefix_triples.md)
uses 01 and 10. Cover all four bit types away from a single central
interval by parameterizing the same witness class in two ways. Test
whether early and late observations can be taken **simultaneously**
when the gap between the sets of shifts exceeds
\(\tfrac12\log_2 M+81000\). Require discrepancy below \(2^{-80000}\)
at every nonzero additive frequency and coverage of more than
99.9475% of strict consecutive triples per input, independent of the
number of 00 and 11 occurrences.

* Verify the signed powers, pole orders and degree bounds for every
  split of every odd H from 3 through 511 at \((T,W)=(2,1),(5,3)\).
  Include controls for an even H, the final state, and changing the
  sign of the substitution.
* Use the [two previous reduced primes](gfn_discovery_prefix_triples.md#reduced-checks-and-reproduction)
  21,317 and 470,597. For each, inspect its first three and last two
  strict powers. Enumerate every witness by the odd subgroup cosets,
  compare all selected states to a binary recurrence, and verify the
  common endpoint. Count joint low-bit cells at one and two bits per
  state. Test individual additive frequencies of weight one, all
  ones and alternating signs on the five states, separately in
  every odd subgroup coset. Also check the early polynomial
  parameterization on the full witness class.
* Fail on any exact mismatch or numerical bound violation above
  \(10^{-10}\). These are reduced checks of the formulas. Neither
  small field meets the 81,000-bit margin. Use one low-priority CPU
  thread and no new labels.

## Witness class and strict powers

Assume a [grid candidate](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold)
\(p=M+1\) is prime. Write
\[
 M=C^{2^{21}}=2^T W H,\qquad \ell=\log_2 M,\qquad
 m=2^{24}W,\qquad \theta=\ell/2-T .
\]
Here \(T=2^{21}v_2(d)\), \(W\) is the entire odd side product and H
is odd. The [radix and side bounds](gfn_discovery_prefix_triples.md#which-trajectories-qualify)
give \(332000000<\ell<333000000,\ 24\le T\le11\cdot2^{21}\)
and \(W<m<2^{500}\). Draw **one** witness w uniformly from
\(3(\mathbb F_p^*)^m\). The endpoint \(w^{M/(2W)}\) is unchanged
because \(2W\mid m\). This preserves all terminal side decisions.
When the full order checks pass, the witness order also agrees with
that of three, by the same valuation argument.

For a strict shift \(1\le s\le\lfloor\log_2 H\rfloor\), set
\(a_s=\lfloor H/2^s\rfloor,\ X_s=w^{a_s}\). Larger shifts are
earlier in the computation. For a set of distinct shifts and a
nonzero frequency vector \((b_s)\) over the field, bound
\[
 \left|\mathbb E_w\,e_p\Big(\sum_s b_s X_s\Big)\right|,
 \qquad e_p(x)=\exp(2\pi i x/p).
\]
The following three cases give a bound below \(2^{-80000}\).
They allow arbitrary subsets of the indicated ranges.

### Early observations

Let k be the smallest selected shift. If \(k\ge\theta+80998\),
put \(w=3t^m\) with t uniform in \(\mathbb F_p^*\). The phase
polynomial has distinct positive powers \(ma_s\), each at most
\[
 ma_k < mH/2^k=M2^{24-T-k}\le\sqrt M\,2^{-80974}.
\]
The two-bit adjustment in the threshold lets a triple with earliest
shift \(j\ge\theta+81000\) extend through \(j-2\).

### Late observations

Let J be the largest selected shift. If \(J\le\theta-81000\),
divide the witness class into cosets of the subgroup of order H.
Its index within the class is \(2^{T-24}\). For each representative c,
take
\[
 w=c\,t^{-B},\qquad B=2^T W\,2^J,\qquad t\in\mathbb F_p^* .
\]
Since \(\gcd(B,M)=2^T W\), this is uniform in that coset. For every
\(s\le J\) the power of t in \(X_s=c^{a_s}t^{-Ba_s}\) reduces
modulo M to
\[
 d_s=2^T W\,2^{J-s}(H\bmod 2^s).
\]
It is positive and has valuation \(T+J-s\), so these exponents
are distinct. Each is below \(B<\sqrt M\,2^{-80500}\). This
uses the positive odd remainders at **strict** shifts. At
\(s=0\) the remainder vanishes and this argument would fail.

### Simultaneous early and late observations

Take two nonempty sets with minimum early shift k and maximum late
shift J. Require
\[
                       k-J>\ell/2+81000 .
\]
Use the **same** odd coset and substitution for both sets. Keep
the late powers \(d_s>0\) and the early powers \(-Ba_s<0\)
without reducing the latter. Because \(2^k\le H\),
\[
 0<d_s<B\le M2^{J-k}<\sqrt M\,2^{-81000},\qquad
 0<Ba_s\le Ba_k<M2^{J-k}<\sqrt M\,2^{-81000}.
\]
The two inequalities concern late and early s respectively. The
early exponents are distinct by strict growth of the binary
prefixes. Opposite signs separate the two groups. Every nonzero
frequency therefore gives a nonconstant Laurent polynomial, even
when some coordinates have zero frequency. No independence between
the early and late portions has been assumed.

### Complete sums and digit cells

Use the [additive Weil bound on a curve](gfn_prefix_digits.md#proof-by-fourier-completion)
in genus zero. For a Laurent polynomial with poles of positive
orders \(D_-,D_+\) at zero and infinity, the bound on the sum over
\(\mathbb F_p^*\) is
\[
 \big[-2+(D_-+1)+(D_++1)\big]\sqrt p=(D_-+D_+)\sqrt p.
\]
Every pole order here is below p, hence prime to p. This excludes
the exceptional form \(g^p-g+\mathrm{constant}\), whose poles
would have orders divisible by p. If only one pole of order D
remains, use the ordinary polynomial bound after inversion if
needed and omit zero, for \((D-1)\sqrt p+1\). Divide by M.
The degree bounds above, \(\sqrt{p/M}<2\) and \(1/M<2^{-332000000}\)
give the claimed discrepancy in all three cases. Averaging over
the cosets keeps the bound for the original witness class.

For r observed states prescribe b bits in total across v contiguous
windows. On each state i require at least \(p2^{-b_i-1}\) matching
integers in \([0,p)\), where \(b_i\) is the number of bits on that
state. A free or zero highest bit suffices. For a prescribed high
one, check for clipping. The [digit Fourier estimate](gfn_prefix_digits.md#fourier-cost-of-an-interior-window)
costs at most \(2^{28(r+v)}\) in absolute coefficient sum across
the states. The zero frequency is the exact probability under r
independent uniform field coordinates. Relative to that probability,
the error for the common witness is below
\[
                  2^{-80000+b+r+28(r+v)}.
\]
Thus every qualifying cell occurs whenever the exponent is
nonpositive. For six states including one triple from each end
satisfying the gap condition, the relative error is below
\(2^{-4490}\) for 75,000 total bits in up to two windows per
state, and below \(2^{-7326}\) for 2,500 arbitrary bits in total.

## Coverage and implication

For a single consecutive triple at shifts \(j,j-1,j-2\), only
\(\theta-81000<j<\theta+81000\) can escape these two one-sided
arguments. This leaves at most 162,000 integer starts. Since
\(\log_2 H>332000000-11\cdot2^{21}-500=308930828\), each input
has at least 308,930,826 starts with all three powers strict.
Coverage exceeds **99.9475%** for all four bit types taken together.
The [separate energy argument](gfn_discovery_prefix_triples.md#pair-sums-cut-down-the-large-fourier-coefficients)
also handles 01 and 10 inside the interval, with at most 672
exceptions among those types on the whole input. Without the
bit-type counts inside the central interval, the joint upper
bound for uncovered starts is still 162,000. The [subsequent curve proof](gfn_discovery_prefix_curve.md)
covers all 00, 01 and 10 triples inside the interval too.

The support result rules out a digit contradiction that would have
to hold for every compatible witness at a fixed prime. The actual
test uses literal three. A predictor exploiting that specific
trajectory or a frequency difference across prime and composite
inputs needs separate evidence. Credit zero eliminated primary
tests and zero savings against the [matched search](gfn_discovery_prefix42.md#result-at-matched-odds).

## Reduced replay and resources

The [checker](gfn_discovery_prefix_ends.py) passed 11,260 split
panels. In 624 panels the gap alone gave pole orders below
\(\sqrt M\) even at reduced scale. Reversing the sign of the
substitution failed at 31,748 tested late positions. An even H
and including shift zero each produced a vanishing remainder.

Use \(p=(2d)^2+1\) with \((d,W)=(73,73),(343,7)\),
\(T=2,\ m=2W\). Both primes were checked by trial
division. With a generator g, the representatives are
\(c=3g^{mi}\) for \(i=0,1\). Evaluating at \(t=g^n\)
for \(0\le n<H\) gives each witness of that coset once. The
full sum over nonzero t repeats this sample \(M/H\) times,
so the two normalized means agree. The independent early
substitution uses \(u=g^i t^{-B/m}\) and \(w=3u^m\).
All signed powers and early polynomial evaluations agreed
with the binary recurrence. Every terminal state agreed
with the corresponding power of literal three.

| Prime | Shifts | Signed exponents | Witnesses | One-bit cells | Two-bit cells |
| ---: | --- | --- | ---: | ---: | ---: |
| 21,317 | 6, 5, 4, 2, 1 | −1168, −2336, −4672, 292, 584 | 146 | 32/32 | 136/1024 |
| 470,597 | 14, 13, 12, 2, 1 | −112, −224, −448, 84, 56 | 33,614 | 32/32 | 1024/1024 |

Each cell specifies the same number of low bits on **each** of
the five states. Each field had 14 signed frequency checks
across the two cosets and five early-only checks on the full
witness class. The bound was below one in 1/19 and 19/19 checks
respectively. The largest observed amplitude divided by its
bound was .060801 and .562537, rounded upward to six places.
These finite checks use floating-point character sums. The
coverage proof uses the exact degree inequalities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --python 3.12 python -B -u gfn_discovery_prefix_ends.py
~~~

The final M4 replay used .73 CPU / 2.28 wall seconds and
22,167,552 peak resident bytes. Both replays together
used 1.34 CPU / 3.15 wall seconds with
22,249,472 peak resident bytes. No full powers at target size,
reserved outcomes, GPU usage or cloud expenses.
