# How many more candidates could changing the screen order eliminate?

## Scope and decision · December 21, 2026

Keep the [ordered lists and quotas](gfn_joint_exposure.md#matching-the-earlier-scores)
of \(n=1{,}654{,}046\) and \(1{,}670{,}831\) distinct primitive
shift-four products. Condition on the lists before drawing any
later lifts. Use the full lists, including the prior hypothetical
padding for shortages. Each column tests every row at a prime
\(q=1+2^{24}k\). Let
\[
 L=2^{55},\quad K=5\cdot2^{57}=20L,\qquad
 P=\{k:L\le k<K,\ q\ \text{prime}\}.
\]
This is the original 79 to 83.321928-bit screen.

* **Same complete range.** The union of confirmed strikes is
  invariant under any permutation. Processing the same complete
  windows at their common tariff preserves the survivor list and
  every paid cap with the original rank and draw. A wall-time
  change would require a different cost per window.
* **Same number of prime columns.** Even an oracle seeing all
  quadratic signs in advance and adapting its future choices
  to all earlier column outcomes can eliminate **fewer than
  63 additional rows in expectation**, under the prescribed
  lift law. Grant free sorting and all fresh prime columns
  with \(k\ge L\), including those beyond the measured widths.
* **Same number of raw positions.** Selecting a different set
  of \(K-L\) raw k can change the number of prime columns.
  An extra percentage point of expected rejections needs the
  mean positive excess over \(|P|\) to exceed \(1.427\cdot10^{16}\)
  prime columns. Any proposed method would have to pay for
  discovering, generating and processing that excess.

These are limits on expected distinct rejections. Pricing a
smaller paid cap would require a tail or overflow analysis and
the original delivery, proof and replay guarantees. No change
to the campaign price follows. The bounds assume fresh random
higher lifts after conditioning on the signs. They do not apply
to a new source of information about unseen lifts.

## Adaptive comparison with the original set

For the [fixed-sign model](gfn_sign_prefix.md#conditional-law-and-variance)
write \(d_i\) for the odd squarefree kernel of product \(D_i\).
The compatible sign and modeled rejection probability at a prime
column are
\[
 s_i(k)=(-1)^k\left(\frac{1+2^{24}k}{d_i}\right),\qquad
 p_i(k)=\frac{1+s_i(k)}{2k}.
\]
All these q exceed the products. Primitivity and the
[minor calculation](gfn_shift_four.md#supply-beyond-40-bits)
bound the same-column joint rejection probability of distinct
rows by \(256/k^2\). Indeed the odd-prime exponent vectors
are nonproportional with entries at most 15. A nonzero
two-row minor has absolute value at most 225. Conditional
on compatibility, the two-row congruence has probability
zero or the gcd of k with all minors divided by \(k^2\).

Let \(S_t\) be the set of distinct prime columns chosen at
time t, each choice made before that column's lifts are seen.
Let \(I_i(t)\) indicate survival. Define
\[
 b_i=\prod_{k\in P}(1-p_i(k)),\quad
 h_i(S)=-\sum_{k\in S}\log(1-p_i(k)),\quad
 w_i(t)=b_i I_i(t)e^{h_i(S_t)}.
\]
Each \(w_i(t)\) is a martingale starting at \(b_i\) because
the conditional survival factor at the next fresh column is
\(1-p_i(k)\). Pad any early stop to the fixed horizon with
idle steps. At termination write \(S=S_T,\ w_i=w_i(T)\)
and \(W=n^{-1}\sum_i w_i\). The expected extra rejection
fraction is exactly
\[
 G=E\,n^{-1}\sum_i w_i e^{h_i(P)}
       \left(e^{-h_i(P)}-e^{-h_i(S)}\right)
 \le E\,n^{-1}\sum_i w_i \left(h_i(S)-h_i(P)\right).
\]
The inequality is \(1-e^{-x}\le x\). This step handles
the potential dependence of S on the earlier hits.

Define \(\delta(k)=n^{-1}\sum_i w_i s_i(k)\) even at composite q.
On added prime columns replace \(-\log(1-1/k)\) by \(1/k\)
with total error at most \(E W\sum_{k\ge K}1/[k(k-1)]\le1/(K-1)\).
On deleted columns \(1/k\) is a lower bound on the logarithm.
Subtract \(W/(2K)\) per addition and add it per deletion,
putting the net difference back explicitly. With
\(r_k=|k/K-1|\), the gain is at most
\[
 \frac1{K-1}+E\frac{W(|S|-|P|)}{2K}
 + E\sum_{\substack{L\le k<2K\\q\ \rm prime}}
 \frac{(|\delta(k)|-W r_k)_+}{2k}.
\]
For \(k\ge2K\), \(|\delta(k)|\le W\) kills the positive part.
The logarithmic correction already covers those additions.

## Weight bounds

For \(T=K,2K\), [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
gives at most \(4(t+1)/\log t\) prime columns up through t.
Sum \(1/(k-1)\) on \([L,T)\) by parts using this upper count.
The resulting cap is
\[
 H(T)=\frac{4(T+1)}{(T-1)\log T}
  +4\left(\frac{L+1}{L-1}\right)^2
       \log\left(\frac{\log T}{\log L}\right).
\]
The integral uses \((t+1)/(t-1)^2\le
((L+1)/(L-1))^2/t\).
Thus \(H(K)<.4,\ H(2K)<.466\) and \(b_i\ge e^{-H(K)}>.67\).

The ratio in \(w_i\) increases only from additions beyond
the original prefix. If there are at most m of these, the
largest reciprocal product is at most \(1+m/(K-1)\) by
using consecutive integers from K. Use \(w_i\le U=1.1\)
for \(|S|\le |P|\), since \(4(K+1)/\log K<.1(K-1)\).
Use \(U=2\) for \(|S|\le K-L\).

At one fresh column the conditional expectation of the product
of two distinct weights is at most its current value times
\(1+256/(k-1)^2\), by the joint rejection bound. Divide by
the running product of those predictable factors to obtain
a supermartingale. For distinct k the product is bounded by
\(\exp(256/(L-2))<1+\epsilon\) with \(\epsilon=10^{-13}\).
Consequently \(E w_i w_j\le b_i b_j(1+\epsilon)\) for \(i\ne j\).
Since \(E w_i^2\le U b_i\),
\[
 \operatorname{Var}(W)\le V=\epsilon+
 \frac{\max_{.67\le b\le1}b(U-b)}n.
\]
The maximum is \(.67(1.1-.67)\) for the prime cap and one
for the raw cap. Replace W in the positive parts by \(a=.65\).
The expected increase needed in the upper bound is at most
\(VH(2K)/[8(.67-a)]\), using \(r_k\le1\) and
\(E(a-W)_+\le V/[4(E W-a)]\), the latter from
\((x-c)_+\le x^2/(4c)\) for \(c>0\).

## A uniform second moment over integer intervals

Enumerating **all** 2,400 by 2,400 axis pairs, including
duplicates and rejects, gives 4,874,247 distinct kernels.
The largest multiplicity is 293. For multiplicities t the
ordered collision total is \(C=\sum t(t-1)=4{,}820{,}680\).
It upper-bounds the total in any set under study by choosing
one representative pair per distinct product. The [replay](gfn_order_limit.py)
computes each pair's kernel as the product of the two axis
kernels divided by their squared gcd. SHA-256 of the sorted
little-endian 64-bit values is
`30f11fdf98f5c585f6cf70ef8b1e0efccfa5fb2a0bdae4d232a2b3f7bd12bc59`.

For every interval J of m integers, put \(D_*=56584254208\),
an upper bound on all products. Then
\[
 E\sum_{k\in J}\delta(k)^2\le B(m)
 =2m\frac{Un+(1+\epsilon)C}{n^2}
   +\sqrt2 D_*(1+\epsilon).
\]
To see this, cover J by the plateau of the convolution of
two integer boxes of lengths m and \(2m-1\) divided by m.
This weight has total mass \(2m-1\), bounding all equal-kernel
contributions by the first term, including the diagonal.

For distinct kernels d and e the sign product is the Jacobi
character modulo de evaluated at \(1+2^{24}k\). Its period
divides \(M=\operatorname{lcm}(d,e)\). In the unnormalized
Fourier transform modulo M, the zero frequency vanishes and
each coefficient has magnitude at most \(\sqrt{de}\).
Indeed CRT gives quadratic Gauss sums of magnitude at most
\(\sqrt p\) at primes dividing just one kernel and sums over
units of magnitude at most p at common primes. At least one
prime divides just one kernel. The affine argument permutes
residues and preserves this bound. At every nonzero frequency
reduce each box length modulo M by dropping complete periods.
Parseval and Cauchy–Schwarz on the two remainders bound the
sum of absolute products of the Fourier coefficients by
\(M\sqrt{m(2m-1)}\). Dividing by \(M m\) gives at most
\(\sqrt{2de}\) for the weighted character sum. Use
\(E w_iw_j\le1+\epsilon\) for these cross terms. This proof
permits random terminal weights shared by every column in
the bound.

## Pricing the deviations

For the near interval \(J=[K-K/64,K+K/64)\), the interval
form of Brun–Titchmarsh gives at most \(4m/\log m\) primes,
using length \(2^{24}m\) in q. Dropping the penalty and
applying Cauchy–Schwarz gives
\(\sqrt{4mB(m)/\log m}/(2\min J)\).
For each adjacent pair \(u,v\) in
\((1,2,4,8,16,32,48,56,64)/64\), use the outer intervals
\([K(1+u),K(1+v))\) and \([\max(L,K(1-v)),K(1-u))\).
Each contributes at most \(B(m)/(8a u\min J)\) by the
positive-part inequality above. Together they cover the
remainder of \([L,2K)\).

| n | Prime cap, extra expected rows below | Raw cap, base term below | Necessary extra joins for one percentage point |
| ---: | ---: | ---: | ---: |
| 1,654,046 | 62.080 | 71.491 | \(1.4270382\cdot10^{16}\) |
| 1,670,831 | 62.126 | 71.545 | \(1.4271356\cdot10^{16}\) |

For the prime cap the explicit count term is nonpositive.
For the raw cap let \(Z=(|S|-|P|)_+/K\), with \(0\le Z\le1\)
and \(h=EZ\). The count term is at most
\((h+\sqrt{V h})/2\) by covariance and \(EW\le1\). Add
this to the raw base term **divided by n**. Solving the
resulting inequality for \(G\ge.01\) yields the thresholds
for \(Kh\) in the last column, both above 2.0846% of all
raw slots. Selecting more prime columns per charged raw
position is the distinguishing requirement. Their join
throughput and any selection cost require separate measures.

## Reproduction

Use the [single-thread environment](gfn_ring_probe.md#resources-and-reproduction)
to run `gfn_order_limit.py` with assertions enabled.
The 192-bit Arb calculation checks both caps and both quotas.
Finite checks cover 504 direct triangular character sums and
324 two-step adaptive policies on correlated toy outcomes
with 14,148 row paths. A separate least-factor implementation
reproduced the collision counts. Independent trial division
and packing reproduced them again. A separate 72-digit
Decimal calculation matched all four limits and both
extra-join thresholds. The main replay on an M4
used 1.08 CPU / 1.11 wall seconds, peak 127,631,360 bytes.
The initial kernel check used .60 CPU / .66 wall seconds,
peak 88,276,992 bytes. Independent checks used .82 and .03
CPU seconds, peak 89,899,008 bytes. All calculations used
local low-priority CPU. The original high-band campaign
remains a projection.
