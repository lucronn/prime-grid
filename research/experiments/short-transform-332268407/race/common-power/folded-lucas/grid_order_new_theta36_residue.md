# Sanity check on predicting a prime's position from residue classes

The [grid's strongest rising diagonal](grid_diagonal_holdout.md#seventh-sample-and-pooled-check)
gave 263,801 prime pairs against 264,018.45 expected after screening.
For the [radial prediction experiment](grid_order_new_theta36_smooth.md),
6,798 of 21,767 selected labels were prime against 6,798.178 expected
from uniform screened picks. Neither experiment demonstrated a gain.

The residue method below tests how accurately a different predictor
would need to compute **cumulative parity**. An error rate of 0.1%
would suffice for a modeled probability above 50% with at most
1,370 calls and one final proof. The full-size predictor and its
runtime remain open. The [replay](grid_order_new_theta36_residue.py)
checks the calculation, a small exact experiment and deliberate errors.

| Largest modulus | Weighted prefix error at most | Lines | Max prefix calls | Success above |
|---:|---:|---:|---:|---:|
| 23 | 0.1% | 5 | 1,370 | 50.290% |
| 32 | 0.1% | 4 | 2,248 | 50.200% |
| 32 | 0.2% | 8 | 4,496 | 50.338% |
| 32 | 0.3% | 51 | 28,662 | 50.008% |

Each row assumes the stated error bound for each good q in the
[random-stride model](grid_order_new_theta36_line.md#numerical-bounds).
The 1,370 calls would have to average under 6.4 hours each even if
the entire year went to these predictions. The shorter
[64-call search](grid_order_new_theta36_noisy.md) needs fresh conditional
accuracy on every reply, including repeats. The
[279-call search](grid_order_new_theta36_weak.md) needs 90% accuracy
on uniformly random linear masks for each population. These are
different questions with distinct distributions of true answers.

## What is being predicted?

Use the [original sampler](grid_order_new_theta36_line.md#lines-and-queries)
with \(L=18{,}400{,}000\), \(X=2^{332192810}\), \(W=9699690\),
\(S=4Wq\), \(r=1+2Wq\) and \(K=\lceil X/S\rceil\).
At fixed fresh q choose A uniformly among the integers in \([K,2K)\)
and B independently from 1 through \(\lfloor K/(2^{18}L)\rfloor\).
At \(0\le i<L\) the label is \(n_i=r+S(A+iB)\). Set
\[
 k(C)=(r+SC-13)/24,\quad s=SB/24,\quad
 P(t)=\prod_{j\ge1}(1-t^j)^{13}\pmod 2.
\]
The mark at i is the coefficient of degree \(k(A+iB)\) in P.
Every prime marks. Some primes times squares also mark.

For each prime power \(d=p^e\) up to the cutoff and each \(0\le a<d\),
let v be the last index below L congruent to a modulo d. The parity
of marks at all such indices is
\[
 F_d(A+vB)\oplus F_d(A+(a-d)B),\qquad
 F_d(C)=[t^{k(C)}]\frac{P(t)}{1+t^{ds}}.
\]
This follows by canceling the common part of the two geometric series.
A fixed flip depending on \(C\bmod dB\), q, d and B cancels as well.

The predictor is a fixed function of q, d, B and its address C.
Let \(\epsilon_d\) be its error probability for \(C=A\), averaged
over A and B for this q, allowing the same fixed flip at both ends.
The B distribution is the original one even when querying stride dB.
Both endpoints must be answered, including addresses outside the
sampling interval. Their laws differ from that at A by at most
\(LB/K\le 2^{-18}\) in total variation for each fixed B.

Give each bit in block d the integer weight
\(w_d=\operatorname{round}(100\log_2 p)\). Define
\[
 W_c=\sum_d w_d,\quad S_c=\sum_d d w_d,\qquad
 \bar\epsilon=\sum_d d w_d\epsilon_d/S_c.
\]
If e is the weighted number of wrong class parities then
\(E[e]\le 2S_c(\bar\epsilon+2^{-18})\) by summation.
The same addresses may fail every time. For predictions of class
parities directly, replace that bound by \(S_c\) times their weighted
error rate on the actual line distribution.

**Accuracy alone can mislead.** Always predicting even for every
class gives weighted accuracy at least 97.381% at cutoff 32, since
each mark can make at most one class per modulus odd. Its expected
weighted error fraction is at most \(W_cL(a_++f)/S_c\) in the
notation below. The resulting vector is zero and never proposes a
candidate. This percentage applies to class parities, not prefixes.

## Recovering a single marked position

One mark at i gives a word with one set bit per block at \(i\bmod d\).
Two words at separation h agree on that position exactly for \(d\mid h\).
Half the minimum weighted Hamming distance is
\[
 D=W_c-\max_{1\le h<L}\sum_{d\mid h}w_d.
\]
Replacing h by its gcd with the least common multiple of all d
preserves every contributing divisor. Enumerating just those divisor
products below L gives the exact maximum.

| Cutoff | Products | Maximizing h | Shared weight | \(W_c\) | \(S_c\) | D | Calls per line |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | 1,794 | 17,907,120 | 2,409 | 3,231 | 42,063 | 822 | 274 |
| 32 | 9,879 | 18,305,056 | 2,413 | 4,702 | 84,768 | 2,289 | 562 |

If a word is at distance \(r'<D\) from the received vector it is
unique. Propose its index with probability \(1-r'/D\), otherwise
abstain. To find it, use blocks having a single set bit. Those that
agree exactly with the word must have weight greater than \(W_c-D\),
since each remaining block costs at least its weight. Their least
common multiple must therefore be at least L. Combine compatible
subsets by the Chinese remainder theorem, stopping a branch once its
modulus reaches L. Check the remaining candidate's full distance.

## Why the probability bound survives correlated errors

Use the [affine estimates](grid_order_new_theta36_line.md#numerical-bounds)
for each good q. For prime count J and composite mark count H they give
\(La_-\le E[J]\le La_+\), \(E[J(J-1)]\le U\), \(E[H]\le Lf\).
Here \(a_\pm\) are about \(2.53938\cdot10^{-8}\),
\(U<1.014345(La_+)^2\), and \(f<2.635\cdot10^{-10}\).

Give a prime proposal payoff 1, a composite proposal −1 and abstention 0.
The expected payoff over the final coin is at least
\[
 J-J(J-1)-2H-e/D .
\]
For a single clean prime the correct proposal contributes \(1-e/D\)
when \(e<D\). Any wrong proposal has \(r'+e\ge2D\), so its negative
contribution also respects the bound. With zero or two clean primes
every block has even weight in the sense of bit count. The true
vector is at distance at least \(W_c\) from every singleton word,
so even a wrong proposal costs at most \(e/D\). For three or more
primes or any composite mark the displayed bound is at most −1.

Let g and c be the respective probabilities of a prime and composite
proposal, \(z=g+c\), and let
\[
 t=La_- - U -2Lf - 2S_c(\bar\epsilon+2^{-18})/D.
\]
Then \(z\ge g-c\ge t>0\) for the table. Draw T independent lines
given q, with fresh decoder coins and a fixed predictor. Stop at the
first proposal. The probability of proposing a prime is
\[
 \frac{g}{z}(1-(1-z)^T)
 \ \ge\ \frac{1+t/z}{2}(1-(1-z)^T)
 \ \ge\ \frac12+\frac{t(1-2s_0)}{2(1-s_0)},
 \qquad s_0=(1-t)^T<1/2.
\]
For the last inequality put \(v=(1-z)^T\). Twice the middle quantity
minus one is \((1-v)(t-zv/(1-v))/z\). The first factor \((1-v)/z\)
is at least one and \(zv/(1-v)=1/\sum_{k=1}^T(1-z)^{-k}\) decreases
in z, with limit zero at one. Subtract the global allowance below
\(2^{-52}\) for q and the [independent final witness](grid_radial_order_tree.md#certificate).

If error is averaged over q, use \(p_0=La_- - U - Lf\),
\(c_0=U/6+Lf\), \(e_q=E[e\mid q]/D\). A clean singleton occurs with
probability at least \(p_0\). A line with any composite mark or at
least three primes has probability at most \(c_0\). Thus
\(g\ge p_0-e_q,\ c\le c_0+e_q\). First-proposal success increases
with g and decreases with c. Its lower bound is
\[
 (p_0-e_q)\frac{1-(1-p_0-c_0)^T}{p_0+c_0}.
\]
This is automatic if the right side is negative. Average this affine
expression over good q and subtract the same global loss. A mean
weighted prefix error of 0.1% over good q gives **above 50.904%**
at cutoff 32 in six lines, or 3,372 calls.

## What can a shortcut discard?

**Rounding the rank.** Keep the address modulo dB and round
\(\lfloor A/(dB)\rfloor\) down to a multiple of \(2^{15}\).
This removes at most 32,767 labels from the prefix. Charge
\(2^{15}dB/K\) for crossing below K. For each possible omitted
offset the starts that stay in range inject into \([K,2K)\),
so their mark probability contributes at most \(a_++f\).
The total error is below **0.0841%** for \(d\le32\). This requires
the exact value at the rounded address, whose cost remains open.

**Dropping the same address bits everywhere.** Now suppose each
of the 562 endpoint predictions omits a common block of u bits
starting at bit j, with \(j+u\le221243920\). The choice may depend
on q and B. Allow every remaining bit of that endpoint, optionally
also its residue modulo the odd product R of primes from 23 through
\(2^{24}\). Use \(R=1\) without that information. The chosen index
can use the replies and coins, with no further access to the omitted
bits. The proposed label is formed afterward from the true A.

Fix q, B, coins, the low j and high remaining bits of A, and its
residue modulo R. The starts advance by \(2^jR\). At a fixed shifted
endpoint, the observed high bits change at most once via a carry or
borrow. Its low bits and residue are constant. All replies together
are constant on at most 563 segments. There are at most
\((K/2^{j+u}+2)2^jR\) choices of fixed data for A. Thus segments
with fewer than \(2^b\) starts have total mass at most
\(1689R\,2^{b-u}\), using \(K>2^{221243920}\).

On longer segments any proposal follows a progression of step
\(S2^jR\). The [Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
gives a prime fraction at most \(2C(SR)/(b\log 2)\) with
\(C(m)=m/\varphi(m)\). The factor 2 already divides S. Nonreduced
classes have a common divisor smaller than every label. The replay
uses \(R<2^{24678239}\) for the screen and rounds its survival
product down at every prime. Combining the ceiling on g with
\(g\ge p_0-2S_c(\bar\epsilon+2^{-18})/D\) gives the following limits.

| Extra screen | Omitted bits u | b | Prime proposal at most | Weighted prefix error above |
|---|---:|---:|---:|---:|
| None | 128 | 108 | 15.783% | 0.111% |
| None | 256 | 224 | 7.532% | 0.223% |
| Through \(2^{24}\) | 24,679,263 | 992 | 8.619% | 0.208% |

These limits require a common hidden block across the shifted
addresses. Rounding a rank while preserving its stride residue
uses different information.

## Independent checks

The replay recovered 260 deliberately corrupted singletons at each
cutoff across the full index range. The midpoint of two nearest
words correctly produced abstention. With six positions and moduli
2, 3 and 5 it checked every one of \(3^6 2^{10}=746496\) combinations
of true labels and received vectors against the payoff inequality.

For \(q=127,\ W=6,\ X=2^{18}\), all 87 starts and 14 reduced strides
gave 1,218 lines. Dense polynomial prefixes agreed with direct mark
enumeration before introducing 446 fixed errors among 24,360 endpoint
reads. Of 295 proposals, 219 passed the base-two proof and 76 were
composite. FLINT independently classified each proposal. The small
labels, repeated windows and imposed errors exercise the decoder.
They provide no measured accuracy for prize-size predictions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_residue.py
~~~
