# Unequal weights in the prime-selection rule

## Protocol · 2026-12-20

Keep the two [packet draws](prime_norm_half_lottery_runs.md),
the [charged screen](prime_norm_half_lottery_sharing.md), both
caps, both proof paths, one proposal and all acquisition charges.
Start with the [ordered threshold calculation](prime_norm_half_lottery_votes.md).
Retain the full integer score of every residual-prime block,
including repeated or overlapping periods. Allow arbitrary
within-block dependence across positions. Test the raw score
distribution without using the variance of an individual vote
as a proxy for the lattice spacing.

* First try the frequency scale from the total variance for
  regular sums. Challenge it with equal lattice jumps, rare
  large jumps, superincreasing weights, deterministic inputs,
  signed scores and a large atom at the threshold. Compare
  charging all large blocks to the initial lcm against a test
  that needs no such observations.
* For a real frequency \(t\) use the sum of the variances of
  the complex phases of the independent reference blocks.
  Stop at its first crossing of \(b^2\) by \(\pi\), otherwise
  invert exactly on the integer lattice. Use two independent
  copies of one block to weight its possible differences by
  their contribution at the crossing. Test the prediction
  that for \(b\ge25\) the integral of the absolute characteristic
  function over the rescaled frequency interval \([-1,1]\)
  is at most \(\sqrt{2\pi}/b\), including all high harmonics.
  Use the same cutoffs for every proposed winner. Account for
  the changed law on prime labels and correlated coordinates.
* Combine this with equal frequency budgets for the sign gates
  and one-sided estimates when the current and previous budgets
  differ. First use groups of eight on the full explicit table
  budget, then check group sizes 2 through 12 within the valid
  frequency range. Include exact inversion, finite Fourier errors,
  the partial terminal groups, leakage, joint choice and actual
  prior probabilities. Require an upper bound below .50 to retire
  a path. Compare the deeper route and the minimum expected number
  passing a filter before unrestricted further processing.
* Test arbitrary real table values by preserving each threshold
  pattern with an integer linear inequality on the whole finite
  product. Bound the size using an independent set of active rows
  and the length of a constraint row. Price the Fourier norm of
  the resulting long integer score. Include exact ties, signed
  coefficients, both constant outcomes and weight shifts depending
  on the observed transcript. Compare with a selection by highest
  score, where winning requires several comparisons.
* Tiny deterministic controls only. Use the integral on individual
  jump angles below, at and above multiples of \(\pi/2\), through
  32 periods, at \(b=25,27,35\). Compare the phase and difference
  definitions for finite nonidentical inputs. Test crossing and
  no-crossing examples on scores with a few repeated block types.
  Compare the gate expectation with direct integer counts, the
  Fourier representation and a deliberately wrong variance-only
  bound. Check small CRT panels with nonconstant votes on common
  periods 7, 11, 13, 14, 21 and repeated seven. Preserve every
  outcome in small exact threshold panels with ties, including
  irrational scores by exact squared comparisons. Check the
  physical bounds using integer and interval arithmetic. A
  failure of an identity requires repair before extrapolation.
  No model fitting or prediction rates from the small panels.

### Additional comparisons before measurement

A second prime-researcher found that paired comparisons can
use the probability of an undefeated vertex in a random
tournament. Try choosing the highest score from a packet by
an exact ordering, including arbitrary preassigned ties.
Compare a shifted gate with an upper sign bound on each edge.
For the latter integrate the derivative from a randomized
tournament to the upper gate. Use only a pointwise excess
bound \(1/(1+\pi)\) above one first. Test stronger constants
only after this replay. Charge a single common polynomial
description of every pair in each group, including exact
ties. Allow a threshold on the maximum by adding a default
outcome.

For dense tables exploit \(\sum q\le2^{66}\) in three places.
Price prime divisors above \(2^{36}\) by the sum of the
periods. Bound the number of remaining distinct blocks by
\(2^{34}\). Bound the product of any \(s=320000\) moduli
by their arithmetic mean raised to \(s\), and bound the
expanded centered norms by a binomial sum at retained degree
160,000. Test a joint allowance of 360 with these counts
and the earlier allowance of 270 without those improvements.
Keep the one-dimensional error bound in both cases. Test
ordered and maximum selection for all group sizes through
twelve allowed by \(b\ge25\). Challenge the result with
all binary tournaments up to five vertices, ties, conflicting
edge priorities, correlated small score vectors, and a
negative control using the same sign for both sides of a tie.
Include a shared-prime grid where separate treatment of
apparently distinct periods changes the winning position.

### After the first measurements

The first Fourier check omitted the translation factor of
the squared shift. Include its half-step translation. The
corrected 81 checks passed. The derivative estimate at the
dense budget gave .418468 for a maximum. Test a stronger
pointwise inequality. For each opposing pair \(x,y\) allow
the entire polygon
\[
     0\le x,y\le5/4,\quad |x-y|\le1,\quad 1\le x+y\le2.
\]
Test whether the sum of the row products is bounded by one
plus the sum of \(x+y-1\). Reduce by separate affinity to
vertices, then by ordering the positive row products. For
a fixed number of positive rows charge the cost of each
internal edge to the losing row. Charge edges to zero rows
to the positive endpoint. Compare direct enumeration through
four vertices with the separated bound, check the complete
forward list at five vertices, and test through twelve with
exact integer arithmetic. Preserve a failed size with a
witness. Compare a \(6/5\) envelope for the actual majorant
using a sharper elementary sine bound. If the pointwise
inequality holds, use the same edge treatment to test
ordering by an arbitrary weighted threshold at each position,
counting first-match products with their appropriate one-sided
bounds. Keep separate results for the more general initial
transcript and for explicit tables.

### More general budget

To test all \(2^{42}\) residual blocks with a 33-million-bit
initial transcript, try centered degree 120,000 and phase
allowance 312. Count how many unit restrictions can be added
by a 64-bit block above \(2^{42}\), given that every other
unscreened prime exceeds \(2^{22}\). Compare with the supply
from \(2^{42}\) to \(2^{47}\) under the same GRH assumption.
Debit missing primes below the split when pricing those above.
Charge the expected screened count for this unconditional upper
bound and pad the final group even on a partial packet. Target
.50 with five positions, then check other valid group sizes.
For an additional check, convert fixed-priority threshold
decisions to maxima by rescaling the signed margins on their
finite supports. Test first positive, ties and the empty case.

## Decision

Allow a different additive score at **every position**, with
arbitrary real entries, signs, scales, exact ties and repeated
periods. On the shallow proof path the following are upper
bounds on choosing a prime from both packets together, under
Dirichlet GRH. Table acquisition is free in this comparison.

| Observations | First position passing its threshold | Highest score |
|---|---:|---:|
| Original \(2^{40}\) coprime blocks | .369470 | .451214 |
| Explicit periods \(q\le2^{64},\ \sum q\le2^{66}\) | **.309788** | **.369173** |
| Initial lcm through \(2^{33000000}\), then \(2^{42}\) coprime blocks | .426390 | .494859 |

The middle row includes the full contribution of every
period sharing a residual prime. It covers arbitrary sums
of local lookups using those periods. The last row allows
arbitrary initial observations of the specified kind followed
by one real-valued lookup per block and position. The earlier
[binary restriction](prime_norm_half_lottery_votes.md) is
removed. These are limits on the stated observation and
selection rules. They leave open other functions of several
unrevealed blocks, a subsequent ranking using new information,
and the deeper maximum-score rule.

For the explicit periods the expected number passing one
threshold per position must exceed **2,483,522** on the
shallow path or **328,856** on the deeper path to contain
a prime with probability .50. The latter bound uses a positive
sieve and does not require GRH. It allows arbitrary processing
after the thresholds.

## Observation model and comparison of measures

Use the [two independent draws](prime_norm_half_lottery_runs.md),
1,024 rows of 32,767 distinct slots apiece, possible overlap
between packets, no prior exclusions and the two and three
conditions. Retain the [screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md)
and abort above 3.8 million survivors in either packet.
Let \(W\) be the product of the screening primes from five
and \(\delta=\varphi(W)/W\), so \(.11<\delta<.110454\).
The slopes, the prior coins and both screening residues
are free. An allowed adaptive initial transcript fixes one
progression \(a=a_0+Lh\) in each packet, with \(W\mid L\).
On each such cell the \(h\)'s are independently uniform
in consecutive ranges. This follows by induction on the
[observed residues](prime_norm_half_lottery_tails.md).

Fix the transcript. An observation block is \(h\bmod q_\ell\)
with \(q_\ell\le2^{64}\) and pairwise coprime blocks. Use
\[
    X_j=\alpha_j+\sum_{\ell=1}^n f_{j\ell}(h\bmod q_\ell)
\]
at position \(j\) with arbitrary local tables. They can use
the fixed data. Within a block all the positions use the
same random residue. Choose either the first threshold pass
in an order fixed by the initial data, or a maximum with
ties resolved by such an order. A uniform random priority
order covers the original uniform first-nonempty-packet rule.
For a maximum one may also decline to propose a label.
Choosing across the two packets requires the winning position
to win within its own packet. We bound that necessary event
and sum across packets.

Use the [joint arithmetic comparison](prime_norm_half_lottery_votes.md).
The common reference \(U\) is the product of uniform block
residues. For candidate \(i\), \(U_i\) conditions each block
to be a unit for the label at \(i\). Its density relative
to \(U\) is bounded by the product of \(p/(p-1)\) over new
prime factors outside \(6L\). A position already forced
composite by the cell contributes zero. Under Dirichlet GRH
the prime fraction in an admissible shallow cell is at most
\(p_+/\delta\), \(p_+=1.30289\cdot10^{-8}\), multiplied by
the unit price of the extra primes in \(L\). Write \(D\)
for the combined price, counting each prime just once.
The actual prime-conditioned law agrees with \(U_i\) on
small sets of blocks up to the endpoint errors below.
The positive sieve at the deeper depth instead compares its
normalized upper measure to \(U\). At either depth the
ordinary unweighted law compares to \(U\).

## A frequency scale for arbitrary jumps

For one coordinate write \(Y_\ell=f_{j\ell}(h\bmod q_\ell)\),
\(\phi_\ell(t)=E_U e^{itY_\ell}\) and define
\[
    d(t)^2=\sum_\ell(1-|\phi_\ell(t)|^2).
\]
This is the sum of complex phase variances, sensitive to
the frequency of the measurement. Assign budget \(b\ge25\).
After integerizing the threshold as described below, use the
first \(T\in(0,\pi]\) with \(d(T)=b\). If there is no
crossing, invert the integer indicator exactly through
\(\pi\). The first crossing guarantees \(d(t)\le b\) on
the entire integration range, regardless of later returns
to zero. We only need existence of a cutoff for the proof.

A variance-only method can fail badly. For \(n\) independent
Bernoulli variables of parameter \(p\), each multiplied by
\(M\), the standard deviation is \(M\sqrt{np(1-p)}\), yet
\[
       d(t)^2=4np(1-p)\sin^2(Mt/2).
\]
At \(n=4,p=1/2\) the largest atom is \(3/8\) for every
positive integer \(M\). For rare jumps with \(4np(1-p)<b^2\)
the entire integer frequency interval is available, even at
arbitrarily large spacing. Otherwise the first crossing
scales exactly as \(1/M\). The regular estimate
\(d(t)\le|t|\operatorname{sd}_U(X_j)\) remains valid.
The new argument also covers the cases where that estimate
is too large, without exposing any further anchor residues.

### Integrated concentration

Let \(\phi(t)=E_U e^{itX_j}\). At a crossing,
\[
           \int_{-1}^1|\phi(Tu)|\,du\le\frac{\sqrt{2\pi}}{b}.
                                                               \tag{1}
\]
To see this take an independent copy \(Y'_\ell\) of the
block and put \(a=T|Y_\ell-Y'_\ell|/2\). The identity
\(d(Tu)^2=\sum_\ell E[2\sin^2(au)]\) holds exactly.
Weight each block and pair of values by its contribution
\(2\sin^2 a/b^2\) times its original probability. The weights
sum to one. Drop zero endpoint weights from the exponent,
which can only enlarge the upper bound. Independence and
Jensen's inequality give
\[
 |\phi(Tu)|\le e^{-d(Tu)^2/2}
       \le E_{\rm weights}\exp\left(-\frac{b^2\sin^2(au)}
                                                 {2\sin^2a}\right).
\]
For \(0<a\le\pi\), concavity gives
\(\sin(a|u|)\ge|u|\sin a\). Integrate the Gaussian.
For \(a>\pi\), write \(a=m\pi+r\) with \(m\ge1\) and
\(0\le r<\pi\). Bound one period by
\[
 J\le\frac{24}{23}\frac{\sqrt{2\pi}}{b}
                 +(\pi-1)e^{-b^2(23/48)^2/2}.
\]
Indeed on \([-1/2,1/2]\) use
\(|\sin x|\ge23|x|/24\), and outside that interval
through \(\pm\pi/2\) use \(23/48\). The integral over
\([-1,1]\) in \(u\) costs at most \(2(m+1/2)J/a\) if
\(r\le\pi/2\) and \(2(m+1)J/a\) otherwise. Both are at
most \(3J/\pi\). The ratio to \(\sqrt{2\pi}/b\) is below
.99645 at \(b=25\) and decreases. This proves (1) for
every mixture of jumps. Two prime-researchers independently
checked the difference representation and period constants.

### Several scores at once

For a group of frequencies \(t_j\) with \(d_j(t_j)\le b_j\)
use one joint phase \(v_\ell=\exp(i\sum_j t_jY_{j\ell})\)
per block. The difference of two unit-modulus products is
bounded in modulus by the sum of the component differences.
Apply the triangle inequality to the independent-copy
differences in the direct sum of \(L^2\) over blocks, divided
by \(\sqrt2\). This gives
\[
       \sum_\ell\operatorname{Var}_{U}(v_\ell)
                          \le\left(\sum_j b_j\right)^2 .
\]
For \(U_i\), center at the raw mean before restricting that
block. At most two new prime factors above \(2^{22}\) divide
any block. The variance bound increases by a factor at most
\(1/(1-2/2^{22})\). The cutoff for each comparison therefore
works under all proposed winners' measures, without changing
the functions when we sum their contributions.

## Real table entries and finite Fourier norms

A threshold or a directed pair comparison on the finite
product space is an affine inequality in the one-hot table
coordinates. Perturb the intercept toward the desired tie
winner by less than the smallest nonzero gap, then scale
to have margin at least one on all inputs. Constant outcomes
are immediate. For each unordered pair perform this once,
using the negated integer form for the reverse comparison.
Only the truth values need to be preserved. Different
comparison forms can be integerized separately.

Multiply each constraint row by its required sign. Keep an
independent set of columns spanning the column space of the
constraint matrix. There are \(k\le1+\sum q_\ell<2^{107}\).
A feasible vertex exists. From a feasible point whose active
rows have rank below \(k\), move in their nullspace, choosing
a sign that makes some other constraint decrease. Full column
rank guarantees such a row. At the first new equality the
active rank increases. Continue to \(k\) independent tight
rows. Cramer's rule and multiplication by the absolute
determinant give integer coefficients. Each replaced row
has norm at most \(\sqrt{n+2}\), since the original row has
an intercept and at most one entry per block. The coefficients
thus have magnitude at most \((n+2)^{k/2}\). With
\(n\le2^{42}\), the base-two log of the resulting score span
plus two is below \(2^{112}\). This is an existence proof of
a representation, with no need to find it in a search.

Even this span fits the analytic comparison. The Fourier
norm for exact lattice inversion of an interval of length
\(N\) is at most \(1+\log N\) by integrating the lesser
of \(N\) and \(\pi/|t|\) in normalized measure. For the
[sign approximation](prime_norm_half_lottery_votes.md), use
\[
 S(x)=\frac{\sin\pi x}{\pi x},\quad K(x)=S(x)^2,\quad
 H(x)=\sum_{m\ge1}(K(x-m)-K(x+m))+2xK(x).
\]
Use \(S(0)=1\). Truncate at \(M=2^{2^{113}}\). On
the relevant scores, including a unit shift, the uniform
error is below \(2^{-120}\) by the inverse-square tail.
The translated kernels have common density \(1-|u|\)
on \([-1,1]\). Sum their geometric multipliers before
bounding absolute values. Each string is bounded by
\(\min(M,1/|\sin\pi u|)\), whose integral is at most
\(2(1+\log M)\) by symmetry and concavity on the half
interval. The \(2xK(x)\) term has bounded density by
integration by parts. Hence the norm of any individual
gate is below \(2^{116}\). Products of twelve cost less
than \(2^{1392}\) in norm. The real-score extension does
not enlarge the residue product in any coefficient.

## Numerical transfer budgets

Use the centered [prefix expansion](prime_norm_half_lottery_votes.md)
at degree \(d_0\). To recall its error test, for each prefix
expand the product of \(m_\ell+Y(v_\ell-m_\ell)\) where \(m_\ell\)
is its reference mean. The remainder at one is bounded by
twice the sum of absolute last retained coefficients over
prefixes. This follows from multiplying one more unit phase.
By orthogonality, the squared norm of the last coefficient
at a prefix is exactly the probability of \(d_0\) successes
for independent flags of means \(1-|m_\ell|^2\) there.
If their summed mean is bounded by \(V<d_0\), the squared
norm's square root is bounded by
\(\exp(-(d_0-V)^2/(4d_0))\). Transferring the squared norm
and the truncated expectation requires \(s=2d_0\) blocks
per term. In place of the earlier crude count, use
\[
       \sum_{j\le d_0}\binom n j 2^j
          \le (2en_*/d_0)^{d_0}
\]
for the specified upper limit \(n_*\) on \(n\), by inserting
\(Y=d_0/(2n_*)<1\) in \((1+2Y)^{n_*}\). Square this price
for the second moments.

For the shallow path the sum of absolute errors in one
joint pattern distribution under Dirichlet GRH is at most
\[
      2^{166096420+29+27+2}\,Q/H_0
\]
where \(H_0\) is the progression length after the initial
transcript and \(Q\) the product of the selected residual
moduli. This is the [common-interval estimate](prime_norm_half_lottery_votes.md)
with \(\log_2 H_0\ge221461780-\lceil\log_2L\rceil\).
It uses both endpoints, the main term shared by all admissible
classes, and the prime count lower bound \(H_0 2^{-27}\).
The unweighted anchor comparison against \(U\) costs only
\(Q/H_0\). The table gives the exponent of the remaining
arithmetic margin after expansion and the separate norm
saving before summing prefixes.

| Family | \(d_0\) | \(\sum b_j\) | \(V\) | Price per order bit, including \(Q\) | Arithmetic margin | Norm saving in bits |
|---|---:|---:|---:|---:|---:|---:|
| Original | 220,000 | 420 | 176,401 | \(64+41\) | 776,668 | 3,116 |
| Dense | 160,000 | 360 | 129,601 | \(48+20\) | 1,444,942 | 2,083 |
| General transcript | 120,000 | 312 | 97,345 | \(64+28\) | 285,302 | 1,542 |

The original line uses the earlier bound \((2n)^s\) on
the second moment expansion. In the general line
\(n_*=2^{42},\ \log_2 L\le33000000\). Use
\(2en_*/d_0<2^{28}\). In all lines \(V\) includes the
unit restriction. The smallest norm saving covers both
prefix sums of at most \(2^{42}\) terms and the product
Fourier norm. Thus products of up to twelve gates have
absolute transfer error below \(2^{-80}\). This includes truncation
and the small change on normalizing the positive measure.

### Dense table reduction and price

For \(q\le2^{64},\sum q\le2^{66}\) use the [prime-power
reduction](prime_norm_half_lottery_votes.md). The list may
depend on the original free observations. First disclose
the anchor modulo the lcm through \(y=2^{24}\). When two
maximal powers in a period exceed \(y\), disclose the smaller
one too. There cannot be three. The [census](quadratic_line_radius_strip_dense.md)
gives 1,077,871 primes through \(y\). Since \((\log q)/q\)
decreases above \(y\), the initial log cost is at most
\(24\cdot1077871+24\cdot2^{18}=32160360\).
Each original lookup now depends on at most one remaining
prime power. Merge all powers of each prime to their largest
one and add their contributions at each slot. This preserves
the **entire score**.

Each residual prime has its own representative original
period at least as large as its residual power. Thus the
residual moduli are distinct and their sum is at most
\(2^{66}\), so \(n(n+1)/2\le2^{66}\) and \(n<2^{34}\).
For any \(t\le s=320000\) distinct blocks the product is
at most \((2^{66}/t)^t\le(2^{66}/s)^s<2^{48s}\) by the
arithmetic mean inequality and monotonicity. The squared
expansion costs at most \(2^{20s}\), giving the dense row.

The explicit width limit is generous. At 320 decimal GB/s
one can write fewer than \(2^{66}\) bits in the longest
18,109,703-second acquisition allowance. The limit applies
to the periods of the explicit tables charged at one bit per
coefficient. A method using implicit information at still
larger total periods requires its own analysis.

### Combined cost of unit restrictions

Let
\[
        C_b=\frac{.110454}{3}\,1.782\,b\log2
                 (1+1/(2(b\log2)^2)).
\]
This bounds the contribution from new prime factors through
\(2^b\) by the [Rosser–Schoenfeld product bound](https://doi.org/10.1215/ijm/1255631807)
and the verified screen. The original case uses
\(D\le C_{46}\exp(1/46)<2.138976\).

In the dense case all new prime factors above \(x=2^{36}\)
divide original periods. Their sum is at most \(\sum q\)
since the sum of distinct prime divisors is at most the
integer. Each contributes at most \(1/(x-1)\) to \(\log D\).
Thus \(D\le C_{36}\exp(2^{66}/(x(x-1)))<1.664295\).

For the general transcript put \(w=2^{42},x=2^{47}\).
Each block has at most one prime above \(w\) and the
initial transcript adds at most \(33000000/42\) of them.
The [two-endpoint GRH bound](quadratic_line_radius_strip_grh.md)
gives at least
\[
    P=(x-w)/\log x-\sqrt x\log x-\sqrt w\log w
                  >4184578777465
\]
primes in \((w,x]\). Each missing prime in this interval
saves at least \(1/(x-1)\) in the log of the full product
through \(x\), since the primes are at most \(x-1\).
Each prime above \(x\) costs at most that much. Hence
\[
       D\le C_{47}\exp((2^{42}+33000000/42-P)/(x-1))
                           <2.141680 .
\]
These prices are for nonnegative comparisons after the
candidate-specific laws have been transferred. They do
not require candidate independence.

## From a frequency comparison to one prime proposal

For a centered integer decision \(A=1_{\{x>0\}}\) without
ties use \(x=T Z/(2\pi)\) on its integerized input \(Z\).
At a crossing put
\[
    p(x)=(1+H(x))/2,\quad g(x)=p(x)+K(x)/2,\quad
    h(x)=p(x-1).
\]
At exact inversion take \(p=g=h=A\), with kernel contribution
zero. The [sign identities](prime_norm_half_lottery_votes.md)
give \(0\le p,h\le1,\ g\ge A,\ p-K/2\le A\) and
\[
     g(x)-h(x)=\tfrac12\left(K(x)+(S(x)+S(x-1))^2\right).
\]
For \(x<0\), \(h(x)\le\sin^2(\pi y)/(6\pi^2 y^3)<.006\)
where \(y=1-x\). Use hundredth intervals on \([1,1.5]\)
with the right numerator and left denominator, then bound
the sine by one. The Fourier transforms of the two squares
are supported on \([-1,1]\) with sup norms at most their
integrals one and two. Thus (1) gives, for **any** threshold,
\[
       E_U K\le\sqrt{2\pi}/b,\qquad
       E_U(g-h)\le1.5\sqrt{2\pi}/b.                         \tag{2}
\]
This calculation uses the complex translation in the
transform of the second square. In numerical integration
its factor \(e^{-\pi i u}\) shifts the first moment by
one half.

### First positive position

Split the fixed order into groups of \(r\) within each
packet and pad the final group by automatic rejections.
Put \(b=B/r\) with \(B\) the joint allowance. Index the
positions from zero. Any global winner is a group winner,
so its event is bounded above by
\[
      c_i g_i\prod_{j<i}(1-h_j),\qquad c_i=.994^{-i}.
\]
Transfer each product under its proposed prime. On the
common reference the terms with \(h_i\) in place of \(g_i\)
telescope to at most \(c_{r-1}\) in sum. The remainder is
bounded by \(\sum_i c_i(g_i-h_i)\), giving a group charge
per position
\[
    A_{\rm first}=
        \frac{c_{r-1}+1.5\sqrt{2\pi}\sum_i c_i/b}{r}.
\]
As a control a first-positive choice is itself a maximum
after rescaling each signed margin so its smallest positive
value exceeds all later positive values. Work backwards on
the finite product and add a default zero for the empty case.
This is an existence argument. The ordered bound is tighter.

### Maximum score, including near ties

For all pairs in a group test who wins the comparison.
Use opposite signs for the two directions, a common cutoff
for those directions and budget \(b=B/(r-1)\) per unordered
pair. The same comparison is used under every candidate law.
On the event that \(i\) wins, \(\prod_{j\ne i} g_{ij}\ge1\).
With \(p\) in place of \(g\) the row products sum to at most
one. Indeed, orient each edge independently with probabilities
\(p_{ij},p_{ji}=1-p_{ij}\). There is at most one vertex with
all edges pointing out. This argument does not require
transitivity of the approximating probabilities.

For \(x>0\) the sign series gives
\[
 g(x)-1=\frac{\sin^2(\pi x)}{\pi^2}
  \left(\frac1x-\sum_{m\ge1}(x+m)^{-2}\right)
 \le\frac{\min(x,1/(\pi^2x))}{1+x}\le\frac1{1+\pi}.
\]
Use the integral from one to infinity for the sum. For
negative \(x\), \(g(x)\le1\). Interpolating each edge by
\(p+uK/2\), the derivative of the summed products costs
at most \((1+u/(1+\pi))^{r-2}\sum_{i<j}K_{ij}\).
At the dense budget this already gives .418468 with five
positions using the cap count. A sharper pointwise argument
removes the integral of this factor.

### Sharp inequality for opposing entries

For each pair let \(x=g_{ij},y=g_{ji}\). We have
\[
    0\le x,y\le1+c,\quad |x-y|\le1,\quad
                   1\le x+y=1+K_{ij}\le2 .
\]
Taking \(c=1/4\) follows from the last bound on \(g\).
In fact \(c=1/5\) works. For \(0<x<1\), Euler's product for
the sinc gives \(S(x)^2\le e^{-\pi^2x^2/3}\le1/(1+3x^2)\).
Thus \(g(x)-1\le x/((1+x)(1+3x^2))\le1/5\), since
\(1-4x+3x^2+3x^3\) is positive at its interior minimum
\((\sqrt5-1)/3\). Above one the earlier bound suffices.

For the entire polygon with \(0<c\le1/2\), the inequality
\[
       \sum_i\prod_{j\ne i}g_{ij}\le 1+\sum_{i<j}K_{ij}     \tag{3}
\]
holds **if and only if**
\[
           (1+c)^{r-1}+c\le1+2c(r-1).                    \tag{4}
\]
Here the characterization concerns the full polygon. Its
counterexamples need not be generated by actual sign gates.

To prove sufficiency, maximize the left side less the
edge costs. It is affine in each pair when all other pairs
are fixed. Choose a maximum at vertices \((1,0)\),
\((1+c,c)\), \((1+c,1-c)\) or their reversals. Order
rows by decreasing product. The larger entry of each edge
with at least one positive row must face the earlier row.
Otherwise that row's product excluding the edge is strictly
larger and swapping increases the objective. On two zero
rows a swap preserving both zeros can always be made.
If a zero would become positive the original point could
not maximize. Hence use only forward orientations.

Call an edge special if its forward entry is \(1+c\). At
\(i<j\), with rows now numbered from one, a special edge
with reverse entry \(v\) costs \(c+v\). Allocate \(2c\)
to the earlier row and \(v-c\) to the later. On a special
edge \(j=i+1\), transfer a further \(c^i\) from the earlier
to the later. Each positive row \(j\ge2\) has only special
incoming edges and receives from them
\[
            c^{j-1}+\sum_{i<j}(v_{ij}-c)
                     \ \ge\ \prod_{i<j}v_{ij}.
\]
The inequality follows by increasing the factors one at a
time from \(c\), with other factors at most one. Give the
first row the initial unit. A row with \(k\ge1\) special
outgoing edges retains at least \(2ck-c\), which pays for
its product increase of at most \((1+c)^k-1\).
By convexity it suffices to check \(k=1,r-1\), exactly
equality at one and condition (4). A zero row needs no
credit. Conversely let the first row have every outward
pair \((1+c,c)\) and all other pairs be ordinary in order.
The resulting two positive products are \((1+c)^{r-1}\)
and \(c\). This proves necessity.

A prime-researcher supplied the allocation proof. A separate
integer calculation fixes the number \(k\) of positive rows.
With \(j\) earlier rows, all \(j\) incoming edges are special.
Charge costs to the receiving row inside this set and to
the positive row on edges leaving it. For \(a\) incoming
values of \(1-c\) and \(b\) special edges to zero rows
the net contribution is
\[
   (1+c)^{k-1-j+b} c^{j-a}(1-c)^a
           -2cj-(1-2c)a-2cb .
\]
Separate convexity puts the maximum at \(a=0,j\) and
\(b=0,r-k\). This gives an upper bound without needing
to enforce the final product order again. Both methods
give (3) through six rows for \(c=1/4\) and eight for
\(c=1/5\). The first failed star gives row sum less
edge costs \(4361/4096\) and \(507741/390625\) respectively.

### Probability of a prime winner

Use (2) on each of the \(\binom r2\) edges of (3). Each
winning product needs only \(r-1\) comparisons. Its
allocation fits even when the slots' scores are correlated.
The resulting common raw charge per position is
\[
                A_{\max}=\frac1r+
                  \frac{\sqrt{2\pi}(r-1)^2}{2B}.
\]
All pair gates were chosen before conditioning on a prime
at any particular slot. Every product is nonnegative, so
the full unit ratio applies. The winner under either rule
must win in its group. Sum the physical comparisons over
all groups and both packets. A partial group can be padded
with ineligible dummy positions below all actual scores.

For a fixed initial cell the marginal contains \(p_+/\delta\),
and the number of positions is bounded by the realized
survivor count plus at most \(2(r-1)\) padding positions.
Average over the **original draws**, including aborted
draws with no proposal. The expected survivor count is at
most \(2\cdot1024\cdot32767\,\delta(1+2^{-100})\) by the
[screen calculation](prime_norm_half_lottery_inert.md).
The larger transcript gives no right to this density inside
a single cell. Unconditionally the upper bound for either
rule is
\[
 \left(2\cdot1024\cdot32767\,p_+(1+2^{-100})+
                  2(r-1)p_+/.11\right)
                \left(D A+2^{-70}\right).
\]
The error includes the largest prefix leakage multiplier
and normalization. The best group sizes in the replay
are 10, 10, 9 for ordered thresholds and 6, 6, 5 for maxima,
in the order of the opening table. At the tightest crossing
the general-transcript five-position result is below .494859.
A common minimum acceptable score or abstention after the
maximum is covered. Position-specific eligibility followed
by ranking with a separate score requires another comparison.

## Expected shortlist at the two depths

For one scalar threshold use the entire budget \(B\).
The upper and lower sign approximations differ by \(K\).
Move the upper approximation from the physical prime
or sieve measure to its reference and the lower from
the raw reference back to the actual anchor. By (2) the
difference costs at most \(\eta=\sqrt{2\pi}/B+2^{-70}\).
Let \(M_0\) count accepted positions on both packets,
zero on abort. The earlier [shortlist proof](prime_norm_half_lottery_votes.md)
now gives
\[
  \Pr(\text{any accepted prime})\le
       c_0\left(E M_0+7600000\eta\right),
\]
where the shallow coefficient is \(p_+ D/.11\).
For the deeper path put \(z=2^l\) and omit the prime
factors of all blocks and of \(6L\) from the one-root
Selberg square. Its coefficient is \(3D/(.11\,l\log2)\).
Use \(l=52000000\) for the original and 50,000,000 for
the dense case. The latter arithmetic margin in bits is
at least
\[
 166096762-32160360-2\cdot50000000-68\cdot320000-28
                  =12176374 .
\]
The same transfer therefore applies with ample room.
The expected list lengths required at .50 are strictly
above 1,928,196 and 263,574 for the original observations,
or 2,483,522 and 328,856 for the dense case respectively.
The unconditional deeper estimate is a necessary list-size
condition. It does not exclude a maximum chosen from a large
list on that path.

## Replay and resource decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_weights.py
~~~

* The [replay](prime_norm_half_lottery_weights.py) sampled
  672 single-jump integrals at three budgets. The largest
  ratio to (1) was .974610 rounded up. The finite inequalities
  above supply the guarantee between sample points. Twenty-four
  phase identities, 100 Jensen checks, 12 correlated phases,
  eight exact inversions and eight crossings agreed. Three
  high-spacing controls violated the variance-only atom bound.
* The first Fourier check omitted the half-step translation
  in the shifted square. Restoring the factor gave agreement
  in all 81 direct gate expectations, including signed scores
  and different lattice spacings. Integerization preserved
  96 decisions on panels containing 15 ties, including
  irrational comparisons and constant signs. All 3,125 first
  positive panels matched the backwards rescaling with a
  default zero.
* The 1,098 tournament orientations included 738 without
  an undefeated vertex. All 81 weighted groups passed.
  Choosing the same sign for both sides of a tie produced
  162 conflicts. At each polygon cap the exact direct check
  covered 105,927 vertex assignments, all orientations through
  four positions and the forward assignments at five. The
  separated integer optimization and the allocation proof
  agreed through twelve, including the failed stars.
* For the actual signed words on clip 600 the grouped integer
  scores matched all 24,024 queries on 6,006 starts. There
  were 13,728 individual block totals above one. Moving only
  the period-fourteen argument by six kept its marginal but
  broke the shared residue, changing 1,791 winning positions.
* Two prime-researchers independently derived or checked the
  first-crossing bound, unit prices, real integerization,
  tournament allocation, arithmetic margins and selection
  constants. Four low-priority local runs including the first
  failed check used **2.10 M4 CPU seconds**, 2.31 summed wall
  seconds and 68,173,824 bytes peak RSS. The final replay took
  .53 CPU and .62 wall seconds. Independent tiny checks were
  untimed. No GPU, cloud use, model fitting or large labels.

Keep the [pre-cap supply](prime_norm_half_lottery_runs.md)
under Dirichlet GRH exceeding \(2^{221461753}\) or
\(2^{166096735}\) proof-eligible starts at each fixed slot
and slope. The [earlier costs](prime_norm_half_lottery_strands.md)
include the original inputs, 10,800 seconds setup, bitmap
operations and selection, output, 75 reserve days, one
deterministic proof and independent replay. The candidate
paths each charge 553,654,609 or 498,289,591 squares and
996,578,221 or 830,483,167 linear steps at .0066899224
and 0–.001 T4 seconds respectively. Remaining allowances
of 15,375,589–17,368,916 or 16,448,608–18,109,703 seconds
must cover the screen, acquisition of every score, all
residues and table movement, retries and handoff.
The upper bounds retire the specified shallow additive rules
even granting these operations for free. There is no measured
prime enrichment. The [direct model](prime_near_precision.md)
gives **139,017–159,354 years for 50%** on one M4 thread and
one T4 with independent final survivors, proof and replay.

The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules) checks apply.
The $150,000 tier requires a distinct prime of at least 100
million digits, earliest verifiable UTC deterministic proof,
reproducible public methods and code, hardware and timing
records, unrestricted redistribution, independent checking
and a published citation after EFF-approved refereed review.
No qualifying discovery.

### Next decisive experiment

Test a two-stage predictor. Let one additive score decide
eligibility and a separately chosen additive score rank the
eligible positions. The priority rescaling argument does
not order arbitrary eligible scores. For a local group,
write winning as eligibility at one position and, for
each competitor, either rejection or a loss in the score
comparison. Test a common reference law with randomized
eligibilities and a tournament on the resulting subset.
Compare the exact multilinear extension with a product
of separate majorants. Charge overlaps only once, including
the cost of every frequency used in an expanded term.
Try the same idea for a short fixed list of candidates
passed to a new reader and for the deeper positive measure.
Use exact grids with sparse eligibility, ties, opposite
rankings, correlation of the two scores, and a control
showing whether naive concatenation reverses the winner.
If the bound fails, identify which dependence of the two
stages can still supply new information.
