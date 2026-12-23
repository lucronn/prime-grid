# What survives a binary split of the 43-lag Euler reader?

## Protocol · 2026-12-20

Use the [fixed projection](prime_norm_one_index.md)
with the first 43 lags of the reciprocal
\(F=\mathtt{0x120400400409}\) on each of two
TF25 rows. Keep the 44-lag version as a control.
Consider both registering the binary filtration
directly and combining the input labels in each
residue class first. Test whether a binary
decomposition exposes fewer ordinary Euler inputs,
including when it jumps across the common power
of two in the stride.

* For \(g=s/24\) peel \(\nu_2(g)\) even steps
  symbolically. At an odd step check the carry
  from each of the seven taps, including its sign
  relative to the requested low digit. Compare
  the denominator-cleared series to direct positive
  \(4x^2+3y^2\) counts, to a direct quotient and
  to an age partition with no denominator expansion.
  Use \(127+480(a+i\Delta)\) for every \(a<\Delta\),
  \(\Delta=3,4,5,6,7,8\), and widths 9, 45, 73.
  Take all 44 slots of the output, including negative
  addresses as zero. Include missing-carry, wrong
  branch and truncated-input controls.
* At each new depth \(r=0,\ldots,22\), allow one
  independent collection of linear forms per Euler
  residue class before a final joint linear read.
  Find the exact sum of the required ranks with and
  without projection. Derive a closed expression for
  the missing direction. Check it by a second method
  using actual coefficient masks. Try choosing any
  direction in the 44-dimensional space, after the
  depth and stride have been chosen. Seek a bound
  uniform over directions. Reject a material late
  reduction if less than 1% of the direct row can
  be saved from depth 17 onward. State the scope of
  this test for correlated arithmetic inputs.
* To check that correlations do not invalidate a
  linear lower bound over actual rows, give the
  evaluator the low anchor and slope bits fixing
  each section. Try to extend the [slope argument](prime_norm_slope_order.md)
  to a common class modulo \(2^{96}\) in both words.
  Require an exceptional probability below \(2^{-60}\)
  at the physical depths, and a simultaneous result
  for every possible anchor residue, assuming
  Dirichlet GRH. Check distinct small classes on real
  norm rows, including at least one finite example
  in which a shorter tape fails this property. Keep
  a promised or approximate reader separate.
* Price per-branch and per-ordinary-input deadlines,
  including proof and independent replay, in the
  existing hardware scenarios. Count packed input
  preparation separately. Do not allocate arrays of
  Euler size or conduct target tests. Use one M4
  thread, small offline replays and no accelerator.

### Stronger controls before replay

The prime-researcher obtained 38 saved dimensions
after 17 odd splits and zero from split 18 onward
when dropping the last lag. Test every raw missing
coordinate by packed bit planes of the field powers
and independently reconstruct the original lag columns
on all predicted exceptions and deterministic control
samples. Try a bound on arbitrary directions by
enlarging the field subspace by five dimensions and
counting six disjoint translates. Also allow shifts
of the common anchor class through \(2^{k+10}\)
steps in the section filters. Treat finite boundaries
conservatively even if a canceled cofactor uses the
same column twice. Check a reduced polynomial example
where shift-dependent weights defeat an unadjusted
crossing count.

## Result

At the seventeenth split after reaching odd stride,
omitting the last lag saves **38 out of 4,194,303**
independent binary contributions. One more split
eliminates even this saving. Choosing an arbitrary
one-dimensional kernel can save at most 20,790 at
any of these late cuts. These are exact linear costs
when each Euler residue class sends its own linear
forms to a joint linear read. A separate argument
below treats short filters on the actual correlated
candidate rows. The cost of a joint arithmetic
evaluator remains open.

### Carries and finite masks

Use \(n=2^{22}-1,\ k=166096420\) and the
[fixed sampler](prime_norm_shared_phase.md). Write
\(g=s/24=2^v h\) with \(h\) odd and
\(I=(N_{n-1}-7)/24=2^v A+r_0,\ 0\le r_0<2^v\).
Let \(B=E(z)^7\) and
\(F(T)=1+T^3+T^{10}+T^{22}+T^{34}+T^{41}+T^{44}\).
The lags are the coefficients of \(B/F(z^g)\)
at \(I-jg\). Define
\(\Lambda_b^M H=\sum_{\ell\ge0}H_{M\ell+b}z^\ell\)
for \(0\le b<M\). Pulling the even shifts through
the first \(v\) sections gives
\(B_*=\Lambda_{r_0}^{2^v}B\) with denominator
\(F(z^h)\). This is symbolic. Producing \(B_*\)
is still an arithmetic task.

At odd stride multiply numerator and denominator
by \(F(z^h)\). For low digit \(b\in\{0,1\}\)
write \(jh=2c_j+e_j\) at each nonzero tap.
Starting from numerator \(P\), the new numerator is
\[
          \sum_{j:F_j=1}
             z^{c_j+e_j(1-b)}\Lambda_{b\oplus e_j}^2 P .
\]
The denominator stays \(F(z^h)\) by Frobenius.
For \(M=2^r\), the \(r\)-step clearing polynomial
is \(F(T)^{M-1}=F(T^M)/F(T)\). Its terms need
to be counted after cancellation and clipping.

The [packed replay](prime_norm_circle_sections.py)
took 109 shifts and .00316 CPU seconds to compute
the reciprocal through a full period. Multiplying
by \(F(T^M)\) and clipping to each lag endpoint
gave the following nonzero numerator incidences
before the remaining reciprocal.

| Extra digits \(r\) | Lag zero | Sum over 44 | Lag 43 |
|---:|---:|---:|---:|
| 1 | 7 | 308 | 7 |
| 2 | 37 | 1,628 | 37 |
| 16 | 1,440,745 | 63,392,780 | 1,440,745 |
| 17 | 2,095,226 | 92,189,440 | 2,095,202 |
| 18 | 2,096,488 | 92,244,973 | 2,096,464 |
| 19 | 2,097,051 | 92,269,751 | 2,097,029 |
| 20 | 2,097,841 | 92,304,553 | 2,097,819 |
| 21 and later | 2,096,186 | 92,232,182 | 2,096,185 |

Once \(3M\ge n\) only the constant term of the
remaining reciprocal contributes. The first 43
lags then have 90,135,997 incidences and touch
all \(n\) ages. The last 43 coefficients of the
full reciprocal period vanish, consistent with
\((1+T^{2^{22}+1})/F(T)\) of degree \(2^{22}+1-44\).

### Rank after grouping by section

Let \(\alpha=T\bmod F\) and \(Q=2^{22}\).
The [lag basis change](prime_norm_deleted_pairs.md)
identifies the impulse at reversed age \(e\)
with \(\alpha^e\). At depth \(r\) each
\(0\le a<M\) with \(a<n\) selects a section
\(\Lambda_{b_a}^M B_*\), where
\[
 b_a=(A-ah)\bmod M,\qquad L_a=\lfloor(A-ah)/M\rfloor .
\]
The requested indices are \(L_a-ih\) at ages
\(a+iM<n\). The sections differ since \(h\)
is odd. For \(0\le r\le22\), put \(t=Q/M\).
The class length \(t_a\) is \(t\) except \(t-1\)
at \(a=M-1\), including a possible empty class.
Its columns are \(\alpha^a(1,\alpha^M,\ldots,
\alpha^{(t_a-1)M})\). The power \(M\) is Frobenius,
so the rank is \(\min(44,t_a)\). A rank-43
projection loses one dimension precisely when its
kernel generator belongs to that span. The sum
of the class ranks is necessary by restriction
to each class, and sufficient by sending a basis
of forms from each.

For \(r\le16\) even the short class has at least
44 positions. The totals are \(44M,43M\).
From \(r=17\) each full-register class already has
independent columns. Write \(V_t\) for the space
of polynomials of degree below \(t\) in \(\alpha\).
Omitting lag \(j\) has kernel generator
\(z_j=\sum_{l\le j} F_l\alpha^{j-l}\).
In particular \(z_{43}=\alpha^{-1}\). Since
\(\alpha^Q=\alpha^{-1}\), inverse Frobenius gives
\[
 z_j\text{ in class span}\quad\Longleftrightarrow\quad
     \sum_{l\le j}F_l\alpha^{(a-j+l)t}\in V_{t_a}.
\]
The replay formed the high binary coordinates of
\(\alpha^{at}\) using short numerators and the
packed reciprocal, then XORed the required translates.
It compared all predicted exceptions and control
samples to elimination on actual lag masks.

| Omitted lag | Loss at 17 | Loss at 18 |
|---|---:|---:|
| 0–2, 41 | 39 | 1 |
| 3–9, 34–40 | 26 | 0 |
| 10–33 | 37 | 0 |
| 42–43 | 38 | 0 |

Splitting an independent class produces disjoint
column spans apart from zero. At most one child
can contain the kernel generator and only if the
parent did. Thus zero loss persists. The four
single losses correspond to actual columns at
ages \(0,1,2,Q-2\), so persist too. At lag 43
one can also prove zero loss directly for \(t\le16\).
A norm-one polynomial in \(V_t\) must be a monomial.
Its product with its reciprocal Laurent polynomial
equals one because the degree span \(2(t-1)\)
is below 44 after clearing negative powers.
The tested exponent \((a+1)t\) lies between
\(t\) and \(Q\), excluding every allowed monomial.

For a general nonzero kernel direction \(z\),
at depth 17 multiply each hit
\(z^{1/M}\alpha^{32a}\in V_{32}\) by
\(1,\alpha,\ldots,\alpha^5\), using inverse
Frobenius for the root. The six products lie
in \(V_{37}\), disjoint across hits because the
exponents are spaced by 32 modulo \(Q+1\) with
one extra place in the last gap. They lie in a
single multiplicative coset of the circle.
The [one-sided Fourier bound](prime_norm_one_index.md)
for such a coset is 92,701 at nonzero characters.
The subspace indicator has nonnegative transform
supported on its orthogonal subspace. Therefore
six times the number of hits is at most
\[
     2^{37}(Q+1)/Q^2 + 92701(1-2^{37}/Q^2).
\]
The integer bound is **20,790**. Refinement gives
the same bound for all later cuts, even if a new
direction is chosen at each cut.

### Shifted independence on actual anchors

Fix any low residues \(\alpha_0,\beta_0\bmod 2^{96}\)
of the physical anchor and slope, writing
\(a_{\rm phys}=\alpha_0+2^{96}x\),
\(b_{\rm phys}=\beta_0+2^{96}y\).
The ranges of \(x,y\) have lengths
\(2^{s_0+34},2^{s_0+2}\) where \(s_0=k+270\).
At step \(m2^{96}\) the [GRH prime count](prime_norm_prefix.md)
has the same prime support and normalized endpoint
error at most \(2^{-275}\). Every slot at every
fixed slope has over \(2^{k+281}\) prime witnesses,
all ordinary marks. The [inert-prime scalar lemma](prime_norm_slope_order.md)
gives recurrence order at least \(2^{s_0}\)
on each slot tape. It still applies after removing
fewer than \(2^{s_0}\) terminal terms since
\(2p+1\le2^{34}-1\) at each guard.

Write \(f_{y,i}(x)\) for these tapes and set
\(D=2^{s_0-260}=2^{166096430}\). Except on a
fraction below \(2^{-93}\) of slopes, for **every**
anchor low residue the columns
\[
      f_{y,i}(x+j),\qquad i<n,\quad 0\le j\le D
\]
are linearly independent over the binary field on
the common prefix of length \(2^{s_0+34}-D\).
This huge shift range is a theoretical bound.

Use windows of \(H=2^{s_0-44}\) successive values
of \(y\), with \(X\) the shift in \(x\).
A dependency at offset \(b\) gives a nonzero
polynomial row \((P_{b,i}(X)X^{ib})_{i<n}\)
with \(\deg P_{b,i}\le D\) acting on the tapes
at the window's left endpoint. If the rational
row span contains a coordinate, take at most
\(n\) independent rows and a pivot minor as in
the [exact slope calculation](prime_norm_slope_order.md).
In the adjugate expansion allow
\[
        D'=(H-1)\left(\binom n2+n-1\right)+nD<2^{s_0}.
\]
The extra column covers a repeat before cancellation
and the degree allowance leaves the entire prefix
needed for the hypothesized dependencies. The
nonzero determinant gives a scalar annihilator of
degree below \(2^{s_0}\) on the tape shortened by
\(D'\), contradicting the scalar lemma.

Otherwise take the full-support polynomial kernel
\(R_i\) from the same calculation. Each tie of
highest degrees satisfies
\[
       |\deg R_i-\deg R_j+(i-j)b|\le D
\]
for some pair. At separation \(l\) this allows at
most \(2D/l+1\) integral offsets. Summing over
pairs gives at most
\(2D(nH_{n-1}-(n-1))+\binom n2<32Dn\), where
\(H_j\) denotes a harmonic number and
\(H_{n-1}\le1+\log(n-1)\). Divide by the window
length and union over \(2^{96}\) anchor low
residues to get the stated exception, uniformly
in \(\beta_0\). Even two positions can tie over
\(2D+1\) offsets when monomial weights are allowed.

The additional valuation \(w=\nu_2(\Delta_0+b_{\rm phys})\)
is less than 74 except with probability \(2^{-74}\).
Then \(v=d-2+w\) in the wheel notation and
\(w+r\le95\) at the relevant cuts. Thus the low
residues fix all the required Euler sections at
that slope. Total exception is below \(2^{-73}\).
For exact binary linear filters within classes,
then linear recombination across classes, independence
forces a polynomial matrix factorization of the
target columns whenever the composite shifts stay
within \(D\). Restrict each class and take rank
over the rational function field to obtain the same
lower bound as above. A unit shift here increments
the anchor by \(2^{96}\), equivalent to
\((W/3)2^{96-w-r}\) in the section. Arbitrary auxiliary
addresses, weights depending on the remaining
anchor bits, or average-error acquisitions fall
outside this argument.

### Price and replay

Use the two full rows from the [previous experiment](prime_norm_one_index.md).
With zero prior exclusions, the same Dirichlet GRH
and execution assumptions, the 43-lag policy has
floor .51704635 conditional on acquisition. Allow
16,196,724–17,719,794 seconds for all remaining work
on one M4 thread and one T4 after primary, independent
signed replay, 75 reserve days, setup, handoffs,
random inputs and position costs. Even allocation
gives the following per-row ranks and average seconds
per transmitted scalar, charging both rows.

| Odd splits | Full rank | First 43 | Seconds per scalar |
|---:|---:|---:|---:|
| 0 | 44 | 43 | 188,334–206,044 |
| 10 | 45,056 | 44,032 | 183.92–201.22 |
| 16 | 2,883,584 | 2,818,048 | 2.874–3.144 |
| 17 | 4,194,303 | 4,194,265 | 1.931–2.112 |
| 18–22 | 4,194,303 | 4,194,303 | 1.931–2.112 |

The measured .00316 seconds covers generating the
binary mask alone. At the direct cut, the deadline
is 1.93–2.11 seconds per distinct Euler coefficient.
No reader was timed at the physical addresses. The
[direct projection](prime_near_affine_trials.md)
still applies.

The [replay](prime_norm_circle_sections.py) matched
99 registers, 792 grouped answers, 70,897 odd-section
coefficients and 3,589 direct rank checks including
1,488 losses. Dropping a carry broke 15,878 terms,
taking the wrong branch broke 32,638 and removing
the oldest age changed 78 registers. All 64 small
anchor classes attained rank 16 with 32 or 63
observations, and none with eight. A prime-researcher
independently obtained the carry and rank totals
and flagged the repeated-column endpoint now also
covered in the earlier proof. The first run used
the cruder pair count's exponent in a check of
the harmonic improvement. The corrected exponent
is −93.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_circle_sections.py
~~~

Three low-priority M4 runs took 1.80 CPU seconds,
1.97 summed wall seconds and 60,358,656 bytes peak
RSS. No new target labels, GPU, cloud or prize-size
arithmetic.
