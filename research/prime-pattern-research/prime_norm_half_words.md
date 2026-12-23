# Two fixed address words and a single public check

## Protocol · 2026-12-19

The [adaptive rank word](prime_norm_half_rounds.md)
requires a mask depending on all public deletions.
Try two fixed, fully parallel 22-bit words with linear
masks and no public rank construction. The extra bits
might be cheaper to acquire if every weight is a
digit of a raw position. Compare with a 45th bit
giving the parity of the first group. Use a single
primary and independent replay with the same TF25
wheel, slope law, GRH and reserve. Preliminary scalar
estimates suggested a floor just over .50 for eight
rows per group, and over .502 with a public divisibility
check on a single proposed label. Require a finite
analytic bound and an exact toy recovery check. Give
no annual credit for a formal coefficient identity.

* Use two independent groups of \(h=2,4,8,16,32\)
  rows, each with \(n=2^{22}/h\) slots. The first
  address is the XOR of the 22-bit row and slot words
  at all ordinary marks in the first group. Likewise
  for the second group. Return the first address
  unless zero or publicly struck, otherwise return
  the second, including zero. Use no check, then
  public checks at TF26 through TF32. Price both
  endpoints in the public tree model. Debit a first
  singleton with zero address. As a control use a
  parity flag for choosing the group and require
  every row to be empty or a singleton.
* Bound the two-group singleton and empty contributions
  jointly. Add the case of two distinct nonzero singleton
  row numbers in the first group. Their XOR lies in
  a third independent row. Estimate the probability
  that this proposed position is struck while the
  third row is empty of primes. Guard against a zero
  row number, extra marks, a composite at the proposed
  position that escapes the public check and a
  spurious answer from two nonempty groups. Compare
  with an incorrect independent-slot calculation.
* Exhaust both groups of four rows of two slots each
  with all binary mark patterns. Test all possible
  strike masks on the third row on every qualifying
  pair. Compare every credited outcome with the
  actual decoder. Include empty groups, a prime
  at zero, three hits, XOR yielding an occupied row
  and the need for a second group. Test exact probabilities
  using a rational exchangeable row law with multiple
  hits permitted. Verify the finite geometric mask
  directly, by Euler coefficients and by positive
  norms for 16 rows of width 16 with
  \(N_i=127+480(a+i(9+a)),\ 0\le a<16\).
  Also check the compact rational series when the
  anchor is below the step. Charge full-width setup,
  materialization and reading costs separately.

### Conditioning checks

An independent audit confirmed the first three-term
formula and the TF31 scalar estimate. Add a bound on
the joint event of an actual prime at a different slot
and a public hit at the predicted slot by summing over
the possible striking primes in the clipped slope law.
Use this to tighten the empty-row term. Also try the
omitted pairs with one singleton in row zero but at a
nonzero slot. Their XOR is a displaced slot in the
other singleton row. Bound a prime with a struck
companion by the same clipped-slope method, subtracting
any additional prime in the row. Debit the excluded
zero address explicitly. Preserve both comparisons.
Use no independence between the prime and companion
events within a row.

### Follow-up after the first replay

At 32 rows per group the TF26 calculation missed .502
by less than .0000025. Extend the third-row argument
to all patterns of at least three singleton rows in
the first group with XOR row outside the occupied set.
Compute the number by binary characters and by an
independent subset recurrence through 32 rows. Include
the credit in the exact toy-law comparison. Retain
the original endpoints and public charges. Check
whether any threshold changes.

## One private batch

**Two 22-bit words suffice for a conditional floor of
.5000578157 with no public post-sieve** at \(h=8\).
A subsequent check for a small prime divisor on just
the first proposal raises this to .5026568175 through
\(2^{28}\). One extra parity bit and four rows per
group give .5054513668 without any public check.
These results assume acquisition of the aggregate
words. The [short recurrence](prime_norm_half_tags.md)
reduces the description of the required masks.

Use the [fixed TF25 wheel and single and pair estimates](prime_norm_half_rounds.md)
under Dirichlet GRH with zero prior exclusions. The two
groups \(A,B\) have \(2^{22}\) positions each and use
independent uniformly sampled rows. Each row label
has at least 100 million digits. Each slope and
slot has over \(2^{166096420+377}\) eligible prime
anchors. Let \(e,s\) be the true row probabilities of
zero and one primes. For a row of length \(n=2^{22}/h\)
write
\[
 L=2^{21},\quad u=.2811038975,\quad v_0=.2811039304,\quad
 c=.0790194197,\quad v=nv_0/L,\quad
 p=nu/L-n(n-1)c/L^2 .
\]
As \(EZ\le v\) and \(E[Z(2-Z)]\ge p\) for the prime
count \(Z\), we have \(v\ge s\ge p\) and
\(e\ge1-(v+s)/2\). In each credit term \(s^k e^r\)
first substitute this latter expression for \(e\).
The result increases on \(p\le s\le v\), since
\(2k(1-v)>rv\) even at \(k=1,r=2h-1\).
Thus evaluate **the whole term** at
\(s=p,\ e=1-(v+p)/2\). The latter value alone need
not be a lower bound on the true empty probability.
The same argument works with one \(s\) replaced by
\(s-v_0/L>0\), whose logarithmic derivative is higher.

Assign row and position numbers starting at zero.
Concatenate their binary expansions for the 22-bit
address. XOR the addresses at all marked positions in
each group. First argue with prime flags. Use word A
if nonzero and unstruck, otherwise word B including
zero. Define \(S=hs e^{h-1}\). The following disjoint
events give the initial gross credit
\[
                  S(1+e^h)-v_0/L .
\]
A singleton in A wins regardless of B unless it has
the one reserved address zero. If A is empty a
singleton in B wins. In the 45-bit control an extra
bit reports the parity of A. Choose A on odd, B on
even. Counting only rows of weight zero or one, the
gross credit becomes
\[
        S\left((e+s)^h+\frac{(e+s)^h+(e-s)^h}2\right).
\]
The expression in parentheses has nonnegative
coefficients after expansion. Neither formula assumes
independent slots within a row.

## Adding a check at one proposed position

Let \(B_c=2^b\), \(26\le b\le32\). Test the first
nonzero proposal for any prime divisor strictly above
\(2^{25}\) and at most \(B_c\). On a hit switch to the
second word. Every prime survives. Let \(\sigma\)
be the upper survival product of the
[rounded Euler calculation](prime_norm_half_rounds.md)
and let \(R\) be an upper bound on the log inverse
of the actual band product. Use
\[
 D=1-\sigma-10^{-13},\qquad
 R=\log\left(.03240017180909\cdot1.782
              (\log B_c+1/(2\log B_c))\right)
\]
with outward rounding of \(R\). The reciprocal sum
is at most \(R<.251\). For a fixed slot the chance
of a hit is at least \(D\). Truncating survival
inclusion and exclusion after 12 primes costs at
most \(.251^{13}/13!\) beyond the product. Conditional
on the slope each prime fixes one anchor residue
and the rounding cost is at most \(13B_c^{12}/K\)
where \(K=2^{166096820}\).

For different slots \(i,j\), freeze the value of
a prime at \(i\). At each public prime a strike on
\(j\) requires one slope residue by the
[clipped-slope argument](prime_norm_public_sieve.md).
The corresponding error summed over all frozen origins
and terms is at most \(26B_c^{12}/J\) with \(J=K/2^{32}\).
Thus
\[
 \frac uL D-2^{-120}
 \le \Pr(i\text{ prime}, j\text{ struck})
 \le \frac{v_0}L R+2^{-120}.
\]
The lower bound uses the same 12-term truncation and
the upper uses a union over single primes. The
rounding terms fit \(2^{-120}\) even after summing
over a row. A strike precludes primality at its own
slot. Hence a specified slot is struck and its row
empty of primes with probability at least
\[
        d=\max(0,D-(n-1)v_0 R/L-10^{-13}).
\]
The initial comparison used the weaker
\(\max(0,D-v)\).

* If A contains exactly two singleton rows with distinct
  nonzero row identifiers, their XOR is a third row.
  After fixing the singleton positions the third row
  is independent. Credit
  \(S\binom{h-1}2s^2 e^{h-3}d\), with zero contribution
  for \(h=2\). The prefactor \(S\) is a singleton
  in B.
* If one identifier is zero and that row's singleton
  has nonzero slot, the XOR is a different slot in the
  other singleton row. For every fixed nonzero shift
  the chance that the second row is a singleton with
  its shifted slot struck is at least
  \(C=\max(0,nuD/L-n(n-1)c/L^2-10^{-13})\).
  Sum over the prime slot and subtract the probability
  of every additional prime jointly with it. This adds
  \(S(h-1)(s-v_0/L)C e^{h-2}\). A zero slot in
  row zero would give the original singleton position,
  making the stated strike impossible.
* For \(3\le k<h\) singleton rows, credit every
  pattern whose XOR row lies outside the occupied rows.
  Given the occupied labels the displaced row is
  independent, so this adds
  \(Sd\sum_k G_k s^k e^{h-k-1}\). A zero full
  address already switches to B, so imposing a hit
  there only decreases the credit.

To compute \(G_k\), count the subsets of row numbers
of size \(j\) with zero XOR. A nontrivial binary
character contributes the coefficient of \(x^j\) in
\((1-x^2)^{h/2}\) and the trivial one contributes
\(\binom hj\). Averaging gives
\[
 Z_j=\frac{\binom hj+(h-1)[x^j](1-x^2)^{h/2}}h,\qquad
 G_k=\binom hk-(h-k+1)Z_{k-1}.
\]
Indeed removing the XOR itself from a bad set leaves
a zero-XOR subset. Any element outside that subset
can be added to invert the operation. In particular
\(G_2=\binom{h-1}2,\ G_3=\binom h3\).

The total net subtracts .002002 execution loss,
\(2^{-60}\) proof-distance failure and \(4\epsilon\)
for ordinary composite marks on the full \(2^{23}\)
positions, with \(\epsilon<8.4\cdot10^{-9}\).
The check is a public predicate computed after the
single private batch. On all hits it discards a
certified composite. Other cases receive only the
specific event credits above.

| Rows per group | No check | Parity bit control | First tested depth over .502 in the three pair bounds | First over .502 with higher weights | Net there |
|---:|---:|---:|---|---:|---:|
| 2 | .48082830 | .46960345 | none | none | — |
| 4 | .49673750 | .50545137 | none | none | — |
| 8 | .50005782 | .51918346 | 31, 28, 28 | 28 | .50265682 |
| 16 | .50081640 | .52518881 | 28, 27, 27 | 27 | .50300991 |
| 32 | .50099774 | .52799845 | 27, 27, 27 | 26 | .50220062 |

At eight rows and TF28 the successive pair bounds
are .5007767780, .5020314631 and .5022717540.
At 32 rows and TF26 they are .5015139573,
.5019631282 and .5019975482. The higher-weight
credit changes that last crossing. With four rows
the final TF32 value .5003031237 still clears .50.
An independent prime-researcher derived the parity
control and checked the first pair formula and
joint substitutions. The counting argument for
two-hit-only decoders does not cover these events.
Even when A has several hits, B can supply the prime.

## Formal address and cost

For a given row put \(I=(N_{n-1}-7)/24\),
\(T=z^{\text{step}/24}\), \(E(z)=\prod_{j\ge1}(1+z^j)\).
In reverse order the bit \(j\) of the raw slot
index is a run of \(2^j\) ones followed by as many
zeros, repeated. The required bit is therefore
\[
      [z^I]\frac{E(z)^7}{(1+T)(1+T^{2^j})}.
\]
A row bit which is one uses just \(E(z)^7/(1+T)\).
Over the binary field, multiplying by \(1+T^n\)
truncates both masks exactly at \(n\). The physical
anchor is below the step so all later powers are
irrelevant. This generates every mask from the row
parameters without a ranking step.

At \(h=8\) both groups require 664,387,216 packed
random bytes in total. At TF28 the
[public price](prime_norm_half_rounds.md) charges a
cap of 14,900,056 primes, 10 ns per odd, 50 ns per
strike and 100 µs to 1 ms per prime including the
tree. A single-label test can reuse that tree, with
at most 29 batches of \(2^{19}\) leaves. The same
365-day model, 75-day reserve, setup, inputs, raw
position charges, one primary and signed independent
replay leave **16,181,565–17,718,301 seconds** to
acquire, decode and process the actual answers,
including any retries. The corresponding allowances
are 16,188,400–17,718,953 at \(h=16\), TF27 and
16,191,473–17,719,197 at \(h=32\), TF26. The
acquisition time remains unknown.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_words.py
~~~

The [replay](prime_norm_half_words.py) checked all 65,536
mark pairs on two eight-slot groups. Among the controls
were 480 compatible strike masks, 48 same-slot cases,
48 displaced same-row cases, 96 third-row cases and
256 triples. An A triple alone pointed to an unmarked
address on 14,336 paired inputs. Give each two-slot
row the probabilities \((12,1,1,2)/16\) for the four
mark masks, and strike an unmarked queried slot with
probability one half. A product of marginal empty-slot
probabilities gives the wrong empty-row mass. The exact
credited event mass is \(134271/524288\), versus
\(31631317/67108864\) for the actual rule and
\(7042273/16777216\) without a check. This is a
logic test under a stipulated toy law. A separate
subset recurrence verified the character counts through
32 rows. All 112 coefficient comparisons and 28
rational mask checks passed. The two runs used .58
M4 CPU seconds, .71 summed wall seconds and 32,522,240
bytes peak RSS. No production labels, GPU or cloud.
