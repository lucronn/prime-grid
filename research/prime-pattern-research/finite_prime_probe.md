# Adaptive residue tests on the entire five-factor population

## Protocol · December 21, 2026

An off-grid product can reuse four of a candidate's five primes.
If its later divisors reveal the hidden residues of those four,
many cheap proxy screens might identify stronger candidates. Compare
every adaptive strategy of sparse equality tests with the same
strategy on independent rows having the same signs and marginals.
Use the [octet lift model](gfn_aligned_octet_moment.md#which-repeated-residues-matter)
after its physical 81.773-bit cut. Include every five-subset
of the 115 variable primes as a potential proxy, whether eligible
or not. Give observations, feature extraction and inference for
free. The primary comparison is total variation of the whole
transcript including the genuine divisibility indicators, independent
of which candidates the selector chooses. The earlier calculation
only controls one zero-winner event per fixed prefix.

Test whether a uniform ceiling below \(10^{-16}\) holds at one
residue per row per remaining prime, and below \(10^{-4}\) at
1,024. Require the same depth to cover observations and validation
together. Reject the argument on any mismatch in exhaustive small
quartet counts, incidence ranks, or adaptive transcript expansions.
Test a truly dependent rectangle as a positive control. The model
is a hypothesis about the unseen arithmetic. This study uses no
labels or fitted rule. It does not license exclusion of any input.

## Scope of the information

Take \(n=2^{21}\), the 115 variable primes in the
[fixed grid](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys), and
\(B_A=512\prod_{i\in A}p_i\) for every five-subset A. There are
\(L=153476148\) such rows. The potential discovery jobs still
come from the same 5,312,089 eligible products. Only 4,301,440
passed the 32-bit sieve and actual deeper supply is unknown.

At each remaining prime \(q=1+2nk\), condition on the prescribed
signs. The order-\(2k\) subgroup of n-th powers has two parity
cosets, each of size k. In the fresh-lift model a row's
\(B_A^n\bmod q\) in its coset has index
\[
 X_A=c_A+\sum_{i\in A} U_i\pmod k ,
\]
with independent uniform \(U_i\) and fixed translations.
Different q are independent. This represents shared fields
exactly within the model. Asking whether the power has a specified
residue is either trivial by parity or one equality \(X_A=y\).
For instance, testing a d-th power against a specified residue
uses at most \(\gcd(d,k)\) such guesses. A fully exposed residue
or a general predicate on many values can exceed the budget.

The selector can adapt the row, q, and guessed value to every
prior response. Count at most H distinct guesses per row at each
q, including any true divisibility inquiry. A hit identifies
the full index, so future queries on the same coordinate are
determined. Use a finite set of q as large as needed, including
an entire modeled range up to the square roots. The comparison
world uses independent uniform indices across both rows and q
with the same translations, signs and budgets. Other randomness,
such as terminal thinning, can be coupled identically when
independent of the indices. None of these hypotheses establish
the distribution of the actual residues of fixed integers.

## Four rows suffice for the whole transcript

Any three row indices are independent and uniform over every
modulus. Four are too if their symmetric difference is nonempty
by the [unit-minor argument](gfn_aligned_octet_moment.md#which-repeated-residues-matter).
For an empty difference, label the rows 1 to 4. Let d be
the number of fields on all four. Every other used field lies
on two rows. Equal row sizes force the multiplicities on opposite
edges of the complete graph to be equal. Call those on the
three opposite pairs a, b and c. Then \(a+b+c+d=5\).
Distinct rows require at least two positive edge types.

* Exactly two positive types give a four-cycle with an alternating
  row relation. The triple result bounds every four-coordinate atom
  by \(1/k^3\).
* With three positive types the columns for edges 12, 13, 14 and
  23 have determinant of magnitude two. Thus each atom has
  probability at most \(2/k^4\), with equality possible at even k.

The number of assignments for given a, b, c and d on F fields is
\[
 \frac{F!}{(F-10+d)!\,d!\,(a!b!c!)^2},
\]
interpreted as zero if too few fields are available. Sum separately
for the two cases, then divide each total by 24 to forget the row
labels. At \(F=115\) the unordered counts R and T respectively are
625,412,440,769,839,800 and 3,132,670,149,395,948,700.

For one q let f be any event of the adaptive transcript. Fix all
external randomness and all other primes. Direct feedback at other
q can then be simulated. Retain the decision tree for this q.
Skip repeated queries and simulate any known row responses.
At a node asking \(X_i=y\), let \(f_0,f_1\) be the miss and
hit continuations. Write
\[
 f=f_0+{\bf1}_{X_i=y}\bigl(f_1-f_0^{i=\bot}\bigr).
\]
In \(f_1\) the row is fixed to y. In \(f_0^{i=\bot}\) simulate
every future probe of i as a miss. This substitution is valid
inside the indicator because after the miss the continuation
never asks y again. It also implements the case where all k
values would be exhausted, by extending the tree arbitrarily
at impossible histories within the same query limits.

Expand until a leaf or four indicators have been multiplied.
Terms with at most three indicators and constant coefficients
agree in expectation. At four the unexpanded difference has
absolute value at most one. The four rows must be distinct,
since choosing an indicator freezes its row in either continuation.
For a fixed unordered four-set there are at most \(8H^4\)
such remainder terms, counting multiplicity. To see this, fix
the ordinal from 1 to H of the chosen probe on each of its four
rows and the three continuation signs in chronological order.
Use the miss continuation until a chosen ordinal is met, then
take the specified sign and freeze its row. This reconstructs
at most one term. In particular there is no permutation factor,
even when an answer changes which row will be queried next.

Charge each term by the probability of its four specified values
in **both** laws. Independent indices cost \(1/k^4\) per atom.
Summing the bounds across q by replacements, using every integer
\(k\ge K=234858361249\cdot2^{22}=985067364020125696\), gives
\[
 \operatorname{TV}\le H^4 D,\qquad
 D=8\left(\frac{R}{2(K-1)^2}
     +\frac{2{L\choose4}-R+T}{3(K-1)^3}\right)
 <2.578199\cdot10^{-18}.
\]
This is a bound on any event, including data-dependent selection
and stopping. It holds conditionally on earlier screens with the
fresh-lift hypothesis. A complete table of genuine strikes on
all rows costs \(H=1\), even though its number of prime positions
is enormous. At \(H=1024\) the bound is below .000002834760.

## Separating proxy observations from genuine strikes

An independent selector could still screen the target itself.
As a stricter comparison allow h *other* values plus one genuine
strike per coordinate, so \(H=h+1\). In the independent-row
world separate the actual strike bit from the stream answering
other guesses by giving the latter a fresh independent index.
The control can simulate this stream using random coins. It can
still make each genuine strike inquiry on the same terms. No
advantage from direct target screening is counted as prediction.

For one coordinate condition on all others, making even its true
strike bit available for choosing the guesses. The sequence up
to its first hit follows a single all-miss path of length at
most h for each value of the bit. On a strike the true index
cannot hit another value, whereas the independent stream hits
with probability at most \(h/k\). Off a strike the respective
probabilities at each guess are \(1/(k-1)\) and \(1/k\), giving
TV at most \(h/[k(k-1)]\). Average with weights \(1/k,1-1/k\).
An incompatible sign costs zero. The total extra error over all
coordinates is at most \(2hL/(K-1)\). This allows authentic
strikes to be revealed adaptively and charged by the control.

For the binary-feedback comparison only, let the true strike
history for each potential job be used solely to determine its
prime label. A label is positive on survival of all its gates
and a separate independent terminal test. Conditioning on a
positive label therefore removes just the one strike value per
compatible q. For one row the off-target transcript changes by
at most \(\sum_{k\ge K} h/[k(k-1)]=h/(K-1)\) on conditioning
on success. The joint law of a binary label of probability p
and the transcript differs from the independent product by at
most \(2ph/(K-1)\). Indeed the negative-label signed difference
is the negative of the positive-label one for each fixed probing
policy. Even when each label value gives a different policy,
apply the bound separately to the two policies. Condition on
the other rows and telescope over at most 4,301,440 potential
jobs. Proxy-only rows can be simulated directly. The binary
column below assumes \(p\le 5\cdot10^{-7}\) per row. This
is an additional calibration condition, stronger than a floor.

| h | General absolute probability error | Binary upper bound |
| ---: | ---: | ---: |
| 1 | \(3.117\cdot10^{-10}\) | \(4.562\cdot10^{-17}\) |
| 15 | \(4.675\cdot10^{-9}\) | \(1.691\cdot10^{-13}\) |
| 63 | \(1.968\cdot10^{-8}\) | \(4.326\cdot10^{-11}\) |
| 1,023 | \(3.154\cdot10^{-6}\) | \(2.835\cdot10^{-6}\) |

The entries include \(D(h+1)^4\). With only pass/fail feedback
and the binary cap, even 15 paid jobs at h=1,023 have gross
success below .000010335 by a union bound along the all-miss
path of the independent strategy. In the general comparison the
control still pays for the same direct information. These errors
are upper bounds on absolute change in discovery probability
against the **independent** simulated control, with proxy
observations and inference free. For a comparison within the
original shared-field law, run that control with independent
dummy replies for off-target queries and genuine direct queries
on the shared fields. Moving the control back adds at most D
because its entire direct transcript needs only one true residue
per coordinate. For a difference of two arbitrary strategies
subject to the same H, transferring both from the shared to
independent fields can instead cost \(2DH^4\), before separating
any off-target replies. In general the triangle inequality
charges each strategy's own comparison error once.

There are no new prime yields or price credits. Retain the
[matched quota and charges](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
including generation, screen, retries, recovery, proof, audit
and independent replay. A different probe would need many-value
predicates, a demonstrated failure of the fresh-lift law, or
another source of information.

## Checks and reproduction

The [driver](finite_prime_probe.py) counted all 5,985 and 367,290
quartets on seven and eight fields by XOR and signed equality.
Respectively 105 and 2,940 had empty difference, of which 105
and 2,100 had a signed equality. Convolving independent field
coordinates checked all three incidence types at k from 2
through 6. Forty adaptive trees agreed with the low-degree
expectations and the pointwise remainder bounds at every
assignment. The binary rectangle attained TV 1/2. All 272
single-coordinate conditional checks matched the two formulas.
The arithmetic bounds use rational numbers. These are synthetic
controls, without held-out prime labels or independent validation
of the physical distribution.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u finite_prime_probe.py
~~~

The two low-priority M4 runs took .53 CPU / .58 wall seconds
combined, peak RSS 18,350,080 bytes. No GPU, remote computation
or full-size primality test.
