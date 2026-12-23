# Errors on grid prefixes and on pooled Euler queries

## Protocol · 2026-12-19

Use the [primary grid](quadratic_line_radius_strip_singular_cube_grid.md)
at \(k=20\) with the same wheel, probabilities, setup
reserve and one proof plus independent replay.
Consider errors depending deterministically on the
draw, the endpoint and all other replies. Measure
mean binary error over the random grid and a uniform
member of a prespecified query list. Charge every
selected row and all visits including repeats.

* Swap adjacent marks on every residue. Predict a
  uniform bound below \(2.69\cdot10^{-7}\) on error for
  each fixed prefix, yet probability below \(10^{-7}\)
  of finding a prime by the original adaptive descent.
  Check on all binary supports of lengths 2, 4 and 8.
  Test whether changing only the final decision can
  mislead the entire path.
* Pool the parity and bitwise XOR of mark indices
  in each row into a binary error-correcting code
  **before acquisition**. Use the same single deletion
  with a different short polynomial circuit in each
  numerator. Select from the last odd row. Credit
  only a singleton there. Check the conditional
  probability recurrence including repeated draws
  against all \(4\times 2\) binary grids.
* Use a primitive binary BCH code of length \(2^m-1\).
  Choose the largest consecutive even number of
  required roots starting at exponent one that
  fits the message. Primary schedules are \(m=9\)
  with eight equal rows of \(2^{21}\), and \(m=10\)
  with twelve of \(2^{20}\). Predict a sufficient
  unconditional mean bit tolerance above 1% in both.
  Compare the original lengths at \(m=9\) and eight
  or fourteen equal rows of \(2^{20}\) at \(m=10\).
  Require positive residual time at 1 ms per
  weighted input, charging even zero weights.
* Verify the two production field periods, generate
  the 12-row generator, encode one word and locate
  a full radius of errors from its actual syndromes.
  At length 15 with two four-position rows, check
  every support against direct coded masks and every
  correctable error vector by syndrome lookup. Test
  single-deletion pooling on all residue pairs
  including repeats at miniature wheel heights 8, 9
  and fresh 11, 13, stride \(17m_{\rm wheel}\),
  translation one and four residues. Obtain marks
  by divisor counts. Reject any failed identity.
  One low-priority local thread, no production labels.

Before running, strengthen the swap prediction to
zero successes. The original adjacent pair retained
at the last step must itself have odd parity.

### Shorter follow-up after the first replay

At 12 and 14 equal rows of \(2^{20}\), protect
the parity vector first, then only the selected
row's 20 index bits. Use two words of 31 or 63
bits, shortening by the unused systematic dimension
in each. Predict a tolerance above 1% with at most
62 replies for mean errors on the actual queries.
Separately bound the selection debit for a uniform
catalog of all counterfactual second queries.
Check both field periods, shortening, the full
error radius in each round, and every joint
correctable error for two toy rows of length four
with two length-seven codes. Charge both rounds
on every path and all visits.

## One wrong decision can destroy every discovery

On the [original 23-reply grid](quadratic_line_radius_strip_singular_cube_grid.md),
there is a deterministic surrogate with error below
\(2.681\cdot10^{-7}\) at **every fixed prefix** and
**zero discovery probability**. A different set of
59 pooled measurements tolerates 1% mean error on
the actual replies with a conditional success floor
above .55885. The distinction between a fixed input
and an adaptively selected input matters here.

Keep the original wheel, heights, stride and random
grid at \(k=20\). In each residue class define the
surrogate sequence by swapping the marks at \(2i\)
and \(2i+1\), for all \(i\). Return its prefix parity.
This is one consistent table, even for repeated
residues. The quotient of the requested degree by
the deletion index gives the zero-based endpoint
within the row. Every even length is exact. At an odd
length the only possible discrepancy comes from
the two marks in the straddling pair. The marginal
prime upper bound \(h\) and extra-mark bound \(e\)
give error at most \(2(h+e)\) by a union bound.

All eight original full lengths are even. If any is
odd in parity, the exact and surrogate paths agree
through the last two-position interval. Both of
its boundaries have even prefix length. The interval
has odd parity, so it contains exactly one original
mark. The surrogate picks the other position. That
position is composite because every prime is marked.
This also handles grids containing extra marks. A
cruder bound from charging adjacent prime pairs
and extra marks is \(9.654\cdot10^{-8}\). The
counterexample concerns the original decoder and
fixed-input error guarantees. Constructing this
surrogate can itself require the exact inputs.

There is also a reply-count constraint. Assume for
each fixed transcript the proposed address has
prime probability at most \(h\). This holds for a
grid position chosen by transcript and residue
coins alone. Allow adaptive binary probes and pad
short transcripts to length \(q\). On a draw where
success survives any one wrong bit, the error-free
transcript and the \(q\) transcripts with a single
flip must all propose primes. They are distinct at
the first differing decision. Fix the coins, or
couple the same coins across these paths, and sum
the prime events over all transcripts. The chance
of such a robust draw is at most
\[
                  \frac{2^q h}{q+1}.
\]
This is below .046851 at 23 replies and .333161
at 26. Half requires at least 27 in this model.
An extra arithmetic ranking step would require
its own fixed-transcript prime bound.

## Pool before acquisition

Write \(R=2^{20}\), \(N_i=C+mu+iS\) in the notation
of the original grid. Draw \(r\) independent residues
\(a_j<R\), with replacement, and take \(n_j=2^{b_j}\)
positions of residue \(a_j\). The message of each row
has \(1+b_j\) bits. They are the parity of all its
marks and the bitwise XOR of their zero-based indices.
Use the index XOR from the **last** row with odd
parity, or make no proposal if all parities are zero.
Submit that one label to the original deterministic
proof and independent replay. Credit only a singleton
prime on the selected row and no composite marks
anywhere in the drawn rows.

Each linear functional of these messages is one
pooled binary coefficient. Put
\[
 y=q^{RS/24},\qquad H(q)=E(q)^7/(1+y),\qquad
 A_j=(N_{a_j+(n_j-1)R}-7)/24,\qquad A=\max_j A_j .
\]
For requested row weights
\(c_j+\sum_{i<b_j} d_{ji}\operatorname{bit}_i(v)\)
at index \(v\), request
\[
 [q^A]H(q)\sum_j q^{A-A_j}
 \left(c_j+\sum_{i<b_j}d_{ji}
                 \prod_{\ell=i}^{b_j-1}(1+y^{2^\ell})\right).
\]
The product selects all multiples of \(2^i\) below
\(n_j\). The coefficient at \(w=n_j-1-v\) after
geometric summation has parity
\(1+\lfloor w/2^i\rfloor=\operatorname{bit}_i(v)\pmod2\)
by binary complementation. The first row address is
below the deletion step, so there are no earlier
terms. The suffix products share a chain of \(b_j\)
multiplications by binomials. A common row length
permits sharing that chain across rows. All offsets,
the fixed deletion and these weights are known before
asking for each response.

The errors below are measured on these **pooled**
coefficients. Combining already corrupted raw
prefix replies by a linear code can give a perfectly
valid codeword for the wrong message. The swap
example does exactly this. A coefficient algorithm
has to meet the error target on the new numerator
circuits, including any errors from shared work.

### Conditional singleton probability

Use the [grid's joint estimates](quadratic_line_radius_strip_singular_cube_grid.md)
under Dirichlet GRH, with slightly wider constants
\[
 \ell=.000000134040779629058857,\quad
 h=.000000134040801726111786,\quad
 e=2.569\cdot10^{-15},\qquad \epsilon=2^{-120}.
\]
For each fixed grid, \(P_j\) is the fraction of
residues with odd prime count in the first \(n_j\)
positions. Let \(Q_j\) be the fraction with exactly
one prime. If \(W_j\) is the probability that the
last odd row among the first \(j\) is a singleton,
then \(W_0=0\) and
\[
          W_j=(1-P_j)W_{j-1}+Q_j .
\]
Conditional independence of the residue draws proves
this even on grids permitting repeated addresses.
The same minorant \([K=1]\ge K-K(K-1)\) yields
\(\mathbb E Q_j\ge g_j=n_j\ell-n_j(n_j-1)(h^2+\epsilon)\).

For the total number of primes in the first \(Rn_j\)
grid positions divided by \(R\), use the original
variable \(X_j\ge P_j\) and bounds
\[
 \mathbb E X_j\le\mu_j=n_jh,\qquad
 \operatorname{Var}X_j\le\sigma_j^2=
   \mu_j/R+n_j^2(h^2/2^{25}+2h(h-\ell)+\epsilon).
\]
The new \(W_j\) lies between zero and
\(1-\prod_{i\le j}(1-P_i)\). Clipping it above
\(1-\prod_{i\le j}(1-\mu_i)\) removes at most
\(\sum_{i\le j}(X_i-\mu_i)_+\), with \(L^2\) norm
bounded by \(\sum_{i\le j}\sigma_i\). Hence the same
standard deviation cap
\[
 d_j=\min\left\{\tfrac12,\,
      \tfrac12(1-\prod_{i\le j}(1-\mu_i))+\sum_{i\le j}\sigma_i\right\}
\]
applies. Replace \(P_j\) by \(X_j\) in the negative
term, use Cauchy–Schwarz for the covariance, and
iterate \(B_0=0,\ B_j=(1-\mu_j)B_{j-1}+g_j-\sigma_jd_{j-1}\).
The ideal credit is \(B=B_r-e\sum n_j\).
All schedules use the original upper endpoint
\(U=332192850\). Only the selected rows need visits.

## Two rounds with a total of 59 replies

Take fourteen rows of \(2^{20}\) positions.
The first round protects the 14 parity flags with
29 measurements correcting three errors. The second
protects the 20-bit index XOR of the selected row
with 30 measurements correcting two errors. Use row
zero as a fallback for the measurement schedule when
there is no selection, and charge all replies.
On decoding failure the procedure may abstain.

Let \(D_1,D_2\) count wrong bits on the two **actual**
words, including the second word for the row selected
by the first decoder. At most two errors in total
suffice for both decodes. If
\(\eta=\mathbb E(D_1+D_2)/59\), Markov's inequality
gives
\[
 \Pr(\text{genuine proposal})\ge
 B-59\eta/3,\qquad B>.755522687152 .
\]
At 1% mean error this is **above .558856020486**.
The expectation permits arbitrary dependence between
the errors, their locations and the success event.

For a fixed catalog, prepare all 29 first-round
functions and all \(14\cdot30\) possible second-round
functions. A deterministic table of answers, or a
joint random table with the actual path as its
restriction, bounds the actual error count by the
total number of wrong entries. Thus the uniform
catalog mean costs \(449\eta_{\rm cat}/3\). This
explicitly charges selection of a difficult row.
It requires a common coupling of the counterfactual
answers. The actual-path bound also allows stateful
algorithms measured on that path.

| Rows | Lengths | Radii | Ideal \(B\) | Sufficient actual mean | Sufficient catalog mean |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 27, 30 | 3, 2 | .719158235470 | 1.1534% | .1698% |
| 14 | 29, 30 | 3, 2 | .755522687152 | 1.2992% | .1707% |
| 12 | 59, 59 | 11, 7 | .719158235470 | 1.4858% | .2285% |
| 14 | 61, 59 | 11, 7 | .755522687152 | 1.7034% | .2304% |

Each percentage is rounded down from the error
rate at which the corresponding lower bound reaches
half. They are targets for an evaluator. The checks
measure code behavior with injected errors.

## One round with a fixed list

To remove the selection debit, encode every row's
flags and XOR bits together. With \(q\) binary
measurements and correction radius \(t\), an
unconditional uniform mean error \(\eta\) on that
fixed list gives credit \(B-q\eta/(t+1)\).

| Rows | Width | Bits carried | Code length, dimension, radius | Ideal \(B\) | Sufficient mean | Floor at 1% |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | Original | 156 | 511, 157, 51 | .511945348178 | .1215% | .413676 |
| 8 | \(2^{21}\) | 176 | 511, 184, 45 | .666922207866 | 1.5026% | .555835 |
| 8 | \(2^{20}\) | 168 | 1,023, 173, 122 | .603182050537 | 1.2406% | .520011 |
| 12 | \(2^{20}\) | 252 | 1,023, 258, 106 | .719158235470 | 2.2922% | .623550 |
| 14 | \(2^{20}\) | 294 | 1,023, 298, 94 | .755522687152 | 2.3728% | .647838 |

At 2% mean error the twelve-row fixed list still
gives **above .527943282199**. The pricing below
charges over twelve billion weighted visits for it.

### Explicit binary codes

For field degree \(m_c\) use length \(N=2^{m_c}-1\)
and a primitive element \(\alpha=X\bmod p(X)\).
The polynomial bit strings in hexadecimal are
\(0{\rm x}25,0{\rm x}43,0{\rm x}211,0{\rm x}409\)
for degrees 5, 6, 9, 10. The replay verifies a
single orbit through every nonzero field element.
For radius \(t\), close exponents \(1,\dots,2t\)
under doubling modulo \(N\) to form \(Z\). Use
\[
             g(x)=\prod_{j\in Z}(x+\alpha^j).
\]
Frobenius preserves this polynomial, so it is
binary. Choose the largest \(t\) with \(N-|Z|\)
at least the message length \(K\). Encode a binary
message polynomial \(a(x)\) of degree below \(K\)
by \(a(x)g(x)\). The linear form for response \(j\)
uses message bit \(i\) with weight \([x^{j-i}]g\).
The short plans omit the identically zero coordinates
above degree \(K-1+|Z|\), restoring zeros for decoding.

A nonzero codeword of weight \(s\le2t\) would give
zero power sums of \(s\) distinct nonzero locations
at exponents 1 through \(s\). The system has a
Vandermonde determinant times the product of those
locations, hence is nonsingular. Distance is at least
\(2t+1\). Evaluating received words at the first
\(2t\) powers gives power sums of error locations.
Berlekamp–Massey recovers their recurrence and
evaluation at inverse locations identifies the
errors. Within radius the recurrence has precisely
the error count as its order by the same Vandermonde
argument. Check the count, corrected divisibility,
degree and allowed indices before using the result.
Beyond radius, even a plausible wrong proposal is
fully debited and must still pass the prime proof.

## Costs and finite controls

Use the grid's 75-day setup, certification and retry
reserve and 84.69–108.65 modeled T4-days for one
deterministic proof and independent replay. The
random input is \(332195000+20r\) bits, or 41,524,410
bytes at fourteen rows. At 1 ms per visit count
every row position in each pooled query including
zero weights. For short lengths \(q_1,q_2\), this is
\((rq_1+q_2)2^{20}\). A fixed list costs \(q\sum n_j\).
The remaining time must include all mask preparation,
coefficient acquisition, decoding and verification.

| Rows, plan | Weighted visits | Seconds left | Seconds per answer |
| --- | ---: | ---: | ---: |
| 12, 57 replies | 371,195,904 | 15,297,716–17,367,704 | 268,380–304,696 |
| 14, 59 replies | 457,179,136 | 15,211,733–17,281,721 | 257,825–292,910 |
| 12, 118 replies | 804,257,792 | 14,864,654–16,934,642 | 125,971–143,513 |
| 14, 120 replies | 957,349,888 | 14,711,562–16,781,550 | 122,596–139,846 |
| Original, 511 replies | 4,269,834,240 | 11,399,078–13,469,066 | 22,307–26,358 |
| 8 at \(2^{21}\), 511 replies | 8,573,157,376 | 7,095,755–9,165,743 | 13,886–17,936 |
| 8 at \(2^{20}\), 1,023 replies | 8,581,545,984 | 7,087,366–9,157,354 | 6,928–8,951 |
| 12 at \(2^{20}\), 1,023 replies | 12,872,318,976 | 2,796,593–4,866,581 | 2,733–4,757 |
| 14 at \(2^{20}\), 1,023 replies | 15,017,705,472 | 651,207–2,721,195 | 636–2,660 |

These visits count the final weighted sum on Euler
marks. Expanding a numerator as many separate prefix
queries would incur their full nested costs. The
59-reply plan has only \(29\cdot14+30\cdot20=1006\)
binary generator entries. The twelve-row fixed list
needs at most 32,225 bytes for its packed generator.
The coefficient input remains unpriced in both cases.

The [replay](quadratic_line_radius_strip_singular_grid_noise.py)
checked 276 swap supports. All 138 odd supports
changed to an unmarked position at the last step.
It checked the conditional recursion on 256 grids,
30,976 correctable single-round and 9,216 paired
toy decodes. Direct numerator masks agreed on every
four-position support pair and all 64 miniature
wheel draws, including repeated residues and fresh
heights 11 and 13. At length 1,023 the 12-row
generator has degree 765. The locator recovered
106 injected errors on one full word. All four
short schedules also passed full-radius injections.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_noise.py
~~~

The first and follow-up M4 runs used .16 and .10
CPU seconds, .23 and .11 wall seconds, maximum
17,268,736 bytes peak RSS. Total .26 CPU seconds
and .34 summed wall seconds. No production powers,
GPU, cloud or training. These are exact controls
and conditional inequalities. Independent production
validation remains open. The next test needs a
costed evaluator for the pooled coefficients with
an error bound on the chosen query distribution.
