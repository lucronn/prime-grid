# A binary section minor for the complete radius word

## Protocol · 2026-12-18

Split the 82,292,722 seed bits into two equal words. Keep
the [complete radius](quadratic_line_radius.md) and the
[32-bit twist](quadratic_line_radius_code.md). Assume only
the stated lower mean for the number of primes. Predict a
minor of order greater than \(2^{173}\) after testing
all 8,192 slopes together at the actual height.

* Use 185 disjoint groups of 8,192 primes in
  \((9\cdot2^{21},2^{27}]\), all seven modulo eight.
  Compare with the [earlier orientation proof](quadratic_line_start_sections.md)
  using prime squares. Choose one residue per prime and
  allow the second digit to vary. Pay for every failed
  lift, both endpoints of the split and all repeated
  indices. Use the even-weight code and test whether
  retaining a triangular submatrix suffices.
* Test the argument with an arbitrary sparse error set,
  selected before any random choices in the proof. Use
  a second moment for the law of an off-diagonal entry.
  Include smaller even codes of weights 4 and 16.
* Check the orientation and recovery on 128 seeded
  two-slope examples with three groups, using direct
  valuation gates, including a bad square lift. Check
  the norm obstruction on positive points at small
  heights. Check the likelihood second moment against
  exact miniature CRT laws. Use one low-priority core
  and seed 20261218. No target powers, GPU, cloud or
  new predictive data.

## A rank bound for the actual scalar

Let \(B=2^{41146361}\), \(i=r+Bc\) with \(0\le r,c<B\).
Write \(W(i)\) for the complete twisted word, and
\(N_t=A^2-XL^2t^2(u_0+2i)^2\) for its labels at the
8,192 positive odd slopes below \(2^{14}\). Use the
[radius mean assumption](quadratic_line_radius.md)
\(\mathbb E C\ge .87/1024\) for the true prime count
\(C\) in one batch. Then
\[
 \operatorname{rank}_{\mathbb F_{2^{32}}}
                   [W(r+Bc)]_{r,c}>2^{173}.
\]
The proof gives a triangular minor. It applies over
any field to any matrix with the same zero pattern,
including the binary nonzero indicator. It concerns
this scalar **after** all cancellations.

Indeed, the [two-tag decoder](quadratic_line_radius_code.md)
has nonzero output word for one or two marks. The
pointwise bound \(1_{C=1,2}\ge C-\binom C2\), the
joint prime estimate and the full composite-mark
charge give
\[
 \Pr(W\ne0)\ge \delta=\frac{.87}{1024}
      -\binom{8192}2\,4.75\cdot10^{-12}
      -\frac{.0004}{1024}=.000689854654 .
\]
An unconditional version of the rank calculation can
use the actual nonzero fraction in place of \(\delta\).

## Prime residues and the next digit

Take \(U=9\cdot2^{21}, V=2^{27}\) and use
\(U<p\le V,\ p=7\bmod8,\ p\nmid A\). The small-modulus
bound \(|\theta(t;8,7)-t/4|\le 2.072\sqrt t\)
and \(\sum_{p\mid A}1/p<.00003714\) give more than
\[
 \frac{(V-U)/4-2.072(\sqrt V+\sqrt U)}{\log V}
                         -.00003714\,V>1534041
\]
available primes, enough for \(185\cdot8192=1515520\).
Partial summation gives a total reciprocal mass below
\[
 \tfrac14\log\frac{\log V}{\log U}
       +\frac{3\cdot2.072}{\sqrt U\log U}
             <.027767347<.028 .
\]
See [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.9](https://arxiv.org/pdf/1802.00085#page=8),
the [integration calculation](quadratic_line_cells.md)
and the [divisor bound on \(A\)](quadratic_dyadic_choice.md).

Use 185 disjoint groups. In group \(j\) assign one
prime \(p_{jt}\) to each slope \(t\), with group
modulus \(g_j=\prod_t p_{jt}\), and \(P=\prod_j g_j\).
Each prime admits two simple roots of \(N_t\) in the
index, since two is a square and \(KLtA\) is a unit.
Roots for distinct slopes at one prime are disjoint
since \(t\ne\pm t'\bmod p\). Pick one root per prime
and combine them to a residue \(\beta_j\bmod g_j\).

At most one second digit above a root gives
\(p^2\mid N_t\). Every other digit kills that label's
contribution. Indeed \(-8\) is a nonsquare, so
\(p\mid x^2+8y^2\) forces \(p\mid x,y\).
At \(i=\beta_j\bmod g_j\) a nonzero word therefore
requires **at least one** bad square lift in group \(j\).
This is the gain from using primes instead of the
prime squares in the [earlier proof](quadratic_line_start_sections.md).
The remaining freedom in a row lift will pay for it.

## Random orientations and a triangular minor

In each group draw two independent uniform residues
\(R_j,S_j\bmod g_j\), independently across groups.
For any even-weight binary vector \(v\) of length 185,
choose the residues of \(r_v,\beta_j-Bc_v\) to be
\((R_j,S_j)\) in group \(j\) if \(v_j=0\), and
\((S_j,R_j)\) otherwise. The odd moduli make \(B\)
invertible. For each row and column independently
draw a uniform representative in \([0,B)\) of its
assigned residue modulo \(P\).

For each \(v\) the two assigned residues modulo \(P\)
are independent uniform. Each physical representative
therefore has probability between
\(1/(B+P)\) and \(1/(B-P)\). The diagonal nonzero
probability is at least \((1-2^{-100})\delta\), since
\[
       \log_2 B-27\cdot185(8192+1)=222326 .
\]
In particular this does not require any prime-density
estimate inside a class modulo \(P\).

For a crossing \(r_v+Bc_w\), let \(D\) be the coordinates
where \(v,w\) differ. Every group in \(D\) enforces
its \(\beta_j\). Condition on all assigned residues
and the column lift. For one chosen bad prime in
each group in \(D\), put \(T\) equal to their
product. Each bad lift fixes one digit of the free
row parameter \(l\) in \(r_v=r_*+Pl\), because
\(P/p\) is a unit modulo \(p\). Together they specify
one class modulo \(T\). The number of available
consecutive \(l\)'s is at least \(B/P-1\), and
\(PT/B<2^{-222326}\). Hence their conditional
probability is at most
\[
       1/T+1/(B/P-1)<(1+2^{-100})/T .
\]
Union over choices of bad primes. With
\(s_j=\sum_t1/p_{jt}\), the chance that this crossing
is nonzero is at most \((1+2^{-100})\prod_{j\in D}s_j\).
There is no independence premise across labels,
orientations or lifts for different crossings.

Use the full code of \(2^{184}\) even vectors or
any subset of size \(M\). Fix an ordering. Delete
every index with a zero diagonal, and the row index
and matching column for each nonzero entry strictly
above the diagonal. For each fixed vector every
nonempty difference support is even and occurs at
most once. The bound on crossing probability is
symmetric, so charging only the upper triangle
costs at most
\[
 \frac{1+2^{-100}}2
     \sum_{\substack{d\ge2\\d\ \mathrm{even}}}
              \frac{.028^d}{d!}
 \le\frac{(1+2^{-100})\,.028^2}{4(1-.028^2/12)}
 <.000196012807
\]
per index in expectation. What remains is triangular
with nonzero diagonal. Repeated physical rows or
columns cannot occur in it, since the corresponding
upper crossing would have been nonzero. Even after
an additional \(2^{-20}\) expected loss per index the
retained fraction exceeds .000492888, larger than
\(2^{-11}\). Some choice achieves the expected
lower bound. This proves the claimed rank.

## Arbitrary sparse corruptions

Allow an error set occupying fraction \(\epsilon\)
of the input, fixed before drawing the minor.
Choose the assigned primes uniformly without
replacement from the available pool of size \(H\)
and toss a fair coin between the two roots at each.
The preceding bounds hold for every assignment.
Diagonal errors cost at most \((1+2^{-100})\epsilon\).

At a distance-\(d\) crossing, let \(T\) now denote
the product of **all** \(l=8192d\) assigned primes in
the differing groups. For any fixed assignment and
roots, the crossing residues modulo \(P\) are uniform
subject just to \(i=\beta_j\bmod g_j\) in those groups.
Indeed, in each differing group there is one free
residue, and in each matching group there are two.
Consequently the probability of any cell is bounded
by \((1+2^{-100})/B^2\) times
\(Z(i)=T\,1_{\text{all required roots}}\). This uses
the same two physical lift bounds as on the diagonal.

Let \(Z_*\) be the average of \(Z\) over assignments
and roots. To bound its second moment on uniform
indices, use two independent assignments. Their joint
modulus is at most \(P_1P_2\), with
\(P_1P_2/B^2<2^{-444652}\), so the uniform CRT
calculation costs at most a factor \(1+2^{-100}\).
An overlapping prime assigned to different slopes
gives zero. At the same slope it multiplies the
average by \(p/2\), since the chosen roots must match.
All other primes have mean factor one.

Fix the first assignment. For any \(j\) specified
positions of the second assignment, at most \(d^j\)
choices match primes at their assigned slopes.
The probability is at most \(d^j/(H)_j\), using
the falling factorial. Bound the shared-prime product
by expanding factors \(1+2^{26}1_{\rm match}\).
Since \((H)_j^{1/j}\ge(H!)^{1/H}\ge H/e\),
\[
     \mathbb E Z_*^2\le(1+2^{-100})
                     (1+3d\,2^{26}/H)^l .
\]
For code diameter \(D\), choose \(b\) with
\(1+3D\,2^{26}/1515520\le2^b\).
Cauchy bounds the error probability at a crossing
by \((1+2^{-100})^{3/2}\sqrt{\epsilon\,2^{8192Db}}\).
Thus for \(m=\lceil\log_2 M\rceil\), the condition
\[
              \epsilon\le2^{-8192Db-2m-50}
\]
pays for all upper crossings and diagonal errors
within the \(2^{-20}\) allowance per index.

| Orientations | Diameter | \(b\) | Error fraction at most | Rank greater than |
| --- | ---: | ---: | ---: | ---: |
| Weight 4 | 8 | 11 | \(2^{-720998}\) | 23,283 |
| Weight 16 | 32 | 13 | \(2^{-3408074}\) | \(2^{64}\) |
| All even | 184 | 15 | \(2^{-22610338}\) | \(2^{173}\) |

These tolerances concern extremely sparse errors.
The method does not establish a lower bound at
ordinary statistical error rates.

## Consequences and controls

A digit-linear program reading either half first
factors this matrix through its state vector. The same
cut bounds a deterministic diagram by its number of
states. A sum of separated functions of the two
words needs at least the indicated rank in terms.
For example a degree-\(e\) field trace of
\(\gamma\lambda^i\) costs at most \(e\) rank by
expanding the conjugates and using \(i=r+Bc\).
Likewise all streams decimated at a fixed dyadic
cut and using the same order-\(e\) linear recurrence
on the remaining index have rank at most \(e\)
at that cut. Independent recurrences cost the sum
of their orders. This complements the [one-dimensional
recurrence test](quadratic_line_radius_recurrence.md).
Nonlinear postprocessing or a circuit implicit in
the high-dimensional representation needs its own
cost model.

At 320 decimal GB/s a dense pass over one bit per
\(2^{173}\) states takes over \(2^{106}\) years.
The [complete acquisition price](quadratic_line_radius.md)
allows 17,950–20,120 seconds per answer after setup,
per-slot generation, proof and independent replay.
The rank proof uses the same unverified mean as the
.50539735 modeled floor and supplies no acquisition
discount.

Run [the program](quadratic_line_radius_minor.py)
with the [one-thread command](quadratic_line_supply.md).
Direct positive enumeration on 85 labels found 35
instances of the simple-prime obstruction and two
nonempty square lifts. A separate two-slope replay
used \(k=125,L=1\), all four even orientations in
three groups and a 112-bit seed. Its synthetic word
was nonzero whenever some slope passed all six
prime-valuation gates. The 128 trials checked 3,072
reversed groups with 255 bad lifts and one nonzero
upper crossing. Binary elimination confirmed all
430 retained pivots. On the period 4,991, explicit
crossing probabilities and the shared-prime formula
both gave second moment \(445/24\).

The M4 run used .12 CPU seconds, .13 wall seconds
and 33,619,968 bytes peak RSS. All large bounds
used integer, rational or interval arithmetic.
