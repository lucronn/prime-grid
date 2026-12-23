# Fewer batches from a joint upper sieve

## Protocol · 2026-12-18

Keep the [full radius](quadratic_line_radius.md),
its exact seed counts, true-prime mean assumption,
terminal proof, independent replay, and charge for
all composite marks. Improve the simultaneous-prime
bound by using the entire region \(de\le z\) in
the product of two ideal sums, keeping all split
primes above the actual wheel cutoff and collapsing
all prime powers only after convolution. Try the
same argument for three or four slopes. Use
\(z=2^{41146000}\). Require a two-prime ceiling
of \(1.5\cdot10^{-12}\) with the finite endpoint
cost included.

* Check the single harmonic coefficients by
  divisors and by their Euler factors through
  2,048. At levels 32, 128, 512 and 2,048
  compare full convolution with the product
  of square cutoffs, the deletion and radical
  map, and the Selberg denominator for four
  roots. Check removal of one extra split
  prime, truncation errors, repeated powers and
  pairs sharing a prime. Require a strict gain
  over the rectangle and a case that fails on
  dropping the weights of higher powers from
  the convolution. Try a small example where
  assigning too few roots undercharges the mass.
* At widths 4,096, 8,192 and 16,384 price the
  existing 32-bit word and untwisted parity plus
  address descent. Test crossing half odds at
  \(W=2^{23}\) positions, the first sufficient
  number of batches, the smallest sufficient
  mean at \(W\) and the corresponding acquisition
  allowance. Keep the negative case at \(W\).
  Check the larger tag set, independent powers,
  decoder and all mirrored pair queries for
  512 reports with the existing implementation.
  Use ball bounds for probabilities, no target
  powers and one low-priority local CPU thread.

### Additional check on the residual density

At a fixed slope and over the full production seed
interval compare survival through \(Z=2^{262144}\)
to the exact local product, before any assumption
about converting survivors to primes. Use an
elementary Euler bound, through order 256 in
inclusion-exclusion. Check the truncation, endpoint
and relative errors and the cancellation against
the normalized local constant. Charge no search
credit for evaluating this formal sieve.

### Decoder refinement before numerical replay

Compare the previous scalar debit to a proposal
from the independent checker. For a false pair
to win over a later genuine pair there can be
no singleton at any other position. Use the
lower bound on singletons at those positions.
Also charge every false pair to at least one
triple of actual primes on the ideal prime-only
input, using the new joint upper sieve. Check
against the old debit at every width and on
the exact five-category laws from the radius
controls. Do not assume the prime flags within
a seed are independent.

## Simultaneous prime bounds on the actual seed interval

Let \(n=2^r,\ r=12,13,14\), \(X=2^{166096417}\),
\(A=X-1\) and \(B=2^{20}\). Use the
[41,003-prime wheel](quadratic_line_proth_density.md)
\(L\) containing every prime \(1,7\bmod8\)
through \(B\). The uniform seed and its labels are
\[
  0\le j<J=2^{82292748-2r},\quad
  u=u_0+2j,\qquad N_t=A^2-X(Lut)^2,\quad
             t=1,3,\ldots,2n-1 .
\]
The [radius bounds](quadratic_line_radius.md)
give distinct labels in the prize range, a
deterministic proof on a positive test, and
an upper bound of \(.0004Mn/W\) on the loss
from composite marks over \(M\) draws.
These properties hold separately at each width.

Take \(k\) distinct slopes, \(k=2,3,4\).
An active sieve prime \(q\) is split for two,
greater than \(B\) and coprime to \(A\).
Each label has two roots in \(j\bmod q\).
A shared root would force \(t=\pm t'\bmod q\),
excluded by \(0<|t-t'|\le t+t'<4n<B\).
Thus there are exactly \(2k\) forbidden classes.
For squarefree products of active primes put
\[
 G_k(z)=\sum_{d\le z}\prod_{q\mid d}
               \frac{2k}{q-2k},\qquad z=2^{41146000}.
\]
Every label exceeds \(z\). The [Selberg weights](quadratic_line_cells.md)
have magnitude at most one, square mean
\(1/G_k(z)\) over a complete period and
pointwise majorize joint primality after
squaring. By CRT, the endpoint discrepancy
for any modulus is at most its number of
forbidden-root tuples. The sum of those
counts through \(z\) is at most
\(z(1+\log z)^{2k-1}\), by majorizing with
the ordered \(2k\)-fold divisor function and
fixing the first \(2k-1\) factors. Consequently
\[
 \Pr(N_{t_1},\ldots,N_{t_k}\ {\rm all\ prime})
 \le G_k(z)^{-1}+
       z^2(1+\log z)^{4k-2}/J .
\]
All probabilities here are over actual seeds.
No prime-density assumption enters this bound.

### Convolve before removing prime powers

Use the real character \(\chi=(2/\cdot)\)
on odd integers and zero on even ones. Write
\[
 c_d=\frac1d\sum_{m\mid d}\chi(m)\quad(d\ {\rm odd}),
 \qquad c_d=0\quad(d\ {\rm even}),\quad
 I(y)=\sum_{d\le y}c_d .
\]
At a split prime the local coefficients before
division by \(d\) are \(e+1\) for exponent
\(e\). At an inert prime they are one for even
\(e\), zero otherwise. In particular all
coefficients are nonnegative. Write
\(\ell=\log(1+\sqrt2)/\sqrt2\) and
\(b=\ell/2-2^{-20}>.31161166\). Then
\[
 I(y)\ge b(\log y-20\log2)_+ .
\]
Indeed the [odd harmonic estimate](quadratic_line_triple_sum.md)
uses \(\sum_{m\le y/v}\chi(m)/m\) for each odd
\(v\le y\). It is positive, with tail at most
\(2v/y\) by summation by parts and the bounded
character sums. Retain \(v\le y/2^{20}\)
and use \(\sum_{v\le T,\ v\ {\rm odd}}1/v
\ge(\log T)/2\).

Let \(I_k(y)\) sum \(c_{d_1}\cdots c_{d_k}\)
over the full range \(d_1\cdots d_k\le y\).
Inductively
\[
 I_k(y)\ge\frac{b^k}{k!}
                (\log y-20k\log2)_+^k .
\]
In fact applying the single bound to the
last factor leaves \(b\int_1^{y/2^{20}}
I_{k-1}(t)\,dt/t\) when \(y\ge2^{20}\).
For two slopes this integrates over the full
triangle in logarithmic coordinates. Using
only \(d_i\le\sqrt y\) loses half the leading
lower bound.

For a single copy, delete all inert primes,
all split primes through \(B\) and all prime
divisors of \(A\). The product \(D\) of the
deleted local sums satisfies
\[
 \begin{aligned}
 D&\le\frac{\pi^2}{8}
   \prod_{\substack{q\le B\\q\ {\rm split}}}
        \frac{q+1}{q-1}
   \exp\left(\frac{2\cdot .00003714}{1-1/B}\right)\\
  &=\frac{\ell C_B}{2}
   \exp\left(\frac{2\cdot .00003714}{1-1/B}\right)
   <7.696031554 .
 \end{aligned}
\]
Use the product of \((1-1/q^2)^{-1}\) over
all odd primes, upgrading each small split
factor to \((1-1/q)^{-2}\). For the other
deletions the [reciprocal bound](quadratic_dyadic_choice.md)
on prime divisors of \(A\) suffices. The
[wheel census](quadratic_line_proth_density.md)
gives \(C_B<24.69559772896267\).

Map each product to the squarefree radical
of its active part. The image is no larger
than the original. For a given image, extending
the sums over removed powers costs at most
\(D^k\). At each retained \(q\), sum jointly
over **all** positive combined exponents in
the \(k\) copies. By Bernoulli's inequality,
\[
        (1-1/q)^{-2k}-1\le 2k/(q-2k).
\]
This includes even the terms using the same
prime in several copies. Hence
\(I_k(z)\le D^kG_k(z)\). The direct upper
bounds with the endpoint added are as follows.

| Slopes | Lower bound on \(G_k(z)\) | Endpoint at most | Rounded probability ceiling |
| ---: | ---: | ---: | ---: |
| 2 | \(666759272324\) | \(2^{-570}\) | \(1.5\cdot10^{-12}\) |
| 3 | \(2.56653\cdot10^{17}\) | \(2^{-470}\) | \(3.897\cdot10^{-18}\) |
| 4 | \(7.40943\cdot10^{22}\) | \(2^{-370}\) | \(1.35\cdot10^{-23}\) |

The [earlier ceiling](quadratic_line_radius.md)
was \(4.75\cdot10^{-12}\) for two. The gain
comes from the product region, the actual
wheel cutoff, the joint collapse and the
slightly larger level. The bound on four
slopes is a check on the extension. It earns
no separate discovery credit.

## Conditional discovery with one word

Keep the assumption \(\mathbb E C\ge
\lambda=\mu n/W\) at the chosen width,
\(W=2^{23},\ \mu=.87\), where \(C\) is
the number of actual primes in one batch.
Write \(\beta=\binom n2(1.5\cdot10^{-12})\),
\(\gamma=\binom n3(3.897\cdot10^{-18})\)
and \(a=\lambda-\beta\). The factorial moment
bounds just proved give
\(\mathbb E\binom C2\le\beta\) and
\(\mathbb E\binom C3\le\gamma\).
No independence among the slopes is needed.

At \(n=16384\), the [one-word decoder](quadratic_line_radius_code.md)
still has unique tags. For distinct odd
\(t,t'\le32767\) both \(t+t'\) and
\(|t-t'|\) lie strictly between zero and
65,537. The norm-one argument for unique
unordered pairs, exclusion of three-mark
singletons and recovery carries over verbatim.

Use the first apparent singleton globally,
falling back to the first apparent pair.
Work first with true prime flags. Let \(f\)
be the probability of a false singleton and
\(g=\Pr(C=1,2)\). Then \(f\le\beta/6\)
and \(g\ge a+2f\), because at least four
marks are required for a false singleton.
Over independent batches the chance of no
false singleton and at least one good set
is bounded below by
\[
 (1-Mf)\big[1-(1-a-2f)^M\big]\ge 1-(1-a)^M .
\]
The derivative divided by \(M\) is bounded
below by \(2(1-M\beta/6)h^{M-1}-(1-h^M)\)
for \(h=1-a-\beta/3\). It is positive over
the stated word schedules, including the
critical-mean brackets. See the
[independent arithmetic](quadratic_line_radius_pair_check.md).

For a false pair to spoil this event it must
come before a later genuine pair, with **no
singleton at any other position**. The false
pair needs at least three marks, so its
probability is at most \(\gamma\), while the
genuine pair costs at most \(\beta\). Every
other batch has a true singleton with probability
at least \(\lambda-2\beta\). This gives
the lower bound for \(M\ge2\)
\[
 \boxed{\ 1-(1-a)^M
   -\binom M2\gamma\beta(1-\lambda+2\beta)^{M-2}
   -.0004Mn/W \ } .
\]
For \(M=1\) omit the pair debit. A complete
list omits it for all \(M\). For ordinary
parity with descent omit that debit and use
\(\lambda-2\beta\) in place of \(a\).
On finding odd parity, at most \(r\) more
restricted parity calls locate one marked
address. A composite anywhere has already
been charged. Independence only concerns
separately drawn seeds, including the small
chance of a repeated seed.

At the assumed mean the floors increase at
least through \(M=W/n+32\) in these comparisons.
The main increment is at least
\((.66 n/W)(1-.87n/W)^{W/n+32}>.25 n/W\).
The composite loss increment is \(.0004n/W\)
and the extra pair debit increases by at most
\(M\gamma\beta<.001n/W\) in this range.
For the earlier pair debit use \(M\beta^2/12\),
also below \(.001n/W\). At fixed \(M\) the
displayed bound increases with \(\mu\) in
the tested range.

| Slopes | Answer | Floor at \(Mn=W\) | First \(M\) at 50% | Sufficient \(\mu\) at \(W\) |
| ---: | --- | ---: | ---: | ---: |
| 4,096 | List | .56978936 | 1,683 | .719594 |
| 4,096 | Word | .56978884 | 1,683 | .719595 |
| 4,096 | Parity | .55856743 | 1,736 | .745357 |
| 8,192 | List | .55863684 | 868 | .745246 |
| 8,192 | Word | .55863246 | 868 | .745256 |
| 8,192 | Parity | .53529829 | 927 | .796780 |
| 16,384 | List | .53542889 | 463 | .796551 |
| 16,384 | Word | .53539009 | 463 | .796634 |
| 16,384 | Parity | .48495858 | 535 | .899624 |

Floors round down and sufficient means round
up to the next millionth. At 8,192 slopes the
old two-prime estimate gave .50539735 for one
word and .41904264 for parity at the same slot
count. At 16,384 the new pair ceiling alone
requires 464 words using the previous decoder
loss. Adding the triple bound and singleton
priority takes the first crossing to 463,
from .49930700 to .50005552 at that step.
At 8,192 the corresponding figures at 867
and 868 words are .49971231 and .50011151.

## How much of the mean can be checked analytically?

For a fixed slope at \(n=8192\), take
\(Z=2^{262144}\) and grant tests at primes
\(B<q\le Z\). Let \(\rho_q=0,1,2\) count
the forbidden seed residues, according as
the prime is inert, divides \(A\) or is a
regular split prime. The [Euler estimate](quadratic_line_radius_endpoint.md)
gives
\[
 m=\sum\rho_q/q\le2(1+\log(5+2\log Z))<28 .
\]
The survival product \(P=\prod(1-\rho_q/q)\)
exceeds \(\exp(-28/(1-2/B))>2^{-41}\).
Sandwich the exact seed fraction between the
Bonferroni sums through orders 255 and 256.
Their independent-product gap is at most
\(28^{256}/256!<2^{-450}\). The CRT error
of either sum is at most
\(257(2Z)^{256}/J<2^{-15000000}\), allowing
all possible ordered tuples and both roots.
Thus the **actual** survival fraction differs
from \(P\) by relative error below \(2^{-408}\)
for every slope. This includes merged roots.

Multiplying \(P\) by the projective constant
\(C_Z\) cancels to \(C_B\) times
\(1-2/(q(q-1))\) at every regular split
prime in that interval and \(1+1/q\) at
each prime dividing \(A\). This is the same
fixed-line product used in the density model.
The estimate controls finite-interval survival,
leaving the conversion to actual primes
unverified. Evaluating the test through \(Z\)
is unnecessary for this proof. On much shorter
populations the [full-width censuses](quadratic_line_radius_density.md)
test that conversion empirically.

## Resource budget and controls

At \(n=8192\), 868 words cost 7,110,656
raw slots. At \(n=16384\), 463 words cost
7,585,792. The respective supplies are
\(2^{82292722}\) and \(2^{82292720}\) seeds,
with \(n\) distinct labels each. For the wider
plan one seed takes 10,286,590 bytes, two live
seeds take 20,573,180 and 463 outputs take
1,852 bytes. The two widths have separate
mean hypotheses.

Use [the same T4 prices](quadratic_line_proth_density.md)
of 6.6899224 ms per square, and free, 1 ms
or one square for each doubling. Charge two
full paths of 25.722, 27.644 or 38.582 days
each for deterministic proof and independent
replay. Reserve 75 days for initialization,
randomness, decoding, validation, failed work
and retries, and 1 ms per raw slot. After these
unverified allowances, the required maximum
average seconds per answer, rounded down, are

| Width and answer | Calls including descent | Free doubling | 1 ms | One square |
| --- | ---: | ---: | ---: | ---: |
| 8,192 word | 868 | 23,737 | 23,354 | 21,177 |
| 8,192 parity | 940 | 21,918 | 21,565 | 19,554 |
| 16,384 word | 463 | 44,500 | 43,783 | 39,700 |
| 16,384 parity | 549 | 37,527 | 36,922 | 33,479 |

The last row requires 535 draws, exceeding
the nominal \(W\) positions. The extra slots
and composite risk are charged. These budgets
include any shared acquisition setup. There
is no implemented acquisition at these prices.
The direct [radius estimate](quadratic_line_radius.md)
is still 455,418–683,154 T4-years at half odds.

Run [the program](quadratic_line_radius_moments.py)
with the [one-thread command](quadratic_line_supply.md).
The finite ideal checks found 42 shared-prime
pairs and nine repeated active powers over
the level and exception controls. At 2,048 the
full weighted convolution was 6.15540102 and
the restricted square gave 3.07906191. The
two-root replacement undercharged 444 local
weights. The singleton-priority check compared
11,700 exact categorical outcomes. All 16,384
tags were distinct, with independent powers on
a subset of each half, and 512 mirrored pairs
decoded. Setup and recovery used .117 and .029
CPU seconds. The M4 run used .78 CPU seconds,
.95 wall seconds and 62,537,728 bytes peak RSS.
A [separate implementation](quadratic_line_radius_pair_check.py)
by a prime-researcher used rational bounds for
the pair and triple estimates and independently
recovered the word and parity crossings. The
four-prime calculation is a single-implementation
extension. No target powers or predictive labels
were used for the sieve proof.
