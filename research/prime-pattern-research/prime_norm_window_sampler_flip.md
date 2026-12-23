# Prime nominations after one change preserving the early grid

On the [768-segment cubic draw](prime_norm_window_sampler_meter.md)
there are **26,776,000** designated binary digits of a quotient
of the initial intercept. Toggling any one of them preserves
every hit, repeat and blank through \(2^{27}\), outside a set of
probability below \(2^{-460}\). Nevertheless, if the digit is
chosen uniformly and its identity withheld, **any two positions**
chosen from the changed draw have probability below **.000032984**
of including a prime on the original draw. Even a list of 65,536
positions gives less than .409. These bounds are unconditional.

This compares corresponding positions, including across a complete
grid of alternative answers. A rule receiving the identity of the
change as extra input has a different observation law. The
[displaced-score calculation](prime_norm_window_sampler_offsets.md)
tests a family of such rules. The [shared template](prime_norm_window_sampler_twins.md)
uses identical early masks to save preparation.

## The two inputs

Use \(S=768,\ w=16384,\ N=Sw,\ K=2^{219000000}\), wheel limit
\(W=2^{20}\), and the [original disjoint labels](prime_norm_window_sampler_thin.md).
Write \(x\) for the first intercept. Freeze all other coefficients,
all movements and independent coins. Each segment's intercept
is a known translation of \(x\) modulo \(K\). The same argument
works for the [unit-step or shared-step affine rows](prime_norm_window_sampler_rails.md)
at \(N=12582912\) and at most 768 rows.

Let \(D=\prod_{W<p\le 2^{27}}p\). With \(d=26776000\), divide
the possible values of \(x\) into intervals of length \(G=D2^d\).
In a complete interval toggle digit \(j\) in the low \(d\) bits
of \(\lfloor x/D\rfloor\), retaining \(x\bmod D\). Use the identity
on the last incomplete interval and charge its full probability.
Choose \(j\) uniformly from 0 through \(d-1\) independently.
Each map is an involution. The changed input \(y\) is uniform
and independent of \(j\).

Use the [integer prime counts and sums](cf_sieve.py) at floor
quotients of \(2^{27}\). There are 7,521,528 extra primes. Summing
count times binary log of mean prime on each interval
\((2^{27}/(k+1),2^{27}/k]\), \(1\le k<128\), gives
\(\log_2D<192223528\) by concavity. Exclude the last incomplete
block and any center \(y\) at which a translated intercept is
within \(G\) of an endpoint. Cost is at most
\((1+2S)G/K<2^{-460}\), since each translated intercept is uniform.
On all other centers the possible originals have common displacement
\(\pm D2^j\) in every segment. In label units multiply by the
wheel modulus \(m\). All original congruences at primes through
\(2^{27}\) are preserved.

For a second test set \(D=1,\ d=218999936\). This toggles ordinary
intercept bits, granting the highest 64 bits. Here the exceptional
probability is below \(10^{-16}\). Only the original wheel is shared.

## How often can one address win?

Condition on the center, allow the selector the entire center and
all possible neighboring inputs, even their prime status. For a
fixed address \(i\) let \(T_i\) count the toggles under which the
corresponding original label is prime. Set \(T_i=0\) on exceptional
centers. Let \(L=109499900,\ Y=2^b,\ b\ge27\),
\(V=.04049846092781\), and
\[
 v=\{e^\gamma(b\ln2+1/(2b\ln2))\}^{-1}.
\]
The [wheel products](prime_norm_window_sampler_occupancy.md) through
\(W,Y\) are at least \(V,v\), respectively.

Take \(r\) distinct digit indices and any of their \(2^r\) signs.
Drop the sign and block constraints when counting simultaneous
prime labels, retaining the fixed signed shifts. At one address
the segment intercept is uniform over \(K\) consecutive integers.
Each prime \(W<p\le2^L\) forbids \(\nu_p\ge1\) distinct residues.
These statements use the size of every actual candidate and apply
as necessary conditions on the good centers. Use the
[separated frequency estimate](prime_norm_prefix_message.md)
with
\[
 G_*=\sum_{a\le2^L}\prod_{p\mid a}\nu_p/(p-\nu_p),
 \qquad \Pr(\text{all pass})\le(1+\epsilon)/G_*,
 \quad \epsilon=(1+2L\ln2)2^{2L}/K<2^{-170},
\]
where the sum uses squarefree support above \(W\) and includes one.

Lower bound \(G_*\) by harmonic weights \(1/(a_1\cdots a_r)\)
with product at most \(2^L\). Before restrictions the sum is at
least \((L\ln2)^r/r!\), by rounding down in the corresponding
integral. The first variable may use primes above \(W\). All
other variables may use only primes above \(Y\), and omit any
prime where their residue agrees with that of a previous shift.
At a fixed prime at most \(\nu_p\) variables can use that prime.
Summing the nonzero exponent choices without the product cap costs
at most \((1-1/p)^{-\nu_p}-1\le\nu_p/(p-\nu_p)\) by Bernoulli's
inequality. Grouping by the radical proves the lower bound from the
restricted sum. Restoring stripped prime powers in the variables
costs at most \(1/(Vv^{r-1})\) times the extra coincidence factors.

At \(p>Y\), a coincidence requires \(p\) to divide the odd part
of a difference of two signed powers of two. That part is below
\(2^{|j-k|+1}\). Bound the log of each restoration factor by
\(1/(p-1)\). The total extra price is bounded by \(\exp A\), where
\[
 A=\frac{\sum_{j<k}(|j-k|+1)}{b(2^b-1)} .
\]
Here \(j,k\) range over the selected indices. The same bound holds
for changing another cubic coefficient at column \(i\ne0\).
The shifts gain the factor \(i^t\) for coefficient degree \(t\),
which is a unit at every relevant prime.

For a uniform \(r\)-subset the mean gap of a pair is \((d+1)/3\).
At each of \(d-1\) cuts at most \(\lfloor r^2/4\rfloor\) pairs
cross. Thus the mean and an upper endpoint of \(A\) are
\[
 a=\frac{\binom r2(d+4)}{3b(2^b-1)},\qquad
 u=\frac{\lfloor r^2/4\rfloor(d-1)+\binom r2}{b(2^b-1)}.
\]
The chord gives \(\mathbb E e^A\le C=1+(e^u-1)a/u\).
Consequently
\[
 \mathbb E\binom{T_i}r\le
 B_r=\binom dr\,2^r\,\frac{(1+\epsilon)r!\, C v}
                                 {V(vL\ln2)^r}.
\]
This expectation includes zero on excluded centers. No conditioning
on the good event or independence of different addresses is needed.

## Shortlists and bit access

Let the expected length of a list independent of the hidden digit
given \(y\) be at most \(M\). The chance of covering a prime is at
most the exceptional probability plus
\[
 \frac{M(r-1)+(M^{r-1}r!N B_r)^{1/r}}{d}.
\]
Indeed \(T_i\le r-1+(r!\binom{T_i}r)^{1/r}\). Sum on the selected
addresses and apply Hölder jointly over inputs and positions.
Binary verification feedback is covered by the list on the
all-failure branch. The first winning proposal belongs to that list.

| Mean proposals | Order | Preserved through \(2^{27}\), \(b=27\) | Raw bits, \(b=29\) |
| ---: | ---: | ---: | ---: |
| 2 | 16 | .000032984 | .000034908 |
| 128 | 12 | .001587802 | .001668364 |
| 2,048 | 9 | .019849785 | .020769563 |
| 65,536 | 6 | .408904165 | .424883928 |

For a literal bit-query algorithm, choose the toggled digit after
running on \(x\). A win with that digit unread through the first
successful nomination implies that the same position occurs in
the all-failure list on \(y\). All prior bit readings and verdicts
are then identical up to the nomination. If success has probability
\(s\), the mean fraction of digits unread on winning paths is at
most the two-proposal bound divided by \(s\). At \(s\ge.5\) the
mean fraction read exceeds **99.993%** for either intercept test.

This statement charges each logical input bit on which the algorithm
depends. In the quotient model the remainder is given, as are the
other quotient bits, the shared early records and wrap decisions.
For the raw model only information invariant under the raw toggle
is free. Transforming the input before charging reads must account
for the bits used by that transform. A combined word operation may
read many digits at once. This is a sensitivity result, with no
lower bound on seconds or on the number of operations per bit.

For the four cubic coefficients, repeat the argument separately on
each coordinate, counting wins in column zero as exceptions.
The one-position upper square charges at most
\(768(1+2^{-170})/(V L\ln2)<.000249853\) for any prime there.
At half odds the average on winning paths exceeds 107,043,414
of the four sets of quotient bits, or 875,500,845 raw bits in
the raw model. Each calculation uses all four sets in the denominator.

A different reuse rule may know the changed digit but require
that a nominated address also be marked on the other input through
\(2^{70000000}\). For an intercept toggle, at each address and
either sign use the [two-residue argument](prime_norm_window_sampler_rails.md)
with harmonic variables restricted by \(a_1a_2\le2^L\) and
\(a_2\le2^h\), \(h=70000000\). Strip primes through \(W\) on
the first variable and \(2^{27}\) on the second. There are no
remaining coincidences. A union over both signs and all addresses
gives a probability below
\[
 2^{-460}+\frac{2N(1+2^{-170})}{Vv(\ln2)^2(hL-h^2/2)}
 <.00000828,\qquad b=27 .
\]
This bounds even the existence of an aligned target prime and
source mark on one random pair of draws.

## Exact miniature transfer

Use 128 centers at each depth \(a\) from the
[ternary progression](prime_norm_window_sampler_panels.py)
with extra factor five. For columns \(0\le i<64\) and center
\(0\le k<128\), take labels
\(o_a+280\cdot3^a(46189q+64k+i)\) where
\(46189=11\cdot13\cdot17\cdot19\). Draw \(q\) uniformly on \(d\)
bits with PCG64 seed \(332192840+a\). Use every single-bit toggle
and a uniform replacement excluding the source and its one-bit
neighbors. All columns have exactly the same initial first-strike
record through 19 across the orbit. Distinct offsets modulo 46,189
and distinct quotient choices keep the labels separate.

Before reading the primality results, pick the first two columns
still clear through 251 on the center in a random tie order.
Compare with using the replacement and with taking the first two
early survivors in the same order. A win means at least one of the
two nominated positions on the target is prime. The hindsight
column maximizes wins over the same pair of addresses across every
toggle at a center, using the entire table of true outcomes.

| Depth | Bits | Target rows | Copy | Replacement | Early random | Hindsight |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 3 | 384 | 133 | 146 | 136 | 384 |
| 11 | 10 | 1,280 | 385 | 379 | 387 | 961 |
| 13 | 16 | 2,048 | 542 | 527 | 538 | 1,234 |

Of 177,776 early-live target cells, 87,719 disagreed with the
center on later survival. Among the 27,247 true target primes,
15,826 aligned with a later survivor at the center. Randomly
permuting the later mask among the eligible columns separately
by center gives mean 15,993.54 and SD 73.97 aligned primes. This
keeps every neighbor outcome at a column together. The .98952
ratio prompted the [inverse likelihood test](prime_norm_window_sampler_offsets.md)
on disjoint rows.

The [replay](prime_norm_window_sampler_flip.py) used FLINT verdicts
on 286,720 small labels. On 3,491 selected and control labels it
also checked both proof ladders and direct first hits. Screen and
selection took .004443, .007102 and .010113 CPU seconds, including
all negative replies and all test inputs. Verification and controls
took .027070, .058737 and .101916 more. A preliminary depth-nine
case with four bits exceeded the required cubic size range and
stopped before label generation. Three bits fit. The replay checks
140 local root patterns, 36,864 list inequalities and all subset
gap bounds for sizes four through ten.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_flip.py
~~~
