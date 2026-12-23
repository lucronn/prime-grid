# Can randomized polynomial phases supply fresh votes?

A concrete feature reads the leading 64 bits of
\[
             (17n^2-31n+d)\bmod 2^{332192840}
\]
with an independent uniform offset \(d\). A phase close to
zero, for example, gives a large cosine score. A certified
recurrence on three 192-bit words took **3.743 ms** for
32,767 outputs on a synthetic row after initialization.

On the [cubic grid](prime_norm_window_sampler_cubic.md),
suppose a standalone classifier using the features below
is at least 60% correct on **every** TF32 survivor, whether
prime or composite. Then the probability that the grid
contains any prime is below **.093938**, unconditionally.
Under the [Dirichlet GRH supply estimate](prime_norm_window_sampler_bulk.md)
even the individual prime probabilities contradict this
consequence. Thus the feature class cannot supply the
[60% vote protocol](prime_norm_window_sampler_votes.md)
at half odds, even with free initialization and evaluation.

## Classifier and side information

Let \(H=332192840,\ U=2^{219000000}-3\) and \(m,o\)
be the [wheel and offset](prime_norm_window_sampler_bulk.md).
Write \(a=a_0\) for the uniform constant coefficient of
the starting polynomial. Give the classifier the named
slot \(t\), its survival through \(2^{32}\), the seven other
coefficients, all cubic wraps, and \(a\bmod q\) as indicated
below. Within each such answer grant a fixed partition of
\(a\) into at most \(2^{500000}\) progression cells, for
example high and low seed windows. This side information
is common to the repeated calls in the proof. One can
also use up to 10,000 bits of adaptive progression splits
per call within that total budget. Training and external
randomness are independent of the hidden seed.

For a modulus \(Q\), the observed word is
\(\lfloor2^{64}\{P(n)/Q\}\rfloor\), with integer polynomial
\(P\) and fractional part in \([0,1)\). Choose each probe
adaptively using previous words. Permit arbitrary processing
and output rules. Each row in the table is a separate
allowance, with the maximum number of probes per call.
A grid probe uses one common polynomial and returns every
one of the 9,830,100 words. The third row additionally
reveals the full TF25 reports on all slots. The TF32
input in every case concerns the named slot alone.

| Probe scope | \(Q\) | \(q\) | Probes | Lifted dimension after 48 calls | Slack in bits |
|---|---:|---:|---:|---:|---:|
| One slot per probe, any degree | \(2^H\) | \(2^{H/2}\) | 2,250 | 108,001 | 1,427,162 |
| Grid quadratic | \(2^H\) | \(2^{H/2}\) | 220 | 95,041 | 701,402 |
| Grid quadratic with TF25 | \(2^H\) | \(2^{H/2}\) | 16 | 6,913 | 179,481 |
| Grid, any degree | \(m^3\) | \(m\) | 4,300 | 206,401 | 1,473,978 |

## Amplifying a single correct vote

Fix a named target, the other coefficients and the
classifier design. Let \(S,E\) denote its TF32 survival
and primality respectively, and \(p=\Pr(E)\). Simulate
48 independent copies of the first call on the same
input with the survival bit set. Let \(F\) be the event
that every copy votes prime. This experiment is used
only in the proof. The per-input hypothesis implies
\[
 \Pr(E\cap F)\ge .6^{48}p,\qquad
 \Pr((S\setminus E)\cap F)\le .4^{48}.
\]
Correlations between different candidates do not enter.

Below we cover \(F\) for each fixed tape by disjoint
progressions of \(a\) with at least \(2^{256}\) terms,
except on a set of probability below \(2^{-79}\).
On such a progression the target has step \(mD\),
\(1\le D<2^{219000000}\), and all target labels exceed
that step. A nonunit class has zero primes. Otherwise
the [step bound and interval Brun–Titchmarsh estimate](prime_norm_window_sampler_observe.md)
bound the prime fraction by
\[
         \theta=\frac{2(34.212225715625)}{256\log2}
                <.385608.
\]
A prime dividing the step cannot strike a unit class.
Each other prime \(2^{20}<\ell\le2^{32}\) hits at most
a fraction \(1/\ell+2^{-256}\) of the progression.
The [product lower bound](prime_norm_window_sampler_occupancy.md)
above .6244 makes the reciprocal sum less than .471.
Thus the survivor fraction is above .528. The ratio of
primes to surviving composites is at most
\(\theta/(.528-\theta)<2.709\).

Sum over the progressions, then average the tapes.
The two inequalities for \(F\) give
\[
 p\le\frac{\theta}{.528-\theta}(2/3)^{48}
                +2^{-79}(5/3)^{48}<9.556147642\cdot10^{-9}.
\]
A union bound over all target slots proves the stated
grid ceiling when the classifier works for all of them.
The conditional supply lower bound \(2^{-24}\) already
exceeds this per-slot upper bound. A classifier trained
for average accuracy has a different specification.

## Why the progression cover holds

Freeze the wraps and \(a\bmod q=r_0\), then write
\(a=r_0+qz\). Every slot is \(n=A+mqz\) for a known
integer \(A\). There are at most 300 wrap intervals.
For an individual dyadic probe, \(q^2=2^H\) implies
\[
            P(n)\equiv P(A)+mqzP'(A)\pmod{2^H}.
\]
A single integer lift of the floor of this affine phase
gives one convex cell for each of the \(2^{64}\) words.
With \(q=m,\ Q=m^3\) the displacement is \(m^2z\) and
\(P'(A)\equiv P'(o)\bmod m\) on the entire grid. Every
phase has a common slope. Lift its fractional part once.
The offsets split \([0,1)\) at fewer than \(2^{90}\)
word boundaries. Charge 92 bits per probe.

For \(P(n)=cn^2+bn+d\) modulo \(2^H\), let \(u_j,v_j\)
be the quotient wraps for the starts and slopes. Define
\[
 \lambda_{ji}=(1,j,j^2,j^3,i,ij,ij^2,ij^3,u_j+i v_j).
\]
The row origins have a common representation
\[
 A_{ji}=\lambda_{ji}\cdot
 (o+mr_0,ma_1,ma_2,ma_3,mb_0,mb_1,mb_2,mb_3,-mU).
\]
Here \(b_k\) denote the cubic slope coefficients.
The phase slope \(mq(2cA_{ji}+b)/2^H\) therefore uses
only nine shared generators, with these same integer
weights. Lift the floors of each generator times \(z\).
The fractional parts lie in the unit nine-cube, where
each slot reads the word of an affine form modulo one.

Since \(\|\lambda_{ji}\|_1\le
2(1+j+j^2+j^3)(1+i)<2^{41}\), each slot contributes
fewer than \(2^{107}\) word boundaries. The grid
contributes fewer than \(2^{131}\) hyperplanes. With
\(M\) hyperplanes in dimension nine there are at most
\(\sum_{k=0}^9\binom Mk\le(1+M)^9\) open regions,
by inserting one hyperplane at a time and counting
regions on it. For floor ties move the thresholds
down by a common sufficiently small positive amount
on the finite input set. Each resulting region has
a fixed word vector. Charge \(9\cdot136\) bits of
branching and nine integer lifts per probe. The lifts
are unique, including when the next coefficients depend
on all earlier words.

For a fixed tape let \(D_*\) count all probes and
\((g,b_*)\) be the number of generators and bits per
generator, respectively \((1,64),(9,136),(1,92)\).
Each path lifts to a convex lattice cell of dimension
\(r\le1+gD_*\), injectively projected to \(a\).
The number of cells is at most
\[
 2^{9+\lceil\log_2 q\rceil+500000+gD_* b_*+B}.
\]
Use \(B=48574161\) for the [TF25 allowance](prime_norm_window_sampler_observe.md)
and zero otherwise. A progression restriction from
the side information changes the lattice translate.
For \(q=m\), charge 113,000,000 bits.

Apply the [lifted lattice lemma](prime_norm_rank_lattice.md)
with \(L=2^{256}\) and \(\epsilon=2^{-80}\). Each cell
loses at most an \(\epsilon\) fraction plus
\((9Lr^4/\epsilon)^r\) points. The table reports
\(218999999\) minus the log cell count and the rounded-up
absolute charge \(r(4+256+4\lceil\log_2r\rceil+80)\).
Every slack exceeds 100,000. Relative errors sum on
disjoint paths, giving the required \(2^{-79}\) allowance.

### Separate ranking control before TF32

On a raw grid, three guesses chosen by gridwide dyadic
quadratics have the following unconditional ceilings.
Use the same side information, no TF25 reports and
no TF32 input, and the same cover with \(\epsilon=2^{-40}\).
Each guess is fixed on a leaf. Sum three prime bounds
using the displayed \(\theta\) with 256 replaced by the
line exponent. Binary proof failures can be simulated
along the all-failure branch.

| Adaptive grid probes | Line exponent | Three guesses upper |
|---:|---:|---:|
| 1 | 5,200,000 | .000056951321 |
| 128 | 45,000 | .006581041126 |
| 6,400 | 660 | .448707349254 |

## A cheap way to emit accurate phase words

For a row \(n_i=n_0+is\) and \(P(n)=17n^2-31n+d\)
the three initial residues modulo \(2^H\) are
\[
       P(n_0),\qquad (34n_0+17s-31)s,\qquad 34s^2.
\]
Retain the top 192 bits of each. Emit the top 64
bits of the first register, then add the second to
the first and the third to the second, modulo \(2^{192}\)
using the old values. At position \(i\), the forward
error from truncation, in units of the retained low
bit and modulo \(2^{192}\), is less than
\(1+i+\binom i2<2^{29}\). Flag any bin that could be
crossed. Resolve those positions exactly or abort the
run on an ambiguity. The classifier sees only the
certified words.

The uniform additive offset makes the initial retained
value uniform even conditional on the two differences.
Hence each position has ambiguity probability at most
\(2^{29-128}\). With fresh uniform offsets, a union
bound over 6,400 grid probes costs less than \(2^{-62}\).
The classifier ceiling itself allows arbitrary offsets.

The [replay](prime_norm_window_sampler_polychirp.py)
matched 10,248 lifted residues, including 2,135 wrapped
positions and four adaptive second probes. On 49,152
small comparisons the guard flagged 23,040 positions
and caught all 2,720 unguarded errors. A 4,096-bit
synthetic row matched 516 direct comparisons including
the endpoints. Initializing its differences took 33 µs.
Four timed recurrence passes averaged .00374275 CPU
seconds each. This projects to 1.123 seconds per grid
or 7,186.08 seconds for 6,400 phases. The
[three-primary budget](prime_norm_window_sampler_votes.md)
of 7,199,776.88 seconds would leave 3.746 seconds per
row and phase for full-width initialization, randomness,
data movement, scoring and any fallback. The projection
uses only the measured recurrence. Target-width setup
and sustained rates remain unmeasured.

One low-priority offline M4 run used .49 CPU seconds,
.50 wall seconds and 75,005,952 bytes peak RSS. No
production labels, prediction holdouts, GPU or Colab.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_polychirp.py
~~~
