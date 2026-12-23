# Character observations beyond a full anchor period

## Protocol · 2026-12-19

The [residue comparison](prime_trace_symbols.md) ceases
to be informative once the common period exceeds the
anchor interval. Test whether the symbol answers
themselves can then identify primes. On a fixed [dyadic
draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) permit one million adaptive
individual Jacobi queries. In a query choose a slot
and an integer numerator using only the transcript,
public offsets and independent coins. On each path
charge once per slot for each distinct prime above
1129 appearing in that slot's nonzero numerators.
Require their product with these multiplicities to
have base-two logarithm at most 300,000,000. Include
zero answers. Use the full basis through \(J=11264\)
on any one chosen slot as a concrete example. Also
consider one large comparison at any prefix-27 index,
granting all the indices if the extra cuts can be paid.

Try the squared prime sieve at \(z=3000000\). Preserve
the exact mass of each leaf for the constant term.
For nonconstant twists separate single-slot quadratic
characters, nonunit indicators and primes shared
between slots. Estimate the cost of the whole decision
tree and selection across up to \(2^{1000000}\) fresh
draws, with only the permitted observations and binary
proof feedback. Test whether \(2^{2000000}\) draws also
fit. Seek a six-choice ceiling below .00012 and a
necessary full-list price for half odds. Retire this
route in the stated model below half.

For the arithmetic controls, check adaptive queries on
small affine labels with odd wheel through five,
including repeated powers, zero symbols, overlapping
primes in different slots and negative arguments.
Reconstruct every leaf indicator from separated local
terms, verify the total absolute expansion charge and
show why counting a shared prime only once in the
character estimate can fail. Compare short twisted
sums over complete and partial periods for squarefree
conductors 7, 11, 77 and 143 with coprime twist
denominators 2, 5 and 17, checking a resonant negative
control. Verify the physical period, costs and risks
by integer or rational arithmetic. No learning or
large primality tests.

## Refinement before checking the larger tree

The one-million-query test passed with a margin of
96,796 error bits using the direct three-answer
expansion. A prime-researcher proposed revealing
one local quadratic symbol at each new prime and
the anchor residue if it appears at a second slot.
Try removing the query count entirely. Charge a
prime at most twice even when it appears at many
slots. Increase the sieve exponent to 3,500,000,
retaining the full redraw and prefix budgets. Require
a six-choice bound below .000097 and an explicit
path-weight proof for adaptive stopping. Verify on
small primes all three local branch weights and all
residue refinement counts. Include a tree in which
the decision to refine one prime depends on the sign
at another prime, and take a third slot after the
second. Check the physical overhead independently
of any statistical assumptions.

## Last refinement before averaging the twists

The local refinement succeeded. The per-frequency
estimate still pays a full possible near resonance
at every primitive numerator. Average its exact
distance term at fixed sieve denominator, exploiting
permutation by units. Keep the same radical budget,
prefix cuts and \(2^{2000000}\) redraws. Target
\(z=7000000\), six chances below .000046. Check the
average with all primitive numerators at small
denominators, including imprimitive integer multiples
as a negative control. Verify constant coefficient
magnitudes directly by squaring a toy Ramanujan
sieve. Retain the previous bounds as comparisons.

## Result with shared primes and arbitrary finite query counts

For the following policy the chance of selecting any
prime in six proof attempts is **below .000046**.
This holds unconditionally over the specified uniform
draws, including selection among them.

* Use at most \(2^{2000000}\) independent uniform anchors.
  On a draw freeze all offsets before seeing its anchor.
  Offsets can depend on permitted answers from previous
  draws and independent randomness. Give the entire
  prefix-29 index vector, hence all earlier indices.
* Permit any finite adaptive sequence of Jacobi symbols
  \((T/N_e)\) on each draw. The numerator and slot may
  depend on all preceding answers. Charge an odd
  prime \(p>1129\) once on that draw if it appears in
  nonzero numerators at just one slot, and twice if
  it appears at two or more different slots. Multiplicity
  in a numerator does not increase this cost. For the
  resulting product \(R\) require \(\log_2 R\le300000000\)
  on every path per anchor.
* Use only these observations of the fresh anchors,
  public parameters, training independent of the draws,
  and binary proof feedback. Any of the six positions
  can use any draw or slot. Charge attempted proofs
  globally, including those on discarded draws.

For \(J=11264\), all signed comparisons and singles
on one adaptive slot require at most 45,056 basis
symbols. The [common period calculation](prime_trace_symbols.md)
gives \(\sum_{i\le22528}\varphi(i)=154266970\) and
a 293,109,950-bit upper bound, which fits this budget.
It exceeds the 166,096,853-bit anchor length. For a
different menu, any signed pair through the largest
neighbor at prefix 27 costs fewer than 223,136,976
bits by the [raw trace bound](prime_trace_feature.md),
leaving over 75 million bits on the draw. All these
counts are upper bounds on information cost. The proof
uses prime divisors only to analyze the information.

## A sieve estimate on the actual answer tree

Set \(K=2^n,\ n=166096853\), and \(N_e=A_e+ma\).
As in the [spaced calculation](prime_trace_spaced.md),
a full prefix vector cuts the anchor into at most
\(2^{54}\) intervals. On one interval consider a
decision tree for one anchor with a distinguished
output position. A leaf can nominate any one slot
or none. Let \(I_L\) be its exact leaf indicator and
\(P_L\) its mass, normalized by the full \(K\).

At each nominating leaf take the [Ramanujan square](selector_sieve.md)
on squarefree indices through \(Z=2^z\) coprime to
\(mR\). Use \(z=7000000\). Its constant coefficient
is \(1/G\) for the corresponding sum of reciprocal
totients. It majorizes primality and has absolute
Fourier coefficient sum at most \(Z^2\). The
[explicit inverse-product estimate](prime_shared_distance.md)
through \(2^{28}\) gives
\[
 1/G\le\frac{mR}{\varphi(mR)\log Z}
 \le\frac{1.782(28\log2)(1+1/(2(28\log2)^2))
            \exp(300000000/(28\cdot2^{28}))}{z\log2}
 <\frac{37}{z\log2}.
\]
Thus the constant contribution is bounded by
\(37P_L/(z\log2)\) with **the true leaf mass**.
In particular there is no loss from rare transcripts
or selection among many draws in this term.

A nonconstant harmonic is \({\rm e}(hN_e/q)\),
where \({\rm e}(x)=e^{2\pi i x}\), \(1<q\le Z^2\),
\((q,mR)=1\), \((h,q)=1\). Its coefficient in the
square before the affine substitution is the same
at every primitive numerator modulo \(q\). Indeed
the Ramanujan sums are invariant under multiplication
of the argument by units modulo their common period.
Those units act transitively on primitive numerators
of each fixed denominator by CRT. The substitution
only adds a constant phase and permutes frequencies
of that denominator.

### Refining a Jacobi query

The signs at \(-1,2\) and the odd wheel primes follow
from \(N_e\bmod24\) and the wheel. An identically zero
numerator has deterministic answer zero. For other
numerators quadratic reciprocity permits refining a
query into the individual ternary symbols \((N_e/p)\)
for primes \(p>1129\). Give those answers to the
policy for free, even when only the product was asked
for. On first use at another slot give \(a\bmod p\)
instead, since it answers all further queries at \(p\).
The original policy is a special case. Refinement can
be done successively within each requested query.

A fixed refined leaf imposes some exact residues
and one symbol condition at each remaining prime.
For \(x=(N_e/p)\) the zero indicator fixes one
residue of \(a\bmod p\). Each nonzero answer
\(\epsilon\) has indicator
\[
       (1-{\bf1}_{p\mid N_e}+\epsilon x)/2.
\]
Expand this product over the nonzero answers. A term
fixes \(a=b+Mj\) in the interval, with \(M\) the
product of all primes imposing exact residues in that
term. Its other factors are quadratic characters at
distinct primes with product \(c\) coprime to \(M\).
By CRT their product on this progression equals a
constant sign times \(\chi_c(j+\beta)\), the product
of the Legendre symbols translated by a common
integer. Here \(c=1\) denotes the constant one.
Both \(M,c\) divide the radical support of \(R\).
They may depend on the leaf and expansion term.

### Character sums with the sieve twist

For \(c>1\) every normalized discrete Fourier
coefficient of \(\chi_c\) has modulus at most
\(1/\sqrt c\). At a prime \(p\) the zero-frequency
sum vanishes. At other frequencies the squared
unnormalized modulus is \(p\), by substituting
\(x=ty\) in the double sum with \(y\ne0\) and using
\(\sum_{y\ne0}{\rm e}((t-1)y/p)=p{\bf1}_{t=1}-1\).
Multiply by CRT. Translation does not change the
magnitudes.

The \(c\) completed frequencies on \(j\) have spacing
\(1/c\). The nearest one to an integer has distance
\(\|cmMh/q\|/c>0\), with \(\|x\|\) distance to the
nearest integer. The geometric bound on that term
and harmonic summation on the rest give
\[
 \left|\sum_{j\ {\rm in\ interval}}
       \chi_c(j+\beta)\,{\rm e}(mMhj/q)\right|
 \le\sqrt c\left(\frac1{2\|cmMh/q\|}+2+\log c\right).
                                                               \tag{1}
\]
Indeed the \(k\)-th nearest point for \(k\ge2\) has
distance at least \((k-1)/(2c)\). For \(c=1\) the
single geometric sum gives the same upper bound.

The parenthesized cost is at most \(8Z^2\) here.
Averaging over primitive \(h\) does much better.
Multiplication by \(cmM\) permutes those numerators.
The average nearest term is at most
\[
   \frac q{\varphi(q)}(1+\log q)
                \le (1+\log_2 q)(1+\log q).
\]
Sum over all nonzero numerators for the first
inequality. For the second, the \(i\)-th distinct
prime factor is at least \(i+1\), so the inverse
product telescopes to at most \(1+\omega(q)\).
Including \(2+\log c\), the average in (1) after
removing \(\sqrt c\) is below \(2^{50}\). The uniform
coefficient at each primitive numerator makes this
average valid before summing over denominators.

### Paying for the whole adaptive tree

Define the leaf weight \(W_L\) to be the product
of \((\sqrt p+2)/2\) at all still unrefined nonzero
answers. Zeros and fixed residues cost one. This
is the sum of absolute expansion coefficients times
\(\sqrt c\) over the terms just considered. The
nonconstant sieve contribution at leaf \(L\), divided
by \(K\), is therefore at most
\(2^{2z+50-n}W_L\).

At a new prime the weights of the three children
relative to the parent sum to \(\sqrt p+3\). When
refining a nonzero answer to an exact residue there
are at most \((p-1)/2\) children, and the old factor
\((\sqrt p+2)/2\) disappears. The relative sum is
below \(\sqrt p\). The zero answer has only one
possible residue. Repeats after that cost one.

To handle adaptivity, at each edge use the child
weight divided by the parent weight and by this
step's bound on the relative sum. These numbers
define transition masses summing to at most one.
Their products over paths sum to at most one over
the leaves. Multiplying back the largest path
charge bounds the full sum of \(W_L\) by
\[
       \max_{\rm paths}
          \sqrt R\prod_{p\mid R}(1+3/\sqrt p)
                         < 2^{150000000+48000}.
\]
There are fewer than 30 million distinct primes
above 1129 in a path budget. The sum of their inverse
square roots is below \(2\sqrt{30000000}<11000\)
by comparison with successive integers. Thus the
extra natural logarithm is below 33,000. This
argument also covers early stopping, pruning of
impossible leaves and query choices based on other
prime answers.

### From one interval to the winning proposal

Run the all-failure list with the independent
randomness fixed. For one position and one possible
draw number, fix the independent anchors for all
other draw numbers. Before this draw is used its
offsets are determined independently of its anchor.
The rest of the interleaved procedure now defines a
tree in that one anchor. Later offsets may adapt to
the allowed answers. A leaf nominates a slot only
when this draw supplies the specified position.

Pay \(2^{54}\) for the intervals on the error, then
unfix the other anchors and sum over draws. A position
has at most one winning draw, so the main term uses
\(\sum P_L\le1\) after averaging and summing. The
error pays the entire redraw cap. The bound per
position is
\[
 \begin{split}
 p_*&=\frac{37}{7000000\log2}
      +2^{54+2000000+150000000+48000+14000000+50-n}\\
    &=\frac{37}{7000000\log2}+2^{-48749}.
 \end{split}
\]
This uses no observed proof failures to condition
the anchor distribution. Any first prime attempted
belongs to this hypothetical list. The union bound
gives \(6p_*<.000045755\), and \(65567p_*<.5\).
Hence at least **65,568 positions** are necessary
within this model. With full [primary costs](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md),
one alternate replay, 75 reserve days and two setup
hours, that list budgets **6,926.47–8,652.02
single-T4 years**. Sufficiency and expected early
stopping time are open. A qualifying proof has yet
to be found.

## Earlier bounds and checks

For the initial direct expansion, a ternary answer
has indicator \(1-x^2\) or \((x^2\pm x)/2\),
\(x=(T/N_e)\), with absolute coefficient sums
2, 1 and 1. The whole tree through \(t\) queries
costs at most \(4^t\). On a term, enumerate the
residues at shared primes, charging \(p\) each,
covered by the two corresponding square roots.
For a single-slot prime with positive even power
use the unit indicator, charging \(2\le\sqrt p\).
The odd powers are the character in (1). At
\(t=1000000,\ z=3000000\) the crude per-frequency
bound gives error exponent \(-96796\) including all
redraws and prefix vectors. With inverse-product
cap 39 this gave below .000113 for six. Refining
the local tree without the twist average permitted
\(z=3500000\), giving error exponent \(-48796\)
and below .000092 for six. The final estimate uses
both refinements suggested by a prime-researcher.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_trace_characters.py
~~~

The [controls](prime_trace_characters.py) matched
27,027 adaptive indicator comparisons, 21 attainable
paths and a direct coefficient charge of 64. The
refined tree had 25 leaves and normalized mass one.
There were 22,848 twisted partial sums, 35 distinct
sieve denominator groups with constant primitive
coefficients, and 3,043 verified unit permutations.
Two coincident shifts at seven had complete character
sum six, exceeding \(\sqrt7\). With a resonant twist
at denominator seven the magnitude after 700 terms
was \(100\sqrt7\), defeating the coprime bound.
The three timed versions used .33 M4 CPU seconds,
.41 wall seconds and at most 26,083,328 bytes RSS.

All candidate generation, observations, redraws
and inference are granted free in the probability
bound. Even writing all 45,056 basis symbols on
every slot would take 755,914,244,096 symbol values.
The one-slot period estimate alone gives insufficient
information to certify that larger menu under the budget.
Other uses of the raw anchor, feedback carrying an
actual failed residue and families outside this
grid require their own analysis.
