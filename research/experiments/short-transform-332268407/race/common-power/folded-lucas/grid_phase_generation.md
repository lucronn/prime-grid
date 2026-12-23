# Choosing a common phase by simultaneous exclusions

Suppose we can sample a phase for which **65,536 different shifts all
clear every prime through \(2^{128}\)**, for free. Even a shift chosen
after the local observations has prime probability below
\(4.02436\cdot10^{-6}\) in the model below. A 50% chance requires at
least **124,244 nominations**. This holds for uniform sampling within
the selected set, however rare that set is. The actual work of finding
the phase is extra. [Interval replay](grid_phase_generation.py)

| Nominations | Success below |
|---:|---:|
| 14 | 0.005635% |
| 731 | 0.294181% |
| 124,243 | 49.999855% |

## Two ways to select a phase

Use any interval of at least \(2^{221243896}\) consecutive integers x.
For example, take the [affine grid](grid_order_new_theta36_axisjump.md#putting-the-address-in-the-number)
and write the allowed starts in one row as \(A=A_0+2Rx\).
Use \(B=2^{24},Y=2^{128},k=65536\).

* **Prescribed exclusions.** Fix one class of x modulo any
  \(Q\le2^{41000000}\) supported on primes through Y. At every prime
  \(B<p\le Y\) outside Q forbid any set of at most k residues. Draw
  uniformly from the remaining x. All primes through B can be included
  in Q, with any allowed class selected or mixed in advance. The bound
  works separately in every such class.
* **Adaptive observations.** Draw x uniformly before screening. Reveal
  x modulo every prime through B. At each larger prime through Y allow
  up to k adaptive guesses of its residue, with equality feedback.
  Interleave the primes in any order. After a hit its residue is known.
  The bound allows a fresh strategy for each branch of this process.

Each nomination may choose any integer affine expression \(a x+c\)
from the observations, with \(0<|a|\le2^{2^{29}}\). Only primes above
\(10^{100000000}\) count. Fix independent coins and follow the path on
which all nominations fail, answering the local queries as usual.
The first successful nomination, if any, appears on this list. Feedback
from nominations is binary. The phase itself is hidden except through
the stated observations.

For each p, a list of k affine shifts of the same phase excludes at
most k residues unless a shift is identically zero modulo p. The same
budget allows tests for vanishing modulo p of integer-valued polynomials
of combined degree at most k, with coefficients chosen adaptively.
Indeed the binomial basis has integer coefficients by finite differences,
and all its factorial denominators are units for \(p>B\). A nonzero
reduction has at most its degree in roots. An identically zero reduction
has a known outcome. This covers polynomial filters followed by affine
outputs. Prime values of nonlinear outputs require a separate argument.
The coefficients may themselves depend on other independent inputs
revealed in full. Conditioning on those inputs covers multivariate
outputs that are affine in one remaining hidden phase.

## Uniform bound in each class

Write \(C(t)=\prod_{p\le t}p/(p-1)\). The [wheel product](grid_order_new_theta36_screenyield.py)
and [explicit large-prime estimate](grid_affine_depth.py) give
\(C(B)>29,\ C(Y)<159\). The primorial at B has fewer than 25 million bits.
In any prescribed class write \(x=x_0+Qt\), with t ranging over
\(M\ge2^{180243895}\) consecutive integers. Each remaining mask excludes
\(r_p\le k\) translated residues of t. For the ideal independent residue law
the probability of clearing them all satisfies
\[
 V=\prod_p(1-r_p/p)\ge\exp(-\mu/(1-k/B))>2^{-162000},
 \qquad \sum_p r_p/p\le\mu=k\log(159/29).
\]
Use Bonferroni truncations at even order \(J=450000\) and odd order
\(J-1\). Their ideal gap is at most
\((e\mu/J)^J<2^{-2000}V\). Each expansion contains at most
\((J+1)(kY)^J\) single CRT classes, each with counting error at most one.

To count eligible primes among the accepted phases multiply the even
upper truncation by a [Selberg upper square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
at \(z=2^{57000000}\) for the one excluded residue of \(ax+c\)
modulo each \(Y<p\le z\) outside a. This product majorizes the desired
indicator since the even truncation is everywhere nonnegative.
The two parts are independent under the ideal law. The square expands
into at most \(z^2\) terms of absolute coefficient at most one, each
specifying one CRT class. The entire rounding cost relative to \(MV\) is
\[
 \frac{(J+1)(kY)^J z^2}{MV}<2^{-1000000}.
\]

The square's ideal mean is \(1/G\), where G sums \(1/\varphi(d)\)
over squarefree \(d\le z\) supported on the selected primes. Group
the harmonic sum through z by the product of distinct prime divisors
after discarding factors through Y and factors of a. Restoring them
costs at most
\[
 C(Y)\prod_{\substack{p\mid a\\p>Y}}\frac p{p-1}
 \le159\exp\!\left(\frac{2^{29}}{128(Y-1)}\right).
\]
For each remaining radical d the sum over positive exponents is
\(1/\varphi(d)\). Thus G is at least \(\log z\) divided by the last
display. Dividing the upper count by the lower Bonferroni count gives
a per-nomination bound
\[
 P=\frac{159}{\log z}\exp\!\left(\frac{2^{29}}{128(Y-1)}\right)
 (1+2^{-1000}).
\]

## Adaptive observations and rare transcripts

Stop the all-failures simulation at \(H=125000\) distinct hit primes
above B. A transcript through that point or earlier fixes x modulo
the initial primorial and the hit primes. Earlier misses at a hit prime
are redundant. All remaining misses are prescribed exclusions. The
modulus has at most \(25000000+128H=41000000\) bits of log budget.
Consequently every transcript, including those stopped early, has
actual probability within relative \(2^{-1500}\) of its independent
residue probability by the two Bonferroni counts and rounding above.
This includes the \(O(1)\) endpoint error when counting the initial
class. Repeated guesses and inconsistent paths can be removed.

In the independent model assign each p a uniform independent rank from
1 to p. Return a hit when that rank is reached in the distinct guesses
at p. This simulates adaptive guessing exactly, since a fresh guess is
uniformly matched among the remaining possibilities. The number of hit
primes is bounded by the number of ranks at most k, of mean at most
\(\mu\). The exponential moment bound gives
\[
 \Pr(\text{stop at H})\le(1+2^{-1500})
 \exp(H-\mu+H\log(\mu/H))<2^{-1000}
\]
under the actual interval law. On every other transcript the conditional
law of x is uniform in the corresponding prescribed class with exclusions.
A union bound for g nominations gives \(gP+2^{-1000}\). Deliberately
conditioning on more than H hit primes could reveal more of x and is
outside this guarantee.

## Reduced check

Over a full period of 30,030 phases, reveal x modulo six. Make one
adaptive guess at each of 5, 7, 11 and 13, then a second guess at the
missed primes in reverse order. All 486 transcript counts matched their
independent-residue predictions. For each phase the transcript chose
one of 17 shifts h in \(1+2^{18}(6(x+h)+1)\). Every multiplier is odd
and below \(2^{18}\), and every label is five modulo twelve. Thus a
base-three Proth check suffices. It agreed with FLINT on every label,
including 3,881 accepted nominations. The experiment checks the adaptive
counting and certificates. The large-size bound uses the interval proof.

```sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phase_generation.py
```
