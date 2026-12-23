# A direct-test ceiling after arbitrary progression selection

## Protocol · 2026-12-19

At the [scheduled height](quadratic_line_radius_strip_singular_grid_cmlength.md)
let a predictor choose any arithmetic progression of at least
\(2^{3072}\) signed inputs \(z\) in the candidate range.
Give it free divisibility screening through \(2^b\),
\(b=40,42,45\). Require every member to have the admissible
size and the progression to consist of odd inputs. Ask whether
a uniform screened draw on its chosen progression can put
the modeled one-year budget of nine full tests above half
odds. Permit unequal steps, large prime factors within
the step, arbitrary overlap between chosen progressions,
fixed slots within actual start intervals and arbitrary
mixtures of the uniform survivor laws. Charge no uncertainty
on prime frequency. A bound below one half must include
the endpoint error and all primes lost when the step is
noninvertible. Test replacing the progression by a prefix
of exactly the required length only in bounds monotone in
that length.

Use the [single-progression Selberg square](quadratic_line_radius_strip_singular_grid_cmspinupper.md)
at \(Z=2^{1516}\), the [finite wheel](quadratic_line_radius_strip_singular_grid_shortscan.md)
and the [arbitrary-step comparison](quadratic_line_triple_sum.md).
Check every local cancellation and the prime-conditioning ratio
at the three physical cutoffs. On small progressions compare
per-prime class counts and every intersection with CRT for
steps with and without common factors, a wholly excluded
class and short nonintegral periods. Count surviving positions
and actual primes. Use a wrong assumption that each prime
always forbids two classes as a negative control. Reject each
exact identity on one discrepancy.

## Cancellation of the deleted primes

Use \(K=166490646,\ H=2K+3,\ N_i=2^H-(a+ih)^2\) for
\(0\le i<L,\ L\ge2^{3072}\), with nonzero integer step
\(h\). Take all the \(N_i\) to have at least 100 million
decimal digits, so in particular they exceed \(2^{1516}\).
Since \(|a+ih|<2^{H/2}\), we have \(|h|<2^{K+3}\).
Probability counts positions, including any repeated values
from opposite signs. Restrictions such as the choice at five
can be built into the progression when setting it up.

Write \(\mathcal P\) for the primes \(p=\pm1\bmod8\).
These are the only possible prime divisors, since the inputs
are odd and \(H\) is odd. A prime in \(\mathcal P\) dividing
\(h\) divides either all the \(N_i\) or none of them.
If it divides them all and is at most \(Z=2^{1516}\), they
are all composite. Set this case aside. Larger primes play
no part in either sieve. For \(p\nmid h\) in \(\mathcal P\),
two distinct residue classes of \(i\) are forbidden.

At the physical cutoff \(B=2^b\) put
\[
 M=\prod_{\substack{p\in\mathcal P,\ p\le B\\p\mid h}}
               (1-2/p)^{-1},\qquad
 P_b=\prod_{p\in\mathcal P,\ p\le B}(1-2/p).
\]
The complete survivor fraction is \(M P_b\). For the finite
progression use the order-39 lower Bonferroni polynomial on
the primes retained. Deleting primes only reduces the
[bound on the sum of the root rates](quadratic_line_radius_strip_singular_grid_shortscan.md).
The complete product loss is at most \(2.77^{40}/40!\).
For any \(j\)-fold intersection the rounded CRT count costs
at most \(2^j/L\), so their summed error through order 39
is below \(\sum_{j=0}^{40}2^{47j-3072}<2^{-159}\).
Together these cost less than \(10^{-29}\). By the
[TF40 and TF42 estimates](quadratic_line_radius_strip_singular_grid_cmspinrough.md)
and the [TF45 product interval](quadratic_line_radius_strip_singular_grid_shortscan.md),
and since \(M\ge1\), the survivor probability exceeds
\(M S_b\) with \(S_{40}=.07480,\ S_{42}=.07125,\ S_{45}=.06658\).

For the upper sieve take the Selberg square supported on
squarefree integers through \(Z\) with prime factors in
\(\mathcal P\) coprime to \(h\). Its denominator \(G\) sums
\(\prod_{p\mid d}2/(p-2)\) on this support. The
[one-character harmonic estimate](quadratic_line_radius_strip_singular_grid_cmspinupper.md)
with \(T=2^{112}\) still gives
\[
 \sum_{n\le Z}(1*\chi_8)(n)/n > .6232\log Z-3 .
\]
Indeed the truncated character tail costs at most
\(2(1+\log Z)/T\), the harmonic approximation at most
\(2T(1+\log T)/Z\), and the one logarithmic term at most
two. Here and below \(\log\) is natural.

In comparing this sum with \(G\), the inactive prime factors
cost less than 2.398 as before. At an allowed active prime,
collapsing all positive powers to one copy costs no extra
factor, since \((1-1/p)^{-2}\le(1-2/p)^{-1}\). For a
deleted prime the entire factor must instead be paid.
The same inequality bounds the product of deleted factors
through \(B\) by \(M\). There are at most \((K+3)/b\)
further deleted primes, whose total logarithmic cost is
at most \(2(K+3)/(b(2^b-1))\) by the bound on \(|h|\).
Exponentiating costs less than 1.00001 in all three cases.
Consequently
\[
 G>\frac{.6232\log Z-3}{2.398\cdot1.00001\,M}.
\]
The Selberg rounding error is at most
\(Z^2(1+\log Z)^2/L \le 2^{-40}(1+.7\cdot1516)^2\).
This uses \(|\lambda_d|\le1\) and
\(2^{\omega([d,e])}\le\tau(d)\tau(e)\) for the count
at each pair. The exponent \(-40\) uses the full 3,072 bits.

Divide the raw prime upper bound by the survivor lower
bound. The multiplier \(M\) cancels in the main term and
only helps in the endpoint term. Thus for a uniform
screened draw the probability of a prime is below
\[
 p_b^*=\frac{1}{S_b}
 \left(\frac{2.398\cdot1.00001}{.6232\cdot1516\cdot.6931-3}
            +2^{-40}(1+.7\cdot1516)^2\right).
\]

| Cutoff | Per draw, upper | Nine draws, upper |
|---:|---:|---:|
| TF40 | .049198 | 44.28% |
| TF42 | .051649 | 46.49% |
| TF45 | .055272 | 49.75% |

## Scope and cost

The last column uses a union bound, so it needs only the
individual marginal bounds. Each marginal can be any mixture
of uniform draws on the screened progressions above. For
example, a predictor may choose any fixed slot and constrain
the start by exact residues and interval comparisons that
leave at least \(2^{3072}\) terms before trial screening.
Such a transcript defines a progression by CRT. The choice
can depend on earlier outcomes if each subsequent conditional
law satisfies the same hypothesis. Within-progression
ranking, shorter leaves, conditioning on a neighboring sieve
pattern and joint parity queries require separate estimates.
In particular, a long list of possible outputs of a deterministic
predictor alone does not imply the mixture hypothesis.

Excluding previously tested labels from each fresh draw also
fits the rounded bounds. At the ninth draw at most sixteen
indices can have one of the eight old values, even allowing
both signs. This increases the conditional bound by a factor
at most \(1/(1-16/(.06658\cdot2^{3072}))<1+2^{-3062}\).
Independent paper review checked the deleted factors, the
tighter TF45 floor, the numerical margins and this extension.

Nine attempts are the optimistic [annual direct budget](quadratic_line_radius_strip_singular_grid_cmspinrough.md)
under the stated full-path costs with a successful proof,
one independent replay, 75 reserve days and free generation
and screening. The nine-draw statement at TF45 also holds
as a probability bound on its own. There is no assertion
about how long a general prime test must take.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinaffine.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinaffine.py)
checked 624 small progressions on two grids, with overlap,
2,496 local counts, 9,984 CRT comparisons and 1,601 wheel
cancellations. Another 271 wheels were wholly excluded.
Forcing two roots everywhere failed 624 local comparisons.
There were 26,308 survivor incidences over the three cutoffs
and 3,143 prime occurrences over the original progressions,
tested by the [small-integer check](structure.py).
All physical inequalities used rational arithmetic. Cost
**.10 M4 CPU seconds**, .12 wall, peak RSS 19,185,664 bytes.
No production sieve, GPU, cloud, fitted predictor or new
large-prime labels.
