# Seven squarings check a proposed root. How much work finds one?

At a candidate n, an integer x with \(x^{128}=-1\bmod n\) takes seven
squarings to check. On the random grid below, **if a search can always
supply such a position on the first line admitting one**, even biased
choice within that line gives over **57.12%** probability of selecting
and certifying a 100,000,001-digit prime. The same lower bound holds
using at most 38 exact sums of root counts modulo 127, with one final
proof. The probability is over fresh draws with the calculations completed.

The direct construction of x takes at least **332,192,802 binary
squarings** before the seven checks. A fixed collection of short
rational expressions also fails the probability target under the
bounds below. Efficient evaluation of the sums or generation of a
useful root remains open. [Interval calculations and tests](grid_affine_support.py)

## What a mark measures

Put \(N=332192810,\ X=2^N,\ W=9699690\), the product of primes through
19. Draw one [certified product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 distinct 512-bit primes with its duplicate abort. For
\(7\le t\le10\) put \(m=2^t,\ W'=mW/2,\ S=qW'\). Choose the unique
\(0\le c<W/2\) making \(r=1+qmc\) equal to 2 modulo 3 and 1 modulo
the other odd primes through 19. Here \(1<r<S\), coprime to S.
Use
\[
 L=2^{22},\qquad K=\lceil X/S\rceil,\qquad
 D=\lfloor K/(2^{18}L)\rfloor.
\]
For each of 16 independent lines given q, draw A uniformly on
\([K,2K)\) and B independently on \([1,D]\), with integer endpoints.
Use the L positions \(n_i=r+S(A+iB)\), \(0\le i<L\), on the first draw.
Each satisfies \(X<n_i<3X<q^3\), \(n_i=1\bmod mq\) and \(n_i=5\bmod12\).

Mark n when \(x^{m/2}=-1\bmod n\) has a solution. Modulo every odd
prime power dividing n a solution has order m. The unit group there
is cyclic, so there are exactly \(m/2\) solutions if the prime is
one modulo m and zero otherwise. By the Chinese remainder theorem,
every prime label is marked and every marked label has
\((m/2)^{\omega(n)}\) roots, with \(\omega\) counting distinct primes.
Thus the root count modulo \(h=m/2-1\) gives exactly the mark bit.

A nonzero sum modulo h on a line allows descent through 22 binary
splits. Read the left child. Follow it if nonzero and otherwise
follow the right child, whose sum must be nonzero. Up to 16 initial
sums and 22 additional sums locate one marked position. A zero
sum can skip a multiple of h marks. The bound below charges this
possibility. Verify the selected number with an independent base in
the [order and discriminant certificate](grid_radial_order_tree.md#certificate).
For example \(257^2\) and \(257\cdot769\) pass the seven-squaring
condition with 128 and 16,384 valid roots respectively. A successful
final certificate proves primality deterministically.

## How many primes and false marks can occur together?

For a fixed good q, write P for the prime count and C for the number
of marked composites on one line. Let \(R(a)=a/\varphi(a)\),
\(\mu=LR(W)/\log X,\ \mu_-=\mu(1-2^{-26})\) and
\(\mu_+=\mu(1+2^{-58})\). The [affine moment calculation](grid_affine_depth.md#prime-count-on-one-attempt)
gives
\[
 \mu_-\le E P\le\mu_+,\qquad
 E[P(P-1)]\le V=\mu_+^2(1+2^{-18})
       (G+2.003\cdot1.234/668)<0.011507 ,
\]
where \(G<1.01064\) bounds the average of
\(R_*(d)=\prod_{p\mid d,\ p>19}p/(p-1)\) over ordered gaps, normalized by
\(L^2\). In particular \(\Pr(P>0)\ge H=\mu_- -V/2>0.1007557\).

Here \(W'L<2^{60}\), \(D>2^{221243867}\) and \(R(W')=R(W)\).
The same uniform bounds apply to the shifted reduced class r.
The [possible exceptional conductor](grid_radial_smooth_pnt.md#small-conductors-and-prime-support)
has 2-part at most eight. If \(f\mid W'd\), then \(f\mid4Wd\),
so exceptional gaps are multiples of a single integer at least
\(\lfloor25878772920/(4W)\rfloor+1=668\). The same bad-step,
duplicate and final-base losses, charged once, total less than
\(2^{-53}\). The replay uses the previous bound including its
additional redraw loss. All line probabilities use unconditioned
moments for one draw.

### Bounding a false mark

Consider a reduced progression of J consecutive indices with step
of absolute value T, \(J>2^b,\ b=221243867\), having positive values
below \(3X\). A composite mark requires some prime \(p\le\sqrt{3X}\)
equal to 1 modulo m. It must also avoid every prime not equal to
1 modulo m. For \(p\nmid T\), divisibility by p selects one residue
class. Apply the [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
at level z to the forbidden primes coprime to T. A pair of weights
indexed by d,e selects one class modulo \(p[d,e]\). Its count differs
from \(J/(p[d,e])\) by at most one. With weights bounded in absolute
value by one, the fraction of positions is at most
\[
 \frac{1}{pG_z}+\frac{z^2}{J},\qquad
 G_z=\sum_{\substack{d\le z\ {\rm squarefree}\\
             \ell\mid d\ \Rightarrow\ \ell\ {\rm forbidden},\ \ell\nmid T}}
                  \frac1{\varphi(d)}
\]
where the conditions on \(\ell\) refer to prime divisors.

Let \(A_*\) bound the reciprocal mass of primes one modulo m through
\(2^{166096406}\). For z up to that endpoint,
\[
 \log z\le \sum_{j\le z}1/j
 \le G_z R(T)\exp(A_*+1/(m-1)).
\]
Indeed, group the forbidden part of each j by its radical d. Allowing
all positive powers of each of its primes gives mass \(1/\varphi(d)\).
Restoring the omitted primes gives at most the two remaining factors.
The extra logarithm beyond the first reciprocal terms is bounded by
\(\sum_{k\ge m}1/(k(k-1))=1/(m-1)\).

Split the primes into bands with upper endpoints \(2^u\) for
\[
 u=20,33,1024,65536,10^6,8\cdot10^6,32\cdot10^6,64\cdot10^6,
          128\cdot10^6,166096406 .
\]
Set \(z_u=2^{\lfloor(b-u)/2\rfloor-1024}\), giving
\(2^uz_u^2/J<2^{-2048}\) per band. Let \(A_u\) upper-bound the
reciprocal mass in that band and take \(A_*=\sum A_u\).

* Sum directly through \(2^{20}\). From \(2^{20}\) to \(2^{33}\)
  partial summation of Brun–Titchmarsh gives at most
  \((4/m)[1/((33-t)\log2)+\log((33-t)/(20-t))]\).
* For later bands \((2^a,2^u]\), put \(l=a\log2\).
  The explicit bound \(|\theta(x;m,1)-x/\varphi(m)|\le x/(840\log x)\)
  applies because \(m\le1024,\ x\ge2^{33}>8\cdot10^9\).
  Integrating against \(1/(x\log x)\) gives
  \(A_u=(2/m)\log(u/a)+(1/l+2/l^2)/840\) as an upper bound.
  The error includes both endpoints and the integral of
  \(1/s^2+1/s^3\) in \(s=\log x\).
  [BMOR Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

Fix B and vary A. With \(T=S,\ J=K\), the bound is
\[
 E C\le U=L\left[R(W)(1+2^{-492})e^{A_*+1/(m-1)}
      \sum_u A_u/\log z_u +10\cdot2^{-2048}\right].
\]

### The mixed moment

Fix distinct i,j. Write \(k=A+iB\), extending k to \([K,2K+LD)\).
For a prime \(n_i=r+Sk\), the progression
\(n_j=n_i+S(j-i)B\) is reduced because \(n_i>S|j-i|\).
All D values remain between \(X/2\) and \(3X\) even on extension.
The preceding sieve applies with \(J=D\) and \(T=S|j-i|\).
The main term increases by \(R_*(|j-i|)\) and the rounding bound
still holds. Summing first over prime \(n_i\), then over ordered gaps,
gives
\[
 E[PC]\le Z=\mu_+(1+2^{-18})GU.
\]
For \(t=8\) this charges less than 0.006393 for a line having both
kinds of marks, even if the choice always favors a composite.

### From one line to a selected label

A line with \(1\le P<h,\ C=0\) has probability at least
\(s=H-Z-V/(h(h-1))\). It forces a prime choice. A line with any
composite mark has probability at most U. In the worst case always
stop on the latter and always skip all other lines outside the two
events. For independent lines given q the success probability is
increasing in the first event probability and decreasing in the second.
Consequently the lower bound including the final proof is
\[
 \frac{s}{s+U}(1-(1-s-U)^{16})-2^{-53}.
\]
If an exact existence procedure can choose arbitrarily across all
16 lines, the probability that there is at least one prime and zero
composite marks is at least \((1-U)^{16}-(1-H)^{16}\).
This last rule requires an actual position whenever any exists.

| t | Squarings to check x | Upper E C per line | First nonzero line, lower | Any mark anywhere, lower after losses |
|---:|---:|---:|---:|---:|
| 7 | 6 | 0.135965 | 38.07% | 0% |
| 8 | 7 | 0.059385 | 57.12% | 19.26% |
| 9 | 8 | 0.026786 | 69.18% | 46.48% |
| 10 | 9 | 0.013003 | 75.29% | 62.82% |

The table rounds lower bounds down. The t=7 calculation leaves
the 50% question open.

## Cost of generating the root

At \(t=8\), \(x=3^{(n-1)/256}\bmod n\) works for all prime labels,
since 3 is a quadratic nonresidue for primes 5 modulo 12. Checking
that x by seven squarings evaluates \(3^{(n-1)/2}\) exactly.
The prefix exponent is at least \(2^{N-8}\), so ordinary binary
powering uses at least \(N-8=332192802\) squarings before checking x.
Together this costs the same as the original Euler test.

Here is a limit on replacing the power with a prediction. At each
position allow a library of up to \(2^a\) fixed rational formulas of
depth d, with a and d nonnegative integers. It may depend on q,
the stride, the index and every other
line, but must be fixed before that line's A is revealed. The choice
within the library can then depend arbitrarily on A. Inputs are A
and constants of at most \(N+2\) bits per component. Gates add,
subtract, multiply or divide by a unit modulo n.

For fixed i replace A by \(-(r+SiB)/S\). This agrees modulo n and
has components below \(3X\). Carry numerator and denominator pairs
without cancellation. Each gate at most doubles the log-height
and adds one, so each final component of \(u/v\) has absolute value
below \(2^{(N+3)2^d}\). A valid evaluation has v a unit at n.
A formula with specialized denominator zero succeeds nowhere.
Otherwise the positive fixed integer \(u^{128}+v^{128}\) must be
divisible by every prime label where the formula succeeds. Each
prime exceeds \(2^N\) and each A gives a distinct label, so this
covers fewer than \(2^{d+8}\) choices of A per formula. This adapts
the [rational specialization argument](grid_flat_locator.md#computing-the-multiplier-implicitly-at-each-label).

At \(t=8\), \(K>2^{221243915}\). A union bound over all \(2^{26}\)
positions and library choices gives success probability below
\(2^{d+a+34-221243915}\). Thus a 50% chance of producing a root
at a prime requires **\(d+a\ge221243881\)** in this model.
An algorithm returning only an index via a count, one using general
integer operations, or an unrestricted input-dependent program
requires a different analysis. This bound concerns direct generation
of a root and gives no general time bound for finding primes.

## Offline checks

* All 911 small labels through 4,096 at the five tested orders
  agreed between direct root enumeration and a residue sieve.
  Of 252 marks, 17 were composite. Direct enumeration also checked
  the two larger composite examples above.
* In each of two reduced trials, 128 groups of 16 lines of eight
  positions used the smaller wheel \(W=6\), with repeated labels
  allowed across lines. The sieve struck nonqualifying primes
  through the square root bound. At most one larger prime could
  remain and it must be one modulo 256 by the label congruence.
  The direct base-three construction and the Euler calculation
  agreed at all 32,768 positions. Descent from the sums recovered a
  mark on every nonempty line.
* With \(q=1009,\ X=2^{28}\), all 2,801 marked occurrences were prime.
  For a stress test I selected \(q=2357,\ X=2^{31}\) after checking
  several small q for the presence of false marks. Of 2,506 marked
  occurrences, 41 were composite. On 25 lines both types appeared.
  Deliberately choosing a composite whenever available on the first
  marked line led to 128 and 126 successful final certificates in
  the two trials. FLINT confirmed every accepted number. These are
  controls of the logic on small inputs.
* On reduced progressions, 18,625 rational evaluations agreed with
  their fixed integer tests. There were 95 nonunit divisions and
  46 successful root predictions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_support.py
~~~
