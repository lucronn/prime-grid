# Diffusion on the cubic profiles of squarefree divisors

The two-coordinate walk rejected **3,318 of 3,595 composites**
on the earlier [cubic controls](proth_cm58cubic.md), with all
636 primes retained. The seven-coordinate walk retained the
same primes and two composites. These comparisons used factors.
A new **354-bit** semiprime passes both walks and all six cubics.

I also computed the first walk from the input alone using
17 intervals. It required 1,025,692 gcd checks on 3,801,089,
taking 0.189 CPU seconds. The Proth proof test took 1.30
microseconds. A lower bound below rules out obtaining the
needed speed by thinning this universal interval construction
and scanning the retained intervals. [Replay](proth_cm58walk.py)

## The walk

Take the first two or all seven coordinates of the cubic
profile \(v\) from the [cyclic cubics](proth_cm58cubic.md).
These are additive logarithms modulo three on the units modulo
\(7,9,13,19,31,37,43\), with the smallest positive primitive
roots. Write \(G=\mathbf F_3^k\). We only use numbers \(n>1\)
coprime to the selected moduli.

For each **distinct** prime divisor \(p\), a walker stays put
or adds \(v(p)\) with equal probability. Start at zero. Before
normalizing, retain the **parity** of the number of paths to
each endpoint. The result in the group algebra is
\[
  D(n)=\prod_{p\mid n}(1+X^{v(p)})=
        \sum_{d\mid\operatorname{rad}(n)}X^{v(d)}
          \quad\text{in }\mathbf F_2[G].
\]
It must equal \(1+X^{v(n)}\) for a prime. Thus a mismatch
certifies compositeness. The distinction from an ordinary
random walk matters when one prime gives a zero step. This doubles
all path counts while leaving all normalized probabilities unchanged.

For \(w=v(n)\ne0\), a match is equivalent to **both**

* every distinct prime divisor has profile \(w\) or \(-w\)
* their profiles add to \(w\), using each divisor prime once.

To see this, evaluate at \(X^x\mapsto \rho^{a\cdot x}\)
for every dual vector \(a\), with \(\rho\) a primitive cube
root in \(\mathbf F_4\). Fourier inversion holds since the
order of \(G\) is odd. A factor gives zero when \(a\cdot v(p)=0\).
Otherwise it gives \(\rho^{-a\cdot v(p)}\).
A zero step or a step outside the line through \(w\) admits a
form annihilating that step and nonzero at \(w\), contradicting
equality. For the remaining steps the character values agree
exactly when the sum condition holds. This proves both directions.

For \(w=0\) the target vanishes. A match means that the
hyperplanes \(v(p)^\perp\) cover the dual space, allowing a
zero step to cover everything. In two coordinates, absent a zero
step, all four directions must occur. Thus the walk and the
corresponding cubic checks can disagree either way in this case.
For example \(17\cdot233\cdot127\) has steps \((1,0),(2,0),(0,0)\).
The walk vanishes and the cubic requiring the first coordinate
to vanish at each prime fails. This is a small algebraic example.

For squarefree semiprimes, the walk passes **exactly when the
two profiles coincide**. This follows also by cancelling the
two endpoint terms for \(1,n\) directly. For a fixed sum \(w\),
just one of the \(3^k\) possible ordered pairs works, versus
three for the corresponding line. These are counts of group
elements. No uniform distribution on actual prime pairs is assumed.

## A walk using only the known total

The cubics for the first check have conductors 7, 9 or 63.
Each projected cyclotomic Galois action on the three conjugates
is a translation on \(\mathbf F_3\). Any convolution by weights
on translations has trace three times its identity coefficient.
Composing such operators convolves the weights, independent
of which conjugates are rational at a prime divisor.
The formal translation given by \(n\) is always zero on
the selected projection by construction.

For example 233 and \(14849=31\cdot479\) are both 44 modulo 63
with profile \((2,0)\). Both select \(X^3-3X+1\). Six steps
of staying put or advancing one give trace
\(3(1+20+1)/64=33/32\) on both. Direct evaluation finds three
roots on 233 and zero on 14849. The walk using the separate
divisor steps distinguishes them. There is no assumption here
that raising to the power \(n\) acts like a Galois automorphism
over a composite.

## Recovering the first walk without supplied factors

For \(n\) coprime to 126, take cells
\(I_j=(j/63,(j+1)/63)\) for \(0\le j<31\). Put
\[
 B_j(r)=\lfloor(j+1)r/63\rfloor-\lfloor jr/63\rfloor,\qquad
 U_j(n)=\#\{x:x/n\in I_j,\ (x,n)=1\}.
\]
By Möbius inversion,
\[
 U_j(n)\equiv\sum_{d\mid\operatorname{rad}(n)} B_j(n/d)
        \pmod2 .
\]
The row \(B_j(r)\bmod2\) has period 126. On the 36 unit
classes modulo 126 the rows have binary rank 18. For each
nonzero \(a\in\mathbf F_3^2\), solve for the row
\([v(r)=a]\) using the same elimination. The eight combinations
together use cells 1 through 10 and 12 through 18.
They give the parities at \(v(n/d)=a\). The missing bit at zero
follows because \(2^{\omega(n)}\) is even. Reflecting each endpoint
\(a\) to \(v(n)-a\) recovers \(D(n)\), including at repeated factors.

The direct replay receives just \(n\), scans those cells and
discards each gcd after testing whether it equals one. Retaining
a proper gcd would itself certify compositeness. This experiment
measures the parity readout. The seven-coordinate experiment
uses the factored inputs only.

## A cost bound for thinning the intervals

Allow an arbitrary union of \(m\) disjoint intervals in \((0,1)\)
of total length \(L\), with arbitrary output weights within
the support. Suppose the row identities used for Möbius
inversion must recover the nonzero profile indicators
for every prime \(r>2^{24}\) up to \(X=2^{166096417}\).
Specifically, summing the weights at \(x/r,\ 1\le x<r\)
must yield the eight indicators at \(r\). This covers the
universal row identities just used. For each prime with
nonzero profile some such rational point is required.

Only four of the 36 unit classes modulo 63 have zero profile.
The Rosser–Schoenfeld lower bound \(\pi(X)>X/\log X\)
for \(X\ge17\) and Brun–Titchmarsh on those four classes
give more than
\[
 \frac{X}{\log X}-2^{24}-\frac{2X}{9\log(X/63)}
 >\frac{X}{2\log X}>2^{166096389}
\]
required prime denominators. Indeed \(\log X>80\log2\) and
\(2\log X<2^{28}\). Distinct prime denominators give distinct
reduced fractions separated by at least \(1/X^2\). Hence at
most \(LX^2+m\) of these points fit. At the prize exponent
\(n=1+58(2^{166096403}s)^2>X^2\) since \(s\ge3073\).
An interval-by-interval scan of the entire support at this
\(n\) touches \(Q\ge nL-m\) points, giving
\[
                 Q+2m>2^{166096389}.
\]
This rules out sparse universal interval lists with literal
scans, even with different boundaries. Restricting identities
to actual divisors of a particular input, using a different
observable or summing whole intervals algebraically falls
outside the argument.

## Controls, falsification and costs

Use the [same two blocks and exclusions](proth_cm58cubic.md)
as before. The prime check uses FLINT and base-three Proth.
The columns after the primes count surviving composites.

| \(u\) | Eligible | Primes | First cubic | Pair walk | Six cubics | Full walk | Full and six |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 18 | 3,385 | 537 | 534 | 219 | 3 | 2 | 2 |
| 23 | 846 | 99 | 150 | 58 | 0 | 0 | 0 |

The two blocks include four zero seven-coordinate profiles.
Both the 197-bit and the 201-bit false passes in the cubic
study have a zero step and nonzero total, so both walks
reject them. A search varied \(p>2^{24}\), solved
\(58(2^u s)^2=-1\bmod p\) for the index, required
\(v(n)=-v(p)\), and tested the cofactor. After 220,887 indices
and 84 matching profiles this produced
\[
 u=147,\quad i=17819131,\quad s=106917859,\quad
 p=16788067,\quad q=(1+58(2^u s)^2)/p.
\]
Both \(p,q\) are primes above the sieve cutoff with profile
\((2,1,1,2,1,1,2)\). The 354-bit product passes both walks
and has nine roots in every selected cubic. Proth rejects it.
This multiplier lies in range at a reduced exponent.

The interval calculation agreed with the divisor walk on all
1,169 odd inputs \(3\le n<4096\) coprime to 63. These included
561 primes, 81 inputs with repeats and 59 composite passes.
An independent check enumerating all \(d\mid n\) with
\(\mu(d)\ne0\) and using explicit residue tables reproduced
every endpoint set. Exhausting the 24,309 multisets of one
through eight steps in \(\mathbf F_3^2\) also verified the
line and zero rules on squarefree step sums.

| \(n\) | Gcd samples | Walk CPU seconds | Proth microseconds |
|---:|---:|---:|---:|
| 59,393 | 16,028 | 0.002747 | 0.809 |
| 237,569 | 64,106 | 0.011051 | 1.096 |
| 950,273 | 256,423 | 0.045835 | 1.056 |
| 3,801,089 | 1,025,692 | 0.189014 | 1.296 |

One thread on the M4 at nice 19 used 7.765 internal CPU
seconds, 12.96 elapsed and 45,154,304 peak resident bytes.
Of that CPU time 7.015 seconds went to preparing the factored
blocks. The independent check took 0.606 CPU seconds and the
counterexample search 0.501. Exploratory runs and regression
were additional. No GPU or Colab use. The
[1.86-second cubic budget](proth_cm58cubicbudget.md) concerns
the earlier six decisions. The walk has a different acceptance
rule and gives no measured prize-scale speedup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58walk.py
~~~
