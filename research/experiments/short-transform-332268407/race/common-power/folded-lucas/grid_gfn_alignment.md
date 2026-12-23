# Comparing two primitive roots on a generalized Fermat grid

For each fixed composite, a uniformly sampled second root passes
the comparison with probability at most \(2^{-19}\). The direct generator
already needs 332,398,572 modular squarings. A full proof in the same
schedule costs just 19 more. I found an obstruction to shorter formulas
and tested it on 512 small candidates. At prize size, a separate exact
sieve rejected **899,226** positions, leaving **7,489,382 unresolved**.
[Replay](grid_gfn_alignment.py)

## Candidate family and proof

For \(0\le t<2^{23}\), put
\[
 D=2^{19},\quad b=2^{314}+3+6t,\qquad a=2^{320}b,\qquad N=a^D+1.
\]
All labels have 100,061,947 decimal digits. Interval logarithms at both
ends of the range give the same floor. Since a is even, the omitted
logarithmic correction from adding one is below \(2^{-100}\). Also
\(b=1\bmod 6\), so \(N=5\bmod 12\). The exact two-part of \(N-1\) is
\(F=2^{320D}=2^{167772160}\), exceeding \(\sqrt N\) because \(b<2^{315}\).
Consequently
\[
                 N\text{ prime}\iff 3^{(N-1)/2}=-1\bmod N .
\]
The forward implication is quadratic reciprocity. The congruence
forces \(F\mid(q-1)\) for every prime factor q by the order of three,
proving the converse. This is Proth's criterion.

Every composite label has at least two distinct prime factors. A
square cannot exceed another positive square by one. If \(N=q^e\)
with e odd and greater than one, then \(F\mid q-1\) because
\(1+q+\cdots+q^{e-1}\) is odd, again impossible.

For a prime divisor q the given a has exact order \(2D\) modulo q,
so \(q=1\bmod 2^{20}\). Only 7,340,033 and 13,631,489 qualify up to
\(2^{24}\), checked by FLINT over the fifteen possible multipliers.
At each q I found a root of order \(2D\) and enumerated its D odd
powers. The map from t to a is affine with invertible slope modulo q.
Inverting it at every root gives every strike. Independent modular
powers checked one in 127 roots and every 977th position. A separate
run computed 19 successive modular squares at every position for both
primes. It reproduced all four counts and the digest in 0.43 CPU seconds.

| Trial prime | Starting root | Positions hit | Exclusive hits |
|---:|---:|---:|---:|
| 7,340,033 | 2,187 | 599,147 | 576,132 |
| 13,631,489 | 1,594,323 | 323,094 | 300,079 |

There were 23,015 shared strikes. In order of t, one byte per position
with the first prime in the low bit and the second in the next has
SHA-256
~~~text
555a83aff2d5236f11d1bfeadf37a110e8efb2d0569586853a06d4eb612f4c62
~~~

## Why the second root would help

Suppose \(y^D=-1\bmod N\). Test whether
\[
             y=a^k\bmod N\quad\text{for an odd } k<2D,\ k>0 .
\]
On each prime power exactly D roots occur. Indeed a supplies D distinct
ones already modulo the prime and all roots lift uniquely by the
derivative. The Chinese remainder theorem gives \(D^r\) roots at a label
with r distinct prime factors. Exactly D pass the test. Thus every prime
passes, and at every composite the pass fraction for a uniform random
root is \(D^{1-r}\le 1/D\). This uses the **same** order in both
representations. [Combining different orders](construction_variable.md)

For scale, the rough-survivor heuristic after the 24-bit screen gives
\(p\approx e^\gamma 24/(634D)=1.286\cdot10^{-7}\) per label. That
corresponds to a mean of 0.963 primes, or a 61.83% chance of presence
assuming independence. With a uniform second root at every label,
the same model gives at most 14.29 expected composite passes. Neither
the heuristic nor the root assumption follows from the sieve.

Sampling representations first changes the calculation. For a label
with r distinct factors, taking roots modulo a common change of odd
power leaves \(D^{r-1}\) choices per root. Of all pairs of choices,
alignment leaves exactly the diagonal. The weight of a label after
this test is the original single-root weight. The replay enumerated
8,192 numbers \(2^{20}+16t+1\) and kept the squarefree ones whose
prime factors are all one modulo 16. The 1,178 primes, 184 semiprimes
and seven triprimes gave 1,369 labels, 3,098 single-root proposals
and 41,626 pairs. The 3,098 aligned pairs contain 1,178 primes.
[Related norm-sampling calculation](grid_norm_sampling.md)

## What an expression in a can supply

Let \(y=P(a)/Q(a)\) with integer polynomials and Q a unit at the
candidate. Reduce each polynomial modulo \(X^D+1\), retaining its name.
Set \(H=\max_i|P_i|+\max_i|Q_i|\). The unreduced degrees are arbitrary.

* If \(H\le2^{634}\), an expression passing even once must be an odd
  power of X modulo \(X^D+1\) in the sense \(P=X^kQ\) there. Such an
  expression passes everywhere its denominator is a unit.
* Suppose \(H<2^{953}\). Allow an entire dictionary of expressions
  whose reduced numerator coefficients use at most m distinct nonzero
  absolute values in total and whose denominators use at most n.
  Excluding the automatic identities above, **at most
  \(4mn+2m+2n\) positions** can pass any expression in this dictionary,
  even with arbitrary coefficient placement and signs. For \(m=n=64\)
  the bound is 16,640 positions.

To see this, reduce \(P-X^kQ\) to \(R=\sum_{i=0}^{D-1}c_i X^i\) for a
successful k. Multiplication by the monomial permutes the coefficients
of Q with signs. Thus \(|c_i|\le H\). Alignment means \(R(a)=rN\)
for an integer r satisfying
\[
           |r|<H/(a-1).
\]
Here \(H>0\) because Q is a unit. In the first case \(H<a\), so \(r=0\).
All coefficients then vanish, by taking the lowest nonzero coefficient
modulo a.

In the second case \(|r|<2^{319}\). Suppose \(R\ne0\), and take the
lowest nonzero coefficient of \(R-r(X^D+1)\). Its index i is below D
because the polynomial vanishes at a. That coefficient is divisible by
a. For \(i=0\) it equals \(c_0-r\), so the nearest integer to
\(c_0/2^{320}\) is a nonzero multiple of b. For \(i>0\) the number
\(c_i/2^{320}\) itself is a nonzero multiple of b.

Taking absolute values, there are at most \(2mn+m+n\) possible
nonzero rounded integers from the sums and differences of coefficient
magnitudes, including a possible zero input on either side. Each is
smaller than \(2^{634}\). Two distinct b values have gcd dividing
their index difference since b is coprime to six. Thus three have lcm
greater than \(2^{3\cdot314-3\cdot23}=2^{873}\), so at most two labels
divide any one rounded integer. This proves the count.

This argument concerns bounded **reduced coefficients**. A short
arithmetic program can form much larger coefficients. Also, a dictionary
that encodes its target label in the coefficients can select that label
whether prime or composite.

## Generator experiment and proof cost

I used \(D=16,\ a=2^{18}b\) with the first 512 primes b above \(2^{14}\).
FLINT and the exact base-three test agreed on all inputs, with nine primes.
At 157 composites the replay used a known coprime split to prescribe
\(a\) on one component and \(a^3\) on the other. All 157 resulting
roots failed alignment.

| Formula class | Formulas | Unit-denominator evaluations | Roots | Aligned |
|---|---:|---:|---:|---:|
| Short rational | 90 | 45,940 | 0 | 0 |
| Automatic | 8 | 4,096 | 4,096 | 4,096 |
| Larger coefficients | 18 | 9,216 | 2 | 2 |

The short trials were \((1+cX^j)/(1-cX^j)\) for \(1\le j<16\) and
\(c\in\{1,2,3,17,257,65537\}\). Automatic cases used odd shifts of
\(1+2X^3\) over that denominator. Larger trials used \(X^3-X+C\)
with 16 powers of two and two deliberately planted values \(C=a\),
one prime label and one composite. Exactly these two plants aligned.
The smaller carry test used the same proof with shift 18, base width
lower bound 14 and coefficient threshold \(2^{49}\).

The candidate-specific choice \(y=3^{(N-1)/(2D)}\) worked on all nine
primes in the experiment. In general \(y^D=-1\bmod N\) is precisely the
full test. To compute the full power at prize size, start at 3, raise
to b by binary powering D successive times, then square \(320D-1\)
times. Each application of b takes 314 squares and
\(\operatorname{popcount}(3+6t)\) extra products. This gives
**332,398,591 squares** and 1,048,576 to 12,582,912 extra products
across the survivors, with mean 6,903,006.51. Stopping 19 squares
early gives the proposed y. The [power reciprocity formula](../../quartets/characters/README.md)
at \(m=2^{20}\) fixes the exact prime target as \(-a^{214467}\), since
\((3^{m/4}-1)/m\equiv834109\bmod m\). These are counts for this schedule.
No prize-sized power was computed.

One low-priority replay of the experiments and sieve took 2.294 CPU
seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_gfn_alignment.py
~~~
