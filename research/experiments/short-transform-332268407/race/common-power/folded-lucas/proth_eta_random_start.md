# Screening a fresh Proth batch with arbitrary factorial multiples

A common integer divisible by every prime through the cutoff can
contain unknown extra prime factors. **Choosing the batch after fixing
the integers** limits the probability of discarding any genuine prime
to less than \(3.02\cdot10^{-9}\) in the design below. Both a random
upper block and a random lower block work. A fresh trial sieve gives
at least 5,262,516 inputs except with probability below \(8\cdot10^{-6}\).
These two bounds use only randomness of the batch.

The missing ingredient is an affordable modular computation of those
multiples. At the previous full-width price a direct circuit evaluation
for every input would already exceed one year before the proof attempts.
[Integer replay](proth_eta_random_start.py) · [Staged budgets](proth_eta_stages.md)

## What must be fixed before drawing the batch

For stage depths \(b_j=31\cdot3^j,\ 1\le j\le13\), suppose there are
nonzero integers \(M_j\), each divisible by every prime through
\(2^{b_j}\), with a known bound
\[
                  \sum_j\log_2 |M_j|\le 2^s.
\]
Factorial multiples and primorial multiples both qualify. One may
supply modular circuits for these integers, provided they evaluate
the same fixed outputs modulo each requested modulus. The condition
matters even when the outputs have bounded size. A circuit allowed to
choose its multiple after seeing an input \(n\) could include \(n\)
as an extra factor.

As a size example only, starting with \(0,\pm1\), any \(g\) gates
of addition, subtraction and multiplication give outputs of absolute
value at most \(2^{2^g}\) by induction. If \(g_j\le b_j+64\), the
distinct powers \(2^{b_j+64}\) sum to less than \(2^{b_{13}+65}\).
Use \(s=49,424,078\) for this example. The construction also works
with a direct bound on output size and different circuit lengths.
A larger size bound consumes more random bits and leaves fewer
trailing powers of two for a Proth proof.

## Either ordering of the counter and the random bits

Use \(L=2^{27}\) raw counter positions \(0\le t<L\).
Draw a single uniform integer \(0\le R<2^s\) independently of all
the fixed outputs. At the example width this takes 6,178,010 uniform
bytes with the top two bits masked. Keep this same draw for every
stage. Choose either layout
\[
   J=LR+t \quad\text{or}\quad J=2^s t+R.
\]
In both layouts distinct pairs \((R,t)\) give distinct \(J\). Put
\[
 m'=332192805-s,\qquad h=6(2^{s+25}+J)+5,\qquad n=1+2^{m'}h .
\]
Take \(s\) even with \(s+30\le m'\). The example has \(m'=282768727\).
The bounds \(2^{s+27}<h<2^{s+30}\) imply
\[
                  2^{332192832}<n<2^{332192835}.
\]
The lower endpoint exceeds \(10^{100000000}\), checked with
\(2^{15437}>10^{4647}\). Also \(h\) is odd, \(h<2^{m'}\) and
\(n=17\bmod24\). At a prime, quadratic reciprocity gives
\((3/n)=-1\), so \(3^{(n-1)/2}=-1\bmod n\). Conversely a pass forces
every prime divisor to be \(1\bmod 2^{m'}\). Two such divisors
counted with multiplicity would exceed \(n\), giving a Proth proof.

The new inputs require a new sieve. For each prime \(5\le p\le2^{31}\)
write \(J=uR+vt\) with \((u,v)=(L,1)\) or \((1,2^s)\).
Strike the single progression
\[
       t=\big((-2^{-m'}-5)/6-2^{s+25}-uR\big)/v\bmod p .
\]
Both coefficients are units. Computing all \(R\bmod p\) can use
a product and remainder tree over groups of primes. It is shared
across labels. Keep the first \(N=5,262,516\) unstruck positions
or count a shortage as failure. This rule uses only the 31-bit
sieve, so the old selection mask and special cases do not transfer.
The selected integers are pairwise coprime since any common prime
would divide a nonzero counter difference smaller than \(2^{31}\).

## Losing a prime to an extraneous factor

Reject whenever \(\gcd(n,M_j)>1\), including equality with \(n\).
Every input having a prime factor through the cutoff is rejected.
A true prime can be rejected only by dividing one of the fixed
integers. At most \(2^s/332192832\) distinct primes of target size
divide their product. Each occurs in at most one batch by injectivity.
Consequently
\[
 \Pr[\text{any prime in the raw batch divides any }M_j]
 \le 1/332192832<3.02\cdot10^{-9}.
\]
The count includes all raw positions and all stages, so selection
after sieving and adaptive early stopping cost no additional factor.
The argument needs neither a multiplicity bound nor a distribution
assumption on the extra primes. If outputs instead vary with \(t\)
but are fixed before the draw, include every such output in the
logarithmic size sum.

Pointwise evaluation uses \(M_j\bmod n\). For a group with product
\(P\), compute \(M_j\bmod P\) once, then intersect the gcd with
each input or reduce to individual residues first. In either case
the same loss bound applies. The first stage's entire product would
occupy about **218.52 TB** before workspace. Grouping in smaller
chunks trades storage for more evaluations.

## A rigorous bound on the fresh trial pool

Let \(\mathcal P\) be the primes from 5 through \(2^{31}\), and
\(V=\prod_{p\in\mathcal P}(1-1/p)\). The replay verifies \(V>0.046\)
using the elementary estimate below. First model the seed as uniform
modulo the product of all these primes. One label survives with
probability \(V\). For two different labels at distance \(d\), one
residue of the seed is forbidden if \(p\mid d\), otherwise two.
Thus their joint probability is
\[
 C\sum_{a\mid d,\ a\mid \prod_{p\in\mathcal P}p}
       \prod_{p\mid a}\frac1{p-2},\qquad
 C=\prod_{p\in\mathcal P}(1-2/p).
\]
There are at most \(L^2/a\) ordered distinct pairs at distance
divisible by \(a\). Summing over pairs gives at most
\[
 L^2 C\prod_{p\in\mathcal P}\left(1+\frac1{p(p-2)}\right)=L^2V^2.
\]

For the actual uniform \(s\)-bit seed, each one- or two-label survival
probability differs from this complete CRT model by less than
\(\delta=2^{-100}\). Use the inclusion-exclusion brackets of orders
63 and 64. In the CRT model the gap is at most
\((\sum 2/p)^{64}/64!<8^{64}/64!<2^{-103}\) since
\(\sum 2/p\le-2\log V<8\). For a chosen set of \(i\) primes there
are at most \(2^i\) forbidden residue combinations. Each combined
residue has probability error at most \(2^{-s}\) by counting whole
periods. Thus each truncated sum changes by at most
\(65\cdot2^{32\cdot64-s}<2^{-103}\) at the example width.

Let \(X\) count the unstruck positions and \(\mu=LV\). The two
moment bounds imply
\[
 \mathbb E[(X-\mu)^2]\le \mu+4L^2\delta<\mu+1,\qquad
 \Pr[X<N]\le\frac{\mu+1}{(\mu-N)^2}<7.432\cdot10^{-6}
\]
using \(\mu>0.046L>N\) and monotonicity. The total charge for
shortage and contamination is below \(7.435\cdot10^{-6}\).
Transferring a discovery probability still requires density and
dependence assumptions on the **new** selected inputs. Under the
same joint assumptions used for the [five-slot estimates](proth_eta_stages.md),
the two failure charges can be subtracted by a union bound. Extra
composite rejections only reduce survivor counts. The old timing
allowances also require fresh cost measurements.

### Elementary product estimate

Write \(A(x)=\sum_{p\le x}(\log p)/p\), including 2 and 3.
The product of the primes in \((\lceil n/2\rceil,n]\) divides
\(\binom n{\lfloor n/2\rfloor}\), bounded by \(2^n\) for even \(n\)
and \(2^{n-1}\) for odd \(n\) by symmetry. Induction gives
\(\sum_{p\le n}\log p\le2n\log2\).
From \(\log(n!)\ge\sum_{p\le n}\lfloor n/p\rfloor\log p\)
we obtain \(A(x)\le\log x+2\log2\) by taking \(n=\lfloor x\rfloor\).
At 256 direct integer comparisons give
\(A(256)>6\log2\) and \(\prod_{5\le p\le256}(1-1/p)>0.3\).
For the first comparison use \(\lfloor\log_2(p^{16})\rfloor/16\)
as a lower bound for \(\log_2 p\).

Partial summation of \(A(x)\) against \(1/\log x\) gives
\[
 \sum_{256<p\le2^{31}}\frac1p
 \le 1+\log(31/8)+\frac{2\log2-A(256)}{\log256}
 <1/2+\log(31/8).
\]
The higher logarithm terms cost at most
\(\sum_{n>256}1/(n(n-1))=1/256\).
It follows that \(V>0.3(8/31)\exp(-1/2-1/256)>0.046\).

## Direct evaluation cost

For \(b\ge93\) a multiple of all primes through \(Y=2^b\) has
base-two logarithm above \(Y/2\). Indeed the central binomial
coefficient divides \(\operatorname{lcm}(1,\ldots,Y)\) by the
factorial valuation formula and is at least \(2^Y/(Y+1)\).
Removing the repeated powers costs at most \(b\sqrt Y\) bits.

In a straight-line program starting with \(0,\pm1\), with \(a\)
additions or subtractions and \(k\) multiplications, the output has
base-two logarithm at most \(a2^k\). An addition increases the maximum
logarithm by at most one and a multiplication at most doubles it.
For \(a\le2^{27}\) this forces at least \(b-28\) multiplications.
If every gate is evaluated separately per input with every
multiplication charged the old \(2256001/332268407\) seconds, the
[stage caps](proth_eta_stages.md) give 7,773,210,646 charged products,
or **52,777,726 seconds**. Even nominal call counts give 41,697,934
seconds. These are scenario costs before gcds, proof attempts and setup.
They allow savings from small intermediate values, early exits,
precomputation, batching, or a different modular algorithm.

For a direct proof a six-bit table of powers \(3^i\bmod n\) takes
at most 2,657,542,720 bytes at fixed width. Computing entries 2
through 63 costs 62 products. Scan \(h\) from its first nonzero
base-64 digit, then square \(m'-1\) times. At most 332,192,833
squarings and \(\lceil(s+30)/6\rceil-1\) further products give
340,430,246 products including setup. At the old uniform rate this
would take about 2,311,417 seconds. The wider multiplier changes
modular reduction costs, and the short-multiplier verification
projection needs separate validation.

## Controls

The replay partitions the same 256 toy integers both ways. Of 44
actual primes, three were deliberately inserted in fixed factorial
and primorial multiples, including one with multiplicity two. Both
layouts lost exactly those three, in two seeds each. Direct trial
division matched the Proth congruence at every input. Two complete
5,005-residue periods independently checked the first and second
moment bounds. The large-width checks use arithmetic on exponents
and bounds, without generating a fresh prize batch.

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_random_start.py
~~~
