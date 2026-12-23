# What a perfect square-condition selector would need

For the ordinary integer interval \((X,2X]\) with \(X=10^{100000000}\),
a uniform sampler of **distinct** labels satisfying 64 simultaneous
square conditions would have a prime probability above **99.828%**
on average over its seed. The missing operation is recognizing or
generating those labels. The available Jacobi tests accept every
screened integer. Even with a free membership test, independent
rejection from screened integers takes **over 6.13 million proposals**
per accepted label on average. [Offline replay](grid_parallel_squnique.py)

## Observable input and grid controls

Let \(B=4000000\) and keep integers coprime to
\(M=4\prod_{q\le B}q\), over primes q. Take the basis
\(d=(-1,2,3,5,\ldots)\) through B, with \(R=283147\) coordinates.
Write \(V(n)\) for the bits indicating negative Jacobi symbols
\((d_i/n)\). The vector adds under multiplication. By reciprocity,
the residue modulo M determines every bit. Modulo eight gives the
first two signs. For each odd prime in the basis, exactly half of
its nonzero residues give either choice of sign after accounting for
the first sign. Thus each vector occurs equally often among units.

Let \(v=V(n)\). For nonzero v choose its first set bit j and put
\(L_v(w)=w+w_j v\) over the binary field. For zero v use the identity.
Choose a uniform field element \(\alpha\) of 64 bits, with reduction
polynomial \(z^{64}+z^4+z^3+z+1\). Define
\[
             H_\alpha(w)=\sum_{i=0}^{R-1} w_i\alpha^i .
\]
Each binary row of \(H_\alpha L_v\) specifies one coefficient,
the product of the selected entries of d. Only column j needs an
adjustment to the powers of alpha, an XOR with \(H_\alpha(v)\).
The global Jacobi test reads \(H_\alpha L_v(v)=0\) by construction.

For the **ideal** selection rule, require that each of these 64
coefficients be a square modulo n. By lifting unit squares at odd
primes and applying CRT, this is equivalent to
\[
       H_\alpha L_v(V(q))=0 \quad\text{for every prime }q\mid n .
\]
Every prime passes. A global sign loses information about the
individual signs. The replay uses local signs only for small-label
evaluation. No efficient membership test or direct generator follows
from the construction.

* The first positive offset surviving the screen at X was 37.
  The replay computed all signs of \(X+37\) by modular powering and
  reciprocity. There were 141,692 negative signs. For \(\alpha=z\)
  the hash was 0x9d48f6e0c58ff36f and the projected hash zero.
  Primality and ideal membership of this label are unknown.
* On the 32,767-wide grid, labels from \(2^{28}\) through
  \(2^{28}+2^{20}-1\) run from pixel (8192,8191) to (8161,8159)
  in the upper half. With B scaled down to 31, all **160,272**
  screened labels passed the projected Jacobi test. The ideal rule
  retained 54,153 labels including all 54,150 primes. This fixed
  seed gave an injective map on the 12 input bits. Exhaustive
  square tables independently cross-checked 77 small labels starting
  at 1369 and the supported composite \(37^3\).
* Rank the 4,096 observable sign vectors by the first half's rate
  \((\text{primes}+1)/(\text{count}+2)\). Keep the top quarter,
  resolving ties by ascending code. On the second half their hit
  rate was 6,787/20,174 against 27,049/80,142 overall, a ratio of
  **0.99677**. This is one control at small size.

## Bounding composite contamination

Count in units \(X/\log X\). Whenever the vectors \(V(q)\) at
prime divisors span at least two dimensions, one of their projections
is nonzero. Its hash vanishes for at most \(R-1\) field elements by
the polynomial root bound. Expected contamination from all such
labels is therefore at most \((R-1)\log X/2^{64}\).

Call a prime \(q>B\) exceptional if \(V(q)=0\). It must exceed
\(B^2\). Otherwise, with \(h=\lfloor\sqrt q\rfloor\), every integer
from 1 through h and also −1 would be a square mod q. For any
nonzero residue t, sort \(0,t,\ldots,ht\) around the q-cycle.
A gap at most \(q/(h+1)<h+1\) expresses t as \(\pm u/v\)
for integers u and v from 1 through h. This would make every
nonzero residue a square.

For the first r coordinates use period
\(M_r=8\prod_{i=2}^{r-1}d_i\) with zero-based indices. There are
\(a_r=\varphi(M_r)/2^r\) possible all-positive unit classes.
For integer endpoints \(l<u\), exceptional primes in \((l,u]\)
contribute at most
\[
    a_r\left(\frac1l+\frac{\log(u/l)}{M_r}\right)
\]
to the sum of \(1/(q-1)\), by integral comparison in each progression.
Start at \(l=B^2\). For r from 2 to 95 take the block ending at
\(M_{r+1}\) whenever this exceeds l, then advance l to its end.
At r = 96 use 231,000,000 for the remaining log width up to
\(\sqrt{2X}\). Interval arithmetic gives total mass
less than 0.000195.

It remains to bound composites with local span at most one.

* If a nonexceptional prime \(q\le\sqrt{2X}\) divides n, then
  \(V(n/q)\) has only two options, 0 and \(V(q)\). The cofactor
  interval has length \(X/q>M\). Counting complete CRT periods
  and a final partial one gives at most \(4X/(q2^R)\) choices.
  When all factors are exceptional, \(V(n)=0\) gives at most
  \(2X/2^R\) choices. Summing with the harmonic bound, these two
  cases contribute less than \(10^{-10}\) in normalized units.
* Otherwise \(n=eb\) where \(b>\sqrt{2X}\) is prime and
  \(1<e\le\sqrt{2X}\) is made entirely from exceptional primes.
  For each e, the interval for b has length \(X/e\).
  [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
  at modulus one bounds its prime count by
  \(2X/(e\log(X/e))<4.01X/(e\log X)\).
  Summing \(1/e\) with the Euler product and deleting 1 gives
  at most \(\exp(0.000195)-1\).

Together the expected number of supported composites C satisfies
\[
 \frac{\mathbb E C}{X/\log X}
 \le \frac{(R-1)\log X}{2^{64}} + 10^{-10}
        +4.01(\exp(0.000195)-1)<0.00079 .
\]

## From support size to sampling cost

The prime count P in this interval obeys
\(0.459 < P\log X/X \le 2\log 2\).
For the upper bound every prime in the interval divides
\(\binom{2X}{X}\). For the lower bound the logarithm of this
coefficient is at least \(2X\log2-\log(2X+1)\).
Primes through \(\sqrt{2X}\) contribute at most
\(\sqrt{2X}\log(2X)\) since each power contributes at most once.
Larger primes in \((2X/3,X]\) contribute zero. Bound the rest up
through \(2X/3\) by \(\theta(m)\le(2m+\lceil\log_2 m\rceil)\log2\),
where m is its floor. This follows by iterating
\(\theta(m)-\theta(\lceil m/2\rceil)\le m\log2\) from the middle
binomial coefficient. The remaining contribution is at least
\(((2/3)\log 2-4\cdot231000000\cdot2^{-500})X\).
Division by \(\log(2X)\) suffices.

Choose alpha uniformly, then sample uniformly among the distinct
supported labels for that seed. By convexity,
\(\mathbb E[P/(P+C)]\ge P/(P+\mathbb E C)>0.99828\).
By Markov the probability over seeds of a prime share below 90%
is less than \(9\cdot0.00079/0.459<0.0155\).

The screen retains \(N>0.03693 X\) labels by a full CRT period,
with \(\varphi(M)/M=0.03693290933\ldots\) and rounding error
at most M. Independent uniform screened proposals need mean count
at least
\[
       \frac{N}{P+\mathbb E C}>
       \frac{0.03693\log X}{2\log2+0.00079}>6130000
\]
per acceptance, either drawing a fresh seed each time or by
convexity if holding a uniform seed fixed throughout the attempt.

Any strategy choosing arbitrary unit classes modulo M and drawing
uniformly **within** the chosen class has per-draw prime probability
at most
\[
      \frac{2}{(\varphi(M)/M)(1-M/X)\log(X/M)}
      < 2.394\cdot10^{-7}.
\]
Apply Brun–Titchmarsh in each class and divide by its population
of at least \(X/M-1\). This covers arbitrary scoring from the
observable residue data alone under that sampling law. A direct
generator with a different within-class distribution would require
a separate analysis.

## Why global signs still leave multiplicity

For a separate variant replace the polynomial hash by a uniformly
random binary \(64\times R\) matrix. For any screened nonsquare n
with t distinct prime divisors, the local vectors after projection
have rank \(s\le t-1\). Their sum weighted by the parities of the
valuations is zero and at least one weight is one. Each row kills
their span with probability \(2^{-s}\), independently. When supported,
n has \(2^{64(t-1)}\) root tuples modulo a global sign per coefficient,
by CRT. Averaged over matrices its multiplicity is therefore
\(2^{64(t-1-s)}\ge1\), exactly one for a prime. Uniform sampling
of matrix, label and root-orbit triples gives at most the prime
share of ordinary screened nonsquares. The argument uses independent
matrix rows and applies specifically to that joint uniform law.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_squnique.py
~~~
