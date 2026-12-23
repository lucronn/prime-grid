# Identity minors at the fixed Mersenne coordinate

## Result · 2026-12-18

Use the [declared rank protocol](quadratic_dyadic_choice.md)
and the [finite checks](quadratic_choice_minor.py). Keep
\(A=2^{166096417}-1\) fixed. Suppose the chance of at
least one prime among the slots of a uniform accepted
draw is at least \(1/2\). Then for some **fixed slope**
the parity matrix across the cut at 43,250,000 low
bits of \(\beta\) has rank **greater than
\(2^{1399973}\)** over every field. For the exact
primality bit the corresponding lower bound is
**\(2^{1499974}\)**. Both proofs use only true primes
on the diagonal, with an entire rectangle of valid
inputs including every cross.

The premise is conditional. The fixed coordinate has
no established prime-density lower bound of this size.
The argument below also gives a linear dependence on
any smaller positive count. It requires no independence
assumption about the locations of prime values.

## Actual interval and supply of letters

Write \(n=166096417=67\cdot751\cdot3301,\ X'=2^{n+1}\),
\(B=2^{25}\). Let \(L\) be the product of primes
\(p\le B,\ p=1,7\bmod8\) and \(H=2^{55365475}L\).
Use either \(R=13332059\) or \(R=2^{24}\). For an odd
slope \(1\le s<2R\), the candidate is
\[
 N_s(\beta)=A^2-2(Hs\beta)^2,\qquad
 \frac{A+1}{2\sqrt2 R}\le H\beta
 <\frac{A+1}{2\sqrt2 R}+X'2^{-55},\qquad (A,\beta)=1 .
\]
The lower endpoint bound follows from
\[
 (1/2-2^{-100})^2-
 (1/(4R)+3/2^{56})^2(2R-1)^2>2^{-29}.
\]
Thus \(N_s>X'^2/2^{29}\) has enough digits, and
the next odd slope has negative norm. All prime
divisors of \(A\) exceed \(B\), as checked below.
The [single-layer identity](quadratic_single.md)
applies since \(A=7\bmod8\), \(H\) is a multiple of
eight and \((A,Hs\beta)=1\). In particular these norms
are nonsquares. The bit for this one slope equals
\(\tau(N_s)/2\bmod2\), hence is one on primes and
zero when two distinct primes divide to exponent one.

The [quotient sieve](quadratic_spectrum_bounds.py)
at \(2^{27}\) counts 1,031,727, 1,978,665 and 3,801,441
split primes through \(B,2B,4B\). Its intermediate
counts and sums for both signs through 4,096 agree
with an independent small sieve. Applying the tangent
to \(\log_2 u\) at \(3/4\) on each dyadic band
\(u=p/2^j\) gives \(\log_2 L<24227910\).
The calculation uses \(3^{1000}<2^{1585}\) and
\(0.69314<\log 2<0.69315\), taking the larger quotient
for the signed linear term. We allow 24,228,000 bits.
The real interval for \(\beta\) has length greater
than \(2^{86502888}\). Its integer count \(V\) exceeds
\(2^{86502887}\).

For \(p\mid A\), the order \(e\) of two divides
\(n\) and \(p=1\bmod 2e\). The check of the original
wheel is independent of the [dyadic grid](quadratic_dyadic_choice.py).
It checks \(2^e\bmod p\) on every possible progression
through \(B\), including composite moduli. Order one
is impossible. For a given order there are at most
\(\lfloor e/25\rfloor\) primes because their product
divides \(2^e-1\). Summing over proper divisors gives
110,184. For full order, \(j=3500000\) distinct primes
would have product exceeding
\((2n)^j j!>(2nj/3)^j>2^{48j}>A\), using the integral
bound on \(\log j!\). Thus \(\omega(A)<3610184\).
For \(T=2B,4B\), at most
\[
 \sum_{e\mid n}\min\left(\lfloor e/25\rfloor,
 \left\lfloor\frac{T-1}{2e}\right\rfloor-
 \left\lfloor\frac{B-1}{2e}\right\rfloor\right)
\]
of the primes in \((B,T]\) can divide \(A\). These
bounds are 580 and 1,413. The union bound over the
prime divisors of \(A\) retains more than
\(1-\omega(A)(1/B+1/V)>0.89\) of the interval.

Put \(W=2^{43250000}\) and \(\beta=x+Wy\).
Use \(0\le x<W\) and only complete columns \(y\).
At most \(2W\) integers are dropped, under \(2^{-100}V\).
Both sides now have length at least \(W\). The first
900,000 test primes \(q\) are split primes in \((B,2B]\)
avoiding \(A\), with the rest from \((2B,4B]\) also
avoiding \(A\). Neither \(Hs\) nor \(W\) has a factor
in these bands. With \(Q\) the product of the \(t\)
test primes, the following are conservative bounds.

| Bit tested | \(t\) | Upper bound on \(\log_2 Q\) | Number of coloring moduli at most | Spare bits on shorter side |
| --- | ---: | ---: | ---: | ---: |
| Parity | 1,400,000 | 36,900,000 | 5,010,184 | 1,339,816 |
| Primality | 1,500,000 | 39,600,000 | 3,610,184 | 39,816 |

Spare bits equal \(43250000\) less the two preceding
columns. In particular a square modulus at each
letter would overrun the available width.

## Extracting the minor

Fix a slope. For each \(q\) choose either root \(z_q\)
of \(N_s(z)=0\bmod q^2\). Both roots modulo \(q\)
are simple and lift uniquely. Independently at each
letter choose an ordered pair of different symbols
\(a_{q,0},a_{q,1}\) uniformly modulo \(q\). The
possible rows and columns of a word \(w\) satisfy
\[
 x=a_{q,w_q}\pmod q,\qquad
 z_q-Wy=a_{q,1-w_q}\pmod q.
\]
Each side costs a single class modulo \(Q\). Distinct
words have disjoint row sets and disjoint column
sets. A row and column from different words force
\(q\mid N_s\) at every changed letter. These divisors
are proper by the size bound. For a fixed prime cell
and fixed word the probability of meeting all letters is
\(\prod_q 1/[q(q-1)]\ge Q^{-2}\). Its two required
symbols are distinct even when one considers both
choices of the lifted root.

Independently color each residue at each of the
following moduli red or blue by a fair coin, using a
single common coloring per modulus across all words.

* At \(p\mid A\), require \(x\) red and \(-Wy\) blue
  modulo \(p\). Every retained cross now has
  \((x+Wy,A)=1\).
* For parity, require \(x\) red and \(z_q-Wy\) blue
  modulo \(q^2\). At a changed letter the cross
  cannot be the selected lift, and its residue
  modulo \(q\) rules out the other lift. The
  valuation is precisely one. Keep the even-weight
  words so every two have distance at least two.

Every prime diagonal cell meets distinct residue
vertices at each coloring modulus before the coin
flips. With \(m\) moduli it survives with probability
\(4^{-m}\). The same colors must work on the
whole rectangle, so individual survival probabilities
alone would give a poor bound.

### Second moment with tied residues

Fix the symbols and one word. Let \(E\) be the set of
prime cells of interest in its completion rectangle,
and \(Y\) the number retained by the colors. Put
\(D=\operatorname{rad}(A)\) for primality and
\(D=Q\operatorname{rad}(A)\) for parity, so
\(\omega(D)=m\). Number the consecutive completions
on each side, which are spaced by \(Q\). Two row
indices \(i,j\) use the same red vertex precisely
at colors with underlying prime \(p\mid i-j\).
For a \(q^2\) color this uses \(q\parallel Q\).
The same statement holds for the blue columns,
since \(W\) is a unit at every color.

Condition on retention of one cell. An opposite-color
conflict makes the probability for a second cell
zero. Each same-side tie saves one independent coin.
For either side of completion length \(l\) and
fixed index \(i\), including the diagonal itself,
\[
 \sum_j 2^{\#\{p\mid D:p\mid i-j\}}
 =\sum_{d\mid D}\#\{j:j=i\bmod d\}
 \le l C+2^m,\qquad C=\prod_{p\mid D}(1+1/p).
\]
Use this product bound over the full rectangle,
enlarging the sum over possible second cells.
For the two lengths \(l_x,l_y\), this gives
\[
 \mathbb E Y=4^{-m}|E|,\qquad
 \mathbb E Y^2\le16^{-m}|E|(l_x C+2^m)(l_y C+2^m).
\]
By Cauchy–Schwarz the probability of a nonempty
word is at least \(|E|/[(l_x C+2^m)(l_y C+2^m)]\),
also valid for empty \(E\). For original side length
\(U\) one has \(l\le U/Q+1\).
Since \(C\le(1-m/B)^{-1}\), the spare bits in the
table give \(lC+2^m<1.18\,U/Q\) on both sides.

Let \(\eta\) denote the fraction of **all** cells of
the complete rectangle in the specified prime set.
Averaging over symbols now gives probability at least
\(\eta/1.18^2\) per word. Linearity gives a common
choice of colors and symbols with at least that
fraction of the words occupied. Pick one retained
prime cell per occupied word. The resulting submatrix
is an identity with order at least
\[
    \frac{\eta}{1.18^2}
    \begin{cases}
       2^{t-1} &\text{for parity},\\
       2^t &\text{for primality}.
    \end{cases}
\]

If at least half the accepted draws have a hit,
some slope has \(\eta>0.44/R\), by union over
slopes, the 0.89 acceptance bound and the discarded
endpoints. Since \(0.44/1.18^2>1/4\) and \(R\le2^{24}\),
this proves the two rank claims. A **sound partial
answer** with ones only on primes and total success
at least half has the same prime bound, taking
only its returned cells as the diagonal set. Random
coins can be fixed by averaging over the accepted
draw. The argument also applies to any extension
of the matrix to the discarded inputs.

These are bounds on exact rank across this cut.
For example an exact linear digit evaluator needs
at least the corresponding width. A deterministic
two-party protocol with one input side per party
and a constant answer on each leaf needs more than
1,399,973 bits for parity or 1,499,974 for primality,
since each all-one leaf is a rank-one rectangle.
The proof gives
no construction of the prime diagonal without
labels. A list of guesses can include the composite
crosses, and a large rank after a proof step says
little about the price of producing unverified
guesses. Approximation, nonlinear evaluation and
the cost of coefficient extraction remain open.

## Independent checks

Run from the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_choice_minor.py
~~~

For \(A=2^{23}-1,\ H=8,\ s=1,\ W=128\), direct
primality checks on \(1\le x\le119,\ 0\le y<119\)
found 1,654 primes. For \(q=7,17\), every choice
of the two root orientations at each prime and
all 11,424 ordered symbol draws gave 45,696 grids.
Each word hit every eligible residue cell once per
orientation. Of 20 grids with all four prime
diagonals, eight had all crosses valid. For the
two even words there were 894 prime pairs, 48
gcd conflicts, 308 additional square conflicts
and 538 valid identity minors. Direct factorization
checked both parity crosses of every such minor.
For a counterexample to dropping the square condition,
\(31^2-2\cdot8^2=7^2\cdot17=833\) has three positive
divisors below its square root, giving odd parity.

For tied completion indices use \(A=5^9\) and
the same \(H,s,W\), with \(x=1+7i,\ y=7j\),
\(0\le i,j<9\). At both lifts above the two roots
modulo seven, enumerate colorings of the reached
vertices modulo 5 and 49 by bitsets, separately for
unit edges and prime edges. Across 2,097,152 cases
both moments agreed with the tie formula and the
nonempty-word bound held. The ordered edge pairs
included 3,582 compatible with ties, 2,264 compatible
without ties and 2,996 conflicts.

The final one-core Apple M4 replay used 0.69 CPU
and 0.72 wall seconds, with 60,719,104 bytes peak
resident memory. A preliminary smaller replay used
0.60 CPU and 0.64 wall seconds, peaking at 60,964,864
bytes. No target-size product, power, prediction
holdout or GPU was used. The minor does not change
the search-cost estimates.
