# Sampling integers whose prime divisors split in every field

In [Prime Grid](<../../../../../../Explore Prime Grid.html>),
**444 of 548** labels passing two primitive norm tests were prime.
Sampling their representations uniformly gives **444 prime outcomes
in 896 choices**. An unbiased selector drawing from those choices
requires at least \(896/548\) draws per output on average, exactly
the ratio of the two prime probabilities. This lower bound allows
adaptive selection and unlimited information about the proposals.

There is an exact uniform sampler that avoids factoring the final
integer. It uses a prime test inside the generator, and a prime output
must already have passed that test. A different approach using fixed
congruences and angle restrictions on norm representations has the
asymptotic limitation below. [Replay](grid_norm_sampling.py)

## A sixteen-way overlap

Search **533567129** at (27083, 99) in the upper grid. It is
\(2^{29}-7\cdot687^2\). Each pair on the left can be combined with
every pair on the right for the same integer.

| \(a,b\) in \(a^2+b^2\) | \(c,d\) in \(c^2+2d^2\) |
|---:|---:|
| 18373, 14000 | 20823, 7070 |
| 16805, 15848 | 18039, 10202 |
| 16315, 16352 | 15927, 11830 |
| 13477, 18760 | 8169, 15278 |

The [prime pixel 28292609](grid_seven_search.md#what-the-visualizer-shows)
has just one combination, \((4505,2828)\) and \((3819,2618)\).
Use positive coordinates, odd first coordinate and coprime pairs.
The replay checks both mirrored copies with the viewer's own
numberAt and smallFactor functions and counts each value once.
It directly enumerates both sets of representations and compares
with an independent factorization of the small displayed numbers.

| Visible labels at odd \(e=7,\ldots,29\) | Labels | Pair combinations |
|---|---:|---:|
| Missing at least one primitive form | 2,360 | 0 |
| Prime | 444 | 444 |
| Two distinct prime divisors, both split | 101 | 404 |
| Three distinct prime divisors, all split | 3 | 48 |
| Total | 2,908 | 896 |

Here all the labels are \(17\bmod24\). The two rings
\(\mathbf Z[i]\) and \(\mathbf Z[\sqrt{-2}]\) are norm Euclidean.
A primitive representation takes the entire power of each split
prime on one side of its conjugate pair. An inert prime prevents a
primitive representation. The common split primes are \(1\bmod8\).
With \(j\) distinct prime divisors, each form has \(2^{j-1}\)
choices after signs, conjugation and order, giving \(4^{j-1}\)
combinations. Keeping only \(a>b\) and \(c^2>2d^2\) left 120 prime
outcomes among 236 combinations. These are exact counts on this
small grid.

## Finite lower bound for selecting from proposals

Take \(t\) independent rational squareclasses and the resulting
multiquadratic field \(K\) of degree \(D=2^t\). Exclude primes
dividing two or any radicand. A label \(n>1\) qualifies when every
prime dividing it splits completely. Each simultaneous tuple of
modular square roots gives \(D\) local choices at each prime,
including at higher prime powers by simple lifting. Quotient by
the \(D\) simultaneous global sign changes. The remaining number
of choices at a qualifying label is
\[
                     w(n)=D^{\omega(n)-1}.
\]
For any finite set of \(A\) qualifying labels containing \(P>0\)
primes put \(Z=\sum_n w(n)\). Draw independent uniform proposals
from these \(Z\) choices. Allow adaptive stopping at a finite-mean
time \(\tau\) and return any label seen by then. A prime output
requires at least one prime proposal. The expected number of prime
proposals is \(\mathbb E[\tau]P/Z\), by summing over draws since
reaching a draw is independent of its outcome. Uniform output therefore
requires
\[
                    \mathbb E[\tau]\ \ge\ Z/A .
\]
With total variation error at most \(\epsilon\) the lower bound is
\((P/A-\epsilon)Z/P\). Accepting with probability \(1/w(n)\)
attains the exact bound if the multiplicities are known. The
result concerns algorithms returning one of the proposals. It
leaves open generators that produce new integers directly.

## An exact alternative using a descending chain

Fix an upper limit \(X\) and let \(S\) consist of the allowed split
primes. Use Adam Kalai's descending-chain method from *Generating
Random Factored Numbers, Easily*, retaining just primes in \(S\).

1. Start at \(m=X,\ n=1\).
2. Draw \(u\) uniformly from \(1,\ldots,m\). If \(u\in S\), multiply
   \(n\) by \(u\). Put \(m=u\) and repeat while \(m>1\).
3. Reject if \(n=1\) or \(n>X\). Otherwise accept with probability
   \(n/X\). Restart after rejection. An additional membership test
   may restrict the output to any nonempty subset.

The generating function \(F_m\) of visit counts for values
\(2,\ldots,m\) satisfies \(mF_m=1+\sum_{u=2}^m z_uF_u\).
Subtracting the identity at \(m-1\) gives
\[
               F_m=F_{m-1}\frac{1-1/m}{1-z_m/m}.
\]
Thus visits to the different primes are independent geometric
counts. Before acceptance a qualifying \(n\le X\) has probability
\(C_X/n\) where \(C_X=\prod_{p\in S,\ p\le X}(1-1/p)\).
The probability of accepting each such label is exactly \(C_X/X\)
per chain. The replay solves the transition probabilities by exact
rational arithmetic at \(X=1023\). All 40 qualifying integers,
including \(17^2\) and \(17\cdot41\), have equal mass. Direct
enumeration of all simultaneous roots verifies the support. The
expected number of chains is 31.3499 per output in this example.

For a prime output the chain must have visited that prime and
tested it. Moreover, for conductor \(f\), the eligible primes use
\(\varphi(f)/D\) reduced classes, by independence. For \(X>f\)
the Brun–Titchmarsh inequality gives
\[
 \Pr(\text{accept a prime on a chain})
 \le C_X\frac{\pi_S(X)}X\le \frac{2}{D\log(X/f)} .
\]
For any one fixed [eight-field panel](principal_quadratics.md),
\(D=256\) and \(f\le8\cdot3\cdot5\cdot7\cdot11\cdot13\cdot17
\cdot19\cdot23=892371480\). For \(X\ge10^{100000000}\), the
expected number of chains through the first accepted prime exceeds
**29,473,086,552**. This is a finite bound on this generator. A
panel chosen differently on each input needs its own analysis.

## Fixed fields and fixed filters on the representations

Here \(X\) tends to infinity with the field, excluded primes,
modulus and selection function fixed. The range is all integers
through \(X\). These asymptotics give no uniform estimate for
growing fields, varying congruences, shrinking sectors or the
finite prize-size progression.

Away from a fixed finite set \(B\) containing all bad primes, the
unquotiented root tuples correspond exactly to integral ideals
\(I\) with cyclic additive quotient \(\mathcal O_K/I\) of order \(n\).
Indeed the square root generators span the ring after inverting
the bad primes, by the discriminant of the monomial basis. The
roots give a surjective ring map to \(\mathbf Z/n\). Conversely
the identity generates any finite ring with cyclic additive group,
so the quotient gives a unique map back to \(\mathbf Z/n\).
There are \(D^{\omega(n)}\) ideals per qualifying label.

Take the compact idele class group modulo the finite ray units
of a fixed modulus and positive diagonal real scaling at infinity.
Include the primes of the modulus in \(B\). Ideals prime to \(B\)
map into this group by finite uniformizers. This records ray classes
and normalized archimedean directions modulo units. Allow any
fixed bounded nonnegative Riemann-integrable selection weight on
this group with positive Haar mean. In particular one can keep
sectors with boundaries of measure zero and discard a fixed
fraction of the prime witnesses. This extends the
[finite orientation question](principal_orientation.md) to such
directions.

For a character \(\chi\) of the compact group, the Dirichlet series
for these ideals with weight \(\chi(I)\) is
\[
                         L_K(s,\chi)\,H_\chi(s).
\]
Indeed at an allowed split prime the local series is
\(1+\sum_{\mathfrak p\mid p}\sum_{j\ge1}
\chi(\mathfrak p)^j p^{-js}\), with exactly the same linear term
as the Hecke Euler factor. At an unramified nonsplit prime there
are no degree-one factors. Thus the ratio product converges
absolutely for \(\Re s>1/2\), with only finite adjustments at \(B\).

Put \(C=H_1(1)\operatorname{Res}_{s=1}\zeta_K(s)>0\).
The trivial series has a simple pole of residue \(C\). Every
nontrivial character here excludes a pure imaginary power of the
norm because positive real scaling was removed. The Hecke
\(L\)-function then has no pole on \(\Re s=1\).
Wiener–Ikehara gives \(CX+o(X)\) ideals in total and \(o(X)\)
for each nontrivial twisted sum, by using the nonnegative weights
\(1\pm\Re\chi\) and \(1\pm\Im\chi\). The prime ideal theorem for
Hecke characters gives equidistribution for prime ideals in the
same group, with total \(\sim X/\log X\). Prime ideals of higher
residue degree contribute only \(O_K(\sqrt X)\), so restricting
to rational prime norms preserves that result.

By character approximation the mean selection weight therefore
multiplies both leading counts equally. The fraction of prime
outcomes among weighted representations is
\[
                          \sim\frac1{C\log X}.
\]
A rule on simultaneous sign orbits fits this argument when it
lifts to a weight of the stated kind on ideals.

For comparison put \(\delta=1/D\) and
\(G=\lim_{s\downarrow1}\zeta(s)^{-\delta}
  \prod_{p\in S}(1-p^{-s})^{-1}\).
The \(D\)-th power of the split-prime product equals \(\zeta_K(s)\)
times a product \(J(s)\) removing excluded primes and the nonsplit
Euler factors. At an unramified nonsplit prime the latter correction
is \((1-p^{-2s})^{D/2}\). Thus \(G^D=J(1)\operatorname{Res}\zeta_K>0\).
Selberg–Delange for these fixed progressions gives
\(A(X)\sim GX(\log X)^{\delta-1}/\Gamma(\delta)\). The prime
fraction among **uniform labels** is consequently
\[
                 \sim\frac{\Gamma(1+\delta)}
                            {G(\log X)^\delta}.
\]
The number-field Mertens theorem with the same correction \(J(1)\)
gives \(C_X^{-1}\sim e^{\gamma\delta}G(\log X)^\delta\).
The mean number of chains per uniform output has leading term
\(e^{\gamma\delta}\Gamma(\delta)\log X\). Substitution of \(D=256\)
and \(\log X=10^8\log 10\) gives about 58.95 billion for that term.
The finite lower bound above uses Brun–Titchmarsh directly.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_norm_sampling.py
~~~
