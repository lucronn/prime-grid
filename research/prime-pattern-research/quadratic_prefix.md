# Can the logarithm recursion share work across the quadratic pool?

## Protocol · 2026-12-18

Follow the [single-convolution calculation](quadratic_log.md)
on the [pinned survivors](quadratic_band.md).
Use \(p=9281,\ m=p^3\), the same scalar logarithm
\(\ell\), \(N_i=1+29s_i^2 2^M\),
\(s_i=3073+6i\), \(M=332192807\). Work modulo \(m\).
Define \(F(X)=\sum_{n\le X,\ p\nmid n}\ell(n)\).
For \(p\nmid n\), let \(g(n)=\sum_{d\mid n}\mu(d)\ell(n/d)\).
Put \(g(n)=0\) on multiples of \(p\) and
\(G(X)=\sum_{n\le X}g(n)\). Test the recurrence
\[
 G(X)=F(X)-\sum_{2\le d\le X,\ p\nmid d}G(\lfloor X/d\rfloor).
\]
The earlier [adjacent-product study](summatory_product.md)
used a different prefix and a direct hyperbola split.

* Test the prime-researcher polynomial for \(F\) including
  partial blocks. Compare every endpoint through \(3p\)
  and at least 64 remote differences against direct modular
  powering. Test arbitrary arithmetic progressions including
  nonunit strides, short wrapped intervals, and compressed
  sums over quadratic labels at \(d=1,2,5\).
* Verify \(G\) through 4,096 against prime-power labels.
  On the same slopes \(y=3j-1,\ 1\le j\le24\)
  as the previous check, compare one-sided, shared and
  adjacent-differenced quotient tables for
  \(N=1+58y^2\). Include direct computation of all required
  divisibility tests, signed coalescing, preparation and
  comparison to trial primality. Charge both endpoints
  of every surviving difference. Check individual outputs,
  linear group totals and the proper-power caveat.
* Bound the number of exact quotient arguments before
  subtraction on the actual first mixed-radix query. After
  subtraction test exact cancellation, remaining support
  and cross-label sharing. Challenge a fixed recurrence
  for the full \(G\) table with weighted prime-power spikes.
  Test the diagonal argument on small powers of two and
  a progression of actual large quotient arguments using
  bit lengths only. Check the caveat from the sieve.
* Bound the number of distinct digit states needed for
  uniform prefix lookup even allowing nonlinear decoding.
  Use a continuous range among the reachable small
  quotients, test a finite two-linear-form sieve bound,
  and check for actual collisions of both digit orders on
  small inputs. Distinguish explicit table size from
  arithmetic complexity. Reject any timing improvement
  requiring a scan to the square root or a supplied divisor
  list. One low-priority core, no GPU, Colab, prize-size
  powers, mask rebuild or fresh prediction holdouts.

### Additional compression checks

Before measuring, test whether the degree-six bound obtained
by substituting a quadratic into a cubic prefix can be reduced
to three modulo \(p^3\). For each \(k=1,2,5\) verify the
first 17 values in a residue class at the target exponent,
and entire reduced sums for the same divisors. Use finite
differences in the quotient of the label by \(kp\).
For the digit-state proof use 83,000,000 bits per half,
a finite Selberg upper sieve with \(z=2^{5000000}\),
\(D=z^4\), and the low-first state graph suggested by
the independent review. Require the bounds to exceed
\(2^{82000000}\) in both directions, including the
errors from proper powers and repeated prime factors.

## Exact input prefix

Extend the logarithm by zero at nonunits. Convolving the
unit indicator with \(g\) gives this extended function, even
at nonunits. Summing gives the proposed recurrence. Write
\(X=pu+r\), \(0\le r<p\), and tabulate
\[
 A_r=\sum_{i=1}^r\ell(i),\quad
 H_{j,r}=\sum_{i=1}^r i^{-j}\pmod {p^{4-j}},\quad j=1,2,3.
\]
Use a star for \(r=p-1\). The logarithm of \(1+pv/i\)
gives the change from block zero to block \(v\). The complete
power sums \(H_{3,*},H_{2,*}\) vanish modulo \(p\).
Pairing \(i,p-i\) gives \(2H_{1,*}=-pH_{2,*}\bmod p^3\).
Summing the complete blocks \(v=0,\ldots,u-1\) and the
partial block gives
\[
 F(X)=A_r+uA_*+(p-1)\left(
 uH_{1,r}-pu^2H_{2,r}/2+p^2u^3H_{3,r}/3
 -pH_{2,*}(u^3-u)/6\right)\pmod {p^3}.
\]
Its period divides \(p^4\). The jump at \(1+p^3\) differs
from that at 1, so the least positive period is \(p^4\).
An arithmetic progression of unit step modulo \(p\) reduces
to consecutive arguments by dividing through by that step
modulo \(p^4\), adding the step logarithm for each unit.
For a step divisible by \(p\), use the same cubic expansion
or zero for a nonunit start.

Put \(B=29\cdot2^M\). For
\(X_i=\lfloor(Bs_i^2+\epsilon)/k\rfloor\) restrict
\(i\) to \(r+kp t\). The digit \(X_i\bmod p\) is constant,
and the quotient by \(p\) is \(u_0+at+pbt^2\) for integers
\(a,b\). In the displayed formula each term of degree
above three then vanishes modulo \(p^3\), including in
the complete block term since \(p\mid H_{2,*}\).
Modulo \(p^2\) the degree is at most two. Four samples
per class and the binomial summation rule give an exact
raw sum with \(O(kp)\) operations on small residues.
Reducing \(B\bmod kp^4\) before the floor is sufficient.

The [implementation](quadratic_prefix.py) checked 27,844
consecutive endpoints, 85 distant jumps by a different
power formula, 140 progressions, 4,097 values of \(G\)
against direct prime powers and six nonunit groupings.
The complete block gave
\((286011573463,244973517084,33346633,0)\) in 0.028709
CPU seconds. The raw pool checks included a smaller
exponent with full enumeration and 17 consecutive values
on each of four classes at the target exponent per cell.

| \(k\) | Sum of \(F(X_i)\), offset 0 | CPU seconds | Offset 1 | CPU seconds |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 290960961303 | 0.05151 | 454911814156 | 0.05121 |
| 2 | 758490875103 | 0.10154 | 758490875103 | 0.11264 |
| 5 | 108268493883 | 0.38041 | 108268493883 | 0.38707 |

The latter two equalities follow because no label is
divisible by 2 or 5. These are the inputs to the recurrence.

## How much can differencing save?

On the 24 small inputs the independent caches used 13,343
states and 0.123306 CPU seconds. Sharing cut those to 2,783
and 0.056256. Differencing at the outermost call reduced
26,566 grouped entries to 72 signed entries and 45 after
weighting and merging. Their evaluation used 285 recursive
states and 0.007260 seconds including a divisor cross-check.
A literal scan for those pairs took 6,660 trial divisors
and 0.000183 seconds. Trial primality took 0.000136 seconds.

For comparison set \(K=2^{166096403}\), \(B=58K^2\),
\(S=402656251\). The original first 14-way query has
12,379,769 active labels, of which at least 2,793,227 have
\(s>S/7\). If a quotient at such a slope and \(2\le d\le K\)
matches one at \(s',e\), allowing either offset, then
\(e<49d\) by size. Indeed \(49s^2-S^2\ge1\) absorbs the
rounding and offsets. Cross multiplication bounds
\(B|s^2 e-s'^2 d|<de+\max(d,e)<B\). Therefore
\(s^2 e=s'^2d\). Either \((s,d)=1\) or squarefreeness of
\(d\) forces \(s\mid s'\). Their ratio is below seven
and is 1 modulo six, so the two labels and denominators agree.

At most seven different primes divide \(s\), all at least
five. Inclusion and exclusion leaves more than \(0.49K\)
denominators coprime to \(ps\), allowing 256 rounding
errors. For the unrolled Möbius sum the proportion of
squarefree \(p\)-units is at least
\(1-1/4-1/9-1/6-1/p\) by bounding the tail over odd squares
by an integral. Removing \(d=1\) still leaves more than
\(2^{166096423}\) different formal quotient arguments on
each side before subtraction. The [finite checks](quadratic_prefix_bounds.py)
tested 32,228 smaller rows. Periodic functions of these
arguments such as \(F\) may admit further mergers.

For a unit target the adjacent floors change precisely
when \(d\mid N\). Each \(d>1\) then contributes
\(G(y)-G(y-1)\), \(y=N/d\), with \(G(0)=0\).
Odd cofactors give disjoint adjacent pairs. A common
cofactor of two labels divides \((s^2-s'^2)/6\), since it
is coprime to \(6B\). This is below \(2^{55}\) in absolute
value. Listing the surviving pairs above that threshold
already identifies divisors of specific candidates.
The one-sided bound gives no corresponding lower bound
after subtraction.

## A large diagonal inside the one-sided recursion

Over \(\mathbb F_p\) the jump at \(2^m+2(i-j)\) is
\(913[i=j]\) for \(0\le i,j<2^{m-2}\). The only power of
two in the interval is its center and \(\ell(2)=913\bmod p\).
This gives a full-rank matrix and rules out a short uniform
linear recurrence on the entire consecutive table.

A related diagonal occurs on the actual quotient grid.
Write \(C=29s^2\). Use \(H=2^{61}\) if \(H/15<C<H\)
and \(H=2^{63}\) if \(2^{61}<C<2^{63}\). Set
\(m=(M+\log_2 H)/2,\ b=2^{M-m}\), \(h=\lceil H/C\rceil\).
Exclude \(p\mid Cb(Cb+1)\). The two choices together
exclude at most six residue classes in addition to the
lower bound on \(C\), leaving at least 202,476 active labels.
Set \(t=T(u-v)\) with \(0\le u,v<2^{83048068}\).

| \(\log_2 H\) | \(T\) | Factors in order at odd offsets \(j<h\) |
| ---: | --- | --- |
| 61 | \(p\cdot9\cdot3923\cdot11^2\cdot5\cdot19^2\) | 3, 3923, 11, 3, 5, 19, 3 |
| 63 | \(p\cdot31^2\cdot25\) | 31, 5 |

The two denominators \(C(b+t)+j\) for \(j=0,1\) are
\(p\)-units. Dividing \(C2^M+\epsilon\) by them gives
\(q-Hj/C\), \(q=2^m-Ht\), plus the positive or zero error
\[
 \frac{H(t+j/C)^2+\epsilon/C}{b+t+j/C}<2^{-70}<1/C.
\]
Here \(T<2^{47}\) and \(C\) is odd. The floors are
\(q,q-h\), both above the corresponding square root.
In the jump interval all even numbers except a possible
central \(2^m\) have mixed factors. At odd offsets the
displayed prime divides \(q-j\), and either the residue
modulo eight rules out its powers or the valuation is
exactly one. The script checks these congruences, the
error exponents and 1,848 small floor identities. Thus
\(G(q)-G(q-h)=913[u=v]\bmod p\). The two matrices have
combined rank at least \(2^{83048068}\). This concerns
the recurrence excluding multiples of \(p\) alone.
The first denominator contains known small factors and
the construction precedes adjacent cancellation.

## Finite bound for explicit digit tables

Let \(R=2^{83000000}\), \(X=R^2\). Every integer in
\([X/2,X)\) occurs among the quotients on either side.
The interval of denominators for a given quotient has
length greater than three, so it contains a \(p\)-unit.
Consider an exact deterministic binary reader for
\(G\bmod p^3\) on this band, with either half read first.
The second half and the state after the first half must
determine the result. This allows arbitrary nonlinear
state transitions and output.

### Many nonzero jumps

The central binomial coefficient has binary logarithm
at least \(X-\log_2(X+1)\). Primes through \(R\) contribute
at most \(R\log_2 X\) by the factorial valuation formula.
The product of primes through \(\lfloor X/3\rfloor\)
costs at most \(2X/3+O(\log X)\) bits, since the log
primorial satisfies \(\theta_2(n)\le n+\theta_2(\lceil n/2\rceil)\)
by the middle binomial coefficient. Primes in
\((X/3,X/2]\) do not divide the coefficient. Each prime
above \(X/2\) costs at most \(\log_2 X\) bits. At most
\(X/p^3+p\) integers in the band have zero unit logarithm,
by the \(p-1\) simple lifts of \(x^{p-1}=1\bmod p^4\).
This leaves over \(2\cdot10^{-9}X\) primes with nonzero
jump. Proper powers in the band number at most
\(166000000 R<2^{-80} X\).

### Uniform bounds along one and two fibers

Hold either the high half \(h\) or an odd low half \(s\)
fixed in \(hR+s\). Vary the other over \(R\) or \(R/2\)
places. A single fiber has fewer than \(6\cdot10^{-7}R\)
primes, and two distinct parallel fibers have fewer than
\(1.6\cdot10^{-11}R\) simultaneous prime positions.
Here is a finite upper-sieve derivation.

Use primes up to \(z=2^{5000000}\), \(D=z^4\), with one
forbidden root per prime for one form, and
\(\rho(q)=2-[q\mid\Delta]\) for two forms spaced by
\(\Delta\ne0\). With odd low halves omit 2, since it
has no forbidden roots. On supported squarefree \(d\le D\)
write \(f(d)=\prod_{q\mid d}\rho(q)/q\),
\(w(d)=\prod_{q\mid d}\rho(q)/(q-\rho(q))\),
\(J=\sum w(d)\). The weights
\[
 \lambda_d=\frac{\mu(d)}{f(d)J}\sum_{d\mid j}w(j)
\]
have \(\lambda_1=1,\ |\lambda_d|\le1\). For the latter
bound include every \(ev\) with \(e\mid d,\ (v,d)=1\),
\(v\le D/d\) in \(J\), then use
\(\prod_{q\mid d}(1+w(q))=w(d)/f(d)\).
Squaring the sum of the weights on forbidden divisors
majorizes the prime indicator. Its density is \(1/J\):
expand \(f([d,e])=f(d)f(e)\sum_{v\mid(d,e)}1/w(v)\)
and invert the divisor sums. The floor errors cost at most
\(D^4\) since each pair has at most \(D^2\) residue classes.
Sixteen exact rational controls verified the main term.

Relative to the full Euler product for \(J\), the retained
mass exceeds 0.49. In the full normalized distribution
include a prime independently with probability \(\rho(q)/q\).
The expected \(\log_2 d\) is at most \(2(\log_2 z+2)\)
by using \(z!\) and \(\theta_2(z)\le2z\) at this dyadic
endpoint. Apply Markov at \(4\log_2 z\). The full inverse
product is at most \(1/\log z\) for one form and
\((|\Delta|/\varphi(|\Delta|))/\log^2 z\) for two, by the
harmonic sum and \(1-2/q\le(1-1/q)^2\). At 2 the omitted
factor doubles these bounds for odd low halves and the
fiber length is halved.

For \(0<|\Delta|<X\) the ratio is below 80. Up to
\(U=2^{30}\) compare with
\(\zeta(1+1/\log U)\le1+\log U\).
The difference of log products is at most
\(1+(2\log2+3)/\log U\), using the factorial bound and
\(\sum_q\log q/(q(q-1))<3\) by comparison with the integer
sum or integral. Larger primes add at most
\(166000000/(30(U-1))\). The script bounds the exponential
by a rational series and verifies both fiber constants.

### Distinct states

For high-first input, derange the high halves within each
nonsingleton state class. Equal output rows imply equal
jumps at every odd low half. Each good prime in these
rows maps to another prime or a proper power. The pair
bound and injectivity charge at most
\(1.6\cdot10^{-11}X/2+2^{-80}X\) such positions. The
single bound forces more than \(R/512=2^{82999991}\)
singleton rows.

For low-first input use each odd \(s\) with at least
\(3.6\cdot10^{-9}R\) good primes and at most \(10^{-13}R\)
proper powers. The single bound and total power count
give more than \(R/2^{13}\) such columns. Each gives
a directed edge from the state at \(s-1\) to the state
at \(s\). The difference of the two output vectors is
the jump vector. An undirected cycle of length at most
200, including loops and parallel edges, would give a
signed telescoping relation. The good primes in one
edge would be covered by the other edges, impossible since
\(199(1.6\cdot10^{-11}+10^{-13})<3.6\cdot10^{-9}\).
For \(E\) edges and \(V\) vertices prune degrees below
\(E/V\). If \(E/V\ge2\), breadth-first expansion to
depth 99 gives \(V\ge(E/(2V))^{99}\). Otherwise
\(V>E/2\). Either way there are more than
\(2^{82169986}\) states. For direct jump lookup distinct
good columns already give different vectors by the same
pair bound. An independent prime-researcher review checked
the sieve constants and graph argument.

At half-widths 4 through 8 the directly counted high
states were 8, 16, 32, 64, 128. The low states were
9, 17, 33, 65, 129 and the ordered low pairs matched
the high counts. The exponential count applies to
explicit universal tables. A state identifier itself
needs only a linear number of bits. The bound allows
succinct arithmetic, special input sets and cancellation
before table evaluation.

## Reproduction

Run each file separately, substituting its name for FILE.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B FILE
~~~

The M4 runs of quadratic_prefix.py and quadratic_prefix_bounds.py
used 5.11 and 0.59 wall seconds, 4.74 and 0.57 CPU seconds
and peak resident sizes of 60,801,024 and 62,636,032 bytes.
No new labels or practical improvement to the direct estimate
resulted. The remaining problem is to sum the contributions
of unknown divisors after the endpoint subtraction.
