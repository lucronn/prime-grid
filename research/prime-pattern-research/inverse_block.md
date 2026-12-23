# A complete negative-inverse table and one Lucas parameter

## Protocol · 2026-12-16

Change the [norm-one experiment](reciprocal.md) to a minus
family. Use \(m=166096404,\ M=2m,\ s=112000000,\ Y=2^{26}\),
the odd primorial \(P\) through \(Y\), and \(A=2^s(P/5)\).
Take \(H=Aw\) in
\([2^{M-1},2^{M-1}+2^{M-28})\) with \(w\) odd and
\(H\equiv1\bmod5\). Let \(B=(2^{25}+1)/3,\ k=3+5j\)
for \(0\le j<B\) and \(N=Hk-1\).

* Require exact supply, digit range, pairwise coprimality
  in each block, and no duplicates across blocks. Try a
  common Lucas parameter 3 and at most one quadratic
  discriminant to certify a prime. Use a separate recurrence
  based solely on Fibonacci squares for replay. Count full
  modular products and give speed sensitivities. Estimate
  the chance of any false pass of \(\tau(N)/2\bmod2\) in
  a uniform block. Aim for below \(10^{-6}\), with the
  previous conditional odds model above 55% for one scalar
  if the required end-to-end time can be met.
* For each unit \(1\le d<H,\ d\equiv1\bmod3\), take
  \(e=-1/d\bmod H,\ 0<e<H\), and \(h=(de+1)/H\).
  Use \(F_H(X)=\sum_d X^h\) in characteristic two. Try
  the ordinary count and one restricting to \((d,e)=1\).
  Test whether lifting \(H\) through powers of two allows
  iteration with only small carries. Derive the first
  correction by a sieve. Test complete root evaluations
  and truncation followed by cyclic folding. Bound the
  linear information needed by a lift at nontrivial roots.
  Distinguish obstruction on arbitrary weights from
  actual coefficients of this family.
* For arithmetic controls use \(H=3\cdot2^s w\) with
  \(s=5,6,7,9,10,11\), odd \(1\le w<80,\ H\equiv1\bmod5\),
  \(H<150000,\ 23H<2^{3s}/4\). Use \(B=5,\ k=3,8,13,18,23\).
  Sort by \(H\), retaining only blocks disjoint from all
  previously retained ones before labeling. All survive
  trial division through five. Correct explicitly for any
  small divisor below \(k\), which is possible with this
  shallower common sieve. Verify every representation and
  compare ordinary, unitary and first decoded selections
  to uniform testing and trial division through 23.
  Use the order-five subgroup from the prior controls.
  Include all preparation, Lucas proofs, independent
  Fibonacci replay and missed primes. Check labels by
  independent factorization.
* On the same retained inputs verify the low-coefficient
  lift through divisors of \(H\) among 2, 4, 8 with
  \(23T<H/T\). Test every lift at \(H_0=12,24,36,48,60\)
  and \(T=2,4,8,16\) by direct inversion at \(TH_0\).
  Check full-root inversion cancellation at order three
  and the lift ranks at the base moduli 60, 120 and 180,
  all divisible by five.
  Use \(T=2,4,8,16\) and a primitive fifth root. Check
  every base unit in the chosen orientation. Generate
  small affine examples at \(H=48w,\ 1\le w<1000\) odd,
  \(H\equiv1\bmod5\). Compare the coefficient at three
  after folding the first eight positive coefficients
  modulo five and after retaining coefficients one through
  four of both \(F_{H/2}\) and \(F_{H/4}\), using the same
  sieve inside each comparison. Check any examples by
  direct inversion. Reject any failed formula
  or uncharged cost before using the result. Preserve the
  previous confirmation sets.

An independent suggestion before the runs gives a
division-free Euclidean word for the sum of all lifts of
one pair when \(T\mid H_0\) and the twist has odd order
dividing \(H_0\). Check it on the lift-rank cases for
which \(T\mid H_0\). Add \(H_0=240\) to those cases.
Check each word separately against direct floor summation
for every \(1\le m_0\le16,\ 0\le a,b<m_0\) and lengths
\(m_0,\lfloor m_0/2\rfloor\), including zero slope.
At the small census sizes test whether only the two
coordinate axes of the lift can reach the low window.
For a separate challenge to the final discriminant check,
enumerate all semiprimes in the size envelope with factors
of opposite signs modulo \(2^s,\ 4\le s\le9\), allowing
the two factors to be composite in the algebraic controls.

The first small census found no false positives. Before
the independent controls, also search \(H=48w\) as above
with \(k=3,8,13,18,23\) for an example separating ordinary
from unitary counts outside the census. Compare the exact
coefficient with both divisor enumerations. This is a
deliberate counterexample search, excluded from timing
and discovery estimates for the original pool.

## Candidate supply and prior

The width in \(H\) is \(2^{M-28}\). The allowed \(w\)
form one residue modulo ten because \(5\nmid A\).
Writing \(W\) for their count, the [primorial calculation](cf_sieve.md)
gives
\[
 W\ge 2^{M-28}/(10A)-1>2^{123192776}.
\]
The highest multiplier is \(5B-2=55924053<Y\).
Every input is at least \(2^{M-1}\) and below \(2^{M+26}\),
hence has 100,000,000 through 100,000,008 decimal digits.
At all trial primes except five the residue is minus one.
At five it is two. Each block is pairwise coprime since
a common divisor divides the difference of the multipliers
and that difference is less than \(Y\). Across all starts
the relative change in \(H\) is less than \(2^{-27}\).
It moves a normalized multiplier by less than one, while
distinct allowed multipliers differ by at least five. This
gives \(WB\) distinct candidates.

At each prime above \(Y\) the \(k\)'s have distinct inverses,
so the forbidden \(w\) classes are distinct. Apply the
[local product model](theta_block.md) to this one-dimensional
progression of starts, with modeled individual probabilities
between \(1.7810724\cdot26/(M+26)\) and
\(1.7810724\cdot26/(M-1)\). In the moment calculation use
the lower rate on positive terms and the upper on negative
terms. The density is a hypothesis for the actual interval.

## A common deterministic test

Let \(S=v_2(N+1)\ge s,\ T=2^S,\ K=(N+1)/T\). The Lucas
sequence with parameter 3 starts \(V_0=2,V_1=3\) with
\(V_{n+1}=3V_n-V_{n-1}\). Use the test
\[
 V_{(N+1)/4}=0\bmod N.
\]
At a prime \(N\equiv2\bmod5\) the discriminant five is a
nonresidue. For a root \(\alpha\) of \(X^2-3X+1\), Frobenius
sends \(\alpha\) to its inverse. Since \((\alpha+1)^2=5\alpha\)
and \((\alpha+1)^{N+1}=5\), Euler's criterion gives
\(\alpha^{(N+1)/2}=-1\). The trace at half that exponent
vanishes.

Conversely work at any prime factor \(p\). The trace pass
forces \(\alpha^{(N+1)/2}=-1\) and \(v_2(\operatorname{ord}
\alpha)=S\). Frobenius fixes or inverts the root, giving
\(p\equiv\pm1\bmod T\). Since \(4(N+1)<T^3,\ T\ge8\),
three factors are impossible. With two, \(N=-1\bmod T\)
forces opposite signs. Write
\[
 N=(Ta+1)(Tb-1),\qquad K=Tab+b-a .
\]
The size bound gives \(0<a,b<T/2\). Let \(d\) be the
centered residue of \(K\bmod T\), and \(v=(K-d)/T\).
Then \(d=b-a,\ v=ab>|d|\). If the inequality fails, a
trace pass proves primality. Otherwise \(d^2+4v\) must
be the square \((a+b)^2\). Check the recovered factors.
These alternatives prove primality or exhibit a composite.

For the primary implementation compute \(V_K,V_{K+1}\)
with the binary Lucas ladder and double \(S-2\) times.
For independent replay, at index \(n\) maintain consecutive
Fibonacci numbers. Cassini gives
\[
 F_{2n}=2F_{n+1}^2-3F_n^2-2(-1)^n,\qquad
 F_{2n+1}=F_n^2+F_{n+1}^2.
\]
Reach \(K\), put \(U_K=5F_K^2\) and double by
\(U_{2n}=U_n^2+4(-1)^nU_n\). At the final even index
\(i=(N+1)/4\), \(V_i=L_{2i}=5F_i^2+2=U_i+2\), with
\(L_j\) the ordinary Lucas numbers. The replay checks
both possible differences before centering. These are
separate arithmetic checks on the same certificate.

## Orienting all the factors

In the complete unit table modulo \(H\), the pair
\(d,e\) with \(de\equiv-1\bmod H\) has exactly one
member one modulo three. For \(1\le k<H\) the integer
coefficient of \(X^k\) in \(F_H\) before parity reduction
counts all unordered divisor pairs of \(N=Hk-1\) with
both members below \(H\). There are no squares. A missing
pair corresponds to exactly one divisor \(d<k\), since
\((Hk-1)/d\ge H\) holds precisely in that range.
At the selected \(k\)'s only \(d=1\) is missing. Thus
\[
 \tau(N)/2=1+[X^k]F_H,\qquad
 2^{\omega(N)-1}=1+[X^k]F_H^{\rm unitary}
\]
before reduction, with \(F_H^{\rm unitary}\) retaining
only \((d,e)=1\). The second formula assigns each full
prime power to one side. Its parity **is the prime bit**.
An odd perfect power would have base \(-1\bmod 2^s\)
since odd powering permutes those units. Its cube already
exceeds the size bound. Even powers fail modulo four.
After summing the coefficients with \(z^j\) for the
[order-\(B\) tags](reciprocal.md), the constant one
contributes zero. The unitary restriction requires a gcd
on each retained pair in the literal implementation.

The ordinary parity also retains every prime. A composite
pass has \(N=p f^2\) with \(v_p(f)\) even and \(f>Y\)
odd. For \(f\le2^{192}\), coprimality fixes a residue of
the start index modulo \(f^2\). The remaining prime is in
one reduced class modulo \(10Ak\), over length \(10AkW/f^2\).
Here \(\varphi(10Ak)/(10Ak)=V/2\), where \(V>0.062\)
is the odd-prime survival product. Brun–Titchmarsh divided
by \(W\) gives at most \(4/(V f^2\log(W/f^2))\).

Above \(2^{192}\) through \(2^{111000000}\), sum
\(1/f^2+1/W\). For larger squares the cofactor is below
\(2^{110192834}\). For each cofactor \(c\) solve
\(c f^2=-1\bmod A\). There are at most \(4\cdot2^{\pi(Y)}\)
roots. Each has at most one possible \(f\), since
\[
 \log_2 A> s+24\big(\pi(Y)-\pi(Y/4)\big)=181118512
 > (M+26)/2.
\]
The quotient sieve gives \(\pi(Y)=3957809\). The two
large-square ranges together cost less than \(2^{-191}\)
per position. Using the odd reciprocal-square tail for
the first range, the block risk of a composite pass is below
\[
 B\left(\frac{2}{0.062Y(123192776-384)\log 2}
    +2^{-191}\right)<6.297\cdot10^{-8}.
\]

## A dyadic lift

Write the final step as \(TJ\), using \(T=2^t\) for the
lift ratio in this section, with \(6\mid J\). Every
oriented pair at \(J\), \(de+1=hJ\), has exactly \(T\)
lifts at \(TJ\). They have coordinates \(d+aJ,e+bJ\)
where \(0\le a,b<T\) and
\[
 b\equiv-(h+ae)(d+aJ)^{-1}\bmod T,\qquad
 h'=(h+ae+bd+abJ)/T.
\]
When \(Tk<J\), a pair at carry \(h'\le k\) must have
\(ab=0\). Only two possible lifts per base pair remain.
Alternatively the integer coefficients obey
\[
 [X^k]F_{TJ}=[X^{Tk}]F_J+
 \#\{d\mid TJk-1:\ k\le d<Tk\}.
\]
The missing-divisor formula proves this directly.
For the target this applies throughout the descent by any
\(T\le 2^{s-1}\), since \(2^{2(s-1)}Y<2^{M-1}\).
For \(T\le Y\) every correction divisor is prime because
\(Tk<Y^2\) and the block already survived TF26. At \(T=2\)
only primes in \((Y,2k)\) can correct a coefficient.
A prime \(p\) in this range with \(p\nmid H\) gives at
most one position by \(5j+3=H^{-1}\bmod p\). The correction
can therefore be sieved once for all positions. The
descending coefficient indices grow as \(Tk\). Keeping
only the same fixed low window loses information.

### Full-root values

At a cube root of unity, inversion \(d\mapsto d^{-1}=J-e\)
preserves the orientation and replaces \(h\) by
\(J-d-e+h\equiv h\bmod3\). All pairs except \(d^2=1\bmod J\)
cancel. For an arbitrary twist \(z\ne1\) of odd order
dividing \(J\), choose \(\omega^T=z\) of the same order.
For one base pair the lifted value equals
\(\omega^h C_{-h\bmod T}\), where
\[
 C_r=\sum_{\substack{0\le a,b<T\\ae+bd+abJ=r\bmod T}}
           \omega^{ae+bd}.
\]
The sum of the \(C_r\)'s is
\[
 \frac{(1+z^e)(1+z^d)}{(1+\omega^e)(1+\omega^d)}\ne0 .
\]
Both endpoints are units modulo the order. The polynomial
with coefficients \(C_r\) is invertible modulo
\(X^T-1=(X+1)^T\), so the \(T\) translates have full
rank. The function of \(r\) has nonzero top binomial
coefficient of order \(T-1\), which is its sum in
characteristic two. This limits linear compression of
arbitrary carry profiles at fixed endpoint residues.

There is still a fast scalar calculation **per base pair**
when \(T\mid J\). Set \(c=-e/d\bmod T,\ r=-h/d\bmod T\).
Then \(b=ca+r-T\lfloor(ca+r)/T\rfloor\) and \(z^{J/T}=1\).
The sum over all lifts is
\[
 z^{(h+dr)/T}\sum_{a<T}
   \left(z^{(e+dc)/T}\right)^a
   (z^{-d})^{\lfloor(ca+r)/T\rfloor}.
\]
Write \(x=(U,1), y=(V,0)\) for the two weights in this
sum and concatenate by \((a,s)(b,t)=(ab,s+at)\).
For \(y_i=\lfloor(ai+b)/m_0\rfloor\) evaluate
\[
 W(a,b,m_0,n;x,y)=y^{y_0}\prod_{i=0}^{n-1}x y^{y_{i+1}-y_i}.
\]
Its second coordinate is the required weighted floor sum
at \(a=c,b=r,m_0=n=T\). First remove whole quotients from
\(a,b\), replacing \(x\) by \(xy^{\lfloor a/m_0\rfloor}\)
and prepending \(y^{\lfloor b/m_0\rfloor}\). For reduced
arguments put \(L=y_n\). If zero, return \(x^n\).
Otherwise the \(j\)-th vertical edge is at horizontal
position \(\lceil(m_0 j-b)/a\rceil\). Interchange the
two axes to obtain
\[
 W(m_0,m_0-b+a-1,a,L-1;y,x)\ y\
 x^{n-\lceil(m_0 L-b)/a\rceil}.
\]
The Euclidean descent has \(O(\log T)\) stages and binary
powering gives \(O(\log^2 T)\) field operations as a simple
upper bound. This excludes the cost of computing the
integer arguments. Full rank and a cheap scalar for a
single lift are compatible. The base table still has
\(\varphi(J)/2\) oriented entries and the full-root sum
also includes the unwanted carries.

## Missing information in the actual low coefficients

For the next two statements allow \(w\) to run arbitrarily
far in the same residue class. The finite digit interval
is outside their conclusions. The statements concern
actual inverse tables, without arbitrary input weights.

**Prior windows.** Even the complete lists of coefficients
at \(1\le j<Y\) of every \(F_{H/2^a}\), \(1\le a<s\),
together with any prescribed finite list of fixed modular
observations of \(H\), cannot always determine the new
weighted sum. To see this, take a selected \(k_*>Y/2\).
The form \(Hk_*-1\) has larger slope in \(w\) than
every preceding form \(Hj/2^a-1\). Combine duplicate
forms. Distinct forms have constant term minus one,
so none are proportional.

Choose a common residue of \(w\) fixing the modular data
and all missing-divisor corrections, while keeping the
anchor coprime to the step of the chosen progression.
For previous \(j<Y\), the missing divisors must be powers
of five since the other primes divide \(H/2^a\). It
suffices to fix \(w\) modulo a power of five above \(Y\).
At primes of any extra modulus outside the initial sieve
one may set \(w=0\) modulo that prime. At five the
selected anchor is always two.

Assign to every other form two distinct new primes with
valuation exactly one by CRT, avoiding the slopes and
determinants with the anchor. Their \(\tau/2\) bits are
zero. Dirichlet gives arbitrarily large values with the
anchor prime. A second choice in the same progression
forces the anchor also to have two private prime factors
of valuation one. Both choices have identical prior
windows, but the new sums differ by the nonzero anchor
weight. This rules out even nonlinear prediction from
just those windows and fixed residue data uniformly
over the unbounded family.

**Finite folds.** Fix a finite list of nonzero binary-field
evaluation points and Hasse orders below \(R_0\). Choose
\(\Delta\) divisible by five, all their multiplicative
orders, and a power of two at least \(R_0\), with
\(3+\Delta>5B-2\). For any fixed truncation through degree
\(L\ge3+\Delta\), choose \(H>L\). Fix the corrections
at every \(j\le L\) by fixing \(w\) modulo the lcm of
\(1,\ldots,L\), with both \(3H-1\) and
\((3+\Delta)H-1\) coprime to the progression step.
The preceding choice at primes outside the sieve works
for both, since both multipliers agree modulo five.

Force all the other forms through \(L\) to have even
\(\tau/2\) as before. Make one anchor prime and the other
have even \(\tau/2\), then interchange their roles in
a second instance. The difference of the two truncated
polynomials is exactly \(X^3(1+X^\Delta)\). It vanishes
to multiplicity at least \(R_0\) at every specified point,
yet the selected sums differ by one. In particular
\(\Delta=5B\) defeats evaluation at all \(5B\)-th roots
even for truncation through \(Y-1\). This result allows
truncation at any sufficiently large **fixed** index.
Values incorporating the entire \(H\)-dependent tail
are a separate question.

## Cost and arithmetic tests

At the lower rate \(1.39400606\cdot10^{-7}\), independent
survivor odds give 58.354361% for exactly one or two
primes. The lower adjusted calculation gives above
**58.35414%**, after the ordinary false-pass and local
correlation charges. The common-rate mixtures of half-width
25%, 50% and 100% give 56.18%, 49.31% and 17.65% before
the charges. Oversized supports count as failures.

Each proof or replay uses at most \(2(M+26)-s=552385668\)
full-size modular products or squares in the long chain.
This allows two per bit of \(K\), one per doubling,
and the switch to \(U_K\) for replay. Model each operation
as a multiple of the 6.6899224 ms measured in the earlier
T4 Mersenne segments. Take 75 days for setup, screening,
candidate generation, small extra costs, interruptions
and retries. Selection must also pay for all inverse-pair
work and extraction. The projection assumes one successful
proof and replay. Uniform testing uses 4,972,340 complete
tests under the lower rate and one replay, before overhead.

| Cost multiplier | Days per proof | Seconds left for selection | Uniform median in T4-years |
| ---: | ---: | ---: | ---: |
| 1 | 42.771 | 17,686,765 | 582,265 |
| 1.5 | 64.157 | 13,991,348 | 873,397 |
| 2 | 85.543 | 10,295,930 | 1,164,529 |
| 3 | 128.314 | 2,905,096 | 1,746,794 |

These are design scenarios. The larger arbitrary-modulus
products and both proof implementations have yet to be
benchmarked at target size. The table rounds selection
seconds down. No measured extractor approaches these limits.

Run [python3 -B inverse_block.py](inverse_block.py) and
[python3 -B inverse_lift.py](inverse_lift.py). Seven
overlapping blocks were dropped before labels. The 17
retained blocks each contained a prime and two exceeded
decoder capacity. All 85 labels agreed with trial division
and independent Fibonacci replay. The shallower sieve
required 20 additional missing-divisor terms.

| Method | Tests | Primes | Missed | Precision lift | Seconds through replay |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 85 | 31 | 0 | 1 | 0.000505 |
| Trial division through 23 | 55 | 31 | 0 | 1.545 | 0.000369 |
| Ordinary inverse table | 31 | 31 | 0 | 2.742 | 0.04695 |
| Unitary inverse table | 31 | 31 | 0 | 2.742 | 0.04710 |
| First decoded position | 16 | 15 | 16 | 2.571 | 0.04818 |

The separate challenge found \(816\cdot23-1=18767=7^2
\cdot383\), with ordinary and unitary pair counts three
and two. At \(H=816,2256\) the first eight positive
coefficients agree after folding modulo five, but the
coefficient at three differs. At \(4656,5136\) the
two prior low vectors agree and this same coefficient
differs. Direct inversion reproduced both examples.

All 1,104 opposite-sign products, 840 lifted triples,
20 cubic folds, 2,992 Euclidean words, 320 full-rank
phase profiles and 240 contractions passed. Of 245
coefficient comparisons, 66 needed a correction and 58
changed parity. Independent review supplied the centered
test, Fibonacci replay, lifting, root and window refinements.
Apple M4 runs used 0.56 seconds summed wall and 0.50 CPU
seconds, under 25 MiB peak RSS. The work used local
arithmetic only. The per-base contraction leaves an
exponential number of pairs, so the new family has no
validated saving.
