# An adaptive order check and a fourth-root certificate

Use the [Legendre-screened grid](grid_heritage_density.md) with
\[
 W=273992304024574539740328983693440,\qquad B=Wt^2,\qquad
 41974809\le t<50363417,\qquad D=2^{21},\qquad N=1+B^D .
\]
At a prime N, one uniformly random unit seed gives a full proof with
failure probability below \(2^{-136}\). A separate checkpoint scheme
has failure probability below \(2^{-144}\) and a verifier whose long
power spans **83,048,203 to 83,323,824 bits**. Both verifiers are
deterministic. The probabilities concern rejection at a prime.
Base three costs less during production and can miss.

[Replay and callable verifiers](grid_heritage_adaptive.py) ·
[Earlier fourth-root descent](grid_reuse_proven.md)

## Two entry points

* Call **verify(base, degree, seed)** with B, D and g. The verifier
  does the whole computation from g, using \(j=2\).
* For a shorter independent check, set \(j=64,\ L=D/4=524288\),
  \(d=D-L-j=1572800\). Produce \(y=g^{B^d}\bmod N\).
  Call **verify_checkpoint(base, degree, checkpoint, d, j=64)**
  with B, D and y. The verifier needs only y and the parameters.

For either path let \(y=g\) and \(L=D-2\) in the first case, or
use the supplied y and L in the second. Compute
\[
 z=y^{B^L}\bmod N,\qquad z^{B^j}=1\bmod N .
\]
Reject a failed equality. For each \(p^e\parallel B\), mark p if
\[
                   X_p=z^{B^j/p^{je}}\ne1\bmod N .
\]
Let \(m=\prod_{p\ {\rm marked}}p^e\). Require the gcd with N of
\(\prod_{p\ {\rm marked}}(X_p-1)\) to be one. Every prime \(q\mid N\)
then sees every marked difference. The order of z modulo q divides
\(B^j\) and has at least one factor p for every mark. Since the
verifier computed z from y, the order of y contains \(p^{eL+1}\).
Writing \(\operatorname{rad}(m)\) for the product of its distinct
primes, we obtain
\[
                       m^L\operatorname{rad}(m)\mid q-1 .
\]

Checking only a supplied z would lose the order lift. For example,
\(B=D=8\) gives \(N=16777217=257\cdot65281\). With \(j=2\), the
value \(z=-1\) passes the final equality, marks two, has unit
difference and gives \(m^2\ge2B\). Both entry points reject \(-1\)
as the starting residue on the corresponding reduced tests.

## Full verification with missing factors allowed

Require \(m^2\ge2B\). At these parameters,
\[
 m^{2(D-2)}\ge (2B)^{D-2}>B^D
\]
because \(2^{D-2}>B^2\). Thus every q exceeds \(\sqrt N\), proving
primality. For reduced degrees the replay additionally checks the
size inequality when necessary. Even equality with \(B^D\) suffices
since \(q\ge m^{D-2}+1\).

For prime N and a uniform unit g, z is uniform in the cyclic group
of order \(B^j\) for either path. A missed mark has probability
\(p^{-je}\), independently over p by the primary decomposition.
There are 15 distinct primes in W. The first seven primes outside
its support have product \(3\cdot7\cdot11\cdot13\cdot23\cdot29
\cdot37=74111037>t\), so \(\omega(B)\le21\).
For \(j=2\), any failing set of omissions has product \(M=B/m\)
satisfying \(M^2>B/2\). The probability of missing at least that
set is \(M^{-2}<2/B\). The union over at most \(2^{21}\) sets
gives a failure bound \(2^{22}/B<2^{-136}\).

## Standalone verification near the fourth root

Require every prime marked. Since \(2^7\mid W\) and \(3\nmid W\),
any primary factor \(p^e\) of B is at least five. In particular if
three divides t then \(e\ge2\). At \(j=64\) the chance of a missing
mark is at most \(21/5^{64}<2^{-144}\). This bound also holds for
a short proof computed after a full search when interpreted as the
unconditional chance of that failure on a fresh uniform seed.

Here is why every mark suffices at exactly \(L=D/4\). More generally
suppose \(L\ge3,\ 3\nmid L,\ D=4L\), and B is even and not a cube.
The grid satisfies this because each exponent in W is nonzero
modulo three and its radical exceeds t, leaving a prime outside t.
Set
\[
 R=\operatorname{rad}(B),\quad F=B^L R,\quad K=B^L/R^3,\quad
 A=F/K=R^4 .
\]
The extra single factor p from each mark gives \(F\mid q-1\).
A proper q would yield \(N=1+KF^3=(1+aF)(1+bF)\) with
\(1\le a\le b\). Thus \(a+b=uF,\ ab+u=KF\) for a positive
integer u. Since \(b\ge uF/2\), \(au<2K\), so \(u<2K<F\).
Consequently \(r=au-K=(a^2-u)/F\) is integral with \(0\le r<K\).
Direct substitution gives
\[
 K^2+r^2-C Kr=u^3,\qquad C=Au^2-2\ge14 .
\]

For any descending positive solution \(w>v>0\),
\(w/v+v/w>C\) implies \(w>(C-1)v\). The pair \((v,Cv-w)\)
preserves the equation and strictly decreases the last coordinate.
Terminate at \((x,-y)\), \(x>0,\ y\ge0\), including the initial
case \(r=0\). Reversing with \(U_0=0,\ U_1=1,\ U_{i+1}=CU_i-U_{i-1}\)
gives some \(i\ge1\) with
\[
             (x-y)^2+Au^2xy=u^3,\qquad K=xU_i+yU_{i-1}.
\]

* For \(y>0\), \(u\mid x-y\) and \(x,y\le xy\le u/A<u\)
  force \(x=y,\ u=Ax^2\). At every \(p\mid B\), \(C=-2\bmod p\),
  so \(U_i=(-1)^{i-1}i\bmod p\). Hence \(U_i+U_{i-1}\) is coprime
  to K, and \(K=x(U_i+U_{i-1})\) forces \(x=K\). This contradicts
  \(u<2K\).
* For \(y=0\), \(x^2=u^3\) makes x a cube. Now \(K=xU_i\).
  For every \(p\mid B\) one has \(\nu_p(U_i)=\nu_p(i)\), proved
  below. All primes of \(U_i\) divide B, so \(U_i\mid i\).
  For \(i>1\), the recurrence gives \(U_i\ge(C-1)^{i-1}>i\).
  At \(i=1\), K would be a cube, contradicting
  \(K=B^L/R^3,\ 3\nmid L\) and B not a cube.

For the valuation claim, expanding the recurrence at \(C=-2\)
gives
\[
 (-1)^{i-1} U_i(C)=\sum_{a=0}^{i-1}
          \binom{i+a}{2a+1}(-Au^2)^a .
\]
This follows by induction using Pascal's rule. The constant is i.
For \(a\ge1\), the binomial coefficient equals
\(i\prod_{k=1}^a(i^2-k^2)/(2a+1)!\). Since \(p^4\mid A\)
and \(\nu_p((2a+1)!)\le2a\), every later term has valuation
at least \(\nu_p(i)+2a\). This proves the equality including at two.

The verifier also accepts longer checks. For \(3L>D\) put
\(C=m^{\min(L,\lfloor D/2\rfloor)}\). If \(C^3>N\), the
congruence \(q=1\bmod C\) already suffices because \(C^2\mid N-1\).
A split would require \(C\mid a+b,\ ab<C,\ a+b\le ab+1\le C\).
Equality would force \(N=C^3+1\). The alternative \(m^{2L}\ge N-1\)
uses the square-root test directly.

## Price of the powers

Each leaf of a balanced product tree holds \(p^{je}\). Pass z
to the root. At each fork raise the incoming residue to the product
of the opposite half to obtain each child. The leaves are the
\(X_p\). Binary powers at each level cost at most
\(2\log_2(B^j)\) modular products, counting squares. There are at
most five levels. The full test checks \(z^{B^2}\) first to reject
composites early. Its entire terminal stage takes under 3,840 products
and one gcd. For the checkpoint, raise the leaf with smallest
\(p^{je}\) to that exponent for the terminal equality.
Its exponent has at most \(64\log_2(B)/15+1\) bits. With the tree
and difference product this costs under **103,140 products** and
one gcd beyond the verifier's long power.

The following upper counts use the largest t. For base three,
five-bit windows allow the [word reduction](grid_heritage_split.md#producer-and-verifier-costs).
For a full-width unit or a supplied y, a six-bit sliding window
uses a 32-entry odd-power table, costing one extra square and
31 products. The table occupies at most 1.34 decimal GB of residue
data. Counts below exclude table setup and the terminal stage.

| Operation | Exponent bits | Main squares | Other operations |
|---|---:|---:|---:|
| Full test from three | 333,294,975 | 333,294,970 | 66,658,994 word reductions |
| Full test from a uniform unit | 333,294,975 | 333,294,974 | 55,549,162 general products |
| Produce y from three | 249,961,298 | 249,961,295 | 49,992,259 word reductions |
| Produce y from a uniform unit | 249,961,298 | 249,961,297 | 41,660,216 general products |
| Check supplied y | 83,323,824 | 83,323,823 | 13,887,303 general products |

The full test and the production-plus-check path are alternatives.
A search that retains y can continue to z and use that same
computation for the short proof. Its trailing power has a general
base even when the original seed was three. Sampling an actual
uniform unit can use rejection from \(1,\ldots,N-1\) with a gcd.
A fixed small seed has no uniform-input guarantee. These arithmetic
counts exclude construction of N, seed sampling, and error checks.
The replay uses GMP powers on reduced inputs. The large numbers
above use only interval logarithms and exact small integers.

## Controls

The full verifier agreed with FLINT on 768 labels across degrees
4 to 128 after retries. It certified 58 of 69 primes at base three.
The fourth-root verifier was checked on an overlapping 512-label
panel and certified 20 of 23 primes at base three, all 23 with
retries. All 55 deliberately weakened checkpoints failed.

* On the four primes 17, 257, 1,297 and 65,537, exhaustive unit
  enumeration gave 12, 240, 864 and 61,440 accepted seeds, exactly
  matching the probabilities with the reduced-size threshold.
* At \(B=30,\ D=32\), deliberately removing every subset of the
  three primary components gave the exact marked sets and decisions.
* The replay checked 42,360 possible split positions and found the
  expected exception at cube base eight. It checked the valuation
  recurrence for four radicals, six values of u and 120 indices.
* A synthetic composite with local marks on different factors
  passed both global inequalities and failed the product gcd.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_adaptive.py
~~~
