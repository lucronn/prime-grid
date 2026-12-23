# Two counts that locate the hidden prime groups

On the [current sieve](proth_cm58wrapguide.md), 7,401,259 labels fit
into 741,432 groups of at most ten tests each after capping.
If the selected labels contain one or two primes, two counts modulo
1,482,863 identify a group containing a prime. Together the counts
fit in **41 bits**. The model probability of one or two is 55.75%
at mean 1.78825, and at least 52.20% for means from 1.5 through
2.2. These numbers assume exact counts and independent prime
indicators of equal probability. Computing the actual counts remains
open. [Replay](proth_cm58wrapcounts.py)

## Which labels and counts

For \(M=332192807,\ s_i=3073+6i,\ n_i=1+29s_i^2 2^M\), take the
12,819,098 unresolved indices of the quadratic list. Let
\(Q=1482863\), a prime congruent to 3 modulo 4 with \((-58/Q)=-1\).
Use the tag \(\min(s_i\bmod Q,-s_i\bmod Q)\). Keep up to the first
ten survivors by index per tag. Set \(A\) equal to the product of
these selected inputs. The verified projection is \(A=905753\bmod Q\),
obtained by multiplying one power per group. Its invertibility also
follows from the nonsquare condition.

Put \(t=83073796,\ K=2^t\) and \(d(x)=\gcd(A,1+x^K)\).
The two desired counts are
\[
 C_1=\#\{0\le x<A:d(x)\equiv2\bmod3\},\quad
 C_2=\#\{0\le x<A:d(x)>1,\ d(x)\equiv1\bmod3\}.
\]
Store \(C_1\bmod Q\) and \(C_2\bmod Q\), or pack as two base-\(Q\)
digits. The replay supports these two integer residues as optional
positional arguments, in that order.

For an odd prime \(p\mid d(x)\), the order of \(x\bmod p\)
is exactly \(2^{t+1}\). The [descent bound](suffix.md) for 63-bit
multipliers at this \(M\) excludes any such proper divisor.
The exceptional cube is impossible because \(M=2\bmod3\).
Every prime label is private to its own index and occurs only
once in \(A\), since a common prime would divide a difference
of distinct multipliers smaller than \(2^{63}\).
Thus only prime labels can divide \(d(x)\), even if composite
inputs share factors with one another. Every prime label
\(p\) has \(K\) roots of \(x^K=-1\bmod p\) and is 2 modulo 3.

## Recovering the two residues

Each prime label is included independently under uniform \(x\bmod A\)
by CRT. At most two prime labels are assumed in the decoder guarantee.
Normalize \(a=C_1/A,\ b=C_2/A\bmod Q\). On a single prime \(p\)
we have \(a=K/p,\ b=0\). On a pair \(p_1,p_2\), put
\(y_i=K/p_i\bmod Q\). Then
\[
 b=y_1y_2,\qquad a=y_1+y_2-2b.
\]
Both \(y_i\) are nonzero. A zero pair of counts signifies no hits
under the stated promise. A nonzero \(b\) gives the roots of
\(Y^2-(a+2b)Y+b\), including multiplicity. For either root compute
\[
 s_i^2=(K/y_i-1)(29\cdot2^M)^{-1}\bmod Q.
\]
Taking a square root recovers the tag. Try one returned tag's first
ten live members by base-three Proth testing. If there are more than
two primes the counts can alias. Every proposed answer still needs a
full proof and independent verification.

## Checks and cost

The original group sizes ranged from 3 through 35, with 8,141 below
ten. Three calculations by residue class, by individual folded sign
and by direct squared residue agreed. An independent scalar modular
product by squared-residue counts reproduced the projection 905753.
The digest of the uncapped counts in tag order as 16-bit
little-endian values is
~~~text
7e75d4ee7685a08f7c921db8ef026615375668561001ed8eb42d546b81d04a2c
~~~

For \(L=7401259,\ p=\lambda/12819098\), the probability of one
or two is \(Lp(1+(L-3)p/2)(1-p)^{L-2}\). Differentiation gives
positive sign when \((1-p)^2>\binom{L-1}2p^2\), which holds
through \(\lambda=2.2\). Arb intervals and separate rational
Taylor lower bounds agreed.

| Mean | One | Two | Sum |
|---:|---:|---:|---:|
| 1.5 | 0.364269 | 0.157736 | 0.522005 |
| 1.78825 | 0.367690 | 0.189814 | 0.557504 |
| 2.2 | 0.356641 | 0.226502 | 0.583144 |

For four toy moduli the replay actually enumerated all 108,618
inputs. At \(257\cdot353\) and \(K=16\) the two counts were
9,248 and 256, recovering 257 and 353. On four reduced quadratic
intervals at exponents 127, 311 and 679 it constructed a CRT
witness for each nonempty support and counted multiplicities
from independently verified prime labels. The target-size tests
used 4,102 **planted** cases, including 412 repeated tags.
The first pilot had an indexing error while creating repeated-tag
test inputs. The corrected run tested all 4,102 cases.

At 2,300,000 T4 seconds per trial, ten tests plus one verification
and 1,000 seconds of setup leave 6,235,000 seconds for selection.
Even if two primes are present, one uniform sample at this \(t\)
has probability below \(2K/2^{M+28}=2^{-249119038}\) of a nonunit
event. The [common exponent](proth_cm58wraplcm.md) instead forces
an event for every prime in another selected subset, at the cost
of a large modular powering.

The last replay used 3.413 internal CPU seconds, 4.85 elapsed and
266,878,976 peak resident bytes. Independent checks and pilots were
additional. All used low-priority CPU execution with zero GPU time.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcounts.py
~~~

