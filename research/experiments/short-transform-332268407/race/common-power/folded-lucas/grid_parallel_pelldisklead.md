# Extracting one coefficient and screening its predecessors

Each prize label has an explicit address in the
[binary coefficient table](grid_parallel_pelldiskmix.md). The address
depends only on a small multiplier, a power of two and a Gray code.
I computed the number of terms required one level back for all
8,334,407 trial survivors and certified **2,693,486 of the 5,056,330
extra terms as zero**. The base term remains for every candidate.
This removes 20.11% of the terms in this single transition, with
10,697,251 still requested. Computing the remaining values efficiently
is open.

[Reproducible screen](grid_parallel_pelldisklead.py) ·
[Conjugate orders](grid_parallel_pelldisklowrank.md) ·
[Conditional selection model and proof budget](grid_parallel_pelldiskfull.md)

## The actual addresses

Retain the [disk constants](grid_parallel_pelldisk.md)
\(m=332192808,\ q=330095656,\ B=2^m,\ H=2^{30}\).
For \(0\le t'<71582789\) put
\[
 \ell=1+15t',\quad C=Z+2^{m-q}\ell,\quad
 N=1+2^q C,\quad k=(N-1)/4,\quad L=2^{m+29},\quad P=L/2.
\]
Here \(0<k<P\) and \(2L\mid k^2\). Use the binary basis at
\(h=m+29=332192837\), with \(g(k)=k\mathbin{\rm XOR}(k\gg1)\)
and \(w(s)\) the number of one bits. Let the scale set S contain
every \(0\le j\le166096417\), enough to cover all norms below
\(2^{m+30}\). Write \(p(N)=[z^N]G_S(\Delta(z))\), the positive
\(x^2+8y^2\) parity. The [earlier high-scale cutoff](grid_parallel_pelldiskprune.md)
applies at the original N. Keeping the larger set here covers
the additional norms that appear in the inverse transformation.

Denote the polynomial of mask s at level h by \(C^{(h)}_s(t)\).
Since \(k(k+1)/2\bmod L=k/2\le\min(k,L-1-k)\), the
[coefficient isolation formula](grid_parallel_pelldisklowrank.md#isolating-a-coefficient)
gives
\[
 \boxed{\quad p(N)=[t^{(A-w(g(k)))/2}]C^{(h)}_{g(k)}(t),\qquad
 A=k-k^2/L=2^{327998471} C(2^{2097183}-C).\quad}                 \tag{1}
\]
The quotient term in the exponent follows from the exact divisibility
by \(2L\). The row and power both have compact descriptions. Only
one coefficient is needed per label, without evaluating the final
substitution. For the ordinary reading at depth 166,096,417, the
[full-table rank bound](grid_parallel_pelldisklowrank.md) already
rules out storing a rank decomposition.

## One step back

For an input row \(g(i)\) at level \(h-1\) and output row \(g(k)\),
the [butterfly](grid_parallel_pelldiskmix.md#half-powers-and-gray-indices)
permits the input exactly when
\[
       U_{ki}=[\,g(k)_a=g(i)_a\text{ at every zero bit a of }i\,]=1.
\]
This implies \(i\ge k\), by considering the highest differing bit.
The required input weight \(2a+w(g(i))\), for polynomial index a,
is \(2A-i\). At \(i=k+d\), the strict order bound at the parent
level requires
\[
 b_d=P(2A-i)-i(P-1-i)=k-d(L-1-2k-d)>0.                         \tag{2}
\]
Call the corresponding input bit \(X_i\), using zero if (2) fails.
For \(k\le i<P\) the values \(b_d\) decrease strictly. Also
\(b_d\le k-d(P-k)\). Since \(\ell\le H-3\) and
\(\alpha=Z/2^{m-q}<1\), one has \(k/(P-k)<2^{29}\).
Only \(d<2^{29}\) matters. The low \(q-2\) bits of k vanish, so
\(U_{k,k+d}=1\) precisely if d consists entirely of low ones,
including zero. Indeed every transition from a higher one to a
lower zero in d puts a one in \(g(k+d)\) at a forbidden position.

For \(c=2d+1\), positivity in (2) is equivalent to
\[
 c\ell\ge 2Hd.
\]
To see this, multiply (2) by \(4/B\). The extra fraction
\(c\alpha+4d(d+1)/B\) lies strictly between zero and one by the
1,479,417-bit bound on Z. Thus the largest d is
\(D=\lfloor\ell/(2(H-\ell))\rfloor\), and
\[
                     p(N)=X_k\ \oplus\
 \bigoplus_{v\ge1:\ 2^v-1\le D} X_{k+2^v-1}.                    \tag{3}
\]
The largest v over the full grid is 27. A term that survives the
positivity test can still have value zero.

## An explicit inverse for the whole block

For \(0\le d\le D\) define the smaller norms
\[
        n_d=1+4b_d=c(N+2d)-4Ld .
\]
In particular \(n_0=N\). The following equality holds for
\(k\le j\le k+D\):
\[
 p(n_{j-k})=\bigoplus_{i\ge j} U_{ji}X_i,\qquad
 X_i=\bigoplus_{\substack{j\ge i\\g(j)\ {\rm AND}\ i=g(i)\ {\rm AND}\ i}}
                         p(n_{j-k}).                           \tag{4}
\]
Both sums stop at \(k+D\).

For the first equality, use the parent field of size parameter P
and the conjugate indexed by j. We have \(0<b_{j-k}<P\) and
\(b_{j-k}-j(j+1)=-k^2-(j-k)L\) divisible by \(2P\).
Thus the leading possible numerator exponent is \(n_{j-k}\).
The weighted order to test is \(b_{j-k}/(2P)<1/2\).
The [order bounds](grid_parallel_pelldisklowrank.md#isolating-a-coefficient)
exclude all rows \(i<j\), since \(b_{j-k}\le k\le j\).

For \(i\ge j\), write \(\lambda_i(j)\) for the conjugate order
of the basis monomial with mask \(g(i)\). Equality
\(\lambda_i(j)-\lambda_i(i)=i-j\) holds exactly when \(U_{ji}=1\).
To verify it, induct simultaneously on two equalities. The equality
with difference \(i-j\) requires agreement of the Gray words on
the zero bits of i. The equality with difference zero requires
agreement on its one bits. At the top bit, the reflection recurrence
in [the orders at zero](grid_parallel_pelldisklowrank.md#the-orders-at-zero)
keeps the lower conditions when i is in the lower half, and exchanges
them when i is in the upper half, since the smaller index then
complements the remaining bits of i. For the first equality a low i
forces a low j. For the second, a high i forces a high j. These are
exactly the two top-bit requirements, with both equalities true at
depth zero.

A strict inequality increases the order by at least one, too much
for the reading. In the equality case a monomial of weight W in
row \(g(i)\) has weighted order
\[
 (W-i)/2+i-j+j(j+1)/(2P).
\]
Equating this to \(b_{j-k}/(2P)\) gives \(W=2A-i\). Each
monomial has leading coefficient one, and all termwise weighted
orders are strictly positive, so later terms cannot enter below
\(1/2\). This proves the first equality in (4).

For the second, multiply the proposed inverse by U. At row i and
column m the intermediate Gray word must agree with \(g(i)\) at
one bits of i and with \(g(m)\) at zero bits of m. Each bit of m
absent in i is free, forcing even parity. If all bits of m occur
in i but \(i\ne m\), the highest differing bit requires conflicting
values. Only \(m=i\) gives exactly one word. This proves inversion,
also on any contiguous principal block by triangularity.

For \(i=k+2^v-1\), (4) selects \(j=k+d\) with
\[
              d\equiv 2^v-1,\ 2^v\pmod{2^{v+1}} .
\]
These groups partition the positive offsets. Each offset belongs
to the group given by the 2-adic valuation of the even member of
\(\{d,d+1\}\). The base \(X_k\) contains all offsets including
zero, so dropping it would lose the original problem.

## Full-size zero certificates

For d positive, \(n_d=c^2\bmod2^q\) and it is a nonsquare.
Indeed \(c<2^{30}\) and any positive integer square root would
have to equal c up to sign modulo \(2^{q-1}\). Its size would
force equality with c. But \(ck=dL\) is impossible by the exact
valuation \(q-2\) of k. These norms are all one modulo eight and
coprime to 15 since \(n_d=c^2-3c+4\bmod15\).

Use primes \(5<p\le65536\). If p divides \(n_d\) exactly once and
the parity is odd, the [norm count](grid_parallel_pelldisklog.md#compressing-the-marks)
requires \(pn_d\) to be a square. Hence \(p=1\bmod8\) and
\(pn_d\bmod15\in\{1,4\}\). For every p violating either condition,
the program strikes the linear progression modulo p and restores
all exceptions modulo \(p^2\). A prime dividing c cannot divide
\(n_d\), by \(n_d=c(N+2d)-4Ld\). A forward calculation checked the
lifted residues. The replay also samples up to seventeen positions
per covered group and checks the original norms modulo the small
prime squares directly.

I first screened each group on the interval where it has exactly
one offset. I then included all offsets through 64 and at least
the first in each higher group. A group is declared zero only if
the whole group lies inside the ranges tested and **every** member
has a zero certificate. The second run includes the first.

| Counts at the first reverse transition | All positions | Original trial survivors |
|---|---:|---:|
| Base terms | 71,582,789 | 8,334,407 |
| Extra terms | 43,428,940 | 5,056,330 |
| Extra terms with one offset | 12,564,835 | 1,463,348 |
| Single-offset zeros | 9,830,268 | 1,136,225 |
| Extra terms in the grouped screen | 40,282,002 | 4,690,314 |
| Grouped zeros | 23,200,378 | 2,693,486 |
| Remaining base and extra terms | 91,811,351 | 10,697,251 |

The full calculation, including regenerating the original trial
mask and checking its digest, took 12.26 CPU seconds on one
low-priority thread. These are exact omissions at the first step.
The work per remaining term can differ. This gives no estimate
of the time needed for the deeper steps.

## Reduced validation

Across levels 3 through 14 the replay checked 2,042 label readings
including 660 marks and 2,307 additional coefficient positions.
For each reading it checked (1), every equation in (4), and the
reverse transform against enumerated \(x^2+8y^2\) parities.
A separate shifted grid with \(m=32,q=21,Z=15,H=64\) supplied
eleven correction norms including one mark, checked against circle
enumeration, FLINT primality and small-prime square tests.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisklead.py
~~~
