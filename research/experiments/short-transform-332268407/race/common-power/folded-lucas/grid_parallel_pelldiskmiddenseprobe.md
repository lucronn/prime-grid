# One weighted read to propose one dense label

The [dense grid](grid_parallel_pelldiskmiddense.md) allows two single
weighted reads. Each returns at most one candidate for the
[Proth proof](grid_parallel_pelldiskmiddenseproof.md).

| Weight | Source positions | Conditional lower estimate | Count assumptions |
|---|---:|---:|---|
| Six random buckets, 162 bits | 134,217,728 | 50.0174% | Existing aggregate model |
| Four residue classes, 104 bits | 83,886,080 | 50.4503% | Local moments conditional on reaching a class |

The second design reduced a complete representation sweep plus readout
by **2.17×** at \(q=4\). At the 100-million-digit exponent the source
cost remains prohibitive. The probabilities assume exact answers and
unverified count models. The reductions below have no measured effect
on the time for proving the selected number.

[Replay](grid_parallel_pelldiskmiddenseprobe.py) ·
[Packed reductions](grid_parallel_pelldiskmiddenseprobe.cpp) ·
[Public mask and aggregate model](grid_parallel_pelldiskmiddensereuse.md#conditional-probability-after-reuse)

## One weighted extraction

Use the same binary product F, \(b=(2^q-16)/120,\ D=2^{q-2}\) and
\(m_j=[z^{b+Dj}]F\). For an L-position weight vector \(w(j)\), form
its polynomial in reverse order. Over the binary field the answer is
\[
 K(X)=\sum_{j<L}w(j)X^{L-1-j},\qquad
 \bigoplus_{j<L}m_j w(j)=[z^{b+D(L-1)}]F(z)K(z^D).
\]
Coefficients of K are packed binary vectors. A representation sweep
can XOR the corresponding weight into an accumulator at every hit.
The replay uses the existing packed mark mask instead, so the exact
same data can be checked independently. All weights are set before
the read. The subsequent decisions use only the readout and public data.

## Six buckets on the entire public mask

Give each of the \(C=15\,202\,085\) eligible positions a distinct
24-bit rank from zero in label order. Draw an independent uniform
ticket \(4g+c\) from 0 to 23 for each rank. Place the following
27-bit word in bucket g, with zeros in all other buckets.
\[
                  2^{26}+2^{24}c+\text{rank}
\]
Ineligible positions have zero weight. For buckets 0 through 5
ignore words with top bit zero. For each other word, interpret the
low 24 bits as a rank and the next two as its check value. Accept
the first valid rank whose ticket matches both the bucket and the
check value. Recover its label by selecting the corresponding set
bit in the public mask. With a packed mark mask, ticket reads are
needed only for eligible marks and at most six proposed ranks.

Fix any set of t marked eligible positions. Let \(A(g,t)\) denote
the probability that the first odd bucket among g uniform buckets
contains exactly one mark. Set \(A(0,t)=A(g,0)=0\). Conditioning
on the first bucket size gives
\[
 g^t A(g,t)=
 \sum_{k=0}^t {t\choose k}(g-1)^{t-k}
 \left([k=1]+[k\text{ even}]A(g-1,t-k)\right).
\]
A singleton always passes. For \(t=4\), a triple before a singleton
has probability \(4{6\choose2}/6^4\). The XOR of three distinct
ranks cannot equal any of those three. It may be out of range or
equal to the singleton in another bucket, both of which force
rejection. Otherwise the unmarked rank has an independent ticket,
so the triple is rejected with probability at least \(23/24\).

Use \(L_t=A(6,t)\), adding \(4{6\choose2}23/(6^4\cdot24)\) at
\(t=4\) only. For \(t=1,\ldots,6\), these lower bounds are
\[
             1,\quad 5/6,\quad 35/36,\quad 2395/2592,\quad
             3535/3888,\quad 715/864 .
\]
If x marks are primes and f are composites, the success probability
is at least \(xL_t/t\) for \(t=x+f>0\), by exchangeability of the
singleton identity and the uniform rejection bound above. A triple
can still pass with a false label. The replay checks that case too.

Use the [aggregate assumptions](grid_parallel_pelldiskmiddensereuse.md#conditional-probability-after-reuse)
with \(\ell=110/10^9,\ h=180/10^9,\ \delta=7644/10^{13}\).
For random counts X and F of primes and marked composites on the
eligible positions assume
\[
 C\ell\le\mu=E[X]\le Ch,\qquad
 E[X(X-1)]\le1.30\mu^2,\qquad E[F]\le C\delta.
\]
The ticket randomness is independent of these counts and positions.
No allowance for other marks enters the weighted answer. Set
\[
 r=1.30C(\ell+h),\qquad B=L_4/[4(r-3)],\qquad A=rB .
\]
The replay checks with rational arithmetic that
\(Ax-Bx(x-1)-3Bf\le xL_{x+f}/(x+f)\) for \(1\le x\le6,\ 0\le f\le3\).
Elsewhere the polynomial is nonpositive since \(A<6B\), the
quadratic is at most one on the integers, and \(12B>1\).
The expected credit is at least
\[
       A\mu-1.30B\mu^2-3BC\delta\ \ge\ 0.5001743956 .
\]
Concavity and the choice of r make both endpoints equal. The
full-grid weighting needs access to the public mask and tickets at
arbitrary eligible ranks. Its reduced readout cost gives no shortcut
to producing the full underlying mask.

## Four classes on a shorter prefix

Use \(L=5\cdot2^{24}\) and write \(j=4t+g\). The entire weight is
zero except for the 26-bit word \(2^{25}+t\) in class g. This direct
weight applies to all labels in the prefix, including screened ones.
For classes 0 through 3 in order, skip a word with top bit zero.
Decode the other words at \(j=4t+g\) using the low 25 bits as t.
Take the first result in range and eligible.

A short polynomial formula avoids a table of input weights. In each
class t runs through \(B+P\) entries with \(B=2^{24},\ P=2^{22}\).
For any power of two S define
\[
 H_{S,25}(X)=(1+X)^{S-1},\qquad
 H_{S,i}(X)=[2^i<S]\,(1+X)^{S-1-2^i}\quad(0\le i<25),
\]
where an absent term is zero. The powers through \(S-1\) all
occur in \(H_{S,25}\). For \(2^i<S\), omitting \(1+X^{2^i}\)
keeps exactly exponents with bit i clear, corresponding to bit i
set in the reversed index \(S-1-t\). The weight polynomial for
bit i of class g is
\[
 K_{g,i}(X)=X^{3-g}\left(
 X^{4P}H_{B,i}(X^4)+H_{P,i}(X^4)+[i=24]H_{P,25}(X^4)\right).
\]
The final term supplies the high bit on the last P entries.
The replay used \(B=64,\ P=16\) with the high bit shifted to 6.
All 104 bits agreed with the direct XOR of the full series products
at \(q=4,8,12\), with 120, 106 and 85 marks respectively.

### Conditional count bound

In a class write X for primes, F for marked composites on eligible
labels and G for other marks. Let \(Y=X+F+G\). Let C and E be
the eligible and possible extra counts in that class. **Conditional
on reaching the class without an earlier proposal**, assume
\[
 \ell C\le\mu=E[X]\le hC,\qquad
 E[F]\le f_*=\delta C,\qquad E[G]\le g_*=(h+\delta)E,\qquad
 E[X(Y-1)]\le1.30\mu(\mu+f_*+g_*).
\]
These local bounds strengthen the modeling requirements. Under an
independent rare-event model on disjoint positions, the cross moment
would be at most \(\mu(\mu+f_*+g_*)\). The factor 1.30 allows a
larger cross moment. The existing aggregate assumptions alone do
not establish any such conditional estimates.

Suppose V is a lower bound for later success given no proposal in
this class, with \(0\le V\le1/2\). Credit an immediate correct
proposal with one, a wrong proposal with zero and continuation with V.
A pointwise lower bound on this credit is
\[
 V+(1-V)x(2-y)-V(f+g/3).
\]
For \(x>0,\ y=1\) the single prime is selected. With \(y=2\) the
top bit is zero. For \(x>0,\ y\ge3\) the bound is at most \(2V-1\).
If \(x=0\), a wrong proposal requires at least one eligible composite
mark or at least three extra marks. A lone extra fails the public mask.

Taking expectations yields the backward update
\[
 s=\min_{\mu\in\{\ell C,hC\}}\mu(1-1.30(\mu+f_*+g_*)),\qquad
 V_{\rm new}=V+(1-V)s-V(f_*+g_*/3).
\]
The minimum occurs at an endpoint by concavity. Begin at zero after
the final class. The table uses the actual public mask at the prize
exponent. The final column rounds down.

| Class processed backward | Eligible | Possible extras | New bound |
|---:|---:|---:|---:|
| 3 | 2,373,979 | 126,315 | 16.4119% |
| 2 | 2,376,116 | 126,700 | 29.9789% |
| 1 | 2,374,512 | 126,638 | 41.1873% |
| 0 | 2,374,339 | 126,602 | 50.4503% |

## Reduced measurement

One low-priority CPU thread ran the [existing full-width sweep](grid_parallel_pelldiskmiddense.cpp)
and [independent sieve and division](grid_parallel_pelldiskmiddensecontrol.cpp)
at \(q=4\). The masks agreed, including a separate sweep of the
shorter prefix. The full-size prize mask was used as a fixed public
input in the ticket timing. The small exponent produces millions
of marks, so this experiment checks arithmetic and costs. The
probabilities above concern the unknown marks at the prize exponent.

| Calculation | CPU seconds |
|---|---:|
| Full sweep, 14,655 roots and 108,871,478 pairs | 0.178376 |
| Full independent sieve | 0.176427 |
| Full 216-bit forward division | 0.056986 |
| Generate one seeded ticket per eligible position | 0.034695 |
| Six-bucket reduction | 0.012787 |
| Prefix sweep, 11,585 roots and 68,044,637 pairs | 0.093496 |
| Four-class reduction | 0.014783 |

The full sweep plus division took 0.235362 CPU seconds. The same
sweep plus tickets and reduction took 0.225858. Prefix sweep plus
reduction took 0.108279. These timings exclude compilation, I/O,
rebuilding the common mask, verification and a proof. A separate
NumPy implementation reproduced every weighted word. Synthetic marks
at 10 and 24 selected 24 in both designs.

At prize depth, cutting the width to \(5/8\) multiplies the
representation sweep's y radius by approximately \(\sqrt{5/8}\).
Its dependence on \(2^{q/2}\) remains exponential.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseprobe.py
~~~
