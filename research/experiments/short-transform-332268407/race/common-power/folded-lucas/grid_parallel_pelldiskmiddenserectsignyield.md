# Does the shared multiplication grid change the odds?

The [new grid](grid_parallel_pelldiskmiddenserectsign.md) has 4,734,622
survivors. Keeping their assumed individual rates, a model sharing
all multiplicative relations between grid addresses gives the same
**3,256,872 tests for 50%**. Its chance of at least one success
differs from independent predictions by less than \(2\cdot10^{-9}\)
for any fixed selection. The much larger uncertainty is the assumed
prime rate and residual independence after the local calculations.

In this model a predictor can see the full two- and three-primary
components at arbitrarily many unseen trial primes, all at once.
With probability above 99.9779% **every** candidate's conditional
rate is below 1.15 times its starting rate. Even giving the predictor
these observations free leaves at least **2,021,351 tests** for an
unconditional 50% chance by a union bound. The bounds describe the
random model. Actual prime occurrences at prize size remain unknown.

On 169 fresh smaller grids, selecting the best tenth by such a
predictor found 27 primes against a baseline of 21.48. The score
predicted 24.18. The difference from the baseline is about 1.2
independent standard deviations. [Replay](grid_parallel_pelldiskmiddenserectsignyield.py)

## Shared factors and independent residual choices

Use the original notation \(X=A^D v^M,\ v=sq,\ N=X^2-X+1\).
At any eligible unseen prime \(p=Mk+1>2^{40}\), put
\(K=\lfloor(2^{40}-1)/M\rfloor=654620\), so \(k>K\). The number
\(h\le2\) of primitive sixth roots in the coset \(A^D H\), where
\(H=(\mathbf F_p^\times)^M\) has order k, follows from the
[coefficient conditions](grid_parallel_pelldiskmiddenserectdesign.md#a-grid-of-pairs-of-primes).
All inputs are units at p.

For each prime factor of any address v independently assign a
uniform unit modulo p and evaluate every product v with those same
assignments. This randomizes \(v^M\) multiplicatively in H and keeps
repeated factors and exact products shared. A stays fixed. Equivalently,
the unused coefficient factor 61487 can absorb the changes to two
and 21523 in A since it occurs once and in no address.
The model treats residues as random even when reciprocity would fix
some of their characters for the actual numerical primes p.

Use independent assignments at each p in any fixed finite collection.
The probability of a local strike is \(a_p=h/k\) for each address
since the row prime q appears once and exceeds every column s.
Write \(S=\prod_p(1-a_p)\). Assume S is at least the largest assigned
rate \(r_i\). Give each label surviving the local trials an independent
chance \(r_i/S\) of success. This sets the marginal rate exactly at
the [starting estimate](grid_parallel_pelldiskmiddenserectsign.md#modeled-cost)
\[
 r_i=\frac{C}{\log A+6\log v_i},\qquad
 C=\frac{e^\gamma\,40\log2}{2D}.
\]
The assumption about the last independent choices matters. More general
couplings with given marginals can behave very differently, as in the
[earlier example](grid_parallel_sqdepend.md#what-the-model-assumes).

## Revealing all powers of two and three in the local groups

Let \(d=2^{\nu_2(k)}3^{\nu_3(k)}\), \(j=k/d\). At every p reveal
the jth powers of all the factor assignments in H. This determines
the full components of orders dividing d. For a fixed address there
remain j equally likely possibilities for its H value, since the
row assignment alone varies uniformly within the remaining subgroup.
The number of compatible primitive sixth roots is either zero or one,
as \(j\) is coprime to six. Thus the new strike chance \(a'_p\)
is \(1/j\) when \(X^j\) is a primitive sixth root and zero otherwise.
This includes \(j=1\), where the reveal gives the strike itself.

The rate multiplier for an address is
\[
 L=\prod_p\frac{1-a'_p}{1-a_p}.
\]
Use \(\log L\le\sum_p Z_p\) for \(Z_p=(a_p-a'_p)/(1-a_p)\), with a
zero multiplier automatically harmless for the upper bound. The terms
are independent and centered. Each is bounded above by \(2/(K-1)\).
Since \(0\le a'_p\le d\,a_p\) and its mean is \(a_p\), the total
variance is at most
\[
 V=4\left(\frac{K+1}{K-1}\right)^2
      \sum_{k>K}\frac{d(k)-1}{k^2}.
\]
This grants all integer k, including those with composite \(Mk+1\).
Expand \(d(k)-1=\sum_{1<t\mid d(k)}\varphi(t)\). For each
\(t=2^u3^w>1\), the inner reciprocal-square sum over \(k=tm>K\)
is at most \(t^{-2}/\lfloor K/t\rfloor\) for \(t\le K\), and
\(5/(3t^2)\) otherwise. The replay sums the latter range geometrically
using \(\varphi(t)/t=\prod_{\ell\mid t}(1-1/\ell)\) over prime divisors.
It gives \(V<0.000410405\).

One-sided Bernstein and a union bound over all \(n=4,734,622\)
addresses, with \(x=\log(1.15)\), give
\[
 \Pr(\max_i L_i\ge1.15)
 \le n\exp\left(-\frac{x^2}{2(V+2x/(3(K-1)))}\right)
 <0.000221.
\]
The maximum initial rate is below \(r_*=2.15\cdot10^{-7}\).
After seeing the observations, fix a search budget m. Even with
adaptive prime or composite outcomes, until success the addresses
tested follow the all-failures path. The unconditional chance is at
most \(0.000221+1.15mr_*\), below one half for \(m\le2021350\).
Tests revealing further arithmetic information lie outside this
argument.

## Why the initial median is stable inside the model

At a fixed p, condition on the column assignments. Distinct rows
have independent uniform shifts from their q factors. For two columns
in the same row, their ratio is uniform on the \(e\)th powers in H,
where e is the greatest common divisor of the prime exponents in
the reduced rational ratio of their s values. This ratio assignment
is independent of the first shifted value by the uniform row shift.
For distinct columns \(e\le4\). Otherwise, writing the larger ratio
as \((a/b)^e\) in lowest terms would give either a ratio of at least
\((7/6)^5>2\) for \(b\le6\), or \(a^e\ge8^5>11999\).

Consequently any pair has joint strike chance at most \(4a_p^2\).
Those in different rows or with \(e=1\) are independent. For a
fixed column at most 40 other columns can give \(e>1\). Indeed they
share a squarefree or cube-free part. For a given part c, the square
multipliers have an interval of length at most
\(\sqrt{12000}-\sqrt{6000}<33\), and the cube multipliers a length
below five. Fourth powers are already counted.

Consider l distinct labels, \(2\le l\le16\), \(B=\binom l2\).
Unless some same-row pair has \(e>1\), or at least two different
pairs coincide in row, all l values are jointly independent. In the
single repeated row the pair is independent unconditionally, and
all other rows are independent uniforms even conditional on that
pair and the column assignments. The exceptional ordered tuples
number at most
\[
 n^l\left(B\frac{40}{n}+\binom B2\left(\frac{5977}{n}\right)^2\right).
\]
The second term holds even for two pairs sharing a point, since
each row constraint limits one further index to 5,977 choices.

For any such tuple the chance of avoiding p is between \(1-la_p\)
and \(1-la_p+4Ba_p^2\) by Bonferroni. The independent value lies in
that interval too. The local survival ratio differs from one by at
most \(4Ba_p^2/(1-la_p)\). Summing this bound over p gives at most
\(BJ\) for \(J=16(K+1)/(K(K+1-32))\) by integral comparison.
The joint success ratio thus differs from one by at most
\(BJ\exp(BJ)<0.000025B\), since the remaining independent choices
cancel out.

Multiply the exceptional count by \(r_*^l\,0.000025B/l!\) and
sum through 16. Alternating Bonferroni bounds of orders 15 and 16
leave at most another \((nr_*)^{16}/16!\) from the independent side.
The total is below \(1.616\cdot10^{-9}\), uniformly for every
subset of the grid.

For a separate numerical check, the replay reads the saved mask and
finds 3,256,871 products below 234,948,931, with exactly one equal to
it. Group the lower products into bins of width 50,000. Evaluate
\(f(v)=-\log(1-r(v))\) at each bin mean with interval arithmetic.
Writing \(z=\log A+6\log v\) gives
\[
 0<f''(v)=\frac{6C}{v^2 z(z-C)}
      \left(1+\frac6z+\frac6{z-C}\right)<10^{-8}/v^2.
\]
The first-order terms cancel within each bin. Taylor's bound on the
total missing hazard is below \(3.491\cdot10^{-9}\). Including the
shared-factor error, the success probability before the pivot is
below 0.499999979 and after the pivot above 0.500000078. No other
subset of the smaller size can reach one half since the lowest v
values maximize the independent prediction and the error is uniform.

## Smaller prime counts on fresh coefficients

Use \(D=2,\ M=12,\ A=2^{164}c\) for primes \(257\le c<8192\).
Require \(A^2=-1\bmod5\) and h zero at 13. This gives 329 choices.
The first 160 were used for an exploratory comparison of coefficients.
The other 169 from 3923 to 8167 supply this test. Use \(18\le s<36\)
with \(5\nmid s\) and the nine prime rows \(36<q<72\).
The 21,294 numbers are distinct since each c exceeds every address
factor and q exceeds s. The sign test uses five since
\(X=-1\bmod5\) and \(2(8192\cdot2414^6)^2<2^{164}\).
For each prime, Python integer powering with a separate nonsquare
base also reproduced the required sign.

Screen through 512. Use the exact finite inverse Mertens product
divided by \(\log N\) for the baseline. Score survivors by L across
the 140 eligible primes between 512 and 8192 with \(1<j<k\).
This omits the direct strike cases \(j=1\) and the uninformative
cases \(j=k\). For the first fresh grid, enumeration of both primitive
sixth roots confirmed the character calculations. Break score ties by
increasing c and then v.

| Highest scores kept | Proven primes | Baseline count | Score forecast |
|---:|---:|---:|---:|
| 12,691 | 221 | 214.77 | 214.93 |
| 6,345 | 119 | 107.38 | 114.51 |
| 1,269 | 27 | 21.48 | 24.18 |

At least one prime occurred on 121 grids against 117.58 expected under
the independent baseline. The best tenth had 1.22 times the observed
overall yield. This sample is too small to resolve that difference
reliably, and the model predicts much smaller gains as the common
screen goes deeper.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignyield.py
~~~
