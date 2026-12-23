# What a full orbit of 19,131,876 positions can reject

On the [Eisenstein grid](grid_order_new.md) a single power difference
tests all positions of a shifted orbit at once. The best of 5,100,019
shifts caught **557** of the 340,166 additional composites found by
screening from 38 to 40 bits. Fixed before the next four bits, that
shift caught **19** more. This leaves **6,628,707 unresolved**.
Two independent implementations agreed on every remaining position.

[Replay](grid_order_new_orbit.py) · [Scoring loop](grid_order_new_orbit.cpp) ·
[Base sieve](grid_order_new.cpp) · [Complete character criterion](grid_order_new_seed.md)

## One calculation for a shifted orbit

Write \(M=3^{13}, L=12M, d=4M, r=uv, N=r^{4M}-r^{2M}+1\).
Modulo each prime divisor q of N, r has exact order L. Put
\(H=\{r^j:0\le j<L\}\). All differences of distinct elements of H
are units. Thus \(X^L-1=\prod_{x\in H}(X-x)\) modulo N, by successive
division by monic linear factors. For any unit \(c=a/b\), cubing H
gives each power of \(r^3\) three times, with \(L/3\) even. Hence
\[
             \prod_{x\in H}(1+(cx)^3)=(1-c^L)^3\pmod N.
\]
If the terms are units, the sum of their Jacobi symbols modulo four
is \(L-1+(\frac{1-c^L}{N})\), since each negative term changes the
sum by two. This gives a partial sum, while the exact test requires
the complete sum over all residues.

Take \(1\le b<a\le4096\) with \(\gcd(a,b)=1\). Since
\(0<a^L-b^L<2^{229582512}<N\), a nonunit term proves N composite.
At any q in the trial range, this happens exactly when
\(a^L=b^L\bmod q\). Thus all 19,131,876 positions for a single shift
can be checked simultaneously. At a given q, group the 4,096 powers
by equality and add the number of grid matches at q to the score of
each matching pair. No full-size power is required for the trial range.

## What transferred to new data

Freeze the 6,968,892 survivors at 38 bits. The next 4,715 eligible
primes gave 348,699 incidences on 340,166 different survivors, leaving
6,628,726. Of the 5,100,019 reduced fractions, 712,123 scored above zero.
The sum of scores was 66,234,037. Each score bounds the number of
distinct eliminations from above, since the same label can recur.
The unique leader **2244/713** scored 557 with no repeats, and every
other score was at most 511. A separate search sorted the powers and
recomputed the grid hits using \(r^{6M}=-1,\ r^{2M}\ne-1\) at q.

| Range | Eligible prime q matching 2244/713 | New positions at q |
|---|---:|---:|
| 38 to 40 bits | 283,247,424,181 | 158 |
| | 315,312,448,357 | 156 |
| | 318,297,021,013 | 151 |
| | 488,819,431,801 | 92 |
| 40 to 44 bits | 3,005,770,774,609 | 12 |
| | 3,141,511,434,829 | 7 |

In the second interval just two of 86,961 eligible primes passed the
shift comparison. Checking those two against the 40-bit survivors
eliminated 0.000287% of them. An example for the first is at zero-based
row 913, column 1,291. The second hits row 194, column 1,716. The
38-to-40-bit screen already accounts for the earlier 557. The 19
additional exclusions are the only 40-to-44-bit results credited here.
The row-major survivor bytes, one for unresolved and zero for excluded,
have SHA-256 digests

| Cutoff | Digest |
|---|---|
| 40 bits | 912cd9e796a609f871e43eefa8e4006ff738e9102b228c61b172eecae76415e7 |
| With the two extra primes | 29138954f79c3516cb701609a00656a5fd7557887972a480413ff4d3c371b6a8 |

The replay used 12.1 CPU seconds on one low-priority thread, excluding
compilation. The independent run used 4.61 CPU seconds. In 261 smaller
shift tests direct multiplication agreed with the power identity. The
nonunit condition caught 38 of 67 composites there.

## Why the unshifted signs cannot rank the inputs

For any odd \(r>10\) prime to three and \(M=3^a\), set
\(\delta=(2\mid r)\). For \(\chi(j)=(1-r^j\mid N)\), the entire table is
\[
 \chi(j)=
 \begin{cases}
  0 & L\mid j,\\
  \delta & j=3M,9M\bmod L,\\
  1 & \text{otherwise}.
 \end{cases}
\]
All pairwise difference symbols follow since \((r\mid N)=1\) by
reciprocity and \(N=1\bmod r\). Here and below the vertical bar in
a symbol denotes the Jacobi symbol.

For odd j and even \(k\ge0\), put \(D_j=(r^j-1)/2^{v_2(r-1)}\)
and \(Q_k=(r^k+1)/2\). With \(g=\gcd(j,k)\),
\[
             (D_j\mid Q_k)=\delta^{(j/g-1)/2}.
\]
Induct on \(j+k\), starting at \(k=0\). For \(k>j\) reduce k to the
even \(k'<j\) congruent to \(\pm k\bmod j\). Reciprocity applies
without a sign because \(Q_k=1\bmod4\). The inverse choice costs
nothing since r has odd order modulo \(D_j\). For \(j>k>0\), reduce
j to odd \(j'<k\) congruent to \(\pm j\bmod 2k\). A minus sign costs
\((-r^{-j'}\mid Q_k)=\delta\), since \((r\mid Q_k)=(2\mid r)\).
It also reverses the odd residue \(j/g\bmod4\), as \(4\mid2k/g\).
Both reductions preserve the gcd.

For odd j multiply the identities at \(k=6M,2M\) using
\(Q_{6M}=NQ_{2M}\) and \(N=1\bmod8\). The two gcds differ by a
factor three precisely when \(3M\mid j\). This proves the odd case.
For odd i, \(\chi(2i)=\chi(i)\chi(i+6M)=1\). Thus for a multiple j
of four, \(\chi(2j)=\chi(j)\). The integer 2 generates the units modulo powers
of three by \(v_3(4^{3^h}-1)=h+1\), so it suffices to check \(j=4t\)
for \(t\mid M\). On the odd part of \(r^{2t}-1\), N is one. On
\(Q_{2t}\), N is three. Reciprocity gives \(\chi(4t)=(3\mid Q_{2t})=1\)
because \(Q_{2t}=1\bmod12\).

### Closing the orbit under the three involutions

For \(x=r^j\), the symbol of \(x^3+1\) is zero three times, equals
\(\delta\) on six exponents \(j=M\bmod2M\), and equals one elsewhere.
Each of the \(L-3\) remaining x belongs to a distinct four-element
orbit under the [three translations](grid_order_new_seed.md#why-the-four-point-orbits-give-the-test).
Indeed, if \(T_e(x)=y\) on H then \(\alpha=x/e,\ \beta=y/e\) satisfy
\(\alpha\beta-\alpha-\beta-2=0\) modulo N. Lift both to powers of a
primitive L-th root \(\zeta\), reducing by \(\zeta\mapsto r\).
The left side has absolute norm at most \(5^d<N\), and vanishing
modulo the ideal \((r-\zeta)\) of norm N forces exact vanishing.
Complex conjugation and multiplication by \(\alpha\beta\) then give
\(\alpha\beta=1,\ \alpha+\beta=-1\), the excluded branch points.
This also rules out fixed points within the sampled set.

Add the six fixed positions supplied by \(t=\pm(z+z^{-1}), z=r^M\).
Their symbols are one, since \(f(e(1+t))=-3t(t+2)\),
\(z+z^{-1}=(1+z^2)/z\), and \(2\pm(z+z^{-1})=\pm(1\pm z)^2/z\).
The table supplies the signs. The resulting **76,527,498 positions**
give \(4(L-9+6\delta)+6\), always two modulo four. On 120 smaller
labels, all 14,400 difference symbols and 56,880 positions agreed.
All 104 composites and all 16 primes gave the same two-bit result.
After the 40-bit screen the two sign classes contain 3,313,553 and
3,315,173 survivors, respectively for positive and negative delta.

## Limits of early exclusion by these shifts

The following is conditional on the same uniform-residue model as
the base sieve. At each eligible \(q>2^{40}\), assume r independently
uniform on the units. Then the hit rate is \(p_q=d/(q-1)\).
The actual grid consists of fixed integers. The deterministic counts
above and the model below have different scopes.

For a fixed list of shifts let D be the product of all \(a^L-b^L\),
with \(\log_2 D\le B\). A rejection requires some \(q\mid D\) dividing N.
Even if every available comparison is free, the reciprocal of modeled
survival is bounded by
\[
  \exp\left(\frac{\sum_{q\mid D,\ q>2^{40},\ q=1\bmod L}p_q}
                   {1-d/(2^{40}-1)}\right)
\]
by \(-\log(1-p)\le p/(1-p)\). This bounds the reduction in expected
candidate count. It also covers adaptive choices from the fixed list,
since its union covers every such choice.

Up to \(U=2^{44}\) the winning shift gives mass below 0.000004152.
For all other lists charge every eligible prime in that interval,
giving less than 0.095106. For \(X=2^k>U\), partial summation using
Brun–Titchmarsh, \(\pi(t;L,1)\le2t/(d\log(t/L))\), gives
\[
 \sum_{U<q\le X,\ q=1\bmod L}p_q
 \le \frac{2U}{U-1}
 \left(\frac1{\log(X/L)}+\log\frac{\log(X/L)}{\log(U/L)}\right).
\]
Above X at most \(B/k\) distinct primes divide D, costing at most
\(dB/(k(X-1))\). The replay rounds the initial sum up and uses interval
arithmetic for the rest.

| Shift list | B | k | Modeled multiplier ceiling |
|---|---:|---:|---:|
| 2244/713 | \(12L\) | 48 | 1.818× |
| All 5,100,019 tested shifts | \(12L\cdot5100019\) | 71 | 6.829× |
| All positive reduced shifts with \(b<a\le2^{17}\) | \(17L\cdot2^{33}\) | 82 | 10.298× |

The last row still has \(a^L<N\). These ceilings allow free screening
against all eligible primes, including those beyond the experiment.
They leave the complete character sum and other uses of its signs open.

## Extending to sums of signed powers

Consider any sum of at most h signed powers of r, allowing repeated
terms and arbitrary exponents. Exclude identities in \(\mathbf Z[\zeta]\).
For \(h<r-1\) its nonzero absolute norm is at most \(h^d<N\). A
nonunit at N therefore certifies compositeness. Every prime caught
divides that norm. Normalize the first term to one, absorbing minus
signs by shifting exponents by \(L/2\). At most
\(\binom{L+h-1}{h-1}\) multisets remain. Thus the previous bound
applies with \(B=d\lceil\log_2 h\rceil\binom{L+h-1}{h-1}\).

There is also an exact coverage guarantee. In the power basis of
degree d, the number of integer vectors of absolute coefficient sum
at most \(s=\lfloor h/2\rfloor\) is
\[
               V=\sum_{j=0}^s2^j\binom dj\binom sj .
\]
Choose the occupied places, signs and positive magnitudes. If
\(q\mid N\) and \(q<V\), two vectors have equal values modulo q.
Their difference gives a nonzero form of weight at most h since the
basis is independent. This proves existence only. Exhausting the
vectors would already take 81,339,719,261,113 entries at \(h=4\).
In 54 reduced examples, the guaranteed range caught 27 composites
and all five primes remained.

| h | Guaranteed bits, \(\lfloor\log_2 V\rfloor\) | k | Modeled multiplier ceiling |
|---:|---:|---:|---:|
| 4 | 46 | 114 | 24.30× |
| 8 | 89 | 202 | 91.64× |
| 16 | 173 | 368 | 337.23× |
| 32 | 333 | 683 | 1,227.67× |
| 43 | 430 | 892 | 2,126.1× |

The last row still falls below the roughly 2,213-fold reduction
required by the optimistic full-chain write budget at 40 bits.
The comparison assumes the same density model and unchanged cost
per full test. A larger ceiling alone would give no algorithm.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_orbit.py
~~~
