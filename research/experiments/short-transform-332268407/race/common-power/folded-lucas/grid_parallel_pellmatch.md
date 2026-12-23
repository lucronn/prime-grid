# A single cutoff and three field sums on a shifted Proth grid

The [shifted grid](grid_parallel_pellgap.md) can keep all **7,159,297**
primary positions while simplifying the cutoff to two bit lengths. A
further interval of 113,944 trial primes then eliminated 7,937 of them.
I constructed the full constant and verified the sieve assignments in
29 CPU seconds on one low-priority thread. Its **7,151,360** remaining
positions are a separate family from the [earlier 4,788,331](grid_parallel_pellpositivesquare.md).

Three exact 30-bit sums would locate every prime when there are at
most three. On small grids, three six-bit sums located all 72 distinct
primes among 369 distinct integers. Omitting the terms where both
factors exceed one changed the result on 62 of 94 grids. At prize
size two implementations agree on the contribution from pairs with first
operand one. The other terms still require an affordable algorithm.
The explicit loop below exceeds the one-year budget.

[Assignment checks](grid_parallel_pellmatch.py) · [Full constant](grid_parallel_pellconstant.py) · [Field checks and decoder](grid_parallel_pellproject.py) · [Native evaluation](grid_parallel_pellproject.cpp)

## Keeping the primary grid while widening the gap

Write \(m=332192807,\ Q=2^m,\ T=2^{26},\ R=4T,\ P=2^{31}-1\).
Choose \(K=1+2^{180000000}z<Q\), with \(z=0\bmod 3P\).
The labels are \(N_t=K+(2+3t)Q\) for \(0\le t<T\).
Set \(h=2+3t,\ d=R-h\). To specify K use the following rules.

1. At each prime \(5\le p\le T\) require \(K=-RQ\bmod p\).
   For every signed power of two d in \([-2T,R-2]\) congruent
   to two modulo three, require \(K=-(R-d)Q\bmod s_d\).
   Use the first 28 primes above \(6T\) in increasing order of
   \(|d|\), ending at \(d=2T,\ s_d=402653729\).
2. In the interval \(3T\le h<6T,\ h=2\bmod3\), rule 1 eliminates
   every displacement except \(d=-p\) for primes \(T<p<2T\)
   congruent to one modulo three. Assign a distinct prime
   \(T<q\le3T/2\) to every such p with \(q=2p\bmod5\).
   Within a residue class pair the entries in increasing order.
   Require \(K=-(R+p)Q\bmod q\). On unused q in the interval
   require \(K=-(3T+2)Q\bmod q\).
3. For each prime \(3T/2<q\le Z=102760448\) require \(K=1\bmod q\).
   Choose the least nonnegative z satisfying all the rules.

The primes p in rule 2 specify a displacement. Only the q values
supply new moduli in that rule. In rule 1, any d having a prime factor
from 5 through T is excluded. No d is divisible by three. After
removing signed powers of two, \(|d|\le2T\) can survive only if
\(|d|\) is prime and above T. In the gap it must have negative sign.
In the target interval \(T<d<4T\) the possibilities are \(p\) and
\(2p\) with \(p>T\) prime. The [independent count](grid_parallel_pellgap.md#exact-count-and-mask)
gives 5,336,384 and 1,822,913 such positions respectively.

| p mod 5 | q mod 5 | Required | Available | Left over |
|---:|---:|---:|---:|---:|
| 1 | 2 | 455,562 | 459,909 | 4,347 |
| 2 | 4 | 455,787 | 459,884 | 4,097 |
| 3 | 1 | 455,943 | 459,986 | 4,043 |
| 4 | 3 | 455,621 | 459,818 | 4,197 |

For a paired q, the gap index \(u=(R+p-2)/3\) lies in \([T,2T)\).
Divisibility by q is equivalent to \(t=u\bmod q\). The only possible
target index is \(u-q\), which has \(d=3q-p=0\bmod5\). Rule 1 already
excluded it. The replay checked all 1,822,913 copies against the bit
mask. An unused q strikes \(t=T\bmod q\), entirely beyond the list.
The matching therefore extends the gap with zero lost positions.

For rule 3 the unique possible t comes from
\(3t=-2-2^{-m}\bmod q\). There are 7,942 incidences at 7,937
distinct eligible labels. Independent positive powering checked the
divisibility. For example \(100663439\mid K+75665999Q\), at
\(t=25221999\). The full-integer replay also checked this example.
The first and last eligible indices are 29 and 67,108,847.

## Testing the viewer pattern on the shifted grid

The [viewer](<../../../../../../Explore Prime Grid.html>)
again selected a displacement of 2,310 at width 150 on the falling
diagonal starting at displayed line 31,881. Its worker tested 9,818,625
placements. A [separate count](grid_census_diagonal.md) verified all
60,179 overlaps, including six across the central fold with different
gaps. The step \(2\cdot3\cdot5\cdot7\cdot11=2310\) preserves five
small-prime residues.

I applied the [previous rules](grid_parallel_sqeven.md#spacing-on-the-prize-candidates)
to the 7,159,297 positions before rule 3. The numeric rule requires
both \(N_t\pm2310\) to clear the primes through 2,657. For each such
prime above three, \(N_t=(2+3t-R)Q\bmod p\). The [replay](grid_parallel_sqspacing.py)
agreed on every selection using a progression sieve and direct residues.
The index rule requires both \(t\pm2310\) on the starting list. It
omits the 468 positions with an out-of-range neighbor, including one
later exclusion. I also checked the intersection of these rules.

| Rule | Picks | Later exclusions | Matched mean | Reference SD | Picks left |
|---|---:|---:|---:|---:|---:|
| Numeric | 776,251 | 844 | 860.49 | 27.68 | 775,407 |
| Index | 322,724 | 361 | 357.55 | 18.44 | 322,363 |
| Both | 33,725 | 39 | 37.36 | 6.09 | 33,686 |

The reference samples the same number of picks in each of 64 blocks
of \(2^{20}\) indices. All differences are below 0.6 reference standard
deviations. This measures survival of the last trial screen. Primality
of the survivors remains unknown. If the grid contains any primes,
even putting every one of them in the intersection could raise the
prime density for uniform draws by at most \(7151360/33686<212.30\)
times. This bound applies only to this fixed subset.

## Constructing the actual integers

The modulus W for z is the product of the odd primes through Z, P
and all 28 auxiliary primes. The bit-length sum for primes from 5
through Z is bounded above by
\(27\pi(Z)-\sum_{i=1}^{26}\pi(2^i)\). The expression also counts
one bit for two and two bits for three. Adding 35 bits for \(3P\)
and \(28\cdot29\) for the auxiliaries gives an upper bound of
151,317,290 bits, below \(m-180000000=152192807\).
All conditions are compatible by the Chinese remainder theorem.

The [full replay](grid_parallel_pellconstant.py) used the product A of
the primes from 5 through T. On A the residue of \(K+RQ\) is zero.
At every other modulus q compute the assigned residue \(b_q\)
of \(K+RQ\), then take
\[
       K+RQ=\sum_{q\mid W/A} b_q (W/q)^{-1}_{\bmod q}\,(W/q)
                      \pmod W
\]
with q ranging over the prime divisors. A tree computes \(W\bmod q^2\)
at each leaf to obtain \(W/q\bmod q\). Sum the fractions with denominator
q in balanced groups and multiply the numerator by A. For the resulting
residue \(c=K\bmod W\) take \(v=(1-c)W^{-1}\bmod 2^{180000000}\)
and \(K=c+vW\). This gives the least nonnegative z. The verification
reduces K directly on A and on all 1,953,571 remaining moduli, using
fresh forward powers of two.

The measured lengths were **148,239,116 bits for W** and **328,239,115
bits for K**. These are reproducible fingerprints.

| Value | Encoding | SHA-256 |
|---|---|---|
| K | Minimal unsigned little-endian bytes | 359c56629429b637c4b875d54a05e987d0b041804f800f3f6c31292e746d92c4 |
| Selection | 8 MiB, bit t low first | 6d93e97125606c008000a7d7a376f3e80b2bcda30f01b21d5e6dec98dc65f96d |

Each label has 100,000,000 through 100,000,008 digits, is 17 modulo
24 and has \(2^{180000000}\mid N_t-1\). Thus
\(3^{(N_t-1)/2}=-1\bmod N_t\) proves primality since the order of
three at each prime divisor must exceed \(\sqrt{N_t}\). Every prime
passes by quadratic reciprocity. A square is impossible modulo three.
An odd proper power \(u^j=N_t\) would require \(2^{180000000}\mid u-1\)
because the geometric quotient is odd, also impossible by size.

## An exact aggregate of 90 bits

Let F be the field with \(2^{30}\) elements and let \(\alpha\) be
the generator in the [replay](grid_parallel_pellproject.py).
The powers of seven modulo P up to sign and the powers of \(\alpha\)
both have period \(L=2^{30}-1\). The replay verifies the orders by
prime divisors of L. Pair corresponding terms of the two cycles,
giving a multiplicative weight \(\chi(\pm7^i)=\alpha^i\). Extend by
zero at multiples of P. Since \(31\mid m\),
\[
     N_t/3=t+1\bmod P,\qquad z_t=\chi(t+1).
\]
Division by three here and in the weights is in the residue field
modulo P. The \(z_t\) are distinct and nonzero since \(T<P/2\).

Take positive x and y with
\[
 xy=K\bmod Q,\quad x=1\bmod3,\quad y=2\bmod3,\quad
 (x,W)=(y,W)=1,\qquad
 \lfloor\log_2x\rfloor+\lfloor\log_2(y/3)\rfloor\le m+25.
\]
Every accepted product is below \(6TQ\), while every product rejected
by the length test is at least \(3TQ\). The gap excludes the entire
ambiguous interval. For each length of x there is just one upper
limit on y. In particular the test needs no 28-bit mantissa product
or per-pair lookup of t.

For \(j=1,3,5\) take the following sums in F over the accepted pairs.
\[
        S_j=\sum_{x,y}\mu^2(x)\chi(x)^j\chi(y/3)^j .
\]
At one surviving label the common product weight is \(z_t^j\).
The count of squarefree divisors congruent to one modulo three
is \(2^{\omega(N_t)-1}\), by toggling a prime divisor congruent to
two modulo three. Its parity selects precisely prime powers.
Thus only primes survive in the field sums. Positions outside the
sieve contribute nothing and are composite.

Pad up to three nonzero tags with zeros to obtain x, y, z. Put
\(D=S_3+S_1^3=(x+y)(y+z)(z+x)\). If D vanishes, the nonzero tags
are empty or the singleton \(S_1\). Otherwise let
\[
 b=(S_5+S_1^2 S_3)/D,\qquad c=D+bS_1.
\]
Expansion gives \(b=xy+yz+zx,\ c=xyz\). The roots of
\(X^3+S_1 X^2+bX+c\) give all three tags including any padding.
The decoder checks consistency by recomputing the three readings.
More than three marks can collide with a smaller set. Every proposed
prime needs its independent Proth check.

Omitting \(\mu^2\) yields the parity of \(\tau(N_t)/2\), since each
unordered pair has one orientation modulo three. This cheaper rule
is exact on squarefree labels. The probability calculation below
charges all repeated factors against it.

## Experiments and cost

The reduced run checked all 41,728 subsets of size at most three
of the 63 nonzero tags over the six-bit field. On 94 grids with
an empty boundary interval, it evaluated the full sums by enumerating
the smaller operand, lifting its partner modulo \(2^m\), and choosing
the orientation modulo three. There were 39 grids with zero primes,
37 with one, 17 with two and one with three. FLINT and base-three
Proth tests agreed on all 376 positions, including 74 prime hits.
Seven integers appeared twice, two of them prime. This leaves 369
distinct inputs and 72 distinct primes. Independent trial division
reproduced both counts. The projection and decoding took about 119
CPU ms against 0.098 ms for direct FLINT tests in the latest run.

Of 240 contributing terms, 155 came from \(x=1\) and 85 from pairs
with both operands above one. Keeping only the former changed the
three readings on 62 grids. In an additional control at \(m=29\),
\(K=1+807\cdot2^{17}\), the only sieve survivor was
\(1179516929=149^2\cdot53129\). Its three unordered divisor pairs
give a false signal under raw parity. The squarefree condition leaves
two terms that cancel. The decoder correctly returned no primes.

At full size the known term \(x=1\) has \(y=N_t\) for each surviving
position. Its three field sums and the change caused by the last
screen are in the following table. Each word uses the coefficient of
\(\alpha^i\) as bit i. The defining degree-30 polynomial has binary
coefficient word 1073948847.

| Input mask | Size | First | Third | Fifth |
|---|---:|---:|---:|---:|
| Current endpoints | 7,151,360 | 1,068,009,034 | 664,909,619 | 616,757,861 |
| Removed endpoints | 7,937 | 369,448,669 | 7,682,306 | 43,583,230 |

The [native pass](grid_parallel_pellproject.cpp) uses
\(7^{L/31}=-2^{20}\bmod P\). Thus 34,636,833 representatives and
31 cyclic rotations per representative cover all signed classes.
Five identical leading bits mark addresses smaller than \(2^{26}\)
after choosing the sign. The omitted endpoint \(t=T-1\) has
\(d=T+1\) divisible by five. For each rotation accumulate the three
weights of the representatives and then multiply by the corresponding
powers of \(\chi(2)^{-1}=\alpha^{-14L/31}\) per shift. The identity
uses \(20\cdot14=1\bmod31\). A second pass walked the entire cycle
and cubed and raised the selected tags to the fifth power directly.

The grouped pass took 1.24 seconds initially and 0.88 seconds on
replay, including lookup of planted tags at indices 1,525,085,
2,862,161 and 28,685,845. The direct pass took 4.21 and 3.88 seconds
respectively on the same masks. The timer starts after compilation,
sieve setup and decoding of the planted tags. This measures the known
endpoint sums and, for the grouped pass, address lookup. The three
planted locations have unknown primality.

For a proper pair, both factors exceed Z, so both are smaller than
\(3TQ/Z<2Q\). For fixed x, at most one y below \(2Q\) has the specified
residues modulo Q and three. A direct loop can use the smaller factor,
through \(\sqrt{3TQ}<2^{166096418}\). Even a loop visiting only possible
prime smaller operands before testing partners would face more than
\(2^{166096388}\) visits. For \(B=2^{166096417}\),
\(\binom{B}{B/2}\ge2^B/(B+1)\), and the contribution of any single
prime to this binomial is at most B by the floor formula for valuations.
Hence \(\pi(B)\ge(B-\log_2(B+1))/\log_2 B\), with ample room to
subtract the primes in W. This count applies to literal traversal.
The missing step is summing or bypassing those contributions cheaply.

## Sensitivity of the three-position limit

For \(n=7151360\) fixed surviving positions assume post-screen prime
rates in \([\ell,h]=[125,165]\cdot10^{-9}\). The rough-number
reference \(e^\gamma\log_2(Z)/m\) is \(142.6964\cdot10^{-9}\).
Assume every joint probability through order 12 is between
\(1-\binom{k}{2}/(Z-k-1)\) times the product of the marginals and
that product. These are [model assumptions](grid_parallel_pellnormsingle.md#how-sensitive-is-the-50-estimate)
for the new CRT choice. At each further prime \(p>Z\) the forbidden
residues are distinct since \(p\nmid3(t-t')\) for distinct positions.
The CRT construction alone gives no prime-density bound.

For Y prime hits, expand the probability of \(1\le Y\le3\) as
the probability of at least one minus the probability of at least
four. Through order twelve the lower Bonferroni sum has coefficients
\(a_k=(-1)^{k+1}(1+\binom{k-1}3)\) on \(E\binom Yk\).
In the independent comparison, increasing one marginal adds the
probability of zero other hits minus the probability of three others
per unit increase. The ratio of the latter to the former is at most
\((nh/(1-h))^3/6<1\). Thus the independent minimum is attained at
the lower marginal. With \(B_k=(nh)^k/k!\), the joint assumptions
and next Bonferroni term give the lower estimate
\[
 \sum_{i=1}^3\binom ni\ell^i(1-\ell)^{n-i}
 -221 B_{13}
 -\sum_{k=3,5,\ldots,11}a_k B_k\binom{k}2/(Z-k-1)
 =0.5777900640\ldots .
\]
For raw parity also assume a post-screen probability of at most
\(1/(p(p-1))\) for each remaining prime square dividing a label.
In each interval \((x,2x]\), starting at Z and doubling, the primes
divide \(\binom{2x}x<4^x\), so there are at most \(2x/26\).
The resulting union allowance is \(4n/(26Z)\), leaving **56.708%**
for one through three primes and no repeated factors. Both estimates
concern an exact evaluation under the specified assumptions.
Runtime, proof, publication and priority enter separately.

Using the [previous planning allowances](grid_parallel_pellpositivesquare.md#cost-of-computing-an-isolated-coefficient)
would permit 27,022,998 seconds for all shared work, about 3.78
seconds per surviving position. The shifted constant changes the
arithmetic of a full proof. Neither its GPU cost nor an affordable
method of producing the proper-pair sums has been measured.

## Replay

Use the following command in this folder. Substitute
grid_parallel_sqspacing.py for the spacing checks,
grid_parallel_pellproject.py for the projection or
grid_parallel_pellconstant.py for the full CRT construction.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellmatch.py
~~~
