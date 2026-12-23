# Two checkpoints in the shared squaring calculation

For the 36,700,160-position [42-bit search](grid_affine_two_buckets.md),
one specific way of supplying the marks has **less than a 0.694% chance
of finishing the scan within one T4-year** on fresh grids. This is a
bound on writing intermediate values, with all arithmetic free.
It allows the algorithm to regroup the surviving positions in any way
after every square. It charges for both components of a stored fraction,
or just the residue if it is an integer.

For the [shorter lines](grid_affine_leakage.md) there is a larger margin.
On the same 262,144 × 128 geometry, writing the complete shared squaring
stream costs over **223 T4-years** except with probability below
\(2^{-140}\). The actual divisor sums and [two-square counts](grid_affine_norm_read.md)
use different operations. The bound here concerns the Euler-test
substitute only.

[Interval bounds and reduced checks](grid_affine_checkpoints.py) ·
[Original calculation](grid_affine_power_share.md) ·
[Earlier limits on regrouping](grid_affine_prefix.md)

## Model

Use the [fresh sampler](grid_affine_two_buckets.md#which-aggregate)
at fixed eligible q, \(N=332192810,\ X=2^N,\ S=1241560320q\).
The grid has m independent lines of L positions
\(n_i=r+S(A+iB)\), with independent uniform starts
\(K\le A<2K\) and strides \(1\le B\le D\), where
\(K=\lceil X/S\rceil,\ D=\lfloor K/(2^{18}L)\rfloor\).
All \(n_i\) lie in \((X,3X)\) and are 5 modulo 12 and 1 modulo 256.
For the tables, \(K,D>2^{221243867}\), \(mL<2^{26}\).
Drop positions divisible by any prime through \(Y=2^{22}\).

The Euler test \(3^{(n-1)/2}=-1\bmod n\) retains every prime.
Each passing position has a root \(x=3^{(n-1)/256}\) of
\(x^{128}=-1\bmod n\). Thus the pass bit can replace the mark in
the 42-bit search on its guaranteed success event. It can also
be used to search sequentially for a marked label. It does not
compute the multiplicity coefficients of the lower-order signals.

The [four-bit bucket method](grid_affine_prefix.md#the-repeated-calculation)
uses \(Z_t=3^{2^t}\) for \(1\le t\le T=332192808\). For every position
covered, require each state to be written to external memory as a
residue or a reduced rational \(a/b\) agreeing with \(Z_t\) modulo n,
\(b>0,\ (b,n)=1\). A common representative costs one write per state
over all its users. Let the sum charge be \(\log_2 |a|+\log_2 b\).
The max charge is \(\log_2\max(|a|,b)\), allowing the smaller component
for free. The sum charge is at most twice the max charge.

One T4-year is \(F=8\cdot320\cdot10^9\cdot365\cdot86400\) written bits.
This model grants free arithmetic, reads, grouping and proof. Retaining
intermediate states on chip, skipping states or deriving the answer
directly would require a separate analysis.

## Counting possible grids from two states

Call a screened label active if its states never equal \(1\) or \(-1\)
modulo n. For each fixed q the following assertion holds simultaneously
over **every choice of groups and every choice of the covered lines**
within a row of the table. Except with probability below \(2^{-142}\),
a sum budget of y years cannot cover two active labels on each of
s different lines. The same assertion applies with y/2 years of max
charge.

| m | L | s | y | Margin in bits |
|---:|---:|---:|---:|---:|
| 1,120 | 32,768 | 1,099 | 1 | 128,010,541 |
| 1,200 | 128 | 1,099 | 1 | 128,010,461 |
| 2,400 | 128 | 2,198 | 2 | 256,021,021 |
| 262,144 | 128 | 1,099 | 1 | 127,749,517 |
| 262,144 | 128 | 2,198 | 2 | 255,761,277 |
| 262,144 | 128 | 246,000 | 223 | 436,870,238,821 |

First exclude the event that a survivor has at least 512 prime factors
counted with multiplicity. Its smallest 256 then have product
\(d\le\sqrt{3X}\). With the stride fixed, divisibility selects at most
one class of starts modulo d, since \((n,S)=1\). Its probability is
at most \(1/d+1/K\le2/d\). Put \(\sigma=1+1/N\). A union bound
over positions and eligible d gives
\[
 2^{26}\cdot 4\cdot 2^{-256}
       \prod_{p>Y}(1-2p^{-\sigma})^{-1}
 \le 2^{26}\cdot 4\cdot 2^{-256}(1+N)^3 <2^{-143}.
\]
Here \(d^{1/N}<2\), \((1-u)^3\le1-2u\) for \(0<u<1/3\)
and \(\zeta(\sigma)\le1+N\).

Suppose the stream fits. Pick two active witnesses per covered line.
By averaging, some states t and \(t+48\) have combined sum charge at
most \(C=2yF/(T-48)<2^{47}\). Keep only representatives used by these
witnesses. For each n, let its representatives be \(a/b,c/d\).
Then n divides the integer
\[
          J=a^{2^{48}}d-cb^{2^{48}}.
\]
This integer is nonzero. Equality would force the reduced fraction
\(c/d=(a/b)^{2^{48}}\), of max charge at least \(2^{48}\) since
\(a/b\ne\pm1\). Also
\(\log_2|J|\le(2^{48}+1)C+1<2^{96}\).
Hence each prime factor of n has a 96-bit address in the sorted
distinct prime divisors of \(|J|\), reserving zero for padding.
This is a counting argument. No computation of the full J is needed.

Describe only the s lines. An m-bit mask chooses them. Another 100
bits give the state index and two list sizes. Each retained fraction
uses its sum charge plus at most 100 bits for lengths, sign and
rounding, with 48 bits per length. Each list has at most \(2s<2^{20}\)
entries. For each witness encode the two list indices, its position
and up to 512 prime indices. Including its share of the fraction
overhead this takes at most \(40+17+96\cdot512+200<50000\) bits.
The decoded factors yield n exactly, and two distinct positions
determine both A and B. Pad each description to a fixed length
\[
             \lfloor C\rfloor+m+100+2s\cdot50000.
\]
Each possible description specifies s independent lines and has
probability at most \((KD)^{-s}\). The margin in the table is
\(2s\cdot221243867\) minus the description length. Summing over all
descriptions and adding the prime-factor exception proves the claim.

## How many lines have two active labels?

A sufficient condition beyond screening is
\(v_2(n-1)\le14\) and \(\gcd(n,3^{16384}-1)=1\).
Indeed some prime dividing n has \(v_2(p-1)\le14\). A state equal
to either sign would force the order of 3 at p to divide \(2^{14}\).

Let H be the product of primes larger than Y dividing \(3^{16384}-1\)
and coprime to S. It has fewer than 26,000 bits and at most 1,181
prime factors. Take \(P=\prod_{19<p\le Y}p\) and \(R=128PH\).
The sufficient condition and screen use only A and B modulo R.
Replacing those residues by uniform independent ones costs less
than \(2^{-1000}\) per line since \(R<2^{7+22Y+26000}\).
The dyadic test excludes one residue of \(A+iB\bmod128\).
By the [sieve products](grid_affine_two_buckets.md#overflow-and-verification-costs),
the marginal density v exceeds
\(0.21527\cdot(127/128)(1-1181/Y)>0.21352\).

For nonzero gap k, the dyadic joint probability divided by the
squared marginal is \(1+(\gcd(k,128)-1)/127^2\).
An odd sieve prime contributes one unless it divides k, in which
case it contributes \(p/(p-1)\). No factor of H divides k.
Expand the odd product and use
\(\gcd(k,128)-1=\sum_{j=1}^7 2^{j-1}[2^j\mid k]\).
There are at most \(L^2/d\) ordered distinct pairs with gap divisible
by d. Thus for Z, the number satisfying the sufficient condition,
\[
 \frac{\operatorname{Var} Z}{(Lv)^2}
 \le \frac1{Lv}+G\left(1+\frac7{2\cdot127^2}\right)-1,
 \qquad G=\prod_{19<p\le Y}(1+1/(p(p-1)))<1.01064 .
\]
Use the one-sided variance inequality at \(Z\le1\). The per-line
probability is below 0.01089 for L=32,768 and 0.04864 for L=128.
Independence gives the following binomial tail bounds, including
the preceding encoding risk. The replay uses the finite product
bounds before rounding.

| Lines × width | Sum charge | Max charge | Chance of covering all survivors below |
|---|---:|---:|---:|
| 1,120 × 32,768 | 1 year | 0.5 years | 0.694% |
| 1,200 × 128 | 1 year | 0.5 years | \(7\cdot10^{-8}\) |
| 2,400 × 128 | 2 years | 1 year | \(2^{-40}\) |
| 262,144 × 128 | 223 years | 111.5 years | \(2^{-140}\) |

## Early stopping on the 128-position lines

For a preassigned order on fresh q, give success whenever any prime
is present in the first 1,200 lines under the sum charge or 2,400
under the max charge. Reaching another line requires completing
the preceding ones. The [prime expectation](grid_affine_two_buckets.md#number-of-marks)
and a union bound, including the preceding tails and bad-q risk,
give one-year success below **0.391%** and **0.781%**, respectively.

For an order chosen by the screen, expose all strides and all
\(A\bmod R\) in advance. Permit choices based on this information
and any earlier completed lines. Require each charged choice to
cover all survivors on its line and allow success only from covered
lines. The following calculation even gives away every line with
fewer than two labels meeting the sufficient condition.

Conditionally the remaining starts on the other lines are independent.
Each position ranges over J consecutive terms of step SR where
\(J\ge\lfloor K/R\rfloor>2^{212800000}\). Here \(P<2^{2Y}\)
by bounding the prime product in each dyadic interval \((j,2j]\)
by \(\binom{2j}j\le2^{2j}\). A non-reduced class contains no prime
of the target size. On a reduced class, [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
on an interval of length JSR gives
\[
  \Pr(n\ \mathrm{prime}\mid\mathrm{exposed\ data})
  \le\frac{2 SR}{\varphi(SR)\log J}<3.684\cdot10^{-7}.
\]
The ratio \(SR/\varphi(SR)\) is below 27.17 by the finite wheel
product, the bounds on H and \(q/\varphi(q)<1+2^{-492}\).

Every prime on a free line is either its sole qualifying position
under the sufficient condition or a screened survivor with
\(v_2(n-1)>14\), since a prime of this size exceeds \(3^{16384}-1\).
Count the second type across the entire grid. The resulting expected
number of free positions is below 69,180 using the unrounded
per-line bound plus \(128\cdot V/128\) per line for the dyadic
exception, where \(V=\prod_{19<p\le Y}(1-1/p)\).
For the other lines use up to 1,098 choices at sum charge or 2,197 at
max charge, each with 128 positions. This truncation is unconditional.
Add the probability of exceeding the line limit separately, so no
independence conditional on the encoding event is assumed.
The one-year success bounds are **7.74%** and **12.92%**, respectively,
for any fixed eligible q. Reading additional digits of unvisited starts
to choose lines, or dropping individual positions within a chosen
line, changes this adaptive model.

## Verification

The reduced replay recovers 144 start/stride pairs from crossed groups
at two states, using signed rational representatives. It includes
22 labels with repeated factors and 20 sharing a factor with a partner.
Exhaustive enumeration verifies the dyadic joint probability for
all 128 gap residues. The full-size numerical bounds use Arb intervals
and integer arithmetic. The time budgets are analytical limits.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_checkpoints.py
~~~
