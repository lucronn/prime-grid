# A lower-order signal that can skip composite matches

Two signed divisor sums and one **12-bit answer per short line** suffice
for a conditional success probability above **55.18%** with one final
certificate. The calculation lets many composites contribute. Their
multipliers usually move the answer outside the set of valid addresses.
This lets the search skip a line containing a single such composite.

| Order m | Independent lines | Width L | Field prime | Bits per line | Success above |
|---:|---:|---:|---:|---:|---:|
| 8 | 262,144 | 128 | 3,037 | 12 | 55.1898% |
| 16 | 2,048 | 16,384 | 378,949 | 19 | 53.2842% |
| 32 | 256 | 131,072 | 3,015,209 | 22 | 53.4472% |
| 32 | 320 | 131,072 | 3,015,209 | 22 | 61.2554% |

The first three options each use 33,554,432 positions. The order-32
option with 256 lines uses 704 bytes for all answers. The earlier
[two-group signal](grid_affine_two_buckets.md) packs all lines into
42 bits. The new tradeoff is more output for fewer divisor sums and
one proof. Each probability assumes completed evaluations. The direct
sweep still visits more than \(2^{166096400}\) odd divisors to try
on a prize-size line. An affordable evaluator remains open.
[Interval calculations and reduced implementation](grid_affine_leakage.py)

## How an isolated composite rejects its own address

Use the [same short lines](grid_affine_two_buckets.md#which-aggregate)
and screen through \(2^{22}\). Draw a fresh
[certified product q](grid_radial_seed.md#distribution-of-the-product)
of 216,697 distinct 512-bit primes with the duplicate abort.
Put \(N=332192810,\ X=2^N,\ W=9699690,\ S=128Wq\).
Choose r reduced modulo S, one modulo \(256q\), two modulo three
and one modulo the remaining odd primes through 19. These requirements
give a unique \(0<r<S\) by the Chinese remainder theorem, since
\(S=256q\cdot(W/2)\) and all prime factors of q exceed 19.

On each line draw A uniformly from the integers in \([K,2K)\) and
a stride b independently from \([1,\lfloor K/(2^{18}L)\rfloor]\),
where \(K=\lceil X/S\rceil\). Draw lines independently given q. Then
\[
 n_i=r+S(A+ib),\quad 0\le i<L,\qquad
 X<n_i<(2+2^{-18})(X+S)<3X<q^3 .
\]
Here \(S/X<2^{-221243915}\) and \(q\ge2^{511\cdot216697}\).
Every label is one modulo 256, hence one modulo 8, 16 and 32,
and two modulo three. All are 100,000,001-digit integers.
For each m in the table, put \(d=m/2\). An eligible prime here
exceeds the screen and is one modulo m. Call n supported if every
prime dividing it is eligible.

Use the prime field of size h in the table. The generators g in
ascending order of m are 2, 2 and 3. The replay verifies their orders,
\[
 23\mid h-1,\qquad L\le(h-1)/23,\qquad
 d^{(h-1)/23}\ne1\bmod h .
\]
Give position i, starting at zero, address \(v_i=g^{23i}\).
These L values are distinct in a subgroup of index 23. In the
quotient the class of d has order 23.

For squarefree survivors let the coefficient be
\(C(n)=d^{\omega(n)-1}\) on support and zero otherwise. Here
\(\omega(n)\) counts distinct prime factors. This equals the number
of solutions of \(x^d=-1\bmod n\) divided by d, by cyclicity at each
prime and the Chinese remainder theorem. For repeated factors take the
divisor formula below. The single field element returned for a line is
\[
                         \sum_i C(n_i)v_i ,
\]
with zero contributions from screened positions. On the first line
whose sum equals a listed address, try the corresponding label with the
[order and discriminant certificate](grid_radial_order_tree.md#certificate).
Stop after this one attempt. If no sum matches, the run fails.

A sole prime contribution selects its own position. A sole supported
squarefree composite with \(2\le\omega(n)\le23\) puts the sum outside
the subgroup and cannot select any position. All sums with multiple
contributions may fail under the bound below. This includes sums
that accidentally select an unrelated address.

## Two, three or four ordinary divisor sums

Put \(s=\log_2 m\). Every odd residue modulo m is uniquely
\((-1)^a5^k\) with \(a\in\{0,1\}\) and \(0\le k<m/4\).
In the chosen field let \(\zeta=g^{(h-1)/(m/4)}\).
Use the \(s-1\) characters
\[
 \chi_*(u)=(-1)^a,\qquad
 \chi_j(u)=\zeta^{2^j k},\quad 0\le j<s-2 .
\]
Since n is a nonsquare and \(\chi(n)=1\), complementary divisors
give the implementable formula
\[
 C(n)=\prod_\chi\left(\frac12\sum_{u\mid n}\chi(u)\right)
 =\prod_\chi\left(\sum_{\substack{u\mid n\\u^2<n}}
                         \frac{\chi(u)+\chi(u)^{-1}}2\right).
\]
The multiplication is at a common n. At order eight the two
inner sums use only signs. The sweep visits each possible smaller
divisor once for the entire line and updates its matching indices.
For a line \(a+bi\) and trial divisor u, let \(w=\gcd(b,u)\).
Skip u if \(w\nmid a\), otherwise solve
\((b/w)i=-a/w\bmod u/w\) and enforce \(a+bi>u^2\). This handles
lines with a common factor between the first label and the step.

At \(p^e\parallel n\), the full divisor sum for a character contains
the factor \(1+\chi(p)+\cdots+\chi(p)^e\). If \(p\ne1\bmod m\),
one character has value \(-1\), using the sign or
\(j=s-3-v_2(k)\) for nonzero k. Therefore every odd exponent at
such a prime gives zero. At a split prime with exponent one the
product of local factors is \(2^{s-1}=d\). This proves the
squarefree formula. Every extra nonzero coefficient with repeats
has \(n=t^2v\) for \(t>2^{22}\) and v squarefree supported, by
putting the odd exponents into v once each. For example
\(257\cdot127^2\) in the unscreened replay has a nonzero coefficient
at all three orders.

## Weighted support at smaller orders

The bounds use the [weighted progression estimate](grid_affine_weighted.md).
Write \(H=N+2,\ B=34000000,\ B_0=1000000\).
For \(c=1,2\) let \(R_c\) bound the sum of \(c^{\omega(n)-1}\)
over supported labels divided by the number of prime labels.
At fixed i and stride b, varying A uses the reduced class r modulo S
on \((r+S(K+ib)-1,r+S(2K+ib)-1]\), of length \(SK\ge X\)
and endpoints in \([X,3X]\). The original proof applies with the
following substitutions.

* Keep both moduli S and \(1241560320\) in the prime estimates.
  The class one modulo m holds on every prime label. When a supported
  cofactor is removed, the remaining prime is one modulo m as well.
  The logarithmic decomposition, the excess prime-power bound and
  both bilinear estimates use the same size restrictions.
* In the harmonic bound take \(l=33\log2\) and
  \[
  A(t)=\frac{1.2+\log(t/33)}d+
       \frac{1/l+2/l^2}{840}+\frac1{2^{22}-1}.
  \]
  Between \(2^{22}\) and \(2^{33}\), partial summation of
  [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
  gives \(d\sum1/p\le
  2[1/((22-s)\log2)+\log((33-s)/(22-s))]<1.2\).
  Above this range the [BMOR theta estimate](https://arxiv.org/pdf/1802.00085#page=5)
  holds for all three moduli since \(2^{33}>8\cdot10^9\) and
  \(m\le10^4\). The log-weighted sum through \(e^u\) differs from \(u/d\)
  by at most \(2.2l/d+(\log(H/33)+2/l)/840<20\).
  Thus use \(B/d+30\) and \(B^2/(2d)+60B\) for the two log-base-two
  moments before multiplying by \(c(1+2^{-18})\).
* For the smooth part take \(\delta_t=3/(t\log2)\) instead of the
  larger tilt. The same increasing-integrand argument gives
  \[
  D_t=c(1+2^{-20})\left[A(t)+
       \frac1d\sum_{i\ge1}\frac{3^i}{i\,i!}+40\delta_t e^3\right].
  \]
  In \(T_0,T_1\) replace the exponent penalties by
  \(3(N-2B)/B_0,\ 3(N-B)/B\), respectively. The replay sums the
  series through term 60 and adds one more copy of that term as
  an upper bound for the tail.
* The coefficient energy remains within
  \(2\cdot11^2\exp(c^2A(H))<2^{135}\). With a single wheel,
  three orders, two weights and two upper sums, the bad-q risk
  is below \(2^{-74}+12\cdot2^{-177}/2^{-86}<2^{-60}\).

| m | \(R_1\) below | \(R_2\) below |
|---:|---:|---:|
| 8 | 79.444 | 6,390.015 |
| 16 | 8.902 | 79.448 |
| 32 | 2.983 | 8.903 |

## Probability of a useful first address

Condition on a good q. Set \(a_0=(9699690/\varphi(9699690))/\log X\),
\(\mu=L a_0,\ \mu_-=\mu(1-2^{-26}),\ \mu_+=\mu(1+2^{-58})\).
The prime expectation per line lies between \(\mu_-\) and \(\mu_+\).
Write Q for the number of supported labels, including repeats. For
\(Z=110620909\) put
\[
 U=(1+2^{-492})e^{A(Z)}N/Z,\qquad
 F=G U\mu R_1\mu_+ + L^2 2^{-2047}.
\]
The [two-position calculation](grid_affine_two_buckets.md#number-of-marks)
gives \(E[Q(Q-1)]\le F\) using its gap product \(G<1.01064\).
The same sieve forbids every prime through the screen and every
prime outside the class one modulo m. All gaps are below the screen.
Each line with \(Q\ge2\) costs at most F in lost prime expectation
and at most \(F/2\) in probability.

For nonzero signals with repeated factors sum over \(n=t^2v\)
as above. At fixed stride and position, for \(t\le2^{60}\),
there are no solutions if \((t,S)>1\). Otherwise the possible v form
a reduced progression of step S and length at most \(K/t^2+1\).
Use the same upper sieve at \(z=2^Z\). In the original A interval
each pair of Selberg weights for v selects one class modulo
\(t^2[e,f]\) for the two weight indices e,f coprime to S,
even if \(t\) shares prime factors with them. Hence the main count is
at most \(K a_0 U/t^2\) and the rounding error is at most \(z^2\).
For larger t simply sum \(K/t^2+1\) through \(2^{H/2}\).
Since \(K>2^J,\ J=221243915\), the expected number of these
repeated signals per line is at most
\[
 D=\frac{\mu U}{2^{22}-1}
   +L(2^{60+2Z-J}+2^{-60}+2^{H/2-J}).
\]

An isolated prime with no additional nonzero contribution selects
its own address. Its probability is at least \(p=\mu_- -F-D\).
If a line selects an address outside this guaranteed event, it
either has multiple supported labels, a nonzero repeat signal, or
an isolated supported squarefree composite with at least 24 distinct
prime divisors. The last case has weight at least \(2^{23}\) at
\(c=2\). Thus the probability of a potentially bad selection is at most
\[
 b=F/2+D+R_2\mu_+/2^{23}.
\]
Independence given q makes success increasing in the useful-event
probability and decreasing in the bad-event probability. For r lines
the table uses the lower bound
\[
 \frac{p}{p+b}\left(1-(1-p-b)^r\right)
        -2^{-60}-216697/2^{511}.
\]

## Reduced replay

The replay checked all 16,384 labels \(257+768i\), omitting the
screen to exercise composites. FLINT factored them independently.
For a common-factor check it also tested 256 labels
\(257(1+768i)\) per order against local geometric sums from
factorizations. The replay reruns the conductor and fixed-wheel
interval checks used in the analytic bounds.
Every squarefree coefficient matched the predicted value. Every
nonzero repeated label had all odd-exponent primes in the required
class. The test then shuffled the labels and read blocks of five,
checking recovery on every block with a single prime contribution
and rejection on every block with one squarefree composite contribution.

| m | Nonzero coefficients | With repeats | Rejected squarefree composite labels | Recovered prime blocks |
|---:|---:|---:|---:|---:|
| 8 | 4,874 | 533 | 1,105 | 779 |
| 16 | 4,000 | 180 | 584 | 1,052 |
| 32 | 3,464 | 40 | 188 | 1,251 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_leakage.py
~~~
