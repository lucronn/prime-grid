# A dense ternary line with a single Gaussian marker

## Protocol · 2026-12-18

Take \(a=104795164,\ D=3^a,\ Y=2^{25}\), and let \(P\) be
the product of primes from 5 through \(Y\). Set \(Q=8DP\).
Use every consecutive index \(h\) with
\[
       D^2/2<N_h=C+Qh<D^2.
\]
Compare \(C=1+4DP\) with the offset fixing \(C=2\bmod7\),
\(C=1\bmod DP/7,\ C=5\bmod8\). Both use the same step and
screen through \(Y\). Predict more than \(2^{117000000}\)
eligible candidates on each line, an exact binary prime
marker up to a \(p f^2\) exception, and total false-mark
probability below \(4\cdot10^{-8}\) for at most \(2^{23}\)
slots in uniformly placed windows. Use interval
Brun–Titchmarsh through \(f=2^{128}\), the square congruence
through \(f=2^{111000000}\), then switch to counting the
remaining primes. Charge proof and independent replay and
cross-check the [dense-interval schedule](quadratic_line_radius_strip_dense.md).

* Verify the 5 modulo 8 flag on every such input below
  8,192, including imprimitive representations and repeated
  prime powers. Compare direct positive counts, divisor
  pairs, and an independent prime check. Find a prime miss
  and a composite mark for the tempting odd-coordinate
  \(\Delta^{17}\) on \(N=1+2^b(8h+5)\) at odd
  \(b=5,7,9,11\).
* On both new lines use \(P=35\), \(a=6,7,8,9\), every
  eligible index and all consecutive windows of widths
  1, 2, 4 and 8 where they fit. Require agreement with
  direct counting, the interval coefficient and parity
  descent. Check the base-by-base cubic test and the
  deterministic offset-seven trace against trial division.
  Include bases which fail on primes. One low-priority
  offline thread, no target integer powers or new fitting.

The [earlier weighted progression](theta_block.md) used
the unrestricted positive Gaussian count at \(1\bmod8\).
The [quadratic strip sign](quadratic_line_radius_lambert.md)
uses the special norm \(A^2-Xw^2\). The question here is
whether changing the certified divisor of \(N-1\) lets a
single small theta power apply on a full linear interval.

## Two offsets and their supply

Use either of the following choices.

* On the first line \(C=1+4DP\).
* On the second line put \(B=DP/7\) and take the unique odd
  \(u\in[1,13]\) with \(4Bu=1\bmod7\). Use \(C=1+4Bu\).
  This is the [deterministic trace line](quadratic_line_radius_strip_cubic_proof.md).

Both give \(N_h=1+4DK_h\) with \(K_h\) odd. The first has
\(K_h=P(1+2h)\), the second \(K_h=(P/7)(u+14h)\).
They are 5 modulo 8 and 1 modulo every odd prime through
\(Y\), with just the second line using 2 modulo 7.
Thus \((C,Q)=1\). All slots survive the same trial sieve.
The exact endpoints and count are
\[
 h_0=\left\lfloor\frac{\lfloor D^2/2\rfloor-C}{Q}\right\rfloor+1,\quad
 h_1=\left\lfloor\frac{D^2-1-C}{Q}\right\rfloor,\quad H=h_1-h_0+1 .
\]
The count differs from \(D/(16P)\) by at most one.

The [rational replay](quadratic_line_radius_strip_ternary_line.py)
bounds \(\log 2,\log 3,\log(5/4)\) by 40 terms of the
inverse hyperbolic tangent series and a geometric tail.
It gives \(166096405<\log_2 D<166096406\), with
\(\log_2 D\simeq166096405.19692367\), and verifies
\[
  10^{99999999}<D^2/2<N_h<D^2<10^{100000001}.
\]
Thus every label has at least 100 million decimal digits.
For each prime in \(P\), put \(b=\lceil\log_2p\rceil\) and
\(x=p/2^b\). The chord and tangent inequalities
\(2x-2\le\log_2x\le(x-1)/\log 2\), summed using counts
and first moments in each dyadic bin, give the bounds
48,284,613.14 and 48,574,160.90 on \(\log_2P\). In particular
\[
 48000000<\log_2P<49000000,\qquad
            2^{117000000}<H<2^{119000000}.
\]
Every interval of length at most \(Y\) even has pairwise
coprime entries. A common divisor must divide the index
difference because \(Q\) is invertible modulo it. Every
prime of a nonzero difference here is already excluded.

## One local condition fixes both signs

Write \(\Delta(q)=\sum_{x>0,\ x\ {\rm odd}}q^{x^2}\) over
the binary field. For every \(N=5\bmod8\) the only squares
modulo eight summing to \(N\) are 1 and 4. There is one
odd coordinate and the other is twice an odd number.
There are no axes or equal coordinates. Each positive
solution \(N=x^2+4z^2\) represents exactly eight signed,
ordered points. Thus the two-square theorem gives
\[
  [q^N]\Delta^5
  =\#\{x,z>0:x^2+4z^2=N\}\bmod2
  =\tfrac12\sum_{d\mid N}\chi_4(d)\bmod2
  =\tfrac12\tau(N)\bmod2 .
\]
For the last step, pair divisors \(d,N/d\). Their signs
modulo four coincide, and \(N\) is never a square. The
halving is over the integers before reduction. This
argument includes imprimitive points. Factoring the divisor
count proves a mark occurs exactly for \(N=p f^2\) with
\(p\) prime and \(v_p(f)\) even. In particular every prime
is marked. A composite mark has \(f>1\).

For the consecutive window \(h,\ldots,h+n-1\), the reply is
\[
   [q^{N_{h+n-1}}]\Delta(q)^5G_n(q^Q),\qquad
   G_n(w)=1+w+\cdots+w^{n-1}.
\]
Equivalently count the square pairs in this one class
modulo \(Q\) with norm between the two endpoints. Both
children of a bisection retain the same form. At a power
of two, \(G_n(w)=(1+w)^{n-1}\). There are no per-slot
quadratic address translations in this formula.

In the earlier power-of-two line \(1+2^b k\), even second
coordinates can matter. For \(b=7,k=93\) the odd-coordinate
\(\Delta^{17}\) marks the composite 11,905. For
\(b=9,k=309\) it misses the prime 158,209. Both multipliers
are 5 modulo 8 and between half and all of \(2^b\).

## Nonprime marks in the full population

Let \(V=\varphi(Q)/Q=\prod_{p\le Y}(1-1/p)\). The
[floor-quotient count and moment sieve](cf_sieve.md) at
\(Y=2^{25}\) gives 2,063,687 primes in \(P\). Take the
small exact product through \(\lfloor Y/\lfloor\sqrt Y\rfloor
\rfloor\), which is one integer beyond \(\lfloor\sqrt Y\rfloor\)
here. For each remaining bin \((l,r]\) with count \(c\)
and prime sum \(s\), Cauchy–Schwarz and the secant for
\(1/(x-1)\) give
\[
   c^2/s\le\sum_{l<p\le r}\log(p/(p-1))
       \le ((l+r-1)c-s)/((l-1)(r-1)).
\]
Round outward in units \(10^{-12}\), then use alternating
Taylor bounds on the exponential. The log correction lies
between .689616134427 and .696428023458. This yields
\[
                .03225094861<V<.03247138845 .
\]
The following upper bounds use only \(V>.032\).

Suppose \(N_h=p f^2\) is a composite mark, and put
\(T=2^{128}\), \(W=2^{111000000}\). Every prime dividing
\(f\) exceeds \(Y\), and \(p\) lies in the reduced class
\(Cf^{-2}\bmod Q\). This applies to either offset.

* **\(1<f\le T\).** The interval for \(p\) has length
  \(y=D^2/(2f^2)\), with \(y/Q=D/(16Pf^2)>2^{116999700}\).
  The [interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
  gives at most \(2y/(\varphi(Q)\log(y/Q))\) possible
  primes. Divide by \(H\) to bound the fraction for this
  \(f\) by
  \[
      \frac{2(1+2^{-100})}{.032\cdot116999700\log2}\frac1{f^2}.
  \]
  Through \(Y^2\) every such \(f\) is prime. For primes
  in \((2^j,2^{j+1}]\) the central binomial coefficient
  bounds their count by \(2^{j+1}/j\). Summing from
  \(j=25\) gives \(\sum_{p>Y}p^{-2}\le4/(25Y)\).
  Above \(Y^2\) add the full tail \(1/(Y^2-1)\).
* **\(T<f\le W\).** The square condition is one class
  of \(h\bmod f^2\), with at most \(H/f^2+1\) occurrences.
  Summing the fractions costs at most \(1/T+W/H\).
* **\(f>W\).** Here \(p<D^2/W^2\). For fixed \(p\),
  \(p f^2=1\bmod D\) has at most two solutions modulo
  \(D=3^a\), by simple root lifting. Since \(f<D\), the
  fraction is at most \(2D^2/(W^2H)\). Both this term
  and \(W/H\) are below \(2^{-150}\).

Together the fraction of all labels that are composite
marks is below **\(3.67486\cdot10^{-15}\)**. At a fixed
position in a length-\(n\) window drawn uniformly among all
legal starts, multiply by at most \(H/(H-n+1)<1+2^{-100}\)
for \(n\le2^{23}\). For up to \(2^{23}\) planned slots the
probability of any such mark is below **\(3.08270\cdot10^{-8}\)**.
Overlaps and repetitions are covered by this union bound.
Reusing those positions on descent needs no fresh debit.
This is a population bound independent of any prime model.

## Certification and cost

For either line a rational base \(b\) suffices when
\[
       r=b^{(N-1)/3}\bmod N,\qquad r^2+r+1=0\bmod N .
\]
For each prime \(p\mid N\) we have \(p\ne3\). The residue
of \(r\) has order exactly three modulo \(p\). Therefore
the order of \(b\) contains the entire three-part of
\(N-1\), at least \(D\). It follows that \(p\ge D+1>\sqrt N\).
This is a deterministic primality proof. For a prime the
probability a uniform \(b\in[1,N-1]\) works is \(2/3\)
by cyclicity. The test needs a cubic nonresidue. Although
2 is always a quadratic nonresidue on a prime here, that
does not suffice for this witness.

The [dense interval bound](quadratic_line_radius_strip_dense.md)
uses 2,047 independently chosen windows of 4,096 slots,
8,384,512 total. It gives at least .5100077196 success
conditional on at least .87 actual primes per \(2^{23}\)
indices on the chosen population, affordable exact replies
and completion of the proof. It allows arbitrary placements
subject to the stated sieve bounds. With at most four
independent bases, the first line retains a conditional
floor above **.5037113280**, after the \(80/81\) witness
chance and a further \(2^{-100}\) sampling charge. Three
bases would miss half under this certificate.

For the second line the [seventh-root criterion](quadratic_line_radius_strip_cubic_proof.md)
uses \(x=(3N-13)/7\) and the recurrence
\(V_0=2,V_1=x,V_{i+1}=xV_i-V_{i-1}\). On this offset
\(V_{(N-1)/3}=-1\bmod N\) is necessary and sufficient for
primality. This removes witness failure and retains the
full **.5100077196** conditional floor.

Use one block of 119,000,128 random bits per start and
reduce modulo \(H-4095\) after discarding the incomplete
final multiple. For each base use a byte-rounded block of
332,192,940 bits, reduce modulo \(N-1\) in the same way
and add one. Abort on a rejection. The 2,047 start blocks
use 30,449,157,752 random bytes and four bases add
166,096,472 bytes. The joint rejection charge is below
\(2052\cdot2^{-128}<2^{-100}\). The starts can be streamed.

A four-bit window for the rational exponent needs at most
83,048,203 digits. Store powers through 15 using at most
14 products. After the first digit, each digit needs four
squares and at most one product. Include a final square
for the certificate. Charge the worst four attempts and
one independent replay of the successful base. The trace
uses at most 270,891,569 squares and 270,891,566 general
products per path. Replay it independently with the opposite
composition order. Use the [T4 projection](quadratic_line_proth_density.md)
of 6.6899224 ms per modular square with fused additions.
For a product-to-square price ratio \(R\) the annual budget
is as follows.

| Test | \(R\) | Days per path | Paths charged | Seconds per reply | Seconds per interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rational | 1 | 32.1520 | 5 | 485,128 | 5,419 |
| Rational | 1.5 | 35.3672 | 5 | 424,739 | 4,744 |
| Rational | 2 | 38.5824 | 5 | 364,349 | 4,069 |
| Trace | 1 | 41.9501 | 2 | 773,853 | 8,644 |
| Trace | 1.5 | 52.4376 | 2 | 695,060 | 7,764 |
| Trace | 2 | 62.9251 | 2 | 616,267 | 6,883 |

The two price columns divide the same balance by 23 replies
or by 2,059 interval visits including descent. Charge 1 ms
per planned slot and 75 days for the prime sieve, wheel
and power construction, endpoints, randomness, candidate
reconstruction, validation and retries. A 1 ms unfused
charge per trace subtraction adds 5.058 days per path.
The actual modular rates and the interval coefficient
acquisition time remain unmeasured. There is no fitting
or inference cost.

The heuristic \(1/(V\log N)\) gives 1.12195–1.12962
primes per \(2^{23}\). These endpoints reflect the wheel
and size bounds, with no statistical coverage guarantee.
Under this model independent uniform draws take
5,147,349–5,182,532 trials for half odds. The deterministic
trace costs 591,594–893,457 projected T4-years including
one independent replay and the same reserve and slot charges.
At exactly .87 primes per \(2^{23}\), the median is
6,683,379 draws. The earlier Mersenne estimate does not
supply a time or density measurement for this family.

## Replay

All 1,024 small marker checks agreed, with 261 primes and
102 composite marks. The eight miniature line populations
contained 104 labels, 23 primes and three composite marks.
The 348 dense window coefficients matched direct positive
representations. All 141 odd windows recovered a mark.
The 936 small rational witness tests included 85 unlucky
bases on primes. All 52 trace checks on the offset-seven
line agreed with trial division. These tests verify the
identities at small sizes. The next experiment needs an
interval norm count that avoids enumerating the individual
square pairs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_ternary_line.py
~~~

The three M4 passes used .16, .16 and .17 CPU seconds and
.17, .18 and .19 wall seconds, with maximum RSS 22,724,608,
22,331,392 and 22,888,448 bytes respectively. The first
used a preliminary three-base budget, the second charged
four and the final replay included the updated interval
certificate and finite wheel bit bounds. Total .49 CPU
and .54 wall seconds. No accelerator, cloud or production
powers were used.
