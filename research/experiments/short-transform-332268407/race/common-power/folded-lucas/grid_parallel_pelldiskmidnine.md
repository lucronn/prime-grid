# A single parity test for a quadratic Proth family

For **134,217,728 distinct numbers with 100,000,001 digits**, a prime
must have an odd number of positive representations
\(x^2+8y^2=N\) with **both coordinates odd**. Counting only coprime
coordinates gives the prime indicator exactly. The restriction on y
reduces the [earlier sum over scales](grid_parallel_pelldiskprune.md#one-product-at-each-scale)
to a single fixed power \(\Delta^9\) on this new family.

Two sieves agreed on **15,252,215 survivors**. A search using at most
25 exact subset sums of the ordinary bits reaches a conditional
50.0542% lower estimate with the assumptions below. Each sum requires
an arbitrary mask on the new quadratic progression. This is a different
operation from the [94 individual paired coefficients](grid_parallel_pelldiskmidprobe.md).
The fastest tested enumeration here still requires exponentially many
visits. No prize-size bit or proof is known.

[Calculation and controls](grid_parallel_pelldiskmidnine.py) ·
[Independent sieve](grid_parallel_pelldiskmidninecheck.py) ·
[Native arithmetic](grid_parallel_pelldiskmidninecheck.cpp) ·
[Short certificate](grid_parallel_pelldiskmidnineproof.md) ·
[Fixed group sums](grid_parallel_pelldiskmidpowers.md) ·
[Trial exclusions](grid_parallel_pelldiskmidextra.md) ·
[Repeated sections](grid_parallel_pelldiskmidsection.md) ·
[Mirror test](grid_parallel_pelldiskmidcone.md) ·
[Cyclic test](grid_parallel_pelldiskmidwrap.md) ·
[Shared lift](grid_parallel_pelldiskmidjumpzero.md) ·
[Affine rank bound](grid_parallel_pelldiskmidliftgeom.md) ·
[Checkpoint production](grid_parallel_pelldiskmidproduce.md) ·
[Centered progression](grid_parallel_pelldiskmidcenter.md)

## Forcing an odd coordinate

Put \(q=166096406,\ t=2^{q/2},\ Q=t^2\). For \(0\le j<2^{27}\)
take \(\ell=1+10j\) and
\[
 \begin{aligned}
 k&=(t^2-4\ell t+5\ell^2-2)/5,\qquad N_j=1+kQ,\\
 a&=(3-4\ell t+t^2)/5,\qquad b=(4+3\ell t-2t^2)/5 .
 \end{aligned}
\]
Here \(t=3\bmod5\) and \(\ell=1\bmod5\), so these are integers.
Direct expansion gives
\[
 N_j=a^2+b^2,\quad b=4\bmod8,\qquad
 25N_j=(Q-5)^2+Q(2t-5\ell)^2.                              \tag{1}
\]
Since \(k\) is odd and \(0<\ell<2^{31}\), k decreases strictly over
the interval and \(1-2^{-64}<5N_j/Q^2<1\). The two ends give
\(\log_{10}N_j\) between 100000000.05699571 and 100000000.05699572
by ball arithmetic. Also \(1<\sqrt{N_j}<Q/2-1\). A square would
need a root congruent to \(\pm1\bmod Q/2\). For an odd power
\(N_j=u^d,\ d\ge3\), the geometric quotient \((u^d-1)/(u-1)\)
is odd, forcing \(u\ge Q+1\). Thus the labels have no proper powers.

Suppose \(p=N_j\) is prime. Write \(\chi\) for its quadratic character.
With \(i=a/b\bmod p\) we have \(i^2=-1\), so \(2=(1+i)^2/i\).
Since \(p=1\bmod16\), \(i^{(p-1)/4}=1\). Hence
\[
 2^{(p-1)/4}=\chi(1+i)=\chi(a+b)\chi(b)
            =\left(\frac{2}{|a+b|}\right)=-1\bmod p.        \tag{2}
\]
Indeed \(\chi(b)=1\) by quadratic reciprocity on its odd part
using \(p=a^2\bmod b\) and \(\chi(2)=1\). Similarly
\(p=2b^2\bmod(a+b)\), and \(a=\pm1\bmod8,\ b=4\bmod8\).
The coordinates are coprime at a prime.

Since \(p=1\bmod8\), it splits in the norm-Euclidean ring
\(\mathbb Z[\sqrt{-2}]\). It has exactly one positive representation
\(p=x^2+8y^2\), as every second coordinate in the norm \(x^2+2v^2\)
is even. Now \(x/(2y)\) is a square root of \(-2\bmod p\).
Using reciprocity again gives
\[
  2^{(p-1)/4}=\chi(x)\chi(2y)=\left(\frac{2}{x}\right)
               =(-1)^y\bmod p.
\]
Here \(p=8y^2\bmod x,\ p=x^2\bmod y\) and
\(x^2=1-8y^2\bmod16\). Thus **every prime occurs at odd y**.

## Exact parity and false hits

Let \(A(N)\) count those positive odd pairs modulo two and let
\(A_*(N)\) impose \(\gcd(x,y)=1\) as well. For this family
\[
 A_*(N)=[N\text{ prime}],\qquad
 A(N)=1\Longrightarrow N=P u^2\text{ for some prime }P.       \tag{3}
\]

To see the second statement, suppose the norm in \(\mathbb Z[\sqrt{-2}]\)
has a solution. Every prime dividing N to odd exponent splits in
this ring and in the Gaussian integers by (1). Such primes are
\(1\bmod8\). For any one of them, exchange its allocation between
a prime element \(\pi\) and its conjugate. If its exponent is odd,
the allocations differ. The coefficient of \(\sqrt{-2}\) in \(\pi\)
is even, so \(\pi\) and its conjugate agree modulo four. The swap
preserves the requirement that the second coordinate be two modulo
four. We count elements up to sign and conjugation, which is equivalent
to positive pairs. With at least two odd exponents, swapping just one
gives a fixed-point-free involution even after this identification.
Since N is nonsquare, an odd count therefore requires a single
odd exponent.

For a primitive representation all its prime divisors must split,
and every power must lie entirely on one of the two conjugate prime
elements. If an exponent is even then the full power has an even
second coordinate as well, by squaring. Swapping that entire power
also preserves the odd-y condition. With two or more distinct prime
divisors the same free involution applies to the primitive pairs.
The proper-power exclusion and (2) prove the first claim.

## What the screen establishes

For odd \(p\ne5\) with \(p=1\bmod4\), choose \(i^2=-1\bmod p\).
By (1) the two possible hits satisfy
\[
        50j=2t-5\ \pm i(t-5/t)\pmod p.
\]
For \(p=3\bmod4\) a hit would require \(Q=5\bmod p\) and
\(5\ell=2t\bmod p\). The first condition is also necessary for a
collision of the two split roots. At five, \(j=4\bmod5\) is the
unique hit by direct substitution.

Through \(T=71582789\) the sieve checked all 4,205,683 primes and
found two distinct roots at each of 2,102,479 split primes other than
five. There were no hits at inert primes. Each root was rechecked in
the defining polynomial for N. The independent sieve used \(a=\pm i b\)
instead. Both implementations give SHA-256
`0436d04605a331b718cf9b19e09c04ca849a3f9d6be33ed86c422e178ab111e6`
on the surviving mask, in increasing j packed low bit first.

A further check verified
\(\gcd(5\ell^2-4,5\ell-2t)=1\) for all 15,252,215 survivors, using
only a 63-bit modulus for each. Any simultaneous zero of a and b
at a prime other than two or five forces \(Q=5\) and \(5\ell=2t\)
by their linear combinations, hence would divide that gcd.
Conversely these two congruences force both coordinates to vanish.
The original sieve already excluded five. This removes singular
roots from consideration for square divisibility on the surviving
list. In one replay the native sieve used 1.56 CPU seconds and the
additional check 5.41.

The first survivor is \(j=3,\ell=31\), with
\(N=(t^4-124t^3+4803t^2+5)/5\). Its 332,192,810-bit integer was also
constructed directly and checked against the primorial through
\(2^{20}\). Its primality remains open.

### Why all surviving representations have odd y

The coprimality check also rules out even y in **every** representation
of a survivor. With \(i=a/b\bmod N\), the Jacobi symbol of \(1+i\)
is \(-1\) by the reciprocity calculation in (2). Both b and \(a+b\)
are units since \(\gcd(a,b)=1\) and N is odd. Each prime divisor of N
splits in the Gaussian integers. If N has a representation in
\(\mathbb Z[\sqrt{-2}]\), its inert prime divisors in that ring occur
to even exponents and contribute one to the Jacobi symbol.

Each remaining prime \(p\equiv1\bmod8\) has a representation
\(p=x_p^2+8y_p^2\). Allowing both classes modulo 16 gives
\[
 \chi_p(1+i)=2^{(p-1)/4}i^{(p-1)/4}
 =\left(\frac{2}{x_p}\right)(-1)^{(p-1)/8}=(-1)^{y_p}.
\]
The second equality follows by applying \(\chi_p\) to
\(x_p/(2y_p)\), a square root of \(-2\). The last uses
\((x_p^2-1)/8=(p-1)/8-y_p^2\).
When multiplying \(x_p\pm2y_p\sqrt{-2}\), the y coordinates add
modulo two, since each real part is odd. Odd scalar factors preserve
that parity. The product of the characters is therefore \((-1)^y\)
for any allocation, proving the claim. A direct check found zero
even-y representations among the 61,689 controls below \(2^{22}\)
with \(N=1\bmod16\) and a coprime Gaussian pair of the required shape.

## Computing requested bits

Over the binary field put
\(\Delta(z)=\sum_{x>0,\ x\text{ odd}}z^{x^2}\) and
\(\psi(z)=\sum_{s\ge0}z^{s(s+1)/2}\). Then
\(A(N)=[z^N]\Delta^9\) by squaring three times in the second factor.
There are two useful ordinary products. Put
\[
 F_c(z)=\psi(z)\sum_{u\in\mathbb Z}z^{16u^2+cu},\qquad c=9,11 .
\]
At N choose the sign of x so \(x=11\bmod32\), since
\(x^2=N-8y^2=57\bmod64\). At 25N choose \(x=9\bmod32\).
Five is inert in \(\mathbb Z[\sqrt{-2}]\), so the pairs at 25N
are exactly those at N scaled by five. Thus
\[
 A(N)=[z^{(N-129)/64}]F_{11}
     =[z^{(25N-89)/64}]F_9 .
\]
Indeed put \(x=32u+c,\ y=2s+1\). For every requested subset S of
survivor indices (1) gives the **one-coefficient** formula
\[
 \bigoplus_{j\in S} A(N_j)=
 [z^{((Q-5)^2-89)/64}]\ F_9(z)
        \sum_{j\in S}z^{-(Q/64)(2t-5-50j)^2}.                 \tag{4}
\]
The Laurent polynomial depends on the mask. All other factors and
the requested exponent are fixed. Equation (4) uses ordinary pairs.
For primitive counts direct pair generation can check the gcd.

### A positive shift and the limits of cancellation

The unscaled product gives a second way to combine the labels. Put
\[
 R=Q/8,\quad w_j=j(2t-5-25j)/2,\quad B=(N_0-129)/64 .
\]
The \(w_j\) are distinct nonnegative integers, since one of the
two factors in the numerator is even and the expression increases
throughout the range. Expanding \(N_0-N_j=8Qw_j\) gives
\[
 \bigoplus_{j\in S}A(N_j)=
 [z^B]\ \psi(z)\left(\sum_u z^{16u^2+11u}\right)
                         \sum_{j\in S}z^{Rw_j}.                 \tag{5}
\]

Multiplying the mask in (5) by **either** series first produces
no cancellations through degree B. In the square series two equal
shifted exponents would imply
\(R\mid(u-v)(16(u+v)+11)\), hence \(R\mid u-v\).
The retained indices have \(|32u+11|<Q/2\), so \(u=v\) and the
shifts agree. For triangular indices s and h a collision requires
\(2R\mid(s-h)(s+h+1)\). The factors have opposite parity and
\(s+h+1<2R\) because \(2s+1,2h+1\le\sqrt{N_0/8}<Q/4\).
Again only identical terms coincide.

At prize size each label retains at least \(\lfloor Q/40\rfloor\)
square terms by taking \(|32u+11|\le2Q/5\), and at least \(Q/16\)
triangular terms from \(2s+1\le Q/8\). The lower bound on \(N_j\)
in (1) covers both ranges. Explicitly listing either intermediate
product therefore takes exponential space. This argument allows
implicit computations and cancellations in the final coefficient.

The replay multiplied the mask by the square series before combining
it with the triangular series. Equations (4) and (5) both agreed with
the independently counted parities on 38 masks at \(q=14\) and 48
at \(q=16\), including a mask of four primes whose contributions
cancel in the final sum.

### Direct enumeration

The replay computed only the requested parities in two ways. For
each positive odd y up to \(\sqrt{N_{\max}/8}\), solve
\(x^2=1-8y^2\bmod Q\). There are two possible positive roots below
\(Q/2\), complementary to \(Q/2\). Compute their norms and retain
only hits on requested positions. The first version uses a root
table. The second lifts inverse square roots by
\(r\mapsto r(3-(1-8y^2)r^2)/2\), with precision growing from h
to \(2h-1\), and uses binary search on the requested positions.
It keeps a fixed page and the list of targets in memory.

| q | Labels | Odd y visits | Ordinary hits | Primes | Table ms | Paged ms | FLINT ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 3 | 237 | 0 | 0 | 0.086 | 0.103 | 0.007 |
| 16 | 13 | 5,141 | 4 | 4 | 0.160 | 0.202 | 0.006 |
| 20 | 51 | 81,443 | 6 | 6 | 2.102 | 2.809 | 0.026 |
| 24 | 205 | 1,325,708 | 26 | 22 | 35.466 | 43.113 | 0.044 |

These controls use all odd \(\ell<t/2\) satisfying the integrality
congruence at each even q from 12 to 24. The table shows four of
seven runs. All 407 labels agreed between the two implementations,
and all 54 primes matched the primitive parities. The ordinary test
flagged seven extra composites. A literal count and both compressed
products agreed through \(q=18\). A separate scan of all 74,988
numbers below \(2^{22}\) with \(N=1\bmod16\) and the prescribed
Gaussian shape caught all 18,521 primes. Its only primitive false
hits were the proper powers 4,913, 912,673 and 1,419,857.

Even the paged implementation visits more than \(2^{q-4}\) odd y
at the prize exponent. Saving memory leaves exponential enumeration.
A practical approach would have to sum many rows implicitly.

## Selection with one proof attempt

Let X count primes and F count ordinary composite hits on the screened
list of size \(C=15252215\). Use the following **unverified assumptions**
on this fixed family, with uncertainty over its unknown arithmetic.
\[
 \mu=E X\ge 110 C/10^9=1.67774365,\qquad
 E[X(X-1)]\le1.30\mu^2,\qquad E F\le\delta=0.029986419 .
\]
The allowance uses twice the [large-square bound](grid_parallel_pelldiskodds.md#large-squares-and-the-resulting-estimate)
per survivor. A composite hit requires \(p^2\mid N\) for some
\(p>T\). At most two nonsingular roots lift to \(p^2\).
The model assumes probability at most \(2/(p(p-1))\) per prime per
survivor. Counting roots does not establish this probability on a
short fixed progression.

Use the [random half and fresh tree](grid_parallel_pelldiskmask.md#a-random-half-and-a-fresh-order)
with \(2^{24}\) leaves after padding with zeros. Ask (4) on a uniformly
random half. If odd, descend that half. Otherwise independently shuffle
the entire tree and descend from its root. At each split query the left
child and follow it when odd, taking the right child otherwise.
This takes at most **25 answers**. For fixed counts \(x,f,\ n=x+f>0\),
each hit is equally likely by symmetry conditional on getting one.
The [miss bound](grid_parallel_pelldiskmask.md#exact-probability-of-missing-all-marks)
gives success at least
\[
    \frac{x}{n}\left(1-\frac{[n\text{ even}]}{2(n+1)}\right).
\]
Give this expression value zero at \(n=0\). The replay verifies two
minorants \(x(a-b(x-1))-23f/80\) with
\[
       (a,b)=(41/80,23/240),\qquad (37/112,59/1680).
\]
It checks every \(x\le10,\ f\le3\). At larger x either quadratic
is nonpositive, and for the checked x both are at most \(4(23/80)\)
before the penalty, covering \(f\ge4\). Take expectations, using the
first pair up to \(\mu=30/13\) and the second up to \(10/3\).
The resulting concave quadratics have their minima at endpoints.
Above \(10/3\), use
\((5/6)(\mu/(1+1.30\mu)-\delta/2)\) by Cauchy–Schwarz and
\(x/n\ge[x>0]-f/2\). The smallest bound is **50.0542%**, rounded down.

If all individual flags were available, uniform selection among
ordinary hits instead gives 52.6435%, or 53.3932% on primitive hits
with the same prime assumptions, by the [integer-count bound](grid_parallel_pelldiskmid.md#chance-of-selecting-a-prime-with-one-proof).
On reduced inputs the selection code consumed 95 exact subset sums
in 23 small groups and proposed 21 primes. These controls check the
algorithm only. They do not validate the prize-size count model.

## Cost of the final proof

Equation (2) implies \(2^{5(N-1)/4}=-1\bmod N\) for every prime
label. Conversely the congruence forces the order of two at every
prime divisor to be divisible by \(2^{q-1}>\sqrt N\), proving
primality. The test matched FLINT on 19,749 reduced labels including
1,015 primes. The [signed schedule](grid_parallel_pelldiskmidnineproof.md#generating-and-saving-the-residue)
uses \(2q-3=332192809\) squarings and at most 94 modular doublings
or halvings. The [saved checkpoint](grid_parallel_pelldiskmidnineproof.md)
adds **92,818,596** independent verification squarings. The total
of 425,011,405 squarings allows at most 74.200 ms each averaged over
365 days before selection and other overhead. At an illustrative
40 ms per step the remaining budget averages 581,421 seconds per
masked sum, or 0.953 seconds per survivor for a full list computation.
The GPU rate and the cost of evaluating (4) remain unmeasured.
