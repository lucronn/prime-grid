# A single sparse Euler numerator for low bits of the ordinary circle

## Protocol before the first replay · December 21, 2026

On the [25-bit progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
test whether all ordinary circle queries through five
bits can use the same sparse denominator as the earlier
[divisor sum](word_sigma.md). The simpler candidate for
a nonsquare \(N=1\bmod 2^s\), \(s\ge8\), is
\[
 A(N)\equiv\frac{9\sigma_1(N)-\sigma_3(N)}{16}
 \equiv-[q^N]\frac{(7D+3D^2)E}{20E}\pmod {32},
 \quad D=q\,d/dq,\quad E=\prod_{m>0}(1-q^m).
\]
Use exact formal power series, including the power of
two lost to division. Compare one weighted read against
five parity reads on the same 32 addresses. Include
a packed parity control that computes the selected
index without five independent scans.

* Improve the polynomial in \(x=(d+d^{-1})/2\) by
  interpolating the reciprocal square root on actual
  squares \(y=((d-d^{-1})/8)^2\) at \(0^2,\ldots,(h-1)^2\).
  Predict sharp uniform precision \(4h-1\) for h through
  five. Compare Taylor truncation at zero, test losses
  at the next bit, and allow imprimitive representations.
  Cross-check all odd residues through the claimed widths
  using symmetry or a direct scan. Keep h equal to five
  for transfer. Control the precision needed to replace
  a reciprocal by the actual complementary divisor.
* For Euler powers one and three generate exact rational
  polynomials of the derivatives divided by the original
  series. Use the Ramanujan differential equations and
  a triangular change of basis to recover the required
  divisor moments. Require a single sparse numerator in
  either case through degree five, or exhibit the first
  degeneracy. Check the first weight with a cusp term.
  Determine the extra binary precision of these integer
  numerators and whether any weight choice avoids it.
* Compare with a direct positive odd-even circle count,
  a literal divisor sieve, the signed Jacobi derivative
  using the two complementary classes modulo twelve
  and direct integer series. Use finite consecutive
  ranges with explicit negative controls for small
  shifts and squares. Check complete small parity and
  affine masks at multiple strides including the first
  and last position and intermediate scales. Count
  sparse terms and real operations before extrapolating
  to a 100-million-digit input. Reject a claimed speedup
  if it depends on enumerating a physical prefix or
  a free reciprocal lookup.

Only low-priority one-thread M4 checks, target under
two CPU seconds plus audits. No GPU, cloud, fitted
rates or physical prime labels.

### Independent alternatives before the rational pilot

A second derivation uses powers of five and exact
Lagrange interpolation at \(x_j=(5^{2j+1}+5^{-2j-1})/2\).
Test a uniform \(4h-1\) bound for all h by a centered
recurrence, avoiding any assumption about Taylor ties.
At h equal to two check the particularly short lift
\[
 A(N)\equiv (13\sigma_1(N)-5\sigma_3(N))/16
     \equiv [q^N]\,(D-3D^2)E/(4E)\pmod {128}.
\]
Test the first possible truncation errors at each h,
including h equal to seven where the direct Taylor
tail has tied valuations. Compare both Jacobi masks
and a direct generating function for the ordinary
integer coefficients. Track guard bits at every stage.

### Joint signed series before the second check

The [15-query decoder](gfn_theta_line_circle_local.md)
needs a signed final answer. Try the alternate form
\(x^2+8y^2\) with sign \((-1)^y\). For \(N=1\bmod16\)
and \(N=2\bmod3\) predict the signed count at
\(t=(N-1)/16\) equals
\[
       [q^t] E(q)\sum_{j\in\mathbb Z}q^{12j^2+j}.
\]
Replace Euler's signs by positives to obtain the
ordinary count on the same form. Check both against
actual representations, including square content, and
a separate division by two at twice the target index.
Use the same signed product for all queries. For the
first digit of 1,024 ranks use tags \(0,1,2,4\bmod8\)
on the four classes, identifying a class up to sign,
then a signed nine-bit moment on the chosen class.
For the first digit condition on small prime divisors
as in the five-bit analysis, now requiring one modulo
eight. Require .500087571661 at .99 with all earlier
debits. Check every unsigned and signed address,
ordinary products, wrong orientations and lower widths.
Charge a packed simultaneous parity read if individual
records are available. Compare exact scans on small
admissible boards and price their physical growth.
For the ordinary quotient compare two sparse ratios
when weight twelve introduces a cusp term.

### Refinement before running the signed tests

Use zero through \(d-2\), then d, as the d signed
addresses modulo \(2d\). This exchanges an odd tag
for the most divisible nonzero tag. At d equal to
four this is the proposed initial tag. Test d equal
to 256 with either the ordinary affine tags or this
one extra endpoint. Tighten the split product below
\(2^u\) by bounding the unsigned and three signed
products at that endpoint directly using the same
small initial product. Compute the joint error by
the maximum threshold along the shared address path.
Include the 512-slot one-sum control and the failed
two-digit 14-call alternative. Verify sharpness of
the last address treatment. Compare a full literal
prefix stream with computing masks on separate scans,
on the same data. The point is to price any sharing
that is actually available before a physical run.

## Odd powers of divisors give four more bits per term

Use the [signed divisor formula](gfn_theta_line_circle_signed.md#signed-count-at-the-same-inverse-entries)
for the ordinary number A of positive odd-even Gaussian
pairs. On our nonsquare inputs the two members of each
divisor pair have the same sign \(\chi_4(d)\). This
includes noncoprime pairs. Write
\[
 x=(d+d^{-1})/2,\qquad u=(d-d^{-1})/8 .
\]
These are binary integers for odd d. One has
\(x^2=1+16u^2,\ x=\chi_4(d)\bmod8\). In particular
\[
 \chi_4(d)=x\sum_{j\ge0}(-4)^j\binom{2j}j u^{2j}.
\]
The root chosen in the binomial series is one modulo
eight. Coefficient orders are \(2j+s_2(j)\) for
binary digit sum \(s_2\). Through h equal to five
the h-term Taylor truncations have worst precisions
3, 5, 8, 9 and 12 bits. At \(u=1\), take
\(d=4+\sqrt{17}\) with root one modulo eight. In
each case only the first omitted term has the lowest
order.

Instead interpolate the series in \(u^2\) through
\(0^2,\ldots,(h-1)^2\). Each omitted monomial
has error divisible by
\[
 \prod_{i=0}^{h-1}(u^2-i^2)
 =\frac{(2h)!}{2}\left(\binom{u+h}{2h}+
                        \binom{u+h-1}{2h}\right).
\]
This follows by multiplying the consecutive factors,
then by continuity on binary integers. Division by the
monic product gives integral quotient polynomials.
The extra order is at least \(2h-s_2(h)-1\).
Through five this proves \(4h-1\) bits. Multiplying
by x yields an odd polynomial of degree at most
\(2h-1\) in x, hence a linear combination of the first
h odd symmetric powers. At seven the Taylor orders
of terms seven and eight tie. A different construction
settles sharpness at every h.

### A centered recurrence and its upper limit

Set \(a_j=5^{2j+1}\), \(x_j=(a_j+a_j^{-1})/2\),
\(0\le j<h\), and
\[
 c_j=\prod_{\ell\ne j}\frac{1-x_\ell}{x_j-x_\ell},
 \qquad F(z)=\sum_j c_j (a_j^z+a_j^{-z})/2 .
\]
Chebyshev interpolation at one gives \(F(z)=1\)
for \(|z|<h\). With T the shift in z,
\[
 P(T)=\prod_j(T-a_j)(T-a_j^{-1}),\qquad P(T)F=0 .
\]
The polynomial is monic, reciprocal and binary integral.
Each \(a_j-1\) has order two, so \(P(1)\) has order
\(4h\). Center the recurrence at zero. The endpoints
give \(2(F(h)-1)=-P(1)\). Propagation in each
direction now gives \(F(z)=1\bmod 2^{4h-1}\)
for every integral z. The powers of five are dense in
one modulo four by \(v_2(5^{2^j}-1)=j+2\).
Taking limits and changing sign handles all odd d.

For **any** rational combination of these h symmetric
powers, a uniform error divisible by \(2^{4h}\) is
impossible. The centered errors occur in identical
pairs except at zero, where the middle coefficient
of P is even by reciprocity and \(P(1)\) even.
The recurrence would force \(2^{4h+1}\mid P(1)\).
This sharpness concerns the pairwise symmetric-power
approximation, with no claim for arbitrary readers.

The differences \(x_j-x_\ell\) have order
\(5+v_2(j-\ell)+v_2(j+\ell+1)\), by factoring
\((a_j-a_\ell)(a_ja_\ell-1)/(2a_ja_\ell)\).
Each numerator \(1-x_\ell\) has order three. Thus
\[
 v_2(c_j)=-2(h-1)-v_2((h-1-j)!(h+j)!).
\]
Replacing \(d^{-1}\) by \(N/d\) costs at worst
\(1-\min_j v_2(c_j)\) bits of the shift s. For
s at least that guard plus the desired precision,
summing over pairs gives the uniform formula
\[
      A(N)=\tfrac12\sum_j c_j\sigma_{2j+1}(N)
                    \pmod {2^{4h-1}} .
\]
The [arithmetic check](gfn_theta_line_circle_euler.py)
takes h through nine, checks the sharp error at
\(d=5^h\), and replays all 262,144 odd representatives
at 19 bits with a guard before division.

## Two short quotients

For h equal to two, \(c_1=-25/936\). Change it
to \(-1/8\) or \(-5/8\), keeping \(c_0+c_1=1\).
The differences have respective orders −1 and 1
and multiply \(4x(x^2-1)\), divisible by 64.
This gives the five- and seven-bit formulas
\[
 \frac{9\sigma_1-\sigma_3}{16},\qquad
 \frac{13\sigma_1-5\sigma_3}{16}.
\]
Both numerator polynomials \(9d-d^3,13d-5d^3\)
have even derivative for odd d, so changing the
reciprocal to \(N/d\) preserves the formulas at
\(s\ge8,10\), respectively.

Put \(S=-DE/E=\sum_{n\ge1}\sigma_1(n)q^n\).
The first Ramanujan differential equation gives
\(12[q^N]S^2=5\sigma_3(N)+(1-6N)\sigma_1(N)\).
Also \(D^2E^p/E^p=p^2 S^2-pDS\).
Thus at N the corresponding coefficients are

| Precision | Using E | Using \(E^3\) |
| ---: | --- | --- |
| 5 | \(-(7D+3D^2)E/(20E)\) | \(-(9D+D^2)E^3/(60E^3)\) |
| 7 | \((D-3D^2)E/(4E)\) | \(-(D+D^2)E^3/(12E^3)\) |

The differences from the divisor expressions are
\(18(N-1)\sigma_1\) for E or \(10(N-1)\sigma_1\)
for its cube, divided by 80 or 16 respectively.
The same shifts suffice. Euler has coefficients
\((-1)^j\) at \(m=j(3j-1)/2,\ j\in\mathbb Z\).
Jacobi's cube has coefficients \((-1)^j(2j+1)\)
at \(m=j(j+1)/2,\ j\ge0\). At seven bits, doubling
the numerator multiplies each base term by
\(-m(3m-1)/2\) or \(-m(m+1)/6\), respectively.
Odd denominators are units. Carry one extra bit
in the series quotient and halve the chosen even
answer once, also for an integer-weighted sum.

An independent exact alternative extends the
[binary derivatives](prime_norm_window_dissections.md#the-two-derivatives).
For \(c=1,5\) use
\[
 Q_c=\sum_{j\in\mathbb Z}(-1)^j q^{6j^2-cj},
 \quad U_c=-\sum_{j\in\mathbb Z}j(-1)^j q^{6j^2-cj}.
\]
Insert \(z^j\) in the first sum. Jacobi's triple
product has z-dependent factors \(1-zq^d\) and
\(1-z^{-1}q^d\) on \(d=6-c,6+c\bmod12\)
respectively. Taking the negative logarithmic
derivative in z at one weights their divisors
by +1 and −1, precisely \(\chi_4(d)\) in the
indicated classes. For \(N=5\bmod12\) each pair
has one member in each of the two sets of classes
\(\{\pm1\}\) and \(\{\pm5\}\). Therefore
\([q^N]U_c/Q_c=A(N)\) exactly for either c.
This version needs no extra binary digit.

## Higher derivatives and the first two cusp terms

For \(p=1,3\) form \(R_{p,j}=((24D+p)^j E^p)/E^p\).
Start at one and iterate \(R_{p,j+1}=(24D+pE_2)R_{p,j}\)
with normalized Eisenstein series \(E_2,E_4,E_6\).
Their derivatives are
\((E_2^2-E_4)/12,(E_2E_4-E_6)/3,(E_2E_6-E_4^2)/2\).
The checker expands in rational polynomials, equating
every monomial of weight \(2j\). Columns are
\(D^{j-k}E_{2k}\) and the same derivatives of
the cusp forms \(\Delta E_4^a E_6^b\) at k equal
to 6, 8, 9, 10, 11, 12 and \(\Delta^2\) at 12.
Here \(2a+3b=k-6,\ b=0,1\) and
\(\Delta=(E_4^3-E_6^2)/1728\).
The normalized Eisenstein polynomial at each weight
is determined by its constant term and the first
one or two positive coefficients as needed, using
the classical level-one modular form basis and
\(-4k\sigma_{2k-1}/B_{2k}\) with Bernoulli number
\(B_{2k}\).

At the selected positive coefficient the derivatives
on each column contribute \(N^{j-k}\). Replace this
power by one and charge s for the **largest** binary
denominator of any affected scaled column and the
divisor-pair guard. Back substitution from the highest
weight matches each divisor term and cancels the
cusps. At k equal to 6, 8, 9, 10 and 11 the two by
two determinants for the highest divisor and cusp
terms have orders 16, 21, 16, 16 and 16. At 12 the
two cusp columns alone have determinant of order 52.
Their exact cancellation forces both highest-degree
multipliers to zero, so this rational construction
cannot also recover \(\sigma_{23}\) there. This
does not bound a modular cancellation or a different
denominator.

| h | Useful bits | Extra bits on E | Extra bits on cube | Sufficient s |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3 | 1 | 1 | 4 |
| 2 | 7 | 1 | 1 | 11 |
| 3 | 11 | 5 | 5 | 19 |
| 4 | 15 | 6 | 6 | 26 |
| 5 | 19 | 13 | 13 | 35 |
| 6 | 23 | 16 | 16 | 42 |
| 7 | 27 | 20 | 20 | 50 |
| 8 | 31 | 22 | 22 | 57 |
| 9 | 35 | 29 | 26 | 67 |
| 10 | 39 | 32 | 32 | 74 |
| 11 | 43 | 36 | 36 | 82 |

Through five use either column alone. Above five
use both with E as the first choice at uncoupled
weights. Clear the indicated denominator in each
numerator, compute through useful plus extra bits
and combine with the common shift before dividing.
After removing the irrelevant constant multiple of
the base, each multiplier on a sparse term is a
polynomial in j of degree at most \(2h\). The first
\(2h+1\) consecutive values determine its binary fixed
divisor by finite differences. The base coefficients
are odd. These costs refer to the constructed weights.
At least one extra bit somewhere is necessary in this
rational matching scheme. The coefficient at index
one of the matched series is \(\sum c_j/2=1/2\)
and every derivative's index replacement is exact
there. Integral normalized numerators on every series
would give an integral coefficient.

The 24 differential rows passed 960 independent
Fourier coefficient checks through index 40. A second
derivation using Fourier rows reproduced the extra
precisions. The direct circle, divisor and two exact
Jacobi quotients matched at all 2,006 positive targets
five modulo twelve through 24,065. An early square
control used the wrong expected count. At 25 the
positive pair \((3,4)\) gives one and the divisor
sum gives three, reflecting the axis. Both short
five-bit quotients passed on \(257+768i,\ 0\le i<32\).
Each gave 12 odd positions, affine mass 21 and all
62 aligned dyadic masks. The affine mass is not a
singleton decoder on this dense board. Each seven-bit
quotient passed its eight eligible indices and failed
at 30 targets under the weaker shift-seven condition.

## One product for every signed read

The sparse ratios require a reciprocal. A two-factor
product gives the signed information with no reciprocal.
For \(N=16t+1=2\bmod3\) put
\[
 J(N)=\sum_{\substack{x,y>0\\x^2+8y^2=N}}(-1)^y .
\]
Then
\[
 J(N)=[q^t]E(q)\sum_{j\in\mathbb Z}q^{12j^2+j}
     =\tfrac12[q^{2t}]E(q)E(q^2).
\]
Indeed write \(P_a=a(3a+1)/2,\ u=6a+1,\ v=6b+1\).
From \(P_a+2P_b=2t\) get \(x=(u+2v)/3,\ y=(v-u)/6\).
Then \(x^2+8y^2=N\) and \((-1)^{a+b}=(-1)^y\).
Conversely \(u=x-4y,\ v=x+2y\). Modulo three one
needs \(3\mid x,\ 3\nmid y\), so choose \(y=-1\bmod3\).
Both signs of x work since x is odd. Neither coordinate
is zero. Exactly one sign has \(x=1\bmod4\), equivalent
to a even, and then \(P_a\) even forces \(4\mid a\).
With \(a=4j\), \(P_a/2=12j^2+j\). This proves
both formulas and also the unsigned representation
formula by dropping the signs.

Use \(\mathbb Z[\sqrt{-2}]\), norm Euclidean by
rounding both coordinates with error norm at most
\(3/4\). An odd prime splits precisely at one or
three modulo eight. At norm N the real coordinate
is odd and imaginary coefficient is \(2y\). For a
split prime choose a factor \(a+b\sqrt{-2}\). Its
conjugate changes the total imaginary coefficient
by \(2bc\) up to sign, c odd the real coordinate
of the product of all other factors. This reverses
\((-1)^y\) exactly when b is odd, at three modulo
eight. Signs are invariant under total conjugation
and negation. Counting assignments modulo conjugation
on squarefree inputs gives
\[
 |J(N)|=
 \begin{cases}
   2^{\omega(N)-1}& p=1\bmod8\text{ for all }p\mid N,\\
   0&\text{otherwise}.
 \end{cases}
\]
For a split prime to exponent e the \(e+1\) choices
alternate when it is three modulo eight, so nonzero
mass requires each such e even. Inert primes also
need even exponent. Thus \(J\ne0\) implies a positive
ordinary Gaussian count. The [.000291 square debit](gfn_theta_line_circle_project.md#a-single-ordinary-circle)
already covers all exceptional nonsquarefree cases.

## Joint address costs

Take the [same uniform starts and certificate](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
with \(n=2^{23}\), \(s=112000000\), \(Y=2^{25}\)
and \(W>2^{171700000}\). Use J modulo two on the
13 parity calls. On the 1,024 selected slots use tags
\(0,1,2,4\) on the low two address bits modulo eight.
On the selected 256 ranks use the local index modulo
512, optionally replacing 255 by 256. In general
the folded rule uses \(0,\ldots,d-2,d\) for radix
\(d=2^r\), while the plain rule uses \(0,\ldots,d-1\).
Decode the absolute residue
\(\min(R,(-R)\bmod 2d)\), reversing the tag map,
rejecting a missing tag. The extra bit covers either
prime sign. With only r output bits, there are
\(1+d/2\) sign orbits, insufficient for \(d>2\).

Use the [mixed pair argument](gfn_theta_line_circle_project.md#conditioning-on-the-small-split-divisors)
with split now meaning one modulo eight. Let \(C(l,h)\)
be that reciprocal product. In the [49 bound](gfn_theta_line_circle_local.md#an-explicit-product-bound-for-the-second-digit)
the initial product through \(2^{16}\) is fixed.
At \(u=\lfloor B/(3k)\rfloor,\ k\le10\), use
\[
 C(25,u)^4\le49^4(u/B)e^{.001},\qquad
 C(u,B)^4\le(B/u)e^{.001}.
\]
For the first bound scale the same unsigned upper
envelope at B by \(u/B\) and the endpoint error
ratio, keeping the three L-value upper bounds.
For the second divide the unrestricted and three
signed products at the two endpoints. In both cases
the extra logarithm is bounded by
\[
 \log\left(\frac{1.782(1+\eta)}{1.781(1-\eta)}\right)
 +6\left(\frac{16}{.69314u}+4\cdot2^{-64}\right)<.001,
 \qquad \eta=\frac1{2(.69314u)^2}.
\]
Take the minimum with the direct 49 cap. The resulting
\(K_k\) rounded upward through six are 1, 5.664295,
15.296330, 27.961104, 39.808273 and 48.140765,
then 49. For a nonzero tag a the threshold is now
\(k=r+1-v_2(a)\). At level t of the [shared-path
recurrence](gfn_theta_line_circle_local.md#the-shared-prefix-of-a-prime-and-a-companion)
the number of safe tags is one for \(t=1\), then
\(\min(d,2^{t-2}+f)\) with f one for folded, zero
otherwise. Folding replaces one odd tag by a tag
of order r. Charge each ordered pair at its largest
threshold through the first differing digit.

| Terminal digit widths | Folded | Calls | Pair debit upper | Nominal lower | .99 lower |
| --- | --- | ---: | ---: | ---: | ---: |
| 2, 8 | Neither | 15 | .086835 | .504814 | .501995 |
| 2, 8 | First | 15 | .074355 | .517294 | .514475 |
| 2, 8 | Both | 15 | .074160 | .517490 | .514670 |
| 9 | Yes | 15 | .111879 | .479770 | .476951 |
| 2, 9 | Both | 14 | .150194 | .441455 | .438636 |
| 3, 8 | Both | 14 | .178304 | .413345 | .410525 |

These use the [fresh-column and terminal model](gfn_theta_line_circle_local.md#fifteen-sequential-calls-and-prices)
with .34 concentration, no prior exclusions and all
of the earlier debits. For comparison see the
[weighted product](gfn_theta_line_circle_weighted.md)
and [variable precision](gfn_theta_line_circle_prefix.md).
The two folded digits use 25 answer bits overall,
13 parity and two local queries, versus 23 parity
queries. This cuts sequential calls 34.78% (1.5333×).
With fixed and per-rank parity prices Q,V and full
signed prices including each tag, require
\[
 E_{\rm extra}+13Q+(n-1024)V+
 J_3(1024,1)+J_9(256,4)\le10295930.931\ {\rm seconds}.
\]
This [budget](gfn_theta_line_circle_cofactor.md#price-and-validation)
charges 75 days for generation, reserves, retries and
handoff, 7,390,834.534344016 seconds each for proof
and independent replay and all excess costs.

## Acquisition and controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_euler.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_euler_read.py
~~~

The [second checker](gfn_theta_line_circle_euler_read.py)
matched all 4,096 norms \(N=16t+1,\ 1\le t\le12288,\
t=1\bmod3\) by direct lattice counts and both products.
There were 767 negative coefficients, 510 cancellations
of positive counts and 1,533 wrong values when omitting
the division by two. Of 4,088 signed address tests,
2,018 failed at the lower width. All 27,440 ordered
path counts matched direct enumeration.

For 1,024-slot scaled panels the following numbers
are from one M4 replay, in CPU milliseconds. The prefix
column forms the whole product through the last index
and slices out the slots. The mask column checks
96 separate unsigned, affine and folded-tag queries,
including direct comparisons to the prefix. Both
exclude initial unary generation. These timings compare
work patterns at tiny sizes only.

| H | Euler terms | Other terms | Prefix ms | 96 masks ms |
| ---: | ---: | ---: | ---: | ---: |
| 160 | 286 | 101 | .969 | 21.254 |
| 640 | 572 | 203 | 4.091 | 36.605 |
| 1,120 | 757 | 267 | 7.271 | 43.942 |
| 4,480 | 1,514 | 535 | 32.912 | 86.813 |

All 384 masks agreed, with 3,329 distinct norms
among 4,096 occurrences. The first singleton check
failed because every one of the 128 blocks of 32
had several odd counts. Keeping those blocks, the
added four- and eight-slot controls had 419 and 85
singletons. At width eight all 50 clear signed
paths passed, with 27 errors outside the promise.
Both signs at every planted 1,024-slot position
passed with two nonzero harmless companions. These
are arithmetic controls without any physical rate fit.

At physical size \(t\ge2^{332192804}\). Already
\(1\le j\le2^{166096400}\) in the second unary fits
below t. A term-by-term scan with constant-time
membership would still visit this many terms per
coefficient. A literal Euler quotient prefix would
also need at least \(2^{332192808}\) indices for the
ordinary formulation. When individual ranks are
available a single 32-bit bitmap provides **all**
five parity decisions on a terminal 32-rank block,
as in the [inverse-pair control](gfn_theta_line_circle_signed.md#work-validation-and-limits).
One affine scan saves zero traversals against that
control. There is no physical reader price. Charge
0% campaign saving and 1.0000× against the
[matched model](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

Final M4 runs took 1.23 and .49 CPU seconds, together
1.76 elapsed. Including tests and repeated pilots,
5.37 CPU / 5.78 elapsed, peak 31,621,120 bytes.
The combined final checks met the two-second target.
The full sequence exceeded it. An independent Euler
audit used another .33 CPU seconds, peak 18,366,464
bytes. Small exploratory arithmetic was unmetered.
No GPU or cloud use. Next look for a way to acquire
the signed product on a progression before expanding
either unary, with both preparation and extraction
priced.
