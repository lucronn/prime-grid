# An ordinary parity criterion with no primitive-point restriction

## Protocol before the census and pricing · December 21, 2026

Use the [first occupied bin](gfn_circle_minimum.md#the-minimum-over-any-number-of-prime-factors).
The unresolved odd-count case has \(N=qY^2\) for a prime q,
\(q=g^2+d^2\), g odd and d even. Try using the **known**
representation \(1-iX\) to force a large imaginary part in
the Gaussian square of norm \(Y^2\) whenever
\(v=\nu_2(d)\) is close to \(h=\nu_2(X)\).
Target a deterministic test for *every* prime factor count
when \(N=X^2+1<2^{6h-2}\), with one ordinary histogram,
no gcd, no angular powers and no odd positional sieve.
Predict a possible failure beyond that height. The
prime-researcher checked the proposed inequalities independently.

* Use every even X from 12,290 to 32,768 inclusive,
  discarding no labels. Verify the three bounds for every
  composite with odd full ordinary count by independent norm
  arithmetic. For X meeting the cut, compare actual histogram
  parity without the endpoint to FLINT labels, and compare
  a clipped-bin version to the same labels. Count all
  coordinates and early-exit odd trial divisors. Require a
  collision outside the cut. Include a case with more than
  two distinct primes in the ambiguous set if present.
* Transfer to \(B=2^{27}D,\ L=2^{22},\ X=B^{L/2}\)
  so the physical radix range is the existing squared
  shift-four range. Take 24,000,000 consecutive D from the
  ceiling of \((256\cdot3256033567)^2/2^{27}\). Keep odd
  D prime to three and delete powers of prime exponents
  by exact integer roots. Require at least 7,999,900 distinct
  bases inside the 100-million-digit strip, with no overlap
  with bases squared from the doubled-exponent family.
  Count only the automatic screen through 23 bits. Use an
  independent occupancy sensitivity at 23 bits, nominal and
  .99 density, the same gross target and loss allowances as
  [one verified candidate](gfn_single_tag.md#annual-sensitivity-for-one-deterministic-proof).
  Require enough rows at both densities. Charge generation,
  classification and selection inside the residual allowance.
  Check the order and final arithmetic needed for a proof
  and independent replay, with transfer assumptions explicit.
* Try a single polynomial over a binary extension using a
  shared random evaluation point, with error below .0001 on
  all eight million rows. Compare the full and clipped
  polynomials. Independently compute small coefficients by
  polynomial multiplication over characteristic two and
  literal square enumeration. Test a short semilinear
  equation for the full polynomial series. Predict algebraic
  degree \(4^r\) over the rational function field in the odd
  square series when the nonzero point has degree r over
  the field of four elements. Verify on small fields including
  a proper subfield and check coefficient ranks. Count the
  state size of literal full-extension arithmetic. Do not
  infer a lower bound for single-index extraction from
  the field degree.

## Existing inventory added before computing prices

The [clipped shift-48 census](gfn_clipped.md#supply-and-independent-checks)
already has 6,151,504 survivors through 32 bits in the
height window. It meets the proposed sufficient condition
and has a simpler Proth proof. Include it as the primary
physical comparison and keep the new shift-27 inventory
as a separate arithmetic construction. Use the full annual
time bill of the previous protocol for the new calculation,
including a conservative replay fee. Check actual order
certificates at exponents 4 and 8, shifts 2 through 6,
odd D through 121 coprime to three whenever \(N<F^3\)
for \(F=2^{L\nu_2(B)}\), requiring the small discriminant
check for the cube bound. Include a control outside the
bound where the inference of the multiplier sum fails,
if available. Do not transfer either population's discovery
probability to the other.

## Additional checks after the first two runs

The initial small certificate run rejected a prime when the
formal product was zero. The discriminant condition requires
two **positive** multipliers. Restore the positive-product guard
and keep both the zero and positive cases as regression controls.
The second run found 82 zero-product squares and no
positive-product square in the 298 selected GFN controls.
Use the independently specified 88 two-multiplier examples
inside the cube bound to check positive discriminants directly.

For the series test let the field degrees over two be 4, 6, 8
and 64. Include a proper subfield in the first three and every
nonzero element in the smallest one. Check every even X through
256 by truncated polynomial multiplication and direct enumeration.
Require exact equality of the full and clipped *polynomials with
their respective definitions*, rather than equality between their
evaluations. Test the prime-researcher's sparse parametrization,
the coefficient rank, and the stronger prediction that clipping
leaves algebraic degree only four. Check the clipped expression
by its separate constant-weight tail and by dyadic doubling
of the finite weighted sum. Count compressed operations separately
from the size of a coefficient extraction.

## A sufficient height bound for every composite

For even X put \(N=X^2+1,\ h=\nu_2(X)\), and let H be
any upper bound on the bit length of N. For every interior
positive solution \(a^2+b^2=N\) with a even and b odd
(\(0<a<X\)), toggle the bit indexed by
\(\min(\nu_2(a),J+1)\), with \(J=\lfloor(H+3)/6\rfloor\).
Under the single condition
\[
                 N<2^{6h-2},
\]
**every bit is zero if and only if N is prime**.
Without clipping, the first condition alone suffices.
This statement permits any number of distinct prime divisors.
There is no primitive-point restriction.

A prime has only the endpoint \((X,1)\) in this orientation.
For a composite with even full ordinary count the interior
has odd size, so some bit must be one. Otherwise the
[minimum-bin proof](gfn_circle_minimum.md#the-minimum-over-any-number-of-prime-factors)
gives \(N=qY^2\) with \(Y>1\), q the unique prime at odd
exponent. The smallest full bin of odd parity is
\(v=\nu_2(\Im\pi)\) for a Gaussian prime \(\pi\) above q
with odd real part.

Factor \(1-iX=\pm\pi C^2\) in the Gaussian integers. All
prime powers have one orientation, since the real part is one.
Choose odd real parts for both \(\pi,C\), absorbing a possible
sign, so \(|C|^2=Y\). A real C would give \(Y\mid1\).
Thus \(u=\nu_2(\Im C)\) is finite. In the imaginary part of
\(\pi C^2\) the two summands have valuations v and \(u+1\).
At distinct valuations the lower wins. At equality the sum
has larger valuation. The norm is at least
\((4^v+1)(4^u+1)^2\). This gives three cases.

| Case | Required valuation | Lower bound |
| --- | --- | --- |
| \(v=h\) | \(u\ge h\) | \(N\ge(4^h+1)^3\) |
| \(v>h\) | \(u=h-1\) | \(N>2^{6h-2}\) |
| \(v<h\) | \(u=v-1\) | \(N>2^{6v-4}\) |

Only the last case can occur under the height bound. Since
\(N<2^H\), it implies \(6v\le H+3\), hence \(v\le J\).
The occupied bin at v survives clipping. Since \(h>v\),
the endpoint is in a different bin even if it is clipped.
This proves the test. In particular the
possible tie on the [earlier shift-four grid](gfn_shift_four.md#inventory-and-the-shared-calculation)
would require **both** \(q\ge4^h+1\) and \(Y\ge4^h+1\).
The shift-four grid itself does not meet the sufficient
height bound. Its v and Y restrictions are necessary only.

### Independent finite checks

The [integer checker](gfn_circle_large_shift.py) examined
10,240 consecutive even X from 12,290 through 32,768.
Among the 266 ambiguous composites, 13 had at least three
distinct primes. The below, equal and above cases occurred
52, 150 and 64 times. Direct reconstruction of \(\Im C\)
from \(Y\) and the two possible signs of \(\Re C^2\) verified
all three inequalities. There were 145 full-bin collisions
outside the cut, beginning with
\(12318^2+1=5^4\cdot242773\).

The 384 qualifying X contained 49 primes and four ambiguous
composites. Both the full and clipped parity tests matched
every primality label. The tests used H equal to the exact bit
length, including the boundary where J can equal h. Direct enumeration
used 4,067,968 positions against 616,955 odd divisors with
early exit. Separately the prime-researcher's
[earlier census](gfn_circle_minimum.md#checks-and-cost)
verified the minimum in 134 other ambiguous composites.

## A single output word

Encode the interior bits as the coefficients of a polynomial
\(P_X(t)\) over \(\mathbb F_2\) of degree at most \(J+1\).
Draw a uniform element of \(\mathbb F_{2^{64}}\) once and
reuse it for the whole list fixed before the draw. Every
prime evaluates to zero. At most \(J+1\) elements of the
field give a false zero at any one composite under the theorem.
The chance of even one false zero among M inputs is bounded
by \(M(J+1)/2^{64}\) with no distributional assumption on
the labels. This is a selection rule. A nomination still
receives its deterministic order test and independent replay.
Computing the uncompressed histogram would itself take
6,941,518 bytes if packed at one bit per bin with bin zero
included. No list of the individual solutions is needed
in the definition of the coefficient below.

Let \(\Delta(z)=\sum_{s>0,\ s\ {\rm odd}}z^{s^2}\) and put
\[
 F_\lambda(y)=\sum_{j\ge1}\lambda^j y^{4^j},\qquad
 U(y)=F_1(y),\quad
 G_\lambda(y)=\lambda^{J+1}U(y)+
        \sum_{j=1}^{J}(\lambda^j+\lambda^{J+1})y^{4^j}.
\]
By the Frobenius identity, the requested evaluation is
\[
 P_X(\lambda)=[z^N]\Delta(z)G_\lambda(\Delta(z))
                     +\lambda^{\min(h,J+1)}.
\]
Using F instead of G and the exponent h gives the full
histogram evaluation. This reduction has exactly one
coefficient request, including ordinary count and overflow
in the same word.

### Algebraic cost of the full series

For nonzero \(\lambda\) of degree r over \(\mathbb F_4\),
\[
 F_\lambda+\lambda^r F_\lambda^{4^r}
       =\sum_{j=1}^r \lambda^j y^{4^j}.
\]
Its algebraic degree over \(k(y)\), k an algebraic closure of
the constants, is exactly \(4^r\). All roots are the chosen
series plus constants and the derivative is one. Thus adjoining
the series gives a Galois extension with automorphisms acting
by translations in a binary subgroup A. If A has dimension
\(d<2r\), then the orbit polynomial
\(\prod_{a\in A}(Z+a)=\sum_{i=0}^{d} c_i Z^{2^i}\) is additive,
with \(c_0\ne0\). Additivity follows by adjoining one basis
element at a time, replacing an additive polynomial f by
\(f^2+f(a)f\). Evaluated at the series, this polynomial
is fixed by the group and integral over \(k[y]\), hence is
a polynomial in y.

At \(y^{4^n}\) for all large n its coefficients must vanish,
giving
\[
 \sum_{i=0}^{\lfloor d/2\rfloor}
 c_{2i}\lambda^{-i4^i}(\lambda^{4^i})^n=0 .
\]
The bases are distinct nonzero conjugates since the last i
is below r. The Vandermonde determinant forces \(c_0=0\),
a contradiction. Substituting \(y=\Delta(z)\) retains the
degree over \(k(\Delta)\) since the series is nonconstant.

At \(r=32\) a dense power basis has \(2^{64}\) slots.
Even a single bit per slot exceeds two exabytes. The
prime-researcher supplied a sparse rational parametrization
showing why this is only a limitation on dense arithmetic.
If the minimal polynomial of \(\lambda\) over \(\mathbb F_4\)
is \(\sum_{i=0}^r p_i x^{r-i}\), \(p_0=1\), put
\[
 D(T)=\sum_{i=0}^r p_i T^{4^i},\qquad
 F_\lambda(D(T))=\sum_{j=1}^r
       \left(\sum_{i=0}^{j-1}p_i\lambda^{j-i}\right)T^{4^j}.
\]
All later coefficients cancel by the minimal polynomial.
The derivative of D is one. The degree argument also gives
\(k(D,F_\lambda(D))=k(T)\).

### Clipping and a unary square series

Clipping reduces the degree of G over \(k(y)\) to **four**
for every nonzero evaluation point. The only nonrational
piece is the nonzero multiple of U, whose degree is four by
the preceding proof at \(\lambda=1\). Here \(U^4+U=y^4\).
The finite weighted prefix also has a compact circuit. At
block length b a multiple of r, doubling its length adds
\(\lambda^b\) times its \(4^b\)-th power. This is a stretch
of formal indices when the coefficients are fixed by the
corresponding Frobenius. Binary decomposition uses logarithmically
many such blocks and at most r residual terms.

There is an explicit parameter for the clipped version.
Write \(T(z)=\sum_{s\ge1}z^{s^2}\). Then
\(T+T^4=\Delta\) and \(U(\Delta)=T^4\). At the odd
target degree the remaining coefficient simplifies to
\[
 [z^N]\left(\lambda T^5+
      \sum_{j=2}^{J+1}(\lambda^j+\lambda^{j-1})T^{1+4^j}\right).
\]
Indeed powers divisible by four cannot contribute and
successive coefficients telescope. A term at j is the
ordinary parity for even coordinates divisible by \(2^j\).
Thus the degree reduction does not by itself evaluate
the widely separated products at a single large index.

The [series replay](gfn_circle_series.py) checked 5,376
full or clipped evaluations on 128 even X through 256,
including all nonzero values of the 16-element field
and generators and unit controls at field degrees 6, 8
and 64. It verified the sparse identity, parametrization
tail, predicted coefficient ranks through 32, and two
doublings per evaluation point. The first run used a
Python truth-value test on a FLINT field element. Explicit
zero tests fixed the assertion and pivot checks. A final replay
also matched all 5,376 values by separately multiplying the
unary series and its stretched copies.

## Candidate supply and proof

Use \(L=2^{22},\ B=2^sD\), D coprime to six, \(X=B^{L/2}\),
\(h=sL/2,\ N=B^L+1\). The two populations below are separate.
Both satisfy \(N<2^H,\ H=333192839,\ J=55532140\).

* At **s = 48**, the [clipped inventory](gfn_clipped.md#supply-and-independent-checks)
  gives 6,151,504 distinct survivors through 32 bits.
  It used 44 progression primes and direct modular confirmation,
  leaving the identities of later survivors unknown. Here
  \(h=100663296\) and \(6h-2=603979774\). This calculation
  reuses that census and its independent checks.
* At **s = 27**, \(h=56623104\) and \(6h-2=339738622\).
  The new interval is
  \(5176637983120481\le D\le5176638007120480\). Exactly
  eight million values are coprime to six. The integer-root
  search removed no perfect powers. Directed logarithms at
  both endpoints give 332,192,807 bits and **100,000,000
  decimal digits** for every N. This supplies a compact
  enumeration without materializing those integers. B has
  odd two-adic valuation, excluding overlap with bases
  squared from the \(2^{23}\) exponent. This construction
  used only the automatic screen through 23 bits, since
  the order of B at every prime divisor is \(2^{23}\).
  It makes no claim of a deeper screen or discovery priority.

For a prime the base-three Euler sign must be minus one,
since \(N=5\bmod12\). Write \(F=2^{sL}\). A sign pass
forces every prime divisor to be one modulo F by the order
of three. At shift 48 the [Proth argument](gfn_bases.md#candidate-range-and-measured-supply)
suffices because \(F>\sqrt N\). At shift 27 we have
\(N<F^3\). There could be at most two prime occurrences,
so a composite on a sign pass must have form
\((1+Fa)(1+Fb)\) for positive a and b. Then \(ab<F\)
and \(a+b\le ab+1\le F\). Equality to F would give zero
residue whereas \((N-1)/F\) is odd. Therefore
\[
 S=((N-1)/F)\bmod F=a+b,\qquad P=\lfloor(N-1)/F^2\rfloor=ab.
\]
To certify a sign pass, exclude the case of positive P
and a nonnegative square \(S^2-4P\). The discriminant
has the parity of S when square-rooted, giving two positive
integral multipliers in that case. A zero product is harmless.
This is the elementary cube-bound refinement of the order test.

On the 298 scaled GFN inputs the corrected certificate
matched FLINT with 46 acceptances. There were 216 cases
outside the square bound, and 82 harmless zero products.
The 88 positive-product controls inside the cube bound
had the required sum, product and square discriminant.
Outside the cube bound 2,268 examples gave an aliased sum.
An independent calculation checked the certificates, widths,
supply and prices using all integral exponents for the
perfect-power test and 70-digit decimal arithmetic.

## Annual performance requirement

Use the [single-primary incident schedule](gfn_late_window.md#one-independently-verified-winner).
Transfer its step prices as a sensitivity. For mixed and plain
seconds m and t, respectively, the initial power costs
\((H-sL-1)m+(sL-1)t+51851.492421711598\) seconds.
Keep the entire overhead, 10,800 seconds of setup and
shallow census, 318 protected intervals, eight retries at
\(4625+1.05(2^{20}m+58.055971+21.21948519+3\cdot32.161051)\)
each and 2,911,279.907665 seconds for a separate windowed
replay. The earlier replay cap of 27,071,116 multiplication
slots exceeds both mixed counts divided into 12-bit windows
plus 4,095 entries. The earlier 82-digit constants fit the
new s = 27 radix because its lower endpoint is at least
the square of the earlier base floor. These are cost
assumptions, with no measurements of the altered layouts.
Stop on dispute or exhausted reserves.

| Shift | Fixed historical s | Fixed slower s | Full-word risk bound | Clipped-word risk bound |
| ---: | ---: | ---: | ---: | ---: |
| 48 | 5,190,747.013 | 5,481,887.417 | .000055555525 | .000018518509 |
| 27 | 5,202,812.260 | 5,486,692.205 | .000072249680 | .000024083228 |

For each list in ascending D order take the smallest n with
\(1-(1-p)^n\ge.504091771761+\epsilon\), where \(\epsilon\)
is the unrounded clipped risk on the full list. The
[occupancy model](gfn_size_conditioning.md#conditioning-on-total-size)
uses \(p\simeq c\,b\,e^\gamma/H\), with b the starting
depth and c equal to 1 or .99. It assumes independent
occupancy and transfer to this family. Especially at the
automatic 23-bit boundary there is no calibration of the
many subsequent local factors by this prior. Subtract
the .0040042001 implementation loss and the word risk.
All quotas and the preceding integer were checked with Arb.

| Shift | Density | Rows | Net success at quota | Historical s/row | Slower s/row |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 48 | 1 | 4,100,445 | .500087642905 | 6.430242 | 6.359240 |
| 48 | .99 | 4,141,863 | .500087589169 | 6.365940 | 6.295648 |
| 27 | 1 | 5,705,058 | .500087620488 | 4.619548 | 4.569788 |
| 27 | .99 | 5,762,685 | .500087629419 | 4.573352 | 4.524090 |

The per-input cap is \((31557600-\text{fixed})/n\).
It includes generation beyond setup, data acquisition, word
draw, all auxiliary coefficients, selection, additional
materialization and any additional verification. At shift 27
charge both the discriminant test and its independent
recalculation here. Subtract their total seconds divided by n
to price coefficient extraction alone. The full-list stressed
probabilities after debits would be .643131235462 and
.618300373945 respectively. The first list supplies the
better tested screen and larger headroom.

Literal extraction at one physical input still examines
at least \(2^{166096402}-1\) even interior coordinates.
The univariate polynomial simplifies the required output,
but even writing the dense prefix through N would have
over \(2^{332192806}\) entries. No measured speedup or
prime discovery follows. Keep the [long campaign](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
at 113,261.547 replicated T4-years at .500088250031.
The next test is to contract the unary square series at
the single decimated index, including the cost of all
remaining carry states.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_circle_large_shift.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_circle_series.py
~~~

Three [census and cost](gfn_circle_large_shift.py) runs
and three [series checks](gfn_circle_series.py), including
the early assertions, used 3.86 CPU / 4.09 wall seconds
on low-priority M4 threads, peak RSS 72,761,344 bytes per
process. The independent pricing and extra boundary checks
used .04 CPU / .07 wall seconds. The earlier minimum-bin
checks have their own accounting. No GPU or cloud allocation.
