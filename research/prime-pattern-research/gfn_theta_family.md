# A shared restriction on the last possible occupied circle bin

## Protocol before checking · December 21, 2026

Use the [minimum-bin theorem](gfn_circle_minimum.md#the-minimum-over-any-number-of-prime-factors)
and the [height bound](gfn_circle_large_shift.md#a-sufficient-height-bound-for-every-composite).
Let \(X=2^hW>0\) for odd W and \(N=X^2+1<2^H\).
When the full count is odd and N composite, write
\(1+iX=(A+i2^v d)(u+i2^{v-1}t)^2\) for odd A,d,u,t
and \(t>0\), in the case \(2\le v<h\).
The parameter v is the minimum occupied full bin.

* Predict a residue of \(R=tA-2du\) depending only on v,
  h, d and t that can be used for **every** X with the
  same shift. Require at most one R in a symmetric interval
  covering every row in the physical strip when
  \(2h>H/2+4\) and \(4v>H/2+6\). Derive a bound on the
  number of possible X per tuple. In the special case
  \(d^2t=s^3\) expect no such row if \(2^v>s^3+s\)
  and the unique residue representative is \(3s\).
  Require an explicit improvement from \(J=\lfloor(H+3)/6\rfloor\)
  to \(J-1\) at shift 48 at the physical height.
* Use every even X from 8 through 16,384. Compute its full
  ordinary count with proven small prime factors, keeping
  every composite with an odd count. For each relevant row
  find A,d,u,t with direct Gaussian division and independently
  check v by enumerating the positive circle points. Check
  the congruence, all integer size bounds, and the two real
  identities for both signs of d. Test the odd cubic lift
  with direct enumeration modulo each \(2^b,\ 1\le b\le10\).
  Seek counterexamples to a forced equality \(R=3s\) when
  the uniqueness condition is absent. Retain a missed
  control as a negative result. On every row with
  \(2h>H/2+4\) and \(4v>H/2+6\), use the smaller
  bound without changing H. Require a prime and a composite
  in the high-shift panel. All labels are scaled mathematical
  checks, with no classification training.
* Separately test each even base from 6 through 96 at
  exponent four, then 4 through 18 at exponent eight,
  screening out proper divisors through 32. For larger
  scaled positive cases use \((A+i2^v d)(u+i2^{v-1}t)^2\)
  with \(2\le v\le8\), odd \(1\le u<3\cdot2^{v-1}\),
  odd \(1\le t\le7\) and odd \(|d|\le63\). Compute A
  from the real part, require it integral and X positive
  with \(h>v\). Verify the formula on all, without using
  primality of the constructed norm. Count ordinary
  examples meeting the uniqueness and cube conditions.
* Price the number of odd pairs at the top five physical
  levels. For a larger tail consider computing a cube root
  once per independent argument. Time a small pilot on
  \(a=9\) through \(2^{20}\) bits if needed. Stop when
  the work exceeds a few local CPU seconds. No exhaustive
  scan of the physical list or target-size primality
  computation. A reduced formal degree alone has no
  credited campaign benefit.

## Refinement after the first checks

An extra exploratory assertion tried using
\(v\le\lfloor H/6\rfloor\) with just \(4h>H+8\),
dropping the lower bound on v needed for the strip.
It failed at \(X=32,\ H=11,\ v=2,\ N=5^2\cdot41\).
The corrected run retained the short exception and
tested the uniqueness bound only within its assumptions.
None of the small genuine or constructed rows attained
that bound. Test the residue proof independently on
integer tuples before imposing the full norm. For
\(4\le v\le20,\ h=v+2,\ldots,3v,\ 1\le t\le9,\)
odd t and positive odd d through 31, use every odd
residue of the cubic lift selected by the single-root
rule and compare the signed representative with its
explicit inverse-power formula. Check the uniqueness
test against the two adjacent lifts on each side.
For the full physical shift perform a small GMP pilot
at \(2^{18},2^{19},2^{20}\) bits on \(d^2t=9\).
Use the direct inverse-power root on every small control.
Only extend to larger widths if the timing justifies it.

## One congruence shared by an entire strip

Put \(l=2^{v-1},\ Y=u^2+l^2t^2\). Use the signed Gaussian
factorization in the protocol. It exists for every composite
of odd full count in the [sufficient height range](gfn_circle_large_shift.md#a-sufficient-height-bound-for-every-composite).
Absorb the sign into the factor over the unique odd-multiplicity
prime and choose the sign of its square cofactor's root to give
\(t>0\). Real and imaginary parts give
\[
 A(u^2-l^2t^2)-4l^2dut=1,\qquad
 X/(2l)=Aut+d(u^2-l^2t^2).
\]
Hence
\[
 X(u^2-l^2t^2)=2l(dY^2+ut).
\]
The sign of d determines whether \(|u|>lt\), since
\(Y\ge2l|ut|\). For size bounds observe
\(\sqrt N=\sqrt{A^2+4l^2d^2}\,Y\), strictly between X
and \(X+1\). Thus
\[
 2l^3|d|t^2\le X,\qquad 2l^2|R|t\le3X,\qquad R=tA-2du.
\]
Indeed \(l^2|A|t^2<\sqrt N\) and
\(2l^2|du|t\le\sqrt N/2\). Round the strict bound
\(2l^2|R|t<3\sqrt N<3X+1\) down using integrality.

Write \(P=tA,\ Q=du\), so \(R=P-2Q\). The imaginary part
gives \(u(P+Q)=X/(2l)+dl^2t^2\). The real part gives
\(PQ^2=d^2t+l^2d^2t^2(P+4Q)\). Consequently
\[
 R^3-27d^2t=(P+Q)^2(P-8Q)+27l^2d^2t^2(P+4Q).
\]
Since u is odd,
\[
 \boxed{R^3\equiv27d^2t\bmod 2^m,\qquad
                 m=\min(2(h-v),2v-2).}
\]
This squares the available precision in the sense of
doubling the exponent \(h-v\) until the second term limits it.
Cubing is a permutation of the odd residues modulo a power
of two by the odd derivative or the group order.

Suppose the entire strip satisfies
\[
                   4h>H+8,\qquad 8v>H+12 .
\]
Then \(2^m l^2=2^{\min(2h-2,4v-4)}>4X\), so
\(|R|<2^{m-1}\). One signed root fixes R **for every X
in this strip at given \(v,|d|,t\)**. A proposed R with
\(2l^2|R|t>3X_{\max}\) excludes the entire tuple.
For the remaining cases the real part requires
\[
      (2Q+R)Q^2-d^2t=(6Q+R)l^2d^2t^2 .
\]
This cubic has at most two distinct integral roots since the
sum of its three complex roots with multiplicity is
\(-R/2\), a noninteger. Each integral Q gives at most one
positive X, because the two simultaneous choices of sign for
d and \(u=Q/d\) give opposite X while \(A=(2Q+R)/t\)
is fixed. Thus **at most two X per absolute pair** can
be ambiguous with that minimum bin. This is a bound on
distinct inputs before requiring primality of the Gaussian
prime norm or matching the power form of X.

## Cubes and the improved shift-48 clip

Suppose \(d^2t=s^3\) for a positive integer s. Then
\(s\le|d|t^2\) and \(6s\le3X/l^3<2^m\) in the strip.
Uniqueness gives \(R=3s\), so the last cubic factors as
\[
         (2Q-s)(Q+s)^2=3(2Q+s)l^2d^2t^2.
\]
All factors except \(Q+s\) and l are odd. Thus \(Q+s\)
is nonzero and a multiple of l. Also \(2Q+s\) divides
\(4(2Q-s)(Q+s)^2\), which reduces to \(-2s^3\) modulo
\(2Q+s\). Hence
\[
                    2l\le |2Q+s|+s\le s^3+s .
\]
But \(s^3+s\le2(|d|t^2)^2\le X^2/2^{6v-5}\). Therefore
**\(7v>H+5\) excludes every cube pair** under the strip
conditions.

For the [shift-48 inventory](gfn_clipped.md#supply-and-independent-checks),
\(h=100663296,\ H=333192839,\ J=55532140\). All three
inequalities hold at \(v=J\), where
\[
          (|d|t^2)^2<2^{H-6v+4}=8 .
\]
The only admissible odd product is one, a cube pair. Thus
the first odd bin of an ambiguous composite is at most
**55,532,139**. Pooling all higher indices into bin
55,532,140 gives the same prime criterion. For an even
ordinary count the interior still has odd cardinality. For
an odd ordinary count on a composite the first occupied
bin remains below both the pool and the endpoint at h.
The argument does not assert that bin J itself always
vanishes on a general composite.

The same proof gives \(v\le\lfloor H/6\rfloor\) for
\(H\ge36,\ 4h>H+8\) and odd-count composites. Indeed
any larger v satisfies \(v>H/6\), hence the two remaining
strict inequalities and \(H-6v+4\le3\). The original
height condition \(N<2^{6h-2}\) follows as well. The
shift-27 and shift-four physical families do not satisfy
the additional high-shift assumption here.

| v | Upper bound on \(\lvert d\rvert t^2\) | Absolute pairs | Cube pairs | Remaining pairs |
| ---: | ---: | ---: | ---: | ---: |
| 55,532,140 | 2 | 1 | 1 | 0 |
| 55,532,139 | 22 | 12 | 1 | 11 |
| 55,532,138 | 181 | 110 | 5 | 105 |
| 55,532,137 | 1,448 | 885 | 13 | 872 |
| 55,532,136 | 11,585 | 7,124 | 27 | 7,097 |

These are discrete upper bounds from \(\sqrt{2^{H-6v+4}-1}\)
rounded down. The next four bins together allow at most
16,170 ambiguous inputs over the entire strip, before any
additional mandatory exclusions. No assumption on the
distribution of the roots enters this count.

## Checks and cost

Run the [single-thread checker](gfn_theta_family.py) with
the cached environment.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with gmpy2==2.3.2 --python 3.12 python -B -u gfn_theta_family.py
~~~

* The consecutive panel had 8,189 inputs, 1,297 primes and
  278 odd-count composites. Gaussian division and direct
  circle enumeration agreed on the minimum for all 278.
  Sixty met the valuation hypothesis for the congruence,
  with 11 positive and 49 negative d. The high-shift
  subset had five primes, 33 composites and four odd-count
  composites, including the short failure at X equal to 32.
* The two distinct exponent panels after the same through-32
  screen gave 15 primes among 36 fourth powers and one
  among four eighth powers. Neither contained an odd-count
  composite. The constructed panel gave 64 further valid
  Gaussian identities, with 23 positive and 41 negative d.
  All four observed cube pairs on the combined panels
  failed the forced equality outside the uniqueness bound.
  The positive strip-exclusion claim rests on the proof.
  Its strongest size hypotheses had no matching scaled
  ambiguity in either panel.
* The direct lift passed 1,023 small odd residues. A separate
  GMP precision-doubling lift matched 31,280 roots computed
  by the inverse exponent of three, including the adjacent
  signed representative checks. For an odd root x of a
  known through k bits, take
  \(x'=x+2^k ((a-x^3)2^{-k}x/(3a)\bmod 2^b)\) for
  \(b\le k\), using exact division by \(2^k\) before
  the odd modular division. The derivative condition proves
  correctness through \(k+b\) bits.
* For \(a=9\) the measured lift alone used .00123, .00223
  and .00475 CPU seconds at 262,144, 524,288 and 1,048,576
  bits. At \(v=J-1\), checking just the first 55,532,160
  bits of R is sufficient to reject a tuple whose signed
  representative there exceeds the height bound. A survivor
  would require more work. Scaling the last time by
  \(n\log n\) gives about 3.6 CPU seconds for 11 distinct
  lifts at this width. This is an order-of-magnitude
  extrapolation with unmeasured memory and multiplication
  effects. No large lifts were run. The number of pairs
  grows approximately eightfold per further bin.

The failed, corrected and extended runs on the Apple M4
used .07, .17 and .33 CPU seconds, .13, .18 and .38 wall
seconds respectively. Total .57 CPU / .69 wall seconds,
peak RSS 48,939,008 bytes. No GPU, cloud or label training.
The proof and the full-width cost extrapolation await
external review. Reducing the degree by one lowers the
shared-word union bound on 6,151,504 screened inputs by
\(6{,}151{,}504/2^{64}\), about \(3.335\cdot10^{-13}\).
The [annual budget](gfn_circle_large_shift.md#annual-performance-requirement)
of 6.295648 seconds per input including the prior proof
and replay reserves still lacks an evaluator. The separate
[matched campaign](gfn_wave_valuation.md#results-at-the-two-matched-budgets)
stays at 112,812.853202 T4-years for .500088250031 modeled
discovery and proof probability. Credit zero time saved.
A decisive improvement would require excluding many bins
at once or using the shared cubic without listing each pair.
