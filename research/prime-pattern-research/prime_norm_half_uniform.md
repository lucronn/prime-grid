# Uniform counts at the second dyadic lift

## Protocol · 2026-12-19

Count every solution on a rectangle of the signed
[secant congruence](prime_norm_half_straddle.md) for a
single normalized target, then sum over any progression
of targets. The previous [lift concentration](prime_norm_concentration.md)
used a weighted interior and a random high target word.
Try to obtain a deterministic two-sided estimate on
the actual signed box, at both \(T^2\) and \(4T^2\)
with \(T=2^{110730954}\). Include coincident targets
and an arbitrary stride. Charge the remaining cost of
finding the points on the exact level.

* At primitive dyadic frequencies predict one stationary
  phase class and an explicit constant-amplitude formula,
  retaining the short quadratic sum at the end. Check
  the phase using both the stationary coordinates and
  a square-root expression, including odd and even
  conductors, nonstationary frequencies, negative
  representatives and high bits of the target.
* After splitting the first frequency into progressions,
  predict that the fifth Taylor coefficient of this phase
  has valuation exactly \(-1\). Test the signed coefficient,
  the precision threshold of the fifth-degree expansion,
  finite differences with arbitrary added linear phase,
  and the geometric progression after four differences.
  Compare with deleting the final quadratic sum or
  using a cubic or quartic expansion. Require cancellation
  uniform in every possible linear phase and every
  start of an incomplete interval.
* Check full Fourier transforms of the dyadic graph by
  direct tables at small precisions and selected frequencies
  above the stationary threshold. Compare inversion
  against direct counts on translated rectangles.
  Check short boxes, wrapping, negative endpoints,
  repeated slopes and absence of the final factor four.
  Verify the exact power-of-two denominator histogram
  in the last differencing step on complete small cubes.
  Reject any identity on one discrepancy. Use integer
  bounds for all physical margins. No fitted prime
  rates or production labels.
* Aim for absolute discrepancy below \(2^{p-p/128+100}\)
  for \(110730947\le p\le111019983\) and coordinate
  lengths at most \(2^{166096420}\). These parameters
  were selected by preliminary exponent arithmetic.
  The dyadic test itself is a necessary condition.
  Distinguish the cost of explicitly streaming survivors
  from the possible cost of aggregating them implicitly.

## The uniform estimate

Write \(k=166096420,\ 110730947\le p\le111019983\),
\(T=2^p,\ q=T^2\), and
\[
 G(r)=2r^2+r,\qquad H(y)=24y^2+9y .
\]
Let \(I,J\) be any two integer arithmetic progressions
of **odd step**, each of length at most \(2^k\). Origins,
signs, steps and lengths are arbitrary. For every integer
target \(A\) the count of pairs in \(I\times J\) satisfies
\[
 \boxed{\displaystyle
 \left|\#\{G(r)+H(y)=A\bmod q\}
            -\frac{|I|\,|J|}q\right|<2^{p-p/128+100}.}     \tag{1}
\]
The bound is simultaneous over all of these choices.
For \(A=A_0+iD,\ 0\le i<n\), sum (1) over the
slots. Multiply both the main term and the error by
\(n\), even if \(D=0\bmod q\). The price of any
cancellation between slots is unnecessary for this
estimate. Requiring a fixed residue modulo three in
either variable amounts to changing its odd step.
Keeping two allowed residues costs two copies of the
error. The same applies to any prescribed odd
wheel class, with an absolute error that need not
be smaller than its main term.

On the full signed rectangle the lengths are
\(2^{k-2}\) and \(2^{k-3}\). The main term per slot
is \(2^{2k-5-2p}\). For \(T=2^{110730954}\),
the relative errors are below **\(2^{-864958}\)**
at \(T^2\) and **\(2^{-864955}\)** at \(4T^2\);
the second uses (1) at \(p+1\). The main terms
are \(2^{110730927}\) and \(2^{110730925}\).
These conclusions require no randomness in the
address, no GRH and no approximation to the
prime distribution. At every slot, even a rectangle
of side \(2^{k-400000}\) on both axes has relative
error below \(2^{-64950}\) at either precision.
Many narrow bands around the real arc still have
a vast deterministic population.

The [first-order test](prime_norm_residual.md)
writing \(r=i+Tu,\ y=j+Tv\) is exactly the
congruence in (1) for \(j\) determined by \(i\)
modulo \(T\). The [extra secant bit](prime_norm_half_straddle.md)
uses \(4T^2\). Thus the theorem counts the actual
linear survivors, including the correct initial
carry and all upper coordinate lifts.

## Complete phases

Let \(e_m(u)=\exp(2\pi i(u\bmod2^m)/2^m)\) for
a 2-adic integer \(u\). Define \(F\) by
\(H(F(r))=A-G(r)\) over \(\mathbb Z_2\). Both
quadratics are bijective on every dyadic quotient
with odd difference quotients. Write
\[
 S_m(a,b)=\sum_{r\bmod 2^m}e_m(ar+bF(r)).
\]
For a primitive frequency pair at least one of
\(a,b\) is odd. Both must be odd for a nonzero
sum, by translating \(r\) by \(2^{m-1}\).
For \(m\ge5\), further require \(a=b\bmod4\).
In this case put
\[
 \begin{gathered}
 W=12a^2+b^2,\qquad C^2=(93+96A)/W,\qquad
 bC=9\bmod16,\\
 \xi=(aC-1)/4,\qquad \eta=(bC-9)/48,\qquad
 \phi(a,b)=\frac{CW-12a-9b}{48}=a\xi+b\eta .
 \end{gathered}
\]
The specified root exists uniquely. Indeed
\(12a^2/b^2=12\bmod32\), so the square of \(bC\)
is \(17\bmod32\), the square of 9. For \(V=9+16u\)
the quotient \((V^2-81)/32=9u+8u^2\) permutes
every dyadic ring. Also \(aC=1\bmod4\).
Completing squares gives
\(12(4\xi+1)^2+(48\eta+9)^2=93+96A\).
Hence \(F(\xi)=\eta\) and
\(a-b(4\xi+1)/(48\eta+9)=0\).

For \(g=\lceil m/2\rceil\), the exact formula is
\[
 S_m(a,b)=e_m(\phi(a,b))
 \begin{cases}
   2^{g+1}e_3(3b),&m=2g,\\
   2^g(1+e_2(3b)),&m=2g-1 .
 \end{cases}                                               \tag{2}
\]
To see this, define \(\theta(r)=(4r+1)/(48F(r)+9)\).
Its difference at two arguments has valuation exactly
two plus that of their difference. The numerator
difference has this valuation and the denominator
difference has two more powers of two. Split the
summation into classes modulo \(2^{m-g}\). The
lift within a class is linear through \(m\) bits,
since its quadratic error has valuation at least
\(2(m-g)+1\). Thus only classes with
\(a-b\theta(r)=0\bmod2^g\) contribute. This
requires \(a=b\bmod4\) and leaves exactly
\(r=\xi\bmod 2^{g-2}\).

Write \(r=\xi+h\) with \(h=2^{g-2}j\).
Substitution into the defining quadratic gives
\[
 F(\xi+h)=\eta-(a/b)h
          -\frac{2+24(a/b)^2}{48\eta+9}h^2
             \pmod {2^m}.
\]
The correction to the linear lift has valuation
at least \(1+2v_2(h)\); using it again in the
quadratic term first affects valuation at least
\(5+3v_2(h)\ge m\). After multiplication by
\(b\) the quadratic coefficient divided by two
is \(3b\bmod8\). The four or two remaining classes
give exactly (2). In particular
\(|S_m(a,b)|=2^{m/2+1}\) at every contributing
primitive frequency. The phase and the amplitude
factor in (2) depend only on the indicated residues.

## Uniform cancellation over one frequency

Fix an odd \(b\), any odd 2-adic unit \(u\) and an
arbitrary 2-adic linear coefficient \(\lambda\).
For \(m\ge128\) and any interval \(I_0\) of consecutive
integers we claim
\[
 \left|\sum_{\substack{a\in I_0\\ua=b\bmod4}}
     e_m(\phi(ua,b)+\lambda a)\right|
 \le 2^{9-m/256}\bigl(|I_0|+2^{m/4}\bigr).                 \tag{3}
\]
In particular \(u\) can be the inverse of an odd step.
No alignment between the frequency window and a
power of two is needed.

### Why order five works

At an admissible argument \(a\), the change of the
square-root part \(CW\) at \(a+h\) is given by
multiplication by
\[
              \left(1+\frac{24ah+12h^2}{W}\right)^{1/2}.
\]
For \(h\) divisible by 16 this selects the same
root branch. Each coefficient in the series for
\(\phi(a+h,b)\) has valuation at least \(-4\).
Indeed the binomial coefficient of order \(j\)
has valuation \(-j-v_2(j!)\ge-2j\), paid for by
the perturbation coefficients before division
by 48. The first five coefficients, starting
at the linear term, are
\[
 \frac{aC-1}{4},\quad
 \frac{Cb^2}{8W},\quad
 -\frac{3aCb^2}{2W^2},\quad
 -\frac{3Cb^2(b^2-48a^2)}{8W^3},\quad
 \frac{27aCb^2(b^2-16a^2)}{2W^4}.
\]
In particular the fifth has valuation **exactly
\(-1\)** at every admissible frequency.

Take \(\ell=\lceil3m/16\rceil\). Within any one
class of the summation variable modulo \(2^\ell\)
the actual increment \(h\) of the first argument
is \(2^\ell u j\). All terms of degree at least
six vanish modulo \(2^m\) since \(6\ell-4\ge m\).
This leaves a polynomial of degree five in \(j\),
with leading coefficient of valuation \(5\ell-1\)
including any unit \(u\). Four finite differences
at jumps \(h_1,\ldots,h_4\) leave a linear phase
whose slope, divided by \(2^m\), is
\[
        c h_1 h_2 h_3 h_4/2^P,\qquad
             c\text{ odd},\qquad P=m-5\ell-2.
\]
The extra three bits arise from \(v_2(5!)=3\).
Here \(m/16-7\le P\le m/16-2\), \(P\ge1\).
Put \(B=2^P\). Importantly \(2^\ell B\le2^{m/4}\).

### Fourth differences on a short interval

For one polynomial progression of length at most
\(B\), denote the exponential sum by \(U\).
Four iterations of differencing and Cauchy–Schwarz
give
\[
 |U|^{16}\le (2B)^{11}
 \sum_{|h_1|,\ldots,|h_4|<B}
    \left|\sum_{j\in I_{\bf h}}
           \exp(2\pi i\,c h_1 h_2 h_3 h_4 j/B)\right|.
\]
After each difference intersect the interval with
its translate, so the remaining interval has length
at most \(B\). The powers of \(2B\) follow
\(0,1,4,11\) by squaring and charging the number
of previous shifts. Any constant phase disappears
in absolute value.

Each residue tuple occurs at most 16 times.
For fixed first three residues put
\(d=\gcd(B,h_1h_2h_3)\). Varying the fourth
visits each multiple of \(d\) exactly \(d\) times.
At zero use \(B\), elsewhere use the geometric
bound \(B/(2\min(j,B-j))\) for frequency
\(j=1,\ldots,B-1\). The sum over that fourth
residue is at most \(B(d+1+\log B)\).
Since \(d\le\prod_{i=1}^3\gcd(B,h_i)\)
and the mean of \(\gcd(B,h)\) over a period is
\(1+P/2\), this implies
\[
               |U|^{16}\le2^{16}B^{15}(P+1)^3.
\]
Here \(P+1<2^{28}\), hence \(|U|\le2^8 B^{15/16}\).
Split each residue progression into consecutive
intervals of length at most \(B\). There are
at most \(|I_0|/B+2^\ell\) pieces. Substituting
the bounds on \(P\) proves (3).

## Returning to the clipped rectangle

For \(I\) put
\(V_I(a)=q^{-1}\sum_{r\in I}e_{2p}(-ar)\), and
similarly for \(J\). Fourier inversion gives the
count as \(\sum_{a,b}V_I(a)V_J(b)S_{2p}(a,b)\).
The zero pair gives the main term of (1).

At the other frequencies let \(v\) be their common
power of two, \(m=2p-v,\ Q=2^m\), so the complete
sum is \(2^v S_m(a',b')\) at the reduced primitive
pair. Only odd \(a',b'\) can contribute. For
\(m<128\), use the trivial \(2^{2p}\) complete sum.
Each interval weight has total absolute value
over odd reduced frequencies at most
\(2^{-v}(1+\log Q)\), by the geometric bound
and the odd step. The contribution summed over
all such small conductors is below
\(2^{-2p+280}\).

For \(m\ge128\) fix odd \(b'\). Change the first
frequency variable to the least signed representative
\(a\) of the original progression step times \(a'\)
modulo \(Q\). Then \(a'=ua\) with \(u\) the
inverse unit. The interval weight now consists of
a starting linear phase times the sum of consecutive
phases in \(a\), divided by \(q\). The factor
outside \(e_m(\phi)\) in (2) is constant as \(a\)
varies over the permitted residue and has magnitude
\(2^{m/2+1}\). Write \(A_*=2^{m-k}\).

* At \(1\le |a|\le A_*\) use (3) once for each
  integer in \(I\), absorbing its linear phase.
  The resulting bound on the weighted phase sum
  is at most
  \(2^{-v}2^{9-m/256}(2+2^{k-3m/4})\).
  This range may be empty.
* Elsewhere split positive and negative frequencies
  separately into dyadic ranges \(R\le |a|<2R\)
  with \(R\ge\max(1,A_*)\), trimming the initial
  range if necessary. Sum the geometric progression
  in the interval weight first. The two endpoint
  phases are linear and the remaining multiplier
  is \(1/(1-e_m(-a))\), divided by \(q\).
  Before division its supremum plus total variation
  on either signed range is at most \(2Q/R\):
  the real part is constant and the imaginary part
  is a monotone cotangent. Partial summation using
  (3) therefore costs at most
  \(8\cdot2^{-v}2^{9-m/256}(1+2^{k-3m/4})\)
  per scale including signs and endpoints.

There are at most \(m\) scales. The second interval
weight has absolute sum at most
\(2^{-v}(1+\log Q)\). Including the full magnitude
\(2^{v+m/2+1}\) of (2) and using \(m<2^{28}\),
the contribution of this conductor is at most
\[
          2^{p-3v/2+80-m/256}(1+2^{k-3m/4}).
\]
Since \(3p/2\ge k\), the last parenthesis is at
most \(2^{1+3v/4}\). The geometric series over
\(v\ge0\) now costs less than four times its
first term. Including the small conductors proves
(1) with slack.

## Implications and price

| \(p\) | Main count per full slot, log base two | Relative error below |
|---:|---:|---:|
| 110,730,947 | 110,730,941 | \(2^{-864979}\) |
| 110,730,954 | 110,730,927 | \(2^{-864958}\) |
| 110,730,955 | 110,730,925 | \(2^{-864955}\) |
| 111,000,000 | 110,192,835 | \(2^{-59922}\) |
| 111,019,983 | 110,152,869 | \(2^{-129}\) |

For instance at \(p=110730954\) the \(2^{22}\)-slot
A row has \(2^{110730949}\) linear survivors to
the stated relative precision. On the same \(T\)
the extra factor four leaves \(2^{110730947}\)
to its own relative precision. The latter exceeds
\(2^{110730946}\) records, or \(2^{110730879}\)
years at one bit per record and 320 decimal GB/s.
Even the exact norm bound of \(2^{13287714}\)
points per slot from the [TF25 wheel](prime_norm_half_straddle.md)
is negligible compared with these counts. The proof
prices explicit traversal of these congruence
survivors. It gives neither the final parity nor
a lower bound for an implicit calculation of that
parity. In particular the absolute error in (1)
is still far larger than one.

The [mixed schedule](prime_norm_half_mix.md) with
4,194,303 and two 1,896,083 slot rows has almost
the same tagged count on its first row. Its
conditional .50336160 floor assumes Dirichlet GRH,
zero prior exclusions, over \(2^{k+377}\) eligible
prime anchors per slope at each slot and a reader
fitting 16,197,109–17,720,243 seconds after setup,
input, reserve, primary T4 proof and independent
signed replay. The estimate here is unconditional
for each slot but supplies no such reader. The
[direct calendar](prime_near_precision.md) remains
139,017–159,354 years for 50% on one M4 thread
and one T4 under the reference assumptions.

## Verification and controls

Use [prime_norm_half_uniform.py](prime_norm_half_uniform.py)
with the [single-thread runner](prime_norm_half_jump.md).
All 252 exact cyclotomic comparisons passed using
the relation \(X^{2^{m-1}}=-1\), including 144
failures from omitting the final quadratic phases.
The independent transforms agreed at all 195,840
primitive frequencies and 48 signed or wrapped
rectangle inversions. The Taylor check covered 2,484
values and 324 terminal linear phases. Dropping
the fifth term failed 1,512 times, stopping at
degree three failed 2,349 times and shortening
the progression precision failed 54 times.
All 139,808 differencing products matched the
gcd distribution. The miniature row means agreed
on 136,000 anchors with arbitrary and repeated
steps. Replacing the \(4T^2\) test by its earlier
version changed 23,370 recorded single-slot counts
in the repeated panels. These are arithmetic tests
of the derivation, without fitting or extrapolating
small-instance prime rates. The one low-priority
M4 run used .57 CPU seconds, .63 wall seconds and
54,099,968 bytes peak RSS. No GPU or cloud was used.
