# A planted pair after full wheel cancellation

## Protocol · 2026-12-18

Replace the [two-prime center](quadratic_line_radius_wheel_support.md)
by the very exceptional pair that caused the
earlier selector failures. For \(X=2^{166096417}\),
\(B=2^b,\ b=110731000\) or \(136000000\), take
\[
  d=1+Bi,\quad e=1+Bj,\quad i=j=1\bmod8,\qquad
  v=de-N_t\in(-X^2/2^{20},0).
\]
Force all shifted products \(m_s=N_s+v\) to
have three odd primes of exponent one, including
the center. Predict an even split-pair count
at every slope but **one extra selector bit**
at the center. Require only one exceptional
pair there and charge every other possible
exception using a fixed divisor count for
each \(i,s\). Try to force \(v_3(v)=r\) and
\(8P\mid v\) at every center, including
depth zero and \(3\mid u\). Check the shifts
for removing the terminal pair, with the
three-unit condition applied before deletion.

* Test the numerical targets of more than
  \(2^{62450000}\) distinct nonzero coefficients
  per tag through depth 30 million at the first
  precision, and \(2^{34030000}\) through
  depth 16 million at the second. Use
  \(3\cdot8192\) fresh primes below \(2^{29}\)
  by a central binomial coefficient estimate.
  Check every rounding allowance, both gcd
  tests, optional wheel, exchange multiplicity,
  phase and all 32 output bits. No target powers.
* For odd \(a=17,\ldots,33\) take
  \(b=\lceil(2a+6)/3\rceil\), all
  \(i,j=1\bmod8\) with \(1+Bi\) in
  \((X/2,X)\), \(0<1+Bj<2X\), unequal
  \(i,j\) and \(de<X^2\). Use \(U=1,3\),
  both centers \(t=1,3\) and all odd slopes
  through seven giving products in range.
  Compare every exceptional pair with direct
  factor enumeration, including both signs,
  the planted change in the selector sum,
  the signed divisor bound on inactive \(j\)
  and a perturbation of the low precision.
  Seek an example where exchanging the two
  marked factors would double-count a coordinate.
* At odd \(a=153,\ldots,165\) use the first
  eligible one-step miniature conductor through
  127 and \(U=P\) or \(3P\). Check the actual
  CRT at both centers in the two-slope batch,
  a wider interval \(v\in(-X^2/256,0)\) and
  \(r=0,1,2\). Take six small primes avoiding
  the input constants, assign three per slope
  and use a sieve on the second powers. Check
  the exceptional-pair quadratic equation at
  every slope without factoring the large
  products. Compare all permitted product
  lifts with the sign test and the predicted
  coefficients. Bound the trial counts before
  any larger replay. Use one low-priority
  thread, no cloud or accelerator.

### Additional alias control

The first CRT examples had no positive unwanted
products inside the actual box window. Keep the
same height range and centers but drop two
ternary levels at the miniature heights. Use
the first single zero-free wheel prime through
4,096, and require at least one off-center
product lift. Check the offset sign at every
lift as well as failure of keeping its phase
unmasked. This is a product-level check,
before any cancellation between orientations.

## Uniform result including the original field

Fix the full [weighted expression](quadratic_line_radius_wheel_support.md)
at the 889-prime choice \(P\),
\(h=3^{209590335}\). In particular keep both
terms of the weight \(D(d)(1+a_P(d)+a_P(e))\),
all allowed signs and every tag. Write
\(a=166096417,\ X=2^a,\ A=X-1,\ U=Lu\)
and \(N_s=A^2-XU^2s^2\). At each listed depth
take the relative trace to the power basis of
degree \(H=h/3^r\). The result holds for
**all seeds** and for each of the 8,192 centers
\(t\), including \(r=0\) and \(3\mid u\).

| \(b\) | Range of \(r\) | Distinct coordinates per center, more than |
| ---: | ---: | ---: |
| 110,731,000 | 0 to 30,000,000 | \(2^{62456521}\) |
| 136,000,000 | 0 to 16,000,000 | \(2^{34107996}\) |

Each indicated index is prime to three, and
its value is \(\omega^{-1}\beta_t\). Thus
each remaining field element has full degree.
For both rows one may impose the additional
low-bit restriction \(de=1\bmod 2^c,\ 3\le c\le b+1\).
The same result holds with both factors also
required coprime to \(ALu\) and to all primes
through \(2^{20}\), keeping the trivial pair.
The following terminal-deletion variant uses
just the original unit conditions and optional
low-bit test.

On deleting all trivial pairs, replace the tag
by \(\beta_t+\sum_{s\in S}\beta_s\), where
\(S\) contains the entire list for \(r\ge1\),
and those \(s\) with \(N_s=N_t\bmod3\) for
\(r=0\). In each case the resulting tags span
the entire 32-bit space. Consequently the
same numerical bounds for a single center
hold on the support of **any nonzero binary
linear projection** of the coefficients.

### The deliberately exceptional pair

Let \(B=2^b,\ Z=X/B=2^z\). Take
\[
 d=1+Bi,\quad e=1+Bj,\qquad
 i,j=1\bmod8,\quad X/2<d<X,\quad
 -X^2/2^{20}<v=de-N_t<0.
\]
Write \(m_s=N_s+v=de+\Delta_s\) with
\(\Delta_s=XU^2(t^2-s^2)\). Then \(1<m_s<X^2\)
and \(m_s=1+2B\bmod8B\). Require each \(m_s\)
to have three different odd prime factors of
exact exponent one. Such an integer is nonsquare
and has an even number of unordered split pairs,
by the [eight-choice count](quadratic_line_radius_wheel_isolate.md).
The ordinary orientation selects one member of
each pair with both factors outside
\(\{\pm1\bmod B\}\), and selects just the
product itself on the trivial pair.

Any other exceptional pair has a representation
\[
       m_s=(1+Bx)(1+By),\qquad xy>0
\]
with signed nonzero \(x,y\). Both are negative
when the two positive factors are \(-1\bmod B\).
The signed sum satisfies
\[
 x+y=(m_s-1)/B\bmod B,\qquad |x+y|<8Z^2 .
\]
This bound follows from
\(|x+y|\le2|xy|\) and
\(m_s\ge(B-1)^2|xy|\). We also have
\(0<i+j<3Z\) and \(32Z^2<B\) at both
precisions. Thus \(x+y-i-j\) is the unique
centered representative \(c_s\) of
\(\Delta_s/B\bmod B\). In particular \(c_s\)
is independent of \(i,j\). Put
\(k_s=(\Delta_s/B-c_s)/B\). The exact integer
relations are
\[
 x+y=i+j+c_s,\qquad xy=ij+k_s,\qquad
                (x-i)(y-i)=k_s-ic_s .
\]

At the center both constants vanish, forcing
\(\{x,y\}=\{i,j\}\). The two planted factors
are unequal because of the three primes of
exponent one. They are **both selected** by
the actual trailing-bit rule. This one
exceptional pair changes the even count to an
odd answer. In particular, simply dropping both
orientations of this proper exceptional pair
would leave the same parity.

For \(s\ne t\), impose \((d,XU)=1\).
The last right side is nonzero. If it vanished,
\(\Delta_s=Bc_s(1+Bi)\), hence
\(d\mid t^2-s^2\), impossible since
\(0<|t^2-s^2|<2^{28}<d\).
For any actual exception \(|c_s|<8Z^2+3Z\)
and \(|k_s|\le Z^2+1\), since
\(|\Delta_s|<X^2\) and \(|c_s|<B/2\).
Therefore \(|k_s-ic_s|<17Z^3\).
At fixed \(i,s\) each signed divisor \(x-i\)
determines \(y-i\) and then \(j=x+y-i-c_s\).
The [explicit divisor estimate](quadratic_line_radius_occupancy.md)
gives
\[
 \log_2\tau(|k_s-ic_s|)
       <(3z+5)/26+356000.
\]
The bound uses only the general prime-sum
part of that estimate. Its application to a
shorter interval elsewhere is unnecessary.
With \(T=\lceil(3z+5)/26\rceil+356000\),
fewer than \(2^{T+14}\) potential \(j\)'s
cover both signs and all 8,191 other slopes.

### Supplying the parameters

Choose three fresh primes \(q\) for each slope,
**including the center**, all between \(2^{20}\)
and \(2^{29}\) and outside the divisors of
\(ALu\). The central binomial coefficient of
order \(M=2^{29}\) is at least \(2^M/(M+1)\).
The contribution of each prime is at most
\(\log_2 M=29\) bits since at each prime
power the difference of factorial valuations
contributes at most one. Hence
\[
 \pi(2^{29})\ge(2^{29}-30)/29 .
\]
Subtracting \(2^{20}\) and at most
\((a+\lceil a/2\rceil)/20\) larger prime
divisors of \(ALu\) leaves over four million
available. Just 24,576 are used.

There are \(2^{z-4}\) possible \(i=1\bmod8\)
in the required interval. Sieve \(d\) for
coprimality with \(ALu\), the small primes and
every chosen \(q\). The same
[one-class sieve](quadratic_line_radius_wheel_support.md)
leaves more than \(2^{z-4-29}\) choices.
For each such \(i\), choose \(j\) by CRT.
In addition to \(j=1\bmod8\) require
\[
 \begin{array}{ll}
 v=0 &\pmod P,\\
 v=3^r &\pmod {3^{r+1}}\quad(r\ge1),\\
 v=N_t &\pmod 3\quad(r=0),\\
 de+\Delta_s=0 &\pmod q\quad(q\ \text{chosen for }s).
 \end{array}
\]
These are linear in \(j\) with unit coefficient
\(dB\) at every odd modulus. The prescribed
center is a unit at three even for \(r=0\)
because \(N_t=1,2\bmod3\). It is a unit at
\(P\) since it equals \(A^2\bmod P\).

The real interval for \(j\) has length
\(X^2/(2^{20}dB)>2^{z-20}\).
Writing
\[
 R=\left\lceil(r_{\max}+1)\log_2 3\right\rceil,\qquad
 E=z-20-3-12645-24576\cdot29-R,
\]
we get at least \(2^E\) consecutive lifts.
Sieve \(e\) for the same small primes and
divisors of \(ALu\) outside the fixed CRT
moduli. On each \(q\) remove the single
residue of the lift parameter giving \(q^2\mid m_s\).
The slope of \(m_s/q\) there is \(dB\) times
the CRT step divided by \(q\), a unit.
No coprimality of \(e\) to the \(q\)'s is
required. In particular the three central
primes must divide \(e\).
There are fewer than \(2^{28}\) sieve primes
in each application, and the same 255-term
Bonferroni cutoff applies.

| \(b\) | \(z\) | \(R\) | \(E\) | \(T\) |
| ---: | ---: | ---: | ---: | ---: |
| 110,731,000 | 55,365,417 | 47,548,877 | 7,091,168 | 6,744,318 |
| 136,000,000 | 30,096,417 | 25,359,402 | 4,011,643 | 3,828,664 |

Subtracting all inactive exceptions leaves
more than \(2^{E-29}-2^{T+14}>2^{E-30}\)
choices of \(j\) per \(i\). A repeated product
has the same unordered planted pair by the
center uniqueness proof. Thus the exponent
after charging exchange is
\((z-4-29)+(E-30)-1\), giving the two counts
in the statement.

### Every other lift and every tag

At index \(H+v/3^r\), any term must have
product \(m_s+8hk\). All nonzero \(k\) are
removed by the [wheel displacement identity](quadratic_line_radius_wheel_support.md).
At \(k=0\) each surviving pair carries the
same phase \(\omega^{-1}\). The chosen center
is a unit at three, and dropping any inactive
product by a unit test preserves its zero.
With the base unit conditions the surviving
slopes are exactly \(S\). Hence deleting the
trivial pair changes the sum by exactly the
specified XOR. Distinct displacements give
distinct indices since \(-h<v<0\), and every
index is prime to three by the exact valuation.
This proves the field and coordinate statements,
using the rank checks in the replay below.

The count concerns the stated selector and
the coefficient-wise applications of a fixed
linear bit. The alternative range test \(d<e\)
would count the planted pair once and invalidate
this witness. Changing the order of a direct
calculation can avoid constructing the exhibited
coordinates. In fact the very next relative
trace discards those with index prime to three.

## Replay and price

The [replay](quadratic_line_radius_wheel_plant.py)
checks both exponent rows with 128-bit interval
logarithms, and rank 32 and shift nonmembership
on lists of lengths 8,192, 2,731 and 5,461.
An independent prime-researcher checked the
center uniqueness, exceptional divisor bound,
sieve hypotheses, exponent arithmetic and shifts
by pencil. In particular the bound on \(c_s\)
is only needed when there is an exception.
Combining terminal deletion with additional gcd
restrictions would require controlling which
inactive products disappear.

On the small products all 3,977 planted pairs
changed the selector parity relative to counting
split pairs once. There were 680 in-range
reversals. Testing the two signs by literal
division on 47,724 inactive products gave
153 exceptions, 109 with the negative sign.
The lower-precision control had 17 collisions.
The full central divisor lists were used only
on these small examples.

For the larger CRT examples we tested the
signed sum and discriminant for exceptional
pairs, the assigned prime valuations and the
wheel signs, with the parity supplied by the
proof. At drop one three heights gave 36
examples, six inactive products removed at
three, 17 second-power rejections and 66
product lifts, all at offset zero. At drop
two seven heights gave 84 examples, 14 removed
at three and 57 second-power rejections. The
characters rejected all 440 unwanted offsets
among 594 lifts. This second pass tests signs
at the product level even where a product has
no pair in the boxes.

The M4 used 1.03 CPU seconds, 1.10 wall
seconds and 62,308,352 bytes peak RSS through
drop one. The additional drop-two call used
.51 CPU seconds, .62 wall seconds and
58,982,400 bytes. The script now includes
both calls in one invocation. Run it with
the [one-thread command](quadratic_line_supply.md)
and this script's filename.

At 320 decimal GB/s one bit per occupied
index for just one tag under the first bound
takes more than \(2^{62456454}\) years.
This rules out explicitly listing these
coefficients within the [batch budget](quadratic_line_radius.md).
Computing coordinate zero directly remains open.
No target candidate, predictive training,
GPU or cloud job was used.
