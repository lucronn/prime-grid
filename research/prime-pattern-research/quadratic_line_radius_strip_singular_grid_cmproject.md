# Price of the last coefficient after moving the common prefix

## Protocol · 2026-12-19

The [paired addition law](quadratic_line_radius_strip_singular_grid_cmlift.md)
has many independent columns before extraction. Test
the one bit at \(Q=4^K\) after keeping just multiples
of \(4q\) in the common factor times the bracket.
Allow the division point \(s\) to move up from
\(s_0=166094307\) to the penultimate address bit
\(h-1\), with \(q=2^s,\ M=2^h,\ W=M/q=2^H\).
Use the actual \(K=166096422,\ h=K-a-3,\ a=21,22\).
At each split let \(b\) be the signed representative
of \(w\) of least absolute value modulo \(4q\). Use
\(w=b+4qA\bmod4M\). Adapt the Laurent formula to
a nonzero common origin by replacing its first
variable by \(t^b\).

Predict three effects. First the \(4q\)-section
can be computed on common offset streams indexed by
signed integers. Second, apart from one exceptional
split with \(b=1-2q\), a large rectangle of the
two-variable coefficients maps injectively to the
indices of the common input at the requested bit.
Prove that for every \(H\ge2\) in the stated range
more than \(2^{61}\) such bits have nonzero multiplier
after all coincidences. Use small exact support
certificates for \(3\le H\le7\), the square series
at \(H=2\), and an explicit check at the exception.
For a first check use the relative masks through
degree 16,383, extending if necessary.

Finally at \(H=1\) predict that a single central
term plus two shifted odd divisor sums give the
exact number. Bound it without a production scan.
Estimate the accessible input bits per second and
the maximum work per bit on the 26-call plan.
In both cases allow the possibility of a different
algorithm that uses the relations among the actual
inputs. Compare with expanding the original numerator.

Use \(s=1,2,3\) then \(4,5\), \(r=K-s=2,3,4\),
all \(1\le H\le r\), every signed low residue and
every relative address. Compare the projected formula
against direct integer counts, exact binary division
of both theta series and the direct convolution.
Check reflection, near-boundary carries, coincidences
and the sign of \(b\). Test the \(H=1\) exact formula
when injective. For a second rectangle test use
\(s\) large relative to \(r\) and a short prefix
of symbolic offsets, avoiding dense \(q\)-length
storage. Reject at any discrepancy. No ranking,
large powers, accelerators or production sieve.

## A movable origin and the projected streams

Let \(D=X+Y,\ K=s+r,\ Q=4^K,\ N=Q/q,\ P=N/(4q)=4^{r-1}\)
and \(B=2P\). Thus \(N=2qB\). Use
\[
 S_A(t)=\sum_{z=A\bmod W}t^{2qz^2+bz},\quad S=\sum_A S_A,\quad
 C_{s,b}=U^s(D R_{s,b})=S\,U^s(t^{(b^2-1)/8}D/L).
\]
The least representative has \(|b|<2q\), so \(S\)
has constant one and all other exponents are positive.
The last identity follows by expanding
\(((b+4qz)^2-1)/8\) and pulling the \(q\)-th power
of \(S\) through \(U^s\). The actual query is
\([t^N]C_{s,b} f_A\) where \(f_A=S_A/S\).

In the [addition law](quadratic_line_radius_strip_singular_grid_cmratio.md)
substitute \(t^b\) for the Laurent variable and
\(t^{2q}\) for \(Z\). This is valid even if \(b<0\)
because each coefficient at Laurent offset \(n\)
has \(Z\)-order at least \(|n|\).
Write \(E_i(t)=R_{H-1,\pm(2i+1)}(t)\), choosing the
sign one modulo four, and \(\alpha=\min(A,W-A)\).
These masks have period \(W\) in \(i\).
For each sign \(\sigma\), define
\[
 V_{\sigma,n}=U^{s+2}(t^{(2q+\sigma b)n} C_{s,b}),\qquad
 J_{\sigma,i}=\sum_{n\ge1}\frac{t^{ni} V_{\sigma,n}}{1+t^{nW}}
                      \quad(0\le i<W).
\]
For \(d=4q,\ (2q+\sigma b)n=dc+e,\ 0\le e<d\),
one obtains \(V_{\sigma,n}=t^c U^{s+2}(t^e C_{s,b})\).
The same shifted sections work for every relative address.
The desired bit is exactly
\[
 [t^P]\left(
   (U^{s+2} C_{s,b})\sum_{j=\alpha}^{W/2-1}E_j(t)
     +\sum_{\sigma=\pm1}\sum_{i=0}^{W-1}
                       E_{i-\sigma A}(t)J_{\sigma,i}(t)
                  \right).                                     \tag{1}
\]
Indeed the powers in each signed Laurent offset are
\((2q+\sigma b)n+4qj\). Pull all series in \(t^{4q}\)
through the section, including the geometric denominator.
This also explains the carry \(c\), which can be large
when the common origin moves.

## Price one bit as a linear functional on its common input

The nonzero coefficients of \(f_A\) at exponents
\(0\le e<N\) correspond exactly to the bits of
\(C_{s,b}\) at \(N-e\) that enter this answer.
We drop index zero of \(C_{s,b}\), known to vanish.
If the other input bits are arbitrary, a deterministic
algorithm reading individual bits needs every one
of these positions. Flipping a single unread bit
reverses the answer. This is the cost model for the
following bounds, after all cancellations in the
multiplier and after final scalar extraction. The
structured \(C_{s,b}\) can have additional relations.

At the two [scheduled root lags](quadratic_line_radius_strip_singular_grid_cmfour.md)
\(a=21,22\), let \(q_0=2^{s_0}\), \(s_0=166094307\).
The start is \(w=1+4q_0 A_0,\ A_0=27+90v\),
\(0\le v<2^{2037}\). We have \(B=2^{2a+5+2H}\)
and \(B\le 2^{4229}\). Except at \(s=s_0+1\),
\[
                        2q-|b|\ge2q_0-1 .
\]
At \(s=s_0\) use \(b=1\). For \(s\ge s_0+2\),
\(2q\) is divisible by \(4q_0\) and the signed
representative is one modulo \(4q_0\), with displacement
from one an odd multiple of \(4q_0\). Thus each
visible offset satisfies \(n\le N/(2q-|b|)<q\).
The signed exponent modulo \(4q\) is
\((2q+b)\sigma n\), with odd multiplier. Distinct
signed offsets therefore cannot cancel, even against
the central term.

### At least two address bits above the split

Use the rectangle
\[
                 B/8\le n<3B/8,\qquad 0\le j<B/8 .
\]
Every exponent \((2q+\sigma b)n+4qj\) lies strictly
below \(N\). At a fixed \(n\), the coefficient at
\(j\) in the normalized offset is just \([t^j]E_{-\sigma A}\),
since \(j<n\) rules out the other summands and the
denominator correction. Thus at least \(B/4\) times
the **sum** of the two mask weights below \(B/8\)
enters this one answer.

* At \(H=2\), the four masks are \(1+V,V,V,1+V\),
  where \(V\) is the series on squares and twice
  squares. This follows from the first tower equation
  \(V^2+V=X\). Every mask includes all odd squares.
  Here \(B\ge2^{51}\), so already the odd squares
  below \(2^{48}\) give \(2^{23}\) terms per sign.
* At \(3\le H\le7\), the minimum mask weights through
  16,383 are 5,576, 6,623, 8,056, 7,931 and 7,100.
  The [finite check](quadratic_line_radius_strip_singular_grid_cmproject.py)
  uses triangular convolution and exact binary division.
  In particular \(B\ge2^{53}\) and each weight exceeds
  \(2^{12}\).
* At \(H\ge8\), \(B\ge2^{63}\). Each mask has at least
  its leading term, of order less than \(W^2/8<B/8\).

At the exception \(s=s_0+1\) the signed representative
is \(b=1-2q\). The exponent for \(z\) is
\(e(z)=2qz(z-1)+z\), so \(S=1+t+O(t^{4q-1})\).
Two distinct \(z,y\) in the same class have difference
of exponents of magnitude
\(|z-y|\cdot|2q(z+y-1)+1|\ge W(2q-1)\)
since \(z+y\) is even. The first shift of \(S_A\)
is at most \(qW^2/2+qW\) by taking \(|z|\le W/2\).
Thus the next \(4q-1\) bits starting at that first
shift all equal one in \(f_A\), strictly before \(N\).

Consequently **every split with \(s_0\le s\le h-2\)**
exceeds \(2^{61}\) input positions at both root lags.
The idealized 320 GB/s traffic allowance is below
this count even at one bit per position.

The [27-call schedule](quadratic_line_radius_strip_singular_grid_cmbulk.md)
also uses lag 20. Here \(B=2^{45+2H}\). The same
argument gives at least \(2^{22}\) odd squares per
sign at \(H=2\), over \(2^{62}\) inputs for
\(3\le H\le7\), and at least \(2^{62}\) for
\(H\ge9\). At \(H=8\), \(b=w,\ A=0\) by the start
bound. Both masks are \(E_0\), which starts with
\(1+t+t^2\) since its numerator starts with one
and no other term through two. Thus the bound there
is at least \(3B/2=3\cdot2^{60}>2^{61}\).

### The last parent, with only one address bit to go

Here \(H=1,\ A=0,\ b=w,\ \theta=b/(2q)<2^{a-66}\)
by the stated bound on \(A_0\). The two \(E\)'s
are one. The central term is one, and all others
are at powers \(n(2qu\pm b)\), \(u>0\) odd. There
are no coincidences by the signed offset argument.
No such exponent equals \(N\), since its odd base
exceeds one and \(N\) is a power of two. The exact
number of input positions is
\[
               1+\sum_{u>0\ {\rm odd}}\sum_{\sigma=\pm1}
                           \left\lfloor\frac{B}{u+\sigma\theta}\right\rfloor.
                                                               \tag{2}
\]

For an estimate let \(D_0(x)=\sum_{i\le x}\lfloor x/i\rfloor\).
Replacing \(\theta\) by zero in (2) gives
\(1+2(D_0(B)-D_0(B/2))\). With \(y=\lfloor\sqrt x\rfloor\),
the hyperbola identity gives \(D_0(x)=2\sum_{i\le y}\lfloor x/i\rfloor-y^2\).
The inequalities
\(0<\sum_{i\le y}1/i-\log y-\gamma<1/y\) and
\(\log(\sqrt x/y)\le1/y\) give
\(\left|D_0(x)-x(\log x+2\gamma-1)\right|\le12\sqrt x\)
for the sizes here. For odd \(u>1\) the unshifted
distance of \(B\) from a multiple of \(u\) is at
least one. A changed floor thus requires
\(u\le B\theta+\theta\), since the crossing multiple
has multiplier at most \(B/(u-\theta)\).
At smaller \(u\), including one, the absolute
change per sign is at most \(1+2B\theta/u^2\).
Summing on odd \(u\) gives an error from both signs
below \(8B\theta+4\). Hence (2) is
\[
       1+B(\log(2B)+2\gamma-1)
              \ \ \text{within }48\sqrt B+8B\theta+4 .
\]

| Lag | Approximate inputs | Absolute error below | Required inputs/s | Ideal traffic bits/input |
| ---: | ---: | ---: | ---: | ---: |
| 20 | \(4.7042203536\cdot10^{15}\) | \(5.70\cdot10^8\) | \(6.132\cdot10^9\) | 417.47 |
| 21 | \(1.9597295760\cdot10^{16}\) | \(1.14\cdot10^9\) | \(2.555\cdot10^{10}\) | 100.21 |
| 22 | \(8.1510840426\cdot10^{16}\) | \(2.28\cdot10^9\) | \(1.063\cdot10^{11}\) | 24.09 |

The rate and traffic columns use the 26-call TF26
allowance of 8.8789 T4-days per answer and ideal
320 GB/s. They include no charge for a separate
precomputed table. The input acquisition would have
to fit inside the same allowance. For comparison,
expanding \(S_A U^s(t^{(b^2-1)/8}D/L)\) directly
needs just 11,863,283, 23,726,567 or 47,453,133
trace positions, respectively. Those individual bits are the very
ordinary marks we need to avoid testing one by one.
Moving to the last parent shrinks the relative
operator substantially, but supplies no inexpensive
way to obtain its common input.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmproject.py)
checked 3,100 shifted groups including 1,550 negative
origins. All 137,516 projected coefficients matched
the direct progression. The 1,124 odd groups agreed
with independent divisor counts. Failing to reflect
the relative address changed 1,972 prefixes.
All 146 injective two-child counts agreed, and
226 smaller examples lost terms to coincidences.
The larger sparse controls checked 108,096 rectangles
across origins on both sides of zero, including
\(|b|>q\). An independent reviewer caught that the
pilot interval \([B/4,B/2)\) could overshoot at a
large origin. The corrected interval above retains
the same width and the replay checks its upper
corner explicitly.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmproject.py
~~~

The support probe used .11 M4 CPU seconds. The first
full replay used 6.04 and a second using distinct
residues instead of an explicit exponent set took
3.29. The corrected sparse rectangle test took .34
and the extended price calculation .02.
Total **9.80 M4 CPU seconds**, 9.94 summed wall,
peak RSS 32,112,640 bytes. No target powers, ranking,
accelerator or cloud. A possible next test is to
use the tower recurrence directly on the two-child
case, where the ratio is a single Artin–Schreier
element. It would need to combine the common input
and both odd-progressions before reading their bits.
