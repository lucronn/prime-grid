# Choosing an integer projection after all wheel restrictions

## Protocol · 2026-12-19

Test the [real-line schedule](prime_norm_half_oblique.md)
on the [fixed TF25 sampler](prime_norm_half_mix.md),
with full widths. For any primitive integer pair \(a,b\)
price the number of integer lines \(ar+bs=\ell\) in
the real envelope that admit a point on the common
norm graph modulo \(m/32\). Use the leading count
in a full period and bound incomplete periods. Check
whether all surviving lines, away from short end
chords, have an actual point on this graph inside
the ellipse. Keep the final exact norm test separate.

* Predict the dyadic winner \((1,1)\) and its
  three-divisible competitor \((1,-3)\) will be near
  the minimum. Compare both axes, all small primitive
  directions and a bound for arbitrarily large
  coefficients. Keep \(N=2\bmod5,\ N=3\bmod7\),
  and one on other odd wheel primes. Also find the
  best leading count if the other units can be
  chosen before the draw. Check the original proof
  and sampling assumptions before using that option.
* Count local images directly on small rings and
  compare to formulas from the quadratic character
  and the stationary point of the dyadic graph.
  Exercise the split isotropic direction, the
  exceptional zero output there, repeated roots,
  both parities of dyadic precision, opposite
  parities of coefficients, and the prime three.
  Compare a small CRT product with direct modular
  solutions on integer lines. Include short chords
  where a modular pass gives no point in the clip.
  Reject any identity on an error.
* Use integer directed bounds, symmetry and early
  pruning before any large-wheel work. Verify the
  finalists against a second character calculation.
  Report the scale of this explicit list against
  the [joint scan](prime_norm_half_batch.md), including
  generation, final checks, proof and replay.
  No physical search, training or prime-rate inference.

## Result

The primitive direction **\(r+s\)** minimizes the
number of distinct real lines meeting the common
modular graph inside the ellipse, up to overall
sign. This holds separately on each full row for
every draw, even allowing the projection to be
chosen from the actual data. Keep all three
[fixed rows](prime_norm_half_quotient.md). Including
both B rows, the three line counts sum to between
**4.970581 and 4.970582 times \(2^{164032730}\)**.
They count a line in each row where it occurs.

Selecting the wheel units above seven in advance
for this one direction lowers that count by
**5.3924–5.3925 times**, to between .921770 and
.921771 in the same units. The minimizing direction
is again \(r+s\). Each such line still needs an
exact test. Both lists are much longer than the
[joint lift](prime_norm_half_batch.md), which uses
a different kind of operation.

### Exact local image

Write \(q=m/32=2^t W,\ t=d-4\) and
\(E=2r^2+r+24s^2+9s=(N-31)/32\). Use
\(x=4r+1,\ y=16s+3,\ N=4x^2+3y^2\).
For the modular graph require \(E\) equal
to the common normalized target modulo \(q\).
Let \(\ell=ar+bs,\ C=b^2+12a^2,\ P=16\ell+4a+3b\).
The [signed square identity](prime_norm_half_oblique.md)
is
\[
    4\theta^2=CN-3P^2,\qquad \theta=bx-3ay .
\]

For a wheel prime \(p\ge5\), let \(\chi\) denote
its quadratic character and \(m_p=p-\chi(-3)\).
For \(p\nmid C\) the change of coordinates is
invertible. Of the \(m_p\) points on the conic
exactly \(1+\chi(3CN)\) have \(\theta=0\).
Every other fiber has two points. The image size
is therefore
\[
             \nu_p=(m_p+1+\chi(3CN))/2 .
\]
For \(p\mid C\), primitivity implies that the form
splits and this linear projection is a nonzero
multiple of one of its two linear factors. On a
nonzero level the image in \(P\) is precisely the
nonzero field elements, so \(\nu_p=p-1\).
Testing the square alone erroneously accepts zero
there. At three the condition is \(r=0,1\bmod3\)
with unrestricted \(s\). The fraction is
\(\rho_3=2/3\) when \(3\mid b\), one otherwise.

At two each \(r\) fixes \(s\) uniquely, with
the same valuation on differences. Opposite
parities give every projected value by injectivity.
If \(a-b=2\bmod4\), reduce \(E\) modulo four to
get a single projected residue modulo four. For
fixed parity of \(r\), the change in the projection
has exactly one more factor two than the change
in \(r\), by the two polynomial difference quotients.
Each branch fills the entire allowed coset.

In the remaining case \(a=b\bmod4\) with both odd,
put \(X=4r+1,\ Y=48s+9,\ Z=12aX+bY\).
Then \(Z=48\ell+12a+9b,\ \theta=bX-aY\) and
\(Z^2+12\theta^2=3CN\). With the graph lifted to
the dyadic integers at any fixed full target,
\(u=\theta/4\) is an isometry of \(r\) by the
extra two powers of two in the change of \(Y\).
Write \(\ell_0,Z_0\) for the values at \(u=0\).
Subtracting the identities gives
\[
     (\ell-\ell_0)(Z_0+24(\ell-\ell_0))=-2u^2 .
\]
The left side permutes the output ring by its
odd difference quotient. Count square residues
modulo \(2^{t-1}\), separating zero and each
even valuation. For \(t\ge2\) the three image
sizes modulo \(2^t\) are respectively
\[
   2^t,\qquad 2^{t-2},\qquad
   \frac{2^{t-2}+4+[t\text{ even}]}3.
\]
At one bit the last two have size one. Write
\(\rho_2=1,1/4,1/12\) for the limiting fractions.

### Passing from residues to a clipped integer line

The product of local sizes counts the image
modulo \(q\) exactly by CRT. Since \(\gcd(a,b)=1\),
a solution at a given residue lifts to every
exact integer value of \(\ell\) in that class.
The free coordinate on the line advances by
\((b,-a)\). A chord containing \(q\) consecutive
values of this integer parameter therefore suffices.
In fact \(q/c\) suffice with \(c=\gcd(4,b-a)\).
The linear term of the change in \(E\) has
coefficient \(b(4r+1)-a(48s+9)\), divisible by
\(c\), and \(2^t\) divides the quadratic term
at this step for \(t\ge3\). If \(3\nmid b\)
even \(2q/(3c)\) suffice, since two of the three
lifts at three work. A prime-researcher checked
these smaller periods and the local formulas
independently.

Let \(N_*\) be the row maximum. Projecting the
ellipse \(4x^2+3y^2\le N_*\) gives real length
\(\sqrt{CN_*/3}/8\) in \(\ell\), with chord length
\(\sqrt{CN_*-3P^2}/(4C)\) in the free parameter.
For \(\max(|a|,|b|)<2^{14}\) the relative loss
in the projected length on restricting to chords
of length at least \(q\) is at most
\(16Cq^2/N_*<2^{-884}\), since
\(q<2^{k-461},\ N_*>2^{2k-2},\ C<2^{32}\).
Rounding a whole projected interval costs at most
one image period. This is a relative error below
\(2^{-455}\) since the length exceeds \(2^{k-5}\).
Thus even with the dyadic correction it suffices
to allow relative error \(2^{-400}\) on the
leading count for these directions.

Large coefficients cannot evade this comparison
by shortening all the chords. The ellipse contains
the square \(|r|,|s|<2^{k-7}\). For every allowed
projected residue, fix a modular witness. Translate
its two coordinates by multiples of \(q\) in this
square. Each coordinate allows over \(2^{k-7}/q\)
consecutive multiples. If \(|a|\ge2^{14}\), retain
just \(2^{14}\) consecutive translates of \(s\)
and all of \(r\). Equality of projections forces
the change in the \(s\) index divisible by \(a\),
hence zero, then equality of both indices. Reverse
the roles for large \(|b|\). Different projected
residues stay disjoint. The resulting count exceeds
\(2^{14}/(18\cdot16)\) times \(2^{k-3}D_0\) below,
well above the minimum. This argument also covers
directions chosen after seeing all three anchors.

### Optimizing the count

Extract the common factor
\[
 D_0=\prod_{5\le p\mid W}\frac{m_p}{2p}
     =2^{-2063687}\cdot 1.10264931605\ldots
\]
using the [directed conic product](prime_norm_half_occupied.md).
The leading line count is \(\sqrt{N_*}D_0 S/8\), where
\[
 S=\sqrt{C/3}\,\rho_2\rho_3\prod_{5\le p\mid W} h_p,
 \qquad h_p=2\nu_p/m_p .
\]
Here \(h_p=2\) for \(p\mid C\). Otherwise
\(h_p=1+2/m_p\) for \(\chi(3CN)=1\) and one
for the opposite sign. Thus \(S^2\ge C/972\).
For odd \(a,b\) prefer the relative sign giving
\(a=b\bmod4\). The other sign costs three times
as much, up to the tiny finite correction.

On the [fixed law](prime_norm_half.md) the units
are two at five, three at seven and one elsewhere.
The product through 4096 on the three initial
directions gives an incumbent below 3.895 by
bounding the remaining \(h_p\le(1-1/p)^{-2}\)
and using the [wheel density](prime_norm_split.md).
All prime divisors of those three \(C\)'s are in
the prefix. With the actual bound only \(C\le14739\)
need consideration. Of 404 geometrically possible
directions eight survived the prefix. The first
two scores and both axes, rounded outward, are

| Projection | Lower | Upper |
|---|---:|---:|
| \(r+s\) | 1.87087204 | 1.87087205 |
| \(r-3s\) | 2.21973971 | 2.21973972 |
| \(s\) | 7.02715103 | 7.02715105 |
| \(r\) | 60.34845626 | 60.34845629 |

For the finalists and axes the prefix through
65536 uses directed integer products at scale
\(2^{64}\). Above that, the character is tabulated
by reciprocity modulo \(12C\). For each nontrivial
factor take \(d_p=p+1-\chi(-3)\). Its logarithm
is \(2/d_p\) plus a positive error below \(1/d_p^3\)
by the odd power series. Sum the first terms
rounding down at \(2^{53}\), add one rounding unit
per term and \(1/(2\cdot65535^2)\) for all tails.
The exponential uses 32 terms after the constant
and twice the next term for the upper tail. All
comparisons use integer or rational endpoints.

If units above seven can be chosen at design time,
choose \(\chi(3CN)=-1\) for each \(p\nmid C\)
there. One can simply take \(N\) equal to a
nonsquare times \(3C\bmod p\). For \(p\mid C\)
use any unit. No \(C\) beyond 972 can beat a
score below one. Exact enumeration gives
\(S=\sqrt{13/108}\) at \((1,1)\), then
\(\sqrt7\cdot4/27\) at \((1,-3)\).
At \(C=13\) the existing units at five and seven
already have the desired sign. The prime 13
itself contributes a factor two. All nonsquares
and the CRT origin must be prepared and charged.
The [uniform prime estimates](prime_norm_prefix.md)
use reduced residues with the same support.
The norm marker uses \(31\bmod96\), and the
[trace-three proof](prime_cube_certificate.md)
and [signed replay](prime_cube_compact.md)
retain two at five and the same distance test.
This change does not require guessing new prime
probabilities.

### Pricing and reproduction

The three counts above use
\(N_*/2^{2k}=(255/256)(u-2^{-22})+2^{-27}\pm2^{-55}\)
for \(u=1,1/2,1/2\). For an explicit scan enumerate
local images, combine by CRT, stream projected
integers in range and apply the [signed-root
procedure](prime_norm_half_oblique.md) with its
singular fallback. A depth-first traversal can
generate a local child by enumerating residues and
testing the character, with polynomial space and
at most polynomial cost in \(k\) per output for
this wheel. The dyadic image uses the valuation
progressions or the square parametrization above.
The endpoints may be included conservatively.
Even one bit of traffic per tuned line at 320 GB/s
would take over \(2^{164032663}\) years, before
the exact tests, the deterministic primary and
independent replay. This rules out pricing the
explicit list as the missing reader.

Run [prime_norm_half_images.py](prime_norm_half_images.py)
with the [low-priority runner](prime_norm_half_mix.md).
There were 3,300 dyadic checks, 75 at three, 4,800
at larger primes including 216 split exceptions,
and 57 CRT panels. The 11,994 exact lines met
the shortened period bounds. For 11,992 the
short end chord below the nearest modular point
could exclude all the solutions. A separate Euler
criterion checked 67,941 character entries. The
initial pruning run, complete local and product
run and directed scale follow-up took **3.25 M4
CPU seconds**, 3.42 summed wall seconds and
66,453,504 bytes peak RSS. No GPU or cloud work.
