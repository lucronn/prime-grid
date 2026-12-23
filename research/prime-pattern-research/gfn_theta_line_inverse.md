# Central pairs close to one on the physical line

## Protocol before the enumeration · December 21, 2026

Use the [single progression](gfn_theta_line.md) with
\(L=2^{22},\ H=2^{40L}=A^2,\ M=D_{\max}^L\). In the
[central inverse sum](gfn_theta_row_divisor.md#an-exact-large-divisor-sum-at-the-actual-powers)
take the smaller divisor b greater than M, and its partner
\(0<a<H,\ ab=1+Hr\). Ask whether orienting these
pairs and retaining the low address suffices for the
coefficient sum. Preserve the physical bounds on both b
and r, including the gap between the last two true powers.

* Predict zero true central hits for \(b=1\bmod A\) by
  the discriminant modulo 25. Extend the test to
  \(b=1\bmod A/2^j\) with \(1\le j\le 9\). At exact
  depth j write \(b=1+At/2^j\), t odd. Enumerate the
  possible \(m=4^j(a+b-2)/H\) from the inverse. Check
  congruences at 3 and 25 and then the three Fermat primes
  17, 257 and 65537, allowing for a possible base multiple.
  Keep the first depth with a surviving m. Reject an
  exclusion on any uncovered residue. Allow a subsequent
  refinement only if explicitly recorded.
* Construct a block of central b in the first branch
  with a false low-address count of odd parity after
  summing over an actual prefix of the line. Require
  the correct orientation, upper and lower size checks,
  fixed residues of powers at two through 47 bits,
  and a nontrivial interval. Seek a second obstruction
  with 25 imposed. Check the scale by integer bounds,
  with no target powers, labels or cloud work.
* Compare exact inverse coordinates and direct divisor
  checks on small analogues for exponents 2, 4 and 8,
  holding the latter out for transfer. Include a true
  central pair and an example where forgetting the
  common factor five invalidates a proposed exclusion.
  Keep a low-priority CPU budget below 1.5 seconds.
  A subinterval discrepancy alone cannot determine
  the total parity on a physical panel.

### Follow-up after the local filters

The first surviving depth was five. At depth three only
\(m=25\) survived 3 and 25 and it failed at 257. Use
this class to construct a stronger odd partial sum on
the **actual first left prefix**. Require an alias with
relative error under \(2^{-4L}\) from the intended
endpoint power, congruence through \(7L\) bits at two
and L digits at five, no small factors up to \(2^{23}\)
or among the screened primes, and a gap of at least
\(2^{27}\) consecutive t containing no other alias.
Test explicit CRT constructions at scaled powers 256,
512 and 1,024, reserving the last for transfer. Use
small wheels through 257 and progression primes through
16 bits. Allow the isolation gap to depend on the
exponent in these small checks. Check one entire reduced
gap by literal inversions at the first power. These are
post-discovery controls for the proposed proof.

## Which central pairs are impossible

For the first paid [line question](gfn_theta_line.md#deterministic-interval-questions)
write \(d=D_{2748124}=632326218605,\ M=d^L,\ A=2^{20L}\)
and \(H=A^2\). Each base uses \(D_i=631914000005+150i\).
The same analysis applies with M the last power in a
different interval. We have
\[
  2^{39L}<D_i^L<2^{39.25L},\qquad
  4M<X_{\min}\le X_{\max}<H/2^{20},
  \qquad X_i=A D_i^{L/2}.
\]
The largest D on the whole line satisfies \(D^4<2^{157}\).
In the central branch \(M<b\le X_{\max}\), an actual
complement must be the least positive inverse a modulo
H. The contribution is the indicator of \(a>b\) and of
\(r=(ab-1)/H\) being one of the permitted powers.

Group \(b=1\bmod A/2^J\) by depth j, taking j zero
when \(b=1\bmod A\), otherwise \(j=20L-\nu_2(b-1)\).
Use \(J\le9\). Set
\[
 W=A/2^j,\quad V=4^j,\quad b=1+Wt,\qquad
 m=t^2\bmod V,\quad 1\le m\le V,
\]
using V for zero. For positive j, t is odd. Because
\(V\mid W\) and \(W^2=H/V\),
\[
 a=1-Wt+Hm/V,\qquad r=(mb-t^2)/V .
\]
Indeed \(ab-1=Hr\) with r integral, while
\(2X_{\max}<H/V\) gives \(b<a<H\) throughout this
range. Thus the orientation holds without any data
from the high part of r. Completing the square, any
match must satisfy
\[
          (Am-2^{j+1}t)^2 =
              m(Hm+4V)-4V^2 D_i^L.                    \tag{1}
\]
This equality gives a useful additional membership test.

At j zero, \(m=V=1\). Since \(H=1\bmod25\) and
\(5\mid D_i\), the right side is five modulo 25.
Thus no central pair here can contribute. The other
depths have m equal to one at j equal to one, and
all m equal to one modulo eight are possible at
each larger j. At 3 the value \(D_i^L\) is one, at
25 it is zero, and at each of 17, 257 and 65537
it is zero or one since the unit group order divides
L. Here H is one throughout these moduli. Keep m if
the right side is a square for **some** allowed value
at every modulus.

| j | Initial | 3 | 25 | 17 | 257 | 65537 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 2 | 2 | 1 | 0 | 0 | 0 | 0 |
| 3 | 8 | 3 | 1 | 1 | 0 | 0 |
| 4 | 32 | 11 | 4 | 2 | 1 | 0 |
| 5 | 128 | 43 | 11 | 8 | 7 | 6 |
| 6 | 512 | 171 | 48 | 37 | 27 | 20 |
| 7 | 2,048 | 683 | 191 | 148 | 117 | 89 |
| 8 | 8,192 | 2,731 | 765 | 584 | 446 | 337 |
| 9 | 32,768 | 10,923 | 3,058 | 2,340 | 1,754 | 1,301 |

Consequently **every central denominator one modulo
\(2^{83886076}=A/16\) is excluded**. At j equal to
five the six survivors are 25, 337, 577, 697, 817
and 937. This is a necessary condition. Their actual
presence in the divisor sum is unresolved.

## A short-address failure in a whole block

Start with j zero. Set \(M<b<M+M^2/(4H)\). The
quotient \(r=b-(b-1)^2/H\) lies strictly between
\(M-4M^2/H\) and M, inside the last gap since
\(M-(d-150)^L\ge150M/d>2^{-33}M\).
The t interval has length \(M^2/(4HA)>2^{18L-2}\).
For \(D_{2748113}\) the residue of \(1-D_i^L\)
modulo \(2^{47}\) equals \(4469921\cdot2^{24}\),
with odd part one modulo eight. A square root t
therefore exists, giving \(r=D_i^L\bmod2^{47}\).
Choose a representative with room for 4,095 further
consecutive t. Since even the first 24 bits of r
being one modulo \(2^{24}\) require \(2^{12}\mid t\),
none of these next t can match. The [short address](gfn_theta_line.md#exact-endpoint-counts-at-low-precision)
is injective, so the oriented short-address sum in
this block equals one. The exact sum is zero. This
first comparison uses the full raw prefix, including
all screened positions. Modulo 25 already repairs
this example.

## A failure retaining the five-adic and sieve checks

Use the same prefix, this time targeting its **last
survivor** d. Look at the whole subsequence
\(b=1+(A/8)t\), including even t. The preceding
filters at 3 and 25 restrict possible matches to
exact depth three with \(m=25\). This is the unique
m remaining at that stage. The filter at 257 will
exclude it. We construct a block in which the short
comparison still gives one before applying 257.
Impose all of the following checks on the alias.

* Both factors are one modulo \(2^{23}\), coprime to
  every prime below \(2^{23}\), and coprime to all
  1,264 screened primes through 37 bits.
* The orientation and both size cutoffs hold, and
  \(0<M-r<2^{-4L}M\).
* \(r=M\bmod 2^{7L}5^L\) and \(r=1\bmod3\).
  This includes the entire common factor \(5^L\)
  and over 29 million low binary digits.

To see this, prescribe \(t^2=25-64M\bmod 2^{7L+6}\).
The right side is one modulo eight and has an odd
square root. Its reduction modulo 64 is 25, giving
the required m. The term \(25(A/8)t\) vanishes at
this precision, so \(r=(25b-t^2)/64\) has the desired
binary residue. To impose \(5^L\mid r\), take
\(t=5z\) with \(z^2-5(A/8)z-1=0\bmod5^{L-2}\).
The roots ±1 modulo five are simple and lift.
Fix t modulo \(5^L\) using either lift. Both a and b
are one modulo five. Choose t zero modulo three
giving \(b=1,\ a=2,\ r=1\bmod3\). At every other
odd prime in the two specified lists avoid the at
most two residues making a or b zero. These are
affine forms with invertible slopes, so a choice
exists.

The Chinese remainder modulus is below \(2^{15L}\).
Indeed the product of primes up through \(2^{23}\)
is less than \(2^{4L}\) by bounding each dyadic
band \((m,2m]\) by \(\binom{2m}m<4^m\). The other
primes cost at most \(1264\cdot37\) bits, so the
total exponent is below \(7L+6+3L+4L+1264\cdot37\).
Only coprimality at the screened primes is imposed,
without prescribing the exact residues of r there.

Write \(\delta=2^{-4L}M\). For real b in \([2M,3M]\)
the function
\[
              R(b)=25b/64-(b-1)^2/H
\]
increases with derivative below one half, crossing
both \(M-3\delta/4\) and \(M-\delta/2\). Between
these two levels the interval of t has length above
\(\delta/(2W)>2^{15L+2}\) for \(W=A/8\).
Hence one permitted t and the next \(2^{27}-1\)
positions fit inside it. At the chosen point
\(R(b)=r\), whereas any genuine \(D_i^L<M\) is
smaller than \(M-\delta\). This verifies both
the proximity and the strict mismatch.

Any additional match in this block must again have
\(m=25\). To satisfy \(r=1\bmod 2^{24}\) it needs
\(t^2=-39\bmod2^{30}\), or
\(t=\pm347831397\bmod2^{29}\). The two classes have
minimum circular spacing 158,791,882, exceeding
\(2^{27}\). Thus exactly one position passes the
short test, even if one also retains the additional
checks listed above. Keeping the actual powers
gives zero. In this argument the smaller j branches
are automatically included through the filter at
3 and 25.

The discrepancy is on a specified subsequence and a
block of it. It rules out replacing membership by
these checks separately on every such block. It
leaves open cancellation between blocks, or new
identities using other residues. The test at 257
is itself a cheap way to repair this particular
block.

## Reproduction and cost

The [checker](gfn_theta_line_inverse.py) compared
15,932 central pairs at powers 2, 4 and 8 to literal
division and modular inverses. Two were hits, including
\(L=2,\ A=1024,\ D=127,\ b=16385\) at depth zero.
Here the base lacks the common factor five. Applying
the 25 exclusion without that condition would lose
the pair. The first toy run also caught a missing
hypothesis in applying \(m=t^2\bmod V\) to smaller
shifts. There the correct general residue is
\(m=t^2b^{-1}\bmod V\), with canonical reduction
of the inverse if it wraps. The physical shifts
always satisfy \(V\mid W\).

The post-discovery CRT checks constructed aliases
at \(L=256,512,1024\) with combined moduli of 3,086,
5,328 and 9,967 bits respectively. The reduced wheels
used odd primes through 257 and progression primes
through 16 bits. At the first power all 1,846 positions
before the next possible short match were checked by
the exact expansion of \(b^{-1}\) through degree two,
using \(H\mid W^3\), plus three direct inversion controls.
One passed and none was exact. The gaps at the next
two powers were 1,846 and 63,690.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_inverse.py
~~~

Final M4 replay used 1.09 CPU / 1.93 elapsed seconds,
peak RSS 30,343,168 bytes. Preliminary timed controls
and the failed toy run used .37 CPU / .47 elapsed
seconds. An earlier exploratory replay using all
1,846 generic inversions exceeded the intended CPU
budget. The process ended before a stop check and
its final timing was unavailable. No target powers,
GPU, cloud, training or primality labels. Independent
reproduction of these results remains open.

Even deleting the whole first branch through j equal
to four removes just one out of \(2^{83886053}\)
progression positions before other filters, up to
endpoints. This is an exact but impractical reduction
on a literal scan. No reader is priced within the
[available 26,080,987.837 seconds](gfn_theta_line.md#reproduction-and-remaining-cost)
after setup, proof, retries and independent replay.
Credit 0% campaign savings, 1.0000×. Next test whether
a residue screen on m can sum entire classes of
**small** 2-adic valuations of \(b-1\), where nearly
all the actual positions lie.
