# Lifting one line of bounded digits with extra binary places

## Protocol before tests · December 21, 2026

Use the [short-rectangle construction](gfn_theta_line_rays.md)
for the 26-bit progression. Try using extra binary
places in T to reduce each segment to at most two
hits across all starts, even when the discriminant
is singular. Let \(a=38000000\) or 39000000 and
\(h=166096404-a\). The first trial moves a bits from
the shorter table exponent to the longer factor. Keep
the 234,000,000-bit total shift in the first design.
For the second design test both a thin-band version
and a wider version that spends some start entropy
to cut the number of bands. Require at least
\(2^{666639}\) starts in the final choices to retain
the [radical controls](gfn_theta_line_radical.md).

Write \(j=\nu_2(J),\ t=\nu_2(T),\ D=t-j\), and
\(L=2^{a+12}\). Use the following binary exponents
before observing the scaled controls.

| a | j | t | Log of band ratio |
| ---: | ---: | ---: | ---: |
| 38,000,000 | 78,999,968 | 155,000,032 | 2,950,000 |
| 39,000,000 | 78,000,080 | 156,000,112 | 52 |
| 39,000,000 | 78,025,000 | 156,025,032 | 24,970 |

The proposed threshold is \(D\ge2\log_2 L\), including
when both steps are even. Use divided differences for
the count and a separate explicit root algorithm for
the positions. Test all reduced coefficient triples
modulo 16 with odd leading coefficient and a range
of common shifts. Include a deliberate precision loss,
a singular residue, a vanishing first derivative and
a segment with an even step. Compare the short rows
with literal inverse digits and every actual oriented
pair with direct trial division on the small boards.
Reserve a larger digit range and several starts for
transfer. Target below two low-priority local M4 CPU
seconds for parent controls. No target arithmetic,
GPU, cloud, training or ranking. Price all physical
residue groups and visits with setup, deterministic
proof, incident allowances and independent replay.

## One segment, two possible positions

Take the [26-bit positive progression](gfn_theta_line_lift.md#the-short-and-the-unbalanced-branches)
with \(N=1+Hk,\ H=JT,\ K=16259998\),
\(k=1+3i\le K,\ J=2^j V,\ T=2^t W_0w\), where V,
\(W_0\) and w are odd. The first two are fixed.
Write \(C=2^j\), and use the three choices in the
protocol. For \(A<B,\ AB=N\), the ordinary smaller
member either lies below J or can be written
\[
          A=d+Jx,\quad B=e+Jy,\quad
          e=d^{-1}\bmod J,\qquad 1\le x\le y .
\]
Use the unbalanced branch separately as before.
Here \(J>2^h(1+2^{-26})\), \(H<2^{332192808}(1+2^{-26})\),
and \(K<2^{24}\), so \(xy<TK/J<L^2\).
Consequently \(x<L\).

For \(b\) the log of the band ratio, take starts
\(s=2^{bi}<L\). Clip x to \([s,\min(2^bs,L))\);
the inclusive upper y bound is \(\lfloor(L^2-1)/s\rfloor\).
This covers every central pair once. Each box has width
times height below \(2^bL^2\), less than \(C/4\) in
every design. The [lattice calculation](gfn_theta_line_rays.md#one-row-of-the-short-congruence)
therefore gives all solutions of
\(AB=1\bmod JC\) on this box as one arithmetic
segment \((x+uz,y+vz),\ 0\le z<n\).
It uses the reduced basis and two endpoint divisions.
An empty segment costs no lift. A singleton needs
one product check.

For a longer segment, \(v=-e^2u\bmod C\). Neither step
vanishes, since both coordinate spans are below C and
the slope is odd. Thus \(\nu_2(u)=\nu_2(v)=m\).
The x span gives \(n\le L/2^m\). Use A and B for the
pair at \(z=0\). To exploit the remaining \(D=t-j\)
binary places require
\[
 G(z)=az^2+b'z+c=
  (J/C)uvz^2+\frac{Av+Bu}{C}z+\frac{AB-1}{JC}
                   =0\bmod 2^D.
\]
All coefficients are integral and \(\nu_2(a)=2m\).
This filter is independent of the random w.

**At most two** indices can pass. If three distinct
indices \(z_1,z_2,z_3\) did, subtract the first two
equations and divide by \(z_1-z_2\). This gives
\(a(z_1+z_2)+b'=0\bmod 2^{D-\nu_2(z_1-z_2)}\).
Repeat with \(z_3\) and subtract. It follows that
\[
 D\le 2m+\nu_2(z_2-z_3)
     +\max_{i=2,3}\nu_2(z_1-z_i)
      \le 2\log_2 L-2 .
\]
The last inequality uses \(|z_i-z_k|<L/2^m\).
This contradicts \(D\ge2\log_2 L\). No assumption
of a simple root or an odd segment step is needed.

## Recovering those positions

The [implementation](gfn_theta_line_dyadic.py) divides
out the common binary factor of the coefficients and
the modulus. Write r for the remaining precision, so
\(2^r\ge n^2\). With an odd linear coefficient, lift
each root modulo two by Newton doubling, keeping roots
below n. An even linear coefficient and an even leading
coefficient leave an odd constant and no roots.
For odd a and even \(b'\) complete the square
\[
         (az+b'/2)^2=(b'/2)^2-ac=\delta\bmod2^r .
\]
Zero \(\delta\) gives a single zero class modulo
\(2^{\lceil r/2\rceil}\) for the left base. An odd
valuation below r is impossible. Otherwise remove
\(2^{2v}\) from the residue and put \(l=r-2v\).
The odd part must be one modulo \(2^{\min(l,3)}\).
At \(l=1,2\) use the odd class modulo two. For
\(l\ge3\), choose the sign of the odd root so it is
one modulo four. Writing it as \(1+4z'\) gives
\[
      z'+2z'^2=(\delta/2^{2v}-1)/8\bmod 2^{l-3}.
\]
The derivative is odd. Lift the sole class by
doubling, restore both signs and the factor \(2^v\).
This gives at most two classes modulo \(2^{l-1+v}\).
In all cases the class spacing is at least n.
Undo the invertible affine change and test one
representative per class. Doubling takes logarithmically
many precision stages, each charged at its actual
operand length. The test \(z^2=0\bmod16\) at length
16 has four solutions, outside the width hypothesis.

For each filtered position require the exact product,
smaller-first order, coefficient class, physical endpoints
and coprimality of the pair. The spacing of \(wk\)
as k varies in the narrow H window implies at most
one start and slot match per pair across all starts.
For an actual search only one start need be checked.
Add the trivial pair separately. Each \(1<d<J\) with
\((d,H)=1\) also has the possible unbalanced partner
\(d^{-1}\bmod H\), since any proper factor exceeds K.
This branch is required even if a central hit occurs.
The power exclusions of the [original exact bit](gfn_theta_line_lift.md#the-short-and-the-unbalanced-branches)
apply since every total shift in the protocol exceeds
half the candidate width. This leaves an exact interval
prime parity, with a slow evaluation.

## Physical support and annual prices

Use \(J_0=2^j\prod_{2^{25}<p\le2^{26}}p\) and
\(W_0=\prod_{5\le p\le2^{25}}p\). Apply the
[smooth padding](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
to \(2^h(1+2^{-26})\) and choose w uniformly in the
single class modulo six giving odd w and H one
modulo three, retaining the old H interval. The odd
parts before padding have binary logs below 48,584,794
and 48,402,919 respectively. Set
\[
       G=h-j-48584794,\quad
       D_W=332192808-h-1-t-48402919-26-3-1 .
\]
G exceeds the required 48 bits. There are more than
\(2^{D_W}\) starts using the bound on J, the factor six
and integer endpoint slack. Each yields 5,420,000
distinct eligible-size integers. The [start injection](gfn_theta_line_linear.md#two-complete-progressions)
holds for the whole design. D prior exclusions would
cost at most D divided by the number of starts. Prices
assume zero exclusions. The earlier low-radical
exception estimate requires only the supply, wheel
and width hypotheses retained here.

| h | G | \(D_W\) | Bands | Central positions per residue at most |
| ---: | ---: | ---: | ---: | ---: |
| 128,096,404 | 511,642 | 693,422 | 13 | 26 |
| 127,096,404 | 511,530 | 693,342 | 750,001 | 1,500,002 |
| 127,096,404 | 486,610 | 668,422 | 1,562 | 3,124 |

The final choice uses 1,562 bands in place of 750,001
at the same h by spending part of the start range.
It has roughly \(2^{38999999}\) times fewer raw
residue groups than the [earlier narrow split](gfn_theta_line_signature.md#a-shorter-common-table),
before charging the 1,562 bands. At the same reduction
the [odd-prime design](gfn_theta_line_rays.md#physical-choices-and-supply)
has fewer bands, fewer starts and a different proof
price. No rate of conversion to time was measured.
Even the prime groups between \(2^{127096403}\) and
\(2^{127096404}\) are all units at J, giving more
than \(2^{127096375}\) groups by the same prime-count
bounds as in the original interval. Direct traversal
is ruled out at annual costs.

Use the [existing prime law](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
at 26 bits with independent future columns and terminal
decisions, a total prime mean at least \(np_{26}\) and
at most 1.2, and squared group mass at most .15 times
total squared mass. The gate, execution and sampler
debits give .504189345533 / .500894710352 nominal / .99.
The prime rate and concentration are assumptions.
One base-three deterministic proof and independent
replay cost at most \(2(664385670-j-t)\) generic
operations. At twice 6.6899224 ms per operation,
after 75 days for construction, generation, handoff,
retries and recovery the remaining inequality is
\(S+25Q+5419999V\le B\) for extra setup, fixed reply
and marginal visit costs respectively.

| Case | B seconds, rounded down | Nominal direct T4-years | .99 direct T4-years |
| --- | ---: | ---: | ---: |
| 38 million | 13,560,613.062 | 922,308.764 | 931,625.058 |
| 39 million, thin | 13,560,618.200 | 922,308.352 | 931,624.642 |
| 39 million, wider | 13,561,951.903 | 922,201.546 | 931,516.757 |

Direct numbers charge the old 5,054,419 / 5,105,474
equal-rate quotas and one replay. The 39-million wider
version allows 2.502205 seconds per purely marginal
visit. Generic prices and the arithmetic for a whole
interval have no native timing. Credit 0% and 1.0000×
against the [matched device comparison](gfn_wave_quantile.md).

## Controls and falsification

The [first implementation](gfn_theta_line_dyadic.py)
tested 8,844 quadratics by literal substitution.
There were 6,374 empty sets, 2,139 singletons and
331 double hits. The independent [signed controls](gfn_theta_line_dyadic_audit.md)
checked 7,056 more cases, including 62 with two
solutions. One explicit ordered row and one row with
both pairs coprime attain the two-hit cap before
the final wheel and slot checks. The latter has
three dividing J. No claim of two actual contributions
on a physical row follows from these examples.

| \(j,\log_2 L\) | Unit residues | Boxes | Rows | Multiple positions | Binary hits | Outer pairs | Central pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8, 2 | 768 | 1,536 | 99 | 2 | 7 | 1 | 0 |
| 10, 3 | 3,072 | 9,216 | 549 | 3 | 8 | 3 | 0 |
| 13, 4 | 746 | 1,492 | 148 | 5 | 4 | 21 | 3 |

The first two boards checked every unit. The
two-start transfer tested all actual residues and
a spaced sample of the others. One longer segment
there had an even step. Literal inverse digits
matched all rows and direct trial division matched
every actual pair on all three boards. An independent
fourth board found five outer pairs, two central
pairs and one prime, with agreement on all prefixes.
The independent sizing check gained one bit in each
start bound by using floor slack. We retain the
conservative counts above.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_dyadic.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_dyadic_audit.py
~~~

M4 first run .17 CPU / .19 elapsed seconds, peak
20,889,600 bytes. Independent controls used .14 CPU /
.18 elapsed. Subsequent replays are included with
the [basis reuse tests](gfn_theta_line_reuse.md).
No device, physical prime label or cloud calculation.
The next question is whether the cost per group
can also be shared across residues.
