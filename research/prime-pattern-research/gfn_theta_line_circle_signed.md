# Signed inverse pairs for a weighted circle interval

## Protocol before the checks · December 21, 2026

Take the [25-bit, 112M-shift panel](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
Test a signed version of the [positive inverse count](gfn_theta_line_linear.md#exact-answer-from-one-low-threshold)
for the [final five-bit sum](gfn_theta_line_circle_project.md#a-single-ordinary-circle)
and any earlier parity interval. Require every ordinary
multiplicity, even when a prime divisor repeats. Compare
direct positive odd-even circle counts, the smaller-divisor
inverse and a full inverse permutation on scaled starts.
Include the trivial contribution, wrong orientation,
missing signs and attempts to count just coprime pairs.
Use three wheel sizes for development and a fourth for
transfer. Check complete prefixes and weighted contiguous
blocks, including a 32-rank passage. Require exact agreement
using the same sieve before scoring any time difference.

For pairs already matched modulo H, try to read the
physical clipping and address using just the two binary
exponents, 24 fractional bits of each normalized mantissa,
the signs modulo three and one sign modulo four. Require
one 25-by-25-bit product, no long multiplication for
this final test, even for out-of-range products. Compare
to the [earlier leading cells on a circle](prime_norm_half_lottery_relabel.md).
Look for failure with 23 fractional bits by simultaneous
choice of two small prime divisors near a common cell
and a shared start w. Try both the last two ranks and
the upper endpoint with its next exterior rank. Check
the presence of a carry with a separate unary tag on
the two binary low residues.

Derive the number of literal inverse visits against
five subsequent unweighted replies. Charge all inverse
preparation, orientation, extraction, reduction and
proof. A reduction at the last comparison has to
survive an independent acquisition price. No GPU,
cloud, physical test or fitted rate. Aim for under
one low-priority M4 CPU second plus review.

### Ternary refinement after the binary-head pilot

The 23-fractional-bit controls produced both predicted
collisions near the high endpoint. Since H omits three,
try \(d,e\bmod3^{16}\) in place of the mantissas.
Scale e by the inverse of H once per endpoint and
shift its binary exponent bin from \([1,2)\) to
\([3/4,3/2)\). Require only the two exponents and
24-bit normalized ternary residues plus the sign.
Try to collide physical pairs when omitting a ternary
digit, and a physical and an exterior pair when using
the usual exponent on both endpoints. Also test the
simpler \(3^{17}\) guard at unshifted exponents.
Check a full scaled analogue of the large endpoint
rule over the complete inverse table on each wheel.

### Extra transfer after the first checks

The 13-wheel transfer had two slots so it could
test only the parity digit on an actual hit. Add an
unseen disjoint 64-slot board at \(H=2101120\) on the
7-wheel. Compare the control dropping the inverse digit
after reducing each local discrepancy modulo the block
size. Retain the initial 74 inputs and their direct
circle labels for arithmetic checks only.

## Signed count at the same inverse entries

Use \(M=332192808,\ n=2^{23},\ Y=2^{25},\ s=112000000\),
\(H=2^s h\) with h odd, \(H=1\bmod3\) and
\(1\le H/2^M<1+2^{-26}\). Put
\[
    k_i=1+3i,\quad N_i=1+Hk_i,\quad 0\le i<n,\quad K=3n-2.
\]
The [supply and certificate](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
give over \(2^{171700000}\) starts and every factor
of an input exceeds Y. All inputs are one modulo
four and two modulo three, hence nonsquares.

Let \(\chi(d)=(-1)^{(d-1)/2}\) for odd d. In an
unordered factorization \(de=N_i\), the two signs
are equal. By the sum of two squares formula, the
number \(A_i\) of positive odd-even representations is
\[
 A_i=\tfrac12\sum_{d\mid N_i}\chi(d)
     =\sum_{\substack{de=N_i\\d=1\bmod3,\ e=2\bmod3}}\chi(d).
\]
The signs modulo three orient the pairs uniquely.
The trivial pair contributes one at every address.
No gcd filter between d and e is applied.

Both partners of every proper pair are less than H,
since the other partner exceeds \(k_i\). It suffices
to examine \(1\le d<H\) with \((d,H)=1,\ d=1\bmod3\)
and \(e=d^{-1}\bmod H\) in the least positive range.
Retain \(e=2\bmod3\), then the slot test below. The
weighted answer on a progression \(i=i_0+za\),
\(0\le a<2^r\), is the sum of \(a\chi(d)\) over
retained pairs plus \(2^{r-1}\) modulo \(2^r\) from
the trivial pairs. The unweighted parity of any
selected set follows by replacing a with one and
including the parity of its size. For a shorter
literal scan the [smaller-divisor rule](gfn_theta_line_linear.md#exact-answer-from-one-low-threshold)
works as written there with the same sign and weight.
The index of a retained pair is
\(((-H^{-1}\bmod d)-1)/3\). It still requires the
original comparison to the square of d.

## One 24-bit product and two shifted exponents

Assume the inverse matching step has actually been
completed and the orientation at three has passed.
Thus \(de=1+Hk\) with \(k=1\bmod3\), positive but
possibly very large. Define
\[
 \alpha=\lfloor\log_2 d\rfloor,\qquad
 \beta=\lfloor\log_2 e\rfloor+
  [e/2^{\lfloor\log_2 e\rfloor}\ge3/2],\qquad
 L=\alpha+\beta-M .
\]
The second comparison inspects the bit just below
the leading one. Now \(d/2^\alpha\in[1,2)\) and
\(e/2^\beta\in[3/4,3/2)\). Hence
\[
       \tfrac34\,2^L\le x=de/2^M<3\cdot2^L .
\]
A true slot has \(k\le x<k+3/8\), including the
upper endpoint since \(K2^{-26}+2^{-M}<3/8\).
Reject outside \(-1\le L\le24\). In that range:

* At \(L\le23\), \(k<3\cdot 2^{23}\), so
  \(i=(k-1)/3\) is in the panel.
* At \(L=24\), \(i<2^{24}\). If \(i<2^{22}\)
  then \(k\le3\cdot2^{22}-2\), a true slot whose
  x is too small for this level. Consequently
  \(2^{22}\le i<2^{24}\).

For \(Q=3^{15}=14348907\), compute these tags modulo
\(3Q\) with \(0\le A,B,C<Q\):
\[
 d=1+3A,\qquad eH^{-1}=2+3B,\qquad H^{-1}=1+3C.
\]
The inverse here is modulo \(3Q\) and is fixed for
the entire start. Since \(k=deH^{-1}-H^{-1}\),
\[
                   i=2A+B+3AB-C\bmod Q .
\]
Write j for the least nonnegative residue. Reject if
\(j\ge n\), or if \(L=24\) and \(j<2^{22}\).
Otherwise \(i=j\) exactly. Any wrap is confined to
\(L=24\) and gives \(j<2^{24}-Q<2^{22}\); an
unwrapped address at that level cannot be so small.
This also settles clipping for any subinterval or
stride before taking the weighted sum.

Each endpoint uses a 29-bit exponent and a 24-bit
normalized residue. Include the sign at d and any
orientation bits still needed. The product AB takes
48 bits, and the combined signed expression fits
in a 64-bit word. Once the tags are prepared the
only two-variable product in this expression is AB.
Constant modular reduction and the stride operations
cost additional word arithmetic. Preparing the tags
includes computing the remainders of the original
long inputs unless supplied by the joining operation.
The unshifted exponent guard through \(L=24\) gives
\(k<2^{26}<3^{17}\), so the elementary alternative
\(k=(de-1)H^{-1}\bmod3^{17}\) works too.

## A second implementation from binary heads

The [earlier circle head rule](prime_norm_half_lottery_relabel.md)
used an additive norm. Here take unshifted exponents
on both factors, so \(x=2^Luv\) with
\(u,v\in[1,2)\). Reject outside \(-1\le L\le24\).
Round each mantissa down to a multiple of
\(p=2^{-24}\), obtaining U and V. Set
\(x_0=2^LUV\). Reject if \(x_0>K+3/8\). For \(L\le23\)
the remaining error is less than two since
\((U+p)(V+p)-UV<4p\). At \(L=24\) the cutoff
forces \(UV<3/2\), so
\(U+V\le1+UV<5/2\). It follows that
\[
                  x_0\le x<x_0+2.5+p .
\]
This gives \(k<K+3\), and the next exterior k with
the correct orientation is already \(K+3\). Thus
\(k\le K\), so the true-slot bound applies. The
interval \([x_0-3/8,x_0+2.5+p)\) has length less
than three and contains exactly one \(1\bmod3\)
integer, namely k. Return
\(i=\lceil(x_0-11/8)/3\rceil\). This version uses
two 25-bit leading integers and a 50-bit product.
It needs no further ternary residue after orientation.
The leading integers can be read directly from
canonical binary inputs with no pass over the low
limbs, provided their lengths are known.

### A separate additive tag

For a reader combining linear sums of separate
endpoints, write \(T=2^s,\ R=2^r,\ r\le s\) and
\(Z=d^{-1}\bmod TR\) in the nonnegative range.
Because \(e=Z\bmod T\), one has
\[
 hk=\frac{de-1}{T}
  =e^{-1}\lfloor e/T\rfloor-d\lfloor Z/T\rfloor
       \pmod R .
\]
Indeed \(d(e-Z)\) differs from \(de-1\) by a
multiple of TR and \(d=e^{-1}\bmod R\). On a
contiguous interval starting with coefficient
\(k_0=1+3i_0\), multiply
\[
 \chi(d)(-d\lfloor Z/T\rfloor-hk_0)
       +\chi(e)e^{-1}\lfloor e/T\rfloor
\]
by \((3h)^{-1}\bmod R\) to obtain the signed local
address. For stride \(2^v\) compute through \(r+v\)
bits with \(r+v\le s\), check the low v bits then
divide by \(2^v\). The range check is still needed.
The extended binary inverse is a cost of this option.
Its high digit cannot in general be omitted.

## Physical counterexamples at smaller precisions

For each row the two entries use the **same** H.
The d entries are prime, one modulo twelve, between
\(2^{31}\) and \(2^{32}\). Set \(e=(1+Hk)/d\)
at each entry. The [replay](gfn_theta_line_circle_signed.py)
checks divisibility feasibility and all head bounds
by integer inequalities.

| Control | k | Next k | d | Next d |
| --- | ---: | ---: | ---: | ---: |
| 23 fractional bits, adjacent ranks | 25,165,819 | 25,165,822 | 2,554,880,521 | 2,554,880,689 |
| 23 fractional bits, endpoint | 25,165,822 | 25,165,825 | 2,554,880,869 | 2,554,881,001 |
| Shifted bins, modulus \(3^{15}\) | 8,388,607 | 22,737,514 | 2,300,002,753 | 4,079,267,221 |
| Unshifted bins, modulus \(3^{16}\) | 18,000,001 | 61,046,722 | 2,250,000,793 | 4,144,056,517 |

Restrict H to \([2^M,2^M(1+2^{-40}))\), still over
\(2^{171699984}\) starts by the same primorial
estimate. For each entry solve \(Fwk=-1\bmod d\).
All eight d are different and coprime to \(6Fk\),
so the allowed start indices j have one simultaneous
residue modulo a product smaller than \(2^{256}\).
Hence these assignments are possible together.
All e are between Y and H, two modulo three and
one modulo four.

In the first two rows both pairs have identical
unshifted exponents at \(L=24\), and the 23-bit
mantissa cells including the leading unit at scale
\(2^{23}\) are \((9980002,10576460)\) and
\((9980003,10576460)\) respectively. The first row
needs two different weights in the final 32-rank
block. The second needs different clipping decisions.
In the third and fourth rows both d and k agree
modulo the indicated power of three, forcing the
same residue of e. The third has \(L=23\) in the
shifted bins and two true addresses, differing by
\(3^{14}\). The last has \(L=24\) in the unshifted
bins and one exterior address. These are limits of
the indicated packet layouts. They do not exclude
other encodings or other ways to compute an aggregate.

## Protocol for the alternating circle sign

The [alternating version](gfn_theta_line_circle_local.md#alternating-the-sign-on-an-ordinary-circle)
uses \((-1)^{y/4}\) on positive odd-even representations.
It has a different composite support. Test two obstructions.
First try two primes at 17 modulo 24 with opposite
signs. Then test whether an ordinary *linear* sum
of arbitrary paired divisor residue weights can at
least be odd at a prime and vanish at every squarefree
composite with a divisor outside the one-modulo-eight
classes. Check every directed weight on the four
eligible classes modulo 24, with values modulo four.
Include all three nonidentity classes separately in
semiprimes and together in a triple. Try to carry the
obstruction to arbitrary fixed residue moduli on the
unbounded progression, keeping the limitation to that
domain explicit. Use an additional small audit only.

## Obstruction for rational residue weights

In this section M is no longer needed. Fix a rational
modulus m divisible by 24 and a unit class \(a=17\bmod24\)
modulo m. The calculation can be restricted to a fixed
slot and start progression **without the finite size
cut** by taking \(m=6Fk_i,\ a=1+Fw_0 k_i\). Further
enlargements can use any compatible unit lift. Each
pair weight depending on \(d,e\bmod m\) is a function
\(f(x)\) of \(x=d\bmod m\) on this progression, since
\(e=a/x\bmod m\). Use d equal to one modulo three to
orient. Summing both orientations also folds into
such a function.

**Support alone.** Work modulo \(2^r\) with \(r\ge2\).
To give an odd result at primes, \(f(1)\) must be odd.
For any unit x one modulo three and unequal to one
modulo eight, Dirichlet's theorem supplies distinct
primes in classes \(x,a/x\bmod m\). Their product has
a forbidden prime and its oriented sum is \(f(1)+f(x)\).
Hence forcing zero requires \(f(x)=-f(1)\).

Now choose three prime classes \(3,5,7\bmod8\), all
two modulo three, with product a modulo m. Choose the
first two by CRT, then the third by division into a.
Choose distinct primes in these classes. The product
again requires zero. The oriented divisors are one
and the three products of two primes, which are all
nonidentity modulo eight. Their sum is \(-2f(1)\),
nonzero even modulo four. This excludes the whole
linear residue-weight scheme on the unbounded domain,
even allowing arbitrary signs on the desired support
and without requiring any specific value on split
composites.

**The exact sign at primes.** Already 17 and 89 have
respective imaginary coordinates 4 and 8 but the same
class modulo 24. For general m the standard prime
ideal theorem in ray classes gives the analogous
statement in \(\mathbb Z[i]\). Choose Gaussian residues
with norm a modulo m and with imaginary part zero or
four modulo the binary part. In each case the real
square is one modulo eight and hence lifts to the
required binary precision. At an odd prime every unit
is a norm modulo the prime, by the split product or
the norm on the quadratic finite field. A nonzero
coordinate derivative lifts the representation to
each prime power. Combine these choices by CRT. The two
invertible Gaussian classes have infinitely many prime
generators of rational prime norm, since each ideal
ray class has positive prime density while degree-two
prime ideals contribute only \(O(\sqrt X)\) up to
norm X. A generator in the prescribed class exists
by the definition of the ray class of a principal
ideal. Taking absolute values preserves each sign.
This last argument is unnecessary for the linear
support obstruction.

Neither argument asserts that those primes occur
within the finite physical window. A sign derived
from Gaussian coordinates has more information than
a term depending only on the rational divisor residues.

## Work, validation and limits

The actual [proof and replay budget](gfn_theta_line_circle_cofactor.md#price-and-validation)
allows 10,295,930.931 seconds for all reader work and
overruns. The [conditional .99 score](gfn_theta_line_circle_project.md#selection-costs-and-evidence)
of .551326 with a 32-rank terminal block still requires
the same prime model, concentration assumption and
execution, square and pair-risk charges. The 25-bit
direct comparison costs 1,231,257.695553 /
1,243,694.493227 T4-years at nominal / .99 density.
The shorter packets are exact and incur no additional
mathematical miss risk when their matching hypotheses
hold.

One signed pass can replace five complete inverse
scans in a literal implementation, saving 80% of
these traversals (5×). But a single pass with each
address exposed can toggle a **32-bit parity bitmap**
and replay all five parity decisions afterwards.
The whole panel of \(2^{23}\) parity bits occupies
one MiB before any storage for the matched records.
Against that comparison the signed pass saves zero
traversals. The packet can reduce the cost of
per-match clipping for either implementation.
A true aggregate operation that answers only one
restricted sum could have different pricing.

Even the shorter literal scan tests more than
\(2^{166096399}\) possible small divisors per full
pass. To see this, the primes through Y give a
unit fraction at H exceeding
\((3/2)\cdot .0224/.69315\) before any new primes
of w, by the [rough slope](gfn_theta_line_circle_cofactor.md#bounding-the-number-of-surviving-composites)
and omission of three. There are fewer than
\(8807713\) additional primes since
\(w<2^{M+1-s}\) and each extra prime exceeds
\(2^{25}\). Their factors in the product have
combined value at least \(1-8807713/Y\). Thus
\(\varphi(H)/H>.035\) and
\(\omega(H)<11000000\) using 2,063,689 wheel
primes through Y. By inclusion-exclusion the units
in \((Y,2^{166096404}]\) number at least
\[
       .035\,(2^{166096404}-Y)-2^{11000000}
         >2^{166096399}.
\]
This whole range is already below the first square
root. The full inverse permutation has even more
entries. Orientation at three and the signs are
inexpensive at each record, but reading the two
endpoints, computing the inverses, finding the
matches, accumulated output and recovery still
need pricing. No end-to-end savings, 0% and 1.0000×
against the [matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_signed.py
~~~

The [checker](gfn_theta_line_circle_signed.py) used
five complete inverse permutations in the chosen
orientation. Where the scaled wheel is too short,
it separately counts divisors through \(3n-2\) by
division. They are below every square root on the
test boards. Both inverse methods then agree with
literal odd-even circle counts at every address.

| H | Slots | Oriented records | Proper pairs with both partners above cap | Negative signs there | Weighted checks | Unsigned mismatches |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 131,200 | 64 | 5,654 | 47 | 20 | 1,887 | 421 |
| 8,260 | 4 | 301 | 5 | 4 | 5 | 0 |
| 66,220 | 4 | 2,219 | 4 | 0 | 5 | 0 |
| 1,101,100 | 2 | 35,254 | 4 | 2 | 1 | 0 |
| 2,101,120 | 64 | 79,883 | 67 | 31 | 1,887 | 518 |

All 138 inputs were distinct. Both packet types and
the unary tag matched 123,311 oriented records.
Dropping the e orientation admitted 231 spurious
products. Restricting to coprime pairs changed three
ordinary counts. Dropping the high inverse digit
changed 69 local contributions. All 3,785 contiguous
and strided weighted tests passed with signs. Among
128 weight rules odd at one modulo four, two survived
the semiprimes \(19\cdot11,13\cdot5,7\cdot23\)
and neither survived \(11\cdot5\cdot23\).

The last five-board M4 run took .51 CPU / .68 elapsed
seconds, 18,153,472 bytes peak. The sign audit took
.02 CPU / .04 elapsed. Including both collision
searches and the first boards, .74 CPU / 1.08 elapsed,
peak 18,268,160 bytes. Additional setup arithmetic
was unmetered. No GPU, cloud, training, target labels
or physical rate estimates. Independent review of the
packet proof remains pending. Next test whether the
paired high cells can be counted together before
visiting individual inverse records, measuring the
cost of supplying a clipped count in each cell.
