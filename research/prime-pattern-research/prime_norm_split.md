# Seven periodic divisor sums and a 23-query selector

## Protocol · 2026-12-19

Test replacing [ordinary norm parity](prime_norm_prefix.md)
by existence of a nonzero coefficient. Start from the
[real cyclotomic ideal criterion](tower_norm.md) at
conductor 512. Allow false positives and replace the large
positive coefficient by a product of **seven** divisor
sums over the quadratic extension of the field of 127
elements. The intended interval reply is one bit testing
the sum of the coefficients for nonzero. Check composite
cancellation, especially on paths using a skipped root.
Compare with an exact Boolean existence oracle, a smaller
conductor and a completely positive ideal count.

Use three independent rows of sizes \(2L,L,L\), 23
answers and one deterministic proof with signed replay.
Randomize the wheel residue outside 2, 3 and 5 to recover
at least 48 million bits of extra length for cofactor
estimates. Use the small-prime strip through 31 below
\(2^{46}\) and the two-endpoint Dirichlet GRH bound
above it, with a split-product cutoff of \(2^{83000000}\).
For the remaining squarefree composites use a greedy
divisor and a sieve at \(2^{23000000}\). Separately
sieve the residual of a single squared prime through
\(2^{64}\), charging all larger squares, cubes and double
squares. Target a total spurious expectation below .35
across the \(2^{23}\) slots and a net success lower
bound above .502. Charge first-mark collisions in order
and test both a Markov overflow debit and a debit using
prime pairs with other marks. Include execution loss,
sampling caps, proof distance, setup and the annual
allowance for actually reading the intervals. Preliminary
bounds informed these choices. Grant no time saving
without an acquisition algorithm and price.

* Enumerate all odd labels equal to minus one modulo
  512 below \(2^{20}\), split in two equal ranges.
  Compare direct divisor enumeration over a small
  field with independent trial prime exponents, the
  local ideal counts, squarefree split products and
  FLINT primality. Test the trace reduction using
  complementary divisors. Force nonsplit squares,
  genuine split composites and examples requiring
  every character. Compare the norm support with
  the relaxed criterion, including a strict difference.
* Test a reduced wheel with \(D=512,\ W'=7\cdot11\),
  four unrestricted anchors per residue, two slopes
  and eight slots. Check accepted residues, equality
  of the two sampling laws, actual finite clipped
  pair sums and coverage of all prime and composite
  cases by the greedy and square categories at a
  reduced threshold. Check complete periods of the
  additive sieve with a nonempty set of exceptions.
* Test all ternary words of lengths 1, 2, 4 and 8,
  including an empty last row, using a deliberately
  small modulus to force cancellations. Check the
  ordered collision and overflow inequalities on
  every word, and the actual decision tree on small
  products of rows. Check physical 23-call paths,
  cancellation at 127 and the effect of reversing
  a child. These checks test the mathematics and
  implementation only. Use one low-priority CPU
  thread with small inputs.

### Tightening and transfer after the initial replay

The reduced wheel had no marked composites. Add forced
accepted rows starting at split semiprimes, checking the
actual clipped prime crossings in both directions. Test
a second pointwise inequality that absorbs every row with
at least three primes in the existing Bonferroni loss,
as suggested by the prime-researcher. In every version
remove all supported square cases by coupling before
using the unit-weight argument. The conductor comparisons
away from 512 use a hypothetical unit indicator unless
an explicit field realizing the weights is supplied.

Combine the [public pre-sieve](prime_norm_public_sieve.md)
with actual small field weights at conductors
\(2^{13},2^{14},2^{15}\). Use the independently checked
TF25 wheel density, the TF32 Mertens upper and widths
2,676,000, 1,338,000 and 1,338,000. Pre-sieve only the
selected row. For the field of 8191 elements and its
quadratic extension test the shortest positive vanishing
sum of powers of two. Check every toy ternary word with
an arbitrary retained subset of its false positives,
including a gap carrying a deleted mark and a wrong
child. Charge case-specific cap overflow and the entire
pre-sieve cost. Use the .502 threshold for a margin and
report sensitivity to the half-odds threshold itself.

## Conditional result

With 23 exact one-bit tests the seven-sum construction
has net discovery probability **above .5392038** under
Dirichlet GRH, the stated execution model and zero prior
exclusions. With a public sieve and 22 answers the
12-sum construction gives **above .5023551**. These
are mathematical reductions. The time to obtain the
answers on physical labels is open. A separate
[six-factor analysis](prime_norm_split_six.md) with
a larger field and sharper divisor estimates also
clears half odds at 23 answers.

### Sampler and prime supply

Take \(H=332192840=2k,\ X=2^H,\ K=2^{k+400},\,
J=2^{k+368},\ L=2^{21},\ Y=2^{25}\) and the
[low-origin parameters](prime_norm_prefix.md).
Let \(W\) be the odd primorial through \(Y\),
\(\ell\) the least odd integer at least
\(\operatorname{bits}(W)+457,\ d=k-\ell,\ D=2^d\)
and \(m=2DW\). Put \(W'=W/15,\ M=30D,\ T=KW'\).
Use the unique odd \(0<c_*<30\) such that
\(Dc_*-1=7\bmod15\). For width \(n\) define
\[
 \begin{aligned}
 A_b&=m\lceil X/(2^{27}m)\rceil+Dc_*-1,\\
 A&=A_b+Mx,\qquad 0\le x<T,\qquad \gcd(A,W')=1,\\
 \Delta&=\lfloor255X/(256nm)\rfloor+b,\qquad 0\le b<J,\\
 N_i&=A+im\Delta,\qquad 0\le i<n .
 \end{aligned}
\]
Use independent rows, uniform raw \(x\) conditioned as
shown and independent uniform \(b\). Every label is
31 modulo 96, two modulo five and a unit at the wheel.
It is minus one modulo \(2^d\), with \(d\ge117521799\).
The [primorial bounds](quadratic_line_radius_strip_grh.md)
give \(T>2^{k+48000397}\). Acceptance is exactly
\[
 \eta=\frac{\varphi(W')}{W'}=\frac{15/4}{m/\varphi(m)}
       >\frac{15}{124}.
\]

Write \(x=r+W'a\). Given accepted \(r\), the original
independent uniform \(K\)-range of \(a\) remains. Its
origin has \(c_0=c_*+30r\) in \((0,2W)\). All earlier
size, unit, prime-count and proof-distance bounds
therefore hold at each such \(r\). In particular each
row has distinct labels between \(X/2^{27}\) and
\(511X/512\), with more than \(2^{k+377}\) eligible
prime anchors per slot at every slope, conditionally
on GRH. Different rows can coincide. Draws are
independent even though labels within a row are not.

Use the [two-endpoint bounds](prime_norm_prefix.md)
\(u/L\le\Pr(P_i)\le v/L,\ \Pr(P_iP_j)\le c/L^2\)
for the prime flags, with \(u>.28062076,\ v<.281715,\,
c<.07936333\). Singles are uniform in slope and the
pair bound is averaged. Generating just \(r\) by
rejection from its least sufficient bit length and
then drawing \(a,b\) avoids repeating the long words.
Per attempt success exceeds \(15/248\). Cap at 1,024
tries per row, debiting less than \(2^{-80}\) by
coupling to uncapped draws. With at most 48,574,160
bits per proposed residue the three streams require
at most 425,732,395 packed bytes in expectation and
18,777,050,043 bytes at the cap. Rejected residues can
be streamed one at a time. Charge the actual generation,
wheel tests and all rejected proposals.

### A small-field weight

For \(Q=2^t,\ g=2^{t-2}\) call a prime split if it is
\(\pm1\bmod Q\). The group of odd residues modulo sign
is cyclic of order \(g\), generated by five. Indeed
\(v_2(5^{2^j}-1)=j+2\) by repeated squaring, and its
powers are one modulo four. In the maximal real
cyclotomic field the residue degree \(f_p\) at an odd
prime is its order in this quotient by Frobenius.
The number of integral ideals of norm \(p^e\) is zero
unless \(f_p\mid e\), and otherwise equals
\(\binom{e/f_p+g/f_p-1}{e/f_p}\), by distributing
\(e/f_p\) among \(g/f_p\) primes. Multiply over prime
powers. This gives the positive support criterion
\(p^e=\pm1\bmod Q\) at every exact prime power. It
does not require a principal ideal.

Use \(t=9\) and \(i^2=-1\) over \(\mathbb F_{127}\).
The element \(\zeta=2+39i\) has norm one and
\(\zeta^{64}=-1\). Define
\[
 \chi(\pm5^j)=\zeta^j,\qquad
 W_t(N)=\prod_{h=0}^{t-3} \sum_{d'\mid N}\chi(d')^{2^h}.
\]
Every label has \(\chi(N)=1\). Complementary divisors
give conjugates because \(127=-1\bmod128\), so each
sum is in the base field. Each can also be obtained
by summing \(2\operatorname{Re}(\chi(d')^{2^h})\) over
strictly smaller divisors. None of the labels is square.

For \(p^e\Vert N\) nonsplit of order \(2^r\), the factor
\(h=r-1\) has local sum \(\sum_{j=0}^e(-1)^j\). An odd
exponent kills it. Consequently squarefree labels with
any nonsplit prime have weight zero. If all primes split,
the squarefree weight is \(g^{\omega(N)}\), **one** in
this field. In particular every prime label has weight
one. At higher multiplicities this screen can retain
more composites than the positive ideal criterion. The
calculation below charges them separately.

All seven order levels are needed for this particular
product to kill every nonsplit squarefree semiprime.
Choose the two prime classes inverse up to sign with
common order \(2^r\). A factor with exponent \(a\)
vanishes precisely at \(v_2(a)=r-1\). These seven
requirements are disjoint. This observation concerns
exact local cancellation, independently of the number
of false positives a policy could tolerate.

## Bounding the unwanted weights

All the following bounds are uniform at a fixed slot
and slope with the indicated random origin. Write
\(B=83000000,\ z=23000000\) and
\(S=\sum_{Y<p\le2^B,\ p\ \mathrm{split}}1/p\).

### Harmonic mass and short products

On \((Y,2^{46}]\) remove multiples of the ten odd primes
through 31 in both split classes by inclusion and exclusion.
A residue class modulo \(v\) has reciprocal mass within
\(1/Y\) of \(\log(2^{46}/Y)/v\) there, by partial
summation of the counting discrepancy from \(Y\).
Thus this part costs at most
\[
 \frac{42\log2}{Q}\prod_{3\le p\le31}(1-1/p)+2^{11}/Y .
\]
Above \(2^{46}\), use the [explicit GRH count](quadratic_line_radius_strip_grh.md)
in each class with error \(a\sqrt y\log y\).
The bracket divided by \(\log y\) is decreasing.
At \(t=9\) take \(a=.12\), and through \(t=15\)
take .14. On \((2^b,2^{b'}]\) partial summation gives
the upper bound
\[
 \frac1g\log(b'/b)+2a(3b\log2+4)2^{-b/2}.
\]
The omitted integral tail absorbs the upper endpoint.
The error is below .000003 at 46 bits for \(t=9\),
below .000004 for the larger conductors, and below
\(10^{-9}\) at \(b\ge B/2\). Thus \(S<.129991\) for
\(t=9\).

Let a squarefree supported composite have largest prime
\(P\) and remaining product \(v_*=N/P\). First take
\(1<v_*\le2^B\). Before conditioning on the wheel,
count \(P\) in the label interval divided by \(v_*\),
in its one reduced class modulo \(M\). Use the first
label minus one and the last plus \(M-1\) before
division. The raw length is exactly \(MT/v_*\) and
both endpoints are in \([X/(2^{27}v_*),X/v_*]\).
Divide by \(\eta T\). As \(M/(\eta\varphi(M))<31\),
the main term is at most \(31/[v_*(H-27-B)\log2]\).
All endpoint errors together are bounded by
\[
       \frac{2^{k+29}}{\eta T}
                \sum_{v_*\le2^B}v_*^{-1/2}<2^{-120}.
\]
The reciprocal mass of the products is at most
\(\prod(1+1/p)-1\le e^S-1\) on the split primes
through \(2^B\) above \(Y\). Across \(4L\) labels this
costs less than **.209005** at \(t=9\).

### Residual sieve and longer products

For any specified divisor \(v_*\le2^k\) coprime to
\(M\), the raw progression of quotients has at most
\(T/v_*+1\) terms and step \(M\). For an all-split
residual after acceptance, exclude one residue at
every prime through \(Z=2^z\) except 2, 3, 5 and
split primes above \(Y\). The
[additive sieve](prime_norm_prefix_message.md) bounds
its count by \((T/v_*+1+Z^2)/G\), with \(G\) the sum
of \(1/\varphi(b)\) over squarefree \(b\le Z\) from
the sieving primes. Start from the harmonic sum through
\(Z\), drop all omitted prime powers at the cost of
their reciprocal Euler products, then group the rest
by radical. The sum at each such radical is at most
\(1/\varphi(b)\). The above-wheel omitted product
costs at most \(\exp(S+1/Y)\) by the square tail.
Thus, including rejection, the probability is at most
\[
     C_z/v_*,\qquad
     C_z=\frac{31\exp(S+1/Y)(1+2^{-100})}{z\log2}.
\]
The raw length bound has over two million spare bits
for the rounding and \(Z^2\) terms.

Now take \(N/P>2^B\). If any prime in that complementary
product exceeds \(2^B\), choose it as the divisor. It
is at most \(2^k\) and has harmonic mass at most
\(\log(k/B)/g+10^{-9}\) over all choices. Otherwise
multiply its factors until first exceeding \(2^B\).
The resulting divisor is at most \(2^{2B}<2^k\). If
there are two factors, one exceeds \(2^{B/2}\), so
the total reciprocal cost is at most
\(S((\log2)/g+10^{-9})\).
All products of at least three cost at most
\(e^S-1-S-S^2/2\) by the ordered exponential expansion.
Multiply the sum of the three bounds by \(4L C_z\).
This costs less than **.120864** at \(t=9\).
The squarefree composite expectation is below .329869.
Use \(e^x\le1+x+x^2/[2(1-x/3)]\) at \(0<x<1\)
and the rational log bounds of the replay.

### Repeated primes

At each fixed accepted residue use \(1/b+1/K\) for
a divisor \(b\) coprime to the wheel. Charge squares
of primes above \(2^{64}\), all cubes, and two distinct
squares with primes at most \(2^{64}\) by reciprocal
tails. There are at most \(2^k\) square or cube bases
in each sum and at most \(2^{128}\) double-square
choices. For exactly one smaller square \(p^2\), with
no cube, the remaining squarefree cofactor must be
all split if the weight is nonzero. Use the raw sieve
above on that cofactor. The total loss is at most
\[
       4L(2^{-64}+3/(2Y^2)+C_z/Y+2^{-100})
                  <5.648\cdot10^{-7}\qquad(t=9).
\]
Set every such weight to zero in the policy analysis,
then subtract this coupling cost once. This matters
because a repeated-prime weight could cancel an earlier
prime with very few terms.

## Ordered search and finite-field cancellation

For the first two rows in order ask whether the field
sum on the row is nonzero. Use the first positive row,
or the third, untested, if both were zero. Repeatedly
query the left part and keep it on nonzero, otherwise
keep the right. At one position submit it. On widths
\(2L,L,L\) this uses at most \(1+22=2+21=23\) replies.

Use \(Z_0\) for the row prime count, \(F\) for the
squarefree extra count, \(C_-\) for pairs of an extra
before a prime and \(C_+\) for the reverse. The prime
moment lower bound is \(p_n=nu/L-\binom n2 c/L^2\).
Write \(e_n\) for the squarefree extra upper scaled to
\(n\) labels. In either direction,
\[
       \mathbb E C_\pm\le b_n
            =e_n(n-1)v/(2L)+2^{-100}.
\]
Indeed freeze the wheel residue and \(a+i\Delta\)
at the extra label. Whether it is an extra is then
fixed. In the clipped interval of slopes count the
other label at \(j\ne i\) by GRH at step \(m|j-i|\),
with unchanged prime support. Sum the main lengths
back over the actual draws, then average the wheel
residue. There are fewer than \(2K\) frozen values,
so the error per pair is at most \(2^{-338}\).
Use the uniform marginal bound on the extra at each
slot and sum the \(\binom n2\) ordered placements.

Suppose every nonempty vanishing sum of surviving weights
has at least \(h\ge3\) terms. For independent suffix
success \(s\), zero on the last row, the following
pointwise lower bound applies after averaging the suffix.
\[
 s+(1-s)(Z_0-\tbinom{Z_0}2)-sF
                      -(1-s)(C_-+C_+/(h-2)).
\]
At zero primes only an extra can interrupt continuation.
At one or two, an extra before the first prime pays for
failure. Otherwise losing that prime requires a vanishing
queried sum containing it, so at least \(h-2\) extras
follow it. At three or more the right side is nonpositive
with any extra. With no extras a zero tested row continues,
and a nonzero row always retains a nonzero child until
a prime is reached. The untested last row has \(s=0\).
Thus apply the increasing update in reverse row order
\[
 s\longmapsto p_n+(1-p_n)s-e_ns
             -(1-s)b_n(1+1/(h-2)).
\]
At \(t=9,\ h=127\), subtract all repeated-prime,
sampler, execution (.002002) and distance (\(2^{-60}\))
debits. The [replay](prime_norm_split.py) gives
**.5392038193**. For comparison, pure existence gives
.5394966223. A Markov debit for any row of 127 marks
gives .5280263236. Charging a lost first prime to
its 126 or more following marks, including other primes,
gives .5375388892. The simpler existence calculation
at \(t=8,10\) gives .3915057 and .5998356 respectively.
Those two figures assume an existence reader.

### Public sieve with 22 answers

Take \(n=2676000,1338000,1338000\) and
\(M_j=L,L/2,L/2\) respectively. After the root decisions
apply the [public sieve and survivor descent](prime_norm_public_sieve.md)
through \(2^{32}\) to just the selected row. Each left
question uses the full physical interval from its first
to last survivor, including gaps. When a prime is present
and no earlier mark exists, an earlier queried interval
cannot spuriously intercept it. Any left interval containing
it and returning zero pays the same \(C_+\) charge, even
when the other terms come from deleted slots. On three
or more primes with no extras every nonzero term survives.
Thus the same argument applies except for overflow on
a prime-bearing row, which is debited separately.

Use the [independent reciprocal computation](quadratic_line_radius_strip_singular_one_word.md)
\(.03240017066179<V=\varphi(m)/m<.03240017180909\).
It gives \(u>.2811038975,\ v<.2811039304,\,
c<.0790194197\) by the same endpoint calculation.
The reciprocal product at 32 bits divided into the
inverse of this lower bound on \(V\) gives
\(\sigma<.782087\) for public sieve survival. Reuse the
8,192-companion factorial bound with these new widths
and this upper \(\sigma\). The clipping proof holds at
every accepted residue. The sum of overflow debits
is below .000020731.

Over \(\mathbb F_{8191}[i]\), the norm-one element
\(2+181i\) has order 8,192. Raise it to \(8192/g\) for
each required character. Again the sums are in the
base field. Every nonzero squarefree weight is a power
of two. Combine equal powers by carrying the exponent
cyclically modulo 13 until all remaining powers are
distinct. A nonempty zero sum then needs all 13 powers,
so \(h=13\) suffices. At \(t=15\) all weights equal one,
giving \(h=8191\).

| \(t\) | Divisor sums | Squarefree extra upper per \(4L\) | Net lower |
|---:|---:|---:|---:|
| 13 | 11 | .017993 | .50077634 |
| 14 | 12 | .009010 | .50235510 |
| 15 | 13 | .004545 | .50316415 |

Only the last two clear the .502 margin. These use a
different field and additional public arithmetic.

## Acquisition and checks

The [trace-three calendar](prime_norm_prefix.md) includes
546,863,877 squares and 761,534,917 linear operations on
each of the deterministic primary and separate signed
replay. At .0066899224 T4 seconds per square and zero
to .001 per linear operation, 75 reserve days, three
hours for setup and bookkeeping and 12–60 input seconds,
16,205,116–17,728,234 seconds remain. The 23-answer
version has 195.71–214.10 hours per answer on average.
At the public sieve assumptions of 100 µs to 1 ms per
prime plus generation, strikes and bitmap work, the
22-answer version spends 27,110–246,710 additional
seconds and has 201.49–223.49 hours per answer. All
sampling, conditioning, transfers, retries, extraction
and actual interval arithmetic must fit these figures.

A direct representation of an answer takes one
coefficient of an ordinary series. For each factor use
\(\sum_{d'\ \mathrm{odd}}\chi(d')^{2^h} x^{d'}/(1-x^{d'})\),
multiply the series **coefficientwise**, then multiply
ordinarily by \(1/(1-x^{m\Delta})\). Read at the last
label of the interval, subtracting the prefix before
it starts. The origin is below the step. The seven
sums use only a small periodic table, yet a full scan
of odd potential smaller divisors at even one physical
label visits more than \(2^{166096405}\) entries.
The calculation gives no affordable implementation
of this coefficient operation.

The [small replay](prime_norm_split.py) used 2,048
consecutive reduced labels with 179 and 158 primes in
the two ranges. None of the composites marked there.
Nine forced controls required every order level, included
a split semiprime and distinguished a nonsplit square
case from the ideal test. The initial wheel had 318
primes among 1,080 labels and zero extra-prime pairs.
The first forced semiprime did not exercise both orders.
Extending to eight forced semiprimes gave 19 earlier
and 47 later crossings on 448 clipped comparisons.
The main wheel had 3,360 clipped comparisons and six
finite sieve checks. The ternary replay checked 19,962
inequalities, 6,561 trees and 12 physical sparse paths.
The public version checked 197,436 inequalities including
21,870 visits to gaps with deleted marks. Dropping the
later-extra term failed 1,109 times.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_split.py
~~~

The initial, failed and extended runs together cost
.98 M4 CPU seconds, 1.10 summed wall seconds and
31,293,440 bytes peak RSS. No empirical extrapolation
of the toy prime rate was used.



