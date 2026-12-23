# CRT word audit for odd-length squares

## Preregistered test · December 21, 2026

Test the three [schoolbook price leads](gfn_discovery_odd_price.py)
\((r,s,f)=(5,18,17),(5,19,9),(9,17,19)\).
Use the [local radices](gfn_discovery_odd_twist.md) with \(k=20\),
the least positive \(a\) satisfying \(2a2^{k-s}=1\bmod r\),
and the smallest odd d such that \((2^a d^r)^{2^k}\ge 2^{332192807}\).
This conservative bit threshold puts each arithmetic fixture above
the decimal floor. Use the largest f primes below \(2^{31}\) in
the progression \(1\bmod 2^{s+1}\) and the first consecutive f
primes in ascending order sufficient for the \(\beta=9/16\)
coefficient bound with \(C_{\max}\le .99Q\). Check both
multipliers, every distinct radix and every output prime.

Reject a single signed 64-bit accumulator if one admissible centered
CRT vector overflows it. Likewise reject a raw signed 32-bit
Montgomery quotient with an explicit out-of-range witness. Align
all input signs to the row, zero the least expensive column, and
try moving one more word inward by up to 16. These are arithmetic
adversaries, with no claim that a given square produces the words.
Check a repair in four-column groups against exact dot products.
Require a proof of integer ranges as well as the test vectors.
Account for extra operations separately from multiplier headroom.

Check whether a \(2^{59}\) reciprocal dot, signed 32-bit predecessor
and split 48-bit fractional dot suffice at all phases. Reject this
precision certificate for any failed range or digit invariant.
Use no primality labels or GPU timings. Measure only local CPU
cost and credit no campaign savings.

## Follow-up before a full-strip certificate

The first nine-prime bank passed the projection and every raw
row check. Test a single bank for the entire k = 21 workload of
the [strip study](gfn_discovery_odd_price.md#single-accumulator-and-supply-test).
Take all four shifts u, even and odd v, a conservative lower
endpoint \(2^{332192806}\), and upper endpoint \(2^{333192839}\).
Choose the lowest consecutive bank meeting the .99Q
threshold throughout. Grant the most adverse signs and
magnitudes for every matrix, even combinations that may be
unattainable. Require all terminal, projection, matrix and emission
ranges to pass with no intermediate matrix correction. Check
the signed reciprocal and fractional carry on both strip ends
against direct arithmetic with independent predecessor values,
including both shift signs. This addresses the carry tariff
only. It assumes signed inverse output and the required input
parity.

## A nine-field bank for the entire strip

Use \(k=21,\ r=5,\ s=19,\ B=2^a d^5\) with \(1\le a\le4\).
The [integer audit](gfn_discovery_odd_words.py) encloses each
endpoint power with a 192-bit mantissa rounded outward after
every squaring. Including the lower bit slack gives 673,230,887
integer d positions, 108 more than the exact raw count in the
[supply check](gfn_discovery_odd_price.md#single-accumulator-and-supply-test).
The following consecutive primes equal 1 modulo \(2^{20}\).

~~~text
1513095169 1536163841 1541406721 1555038209 1558183937
1570766849 1572864001 1594884097 1601175553
~~~

The progression sieve and deterministic strong-prime check agree.
Write \(Q=\prod p_j\), \(M_j=Q/p_j\), \(J_p=\lfloor p/2\rfloor\),
\(\mathcal R=2^{32}\) and \(\beta=9/16\). For every d in the
strip the largest coefficient bound from the
[odd square](gfn_discovery_odd_twist.md#exact-deterministic-lift)
is below .934100Q. Its maximum occurs at an upper endpoint
since each radix grows with d. The projection error and largest
scale products are bounded using the lower endpoint in each
phase, with the same scale shift throughout that phase.

For a numerator A, signed Montgomery reduction returns
\(z=(A-p\,\operatorname{center}(A p^{-1},\mathcal R))/\mathcal R\).
Here and below center uses the half-open interval with its left
endpoint included. For the schoolbook terminal
\(|A|\le9J_p^2 < .625419\cdot2^{63}\). Even after adding the
worst possible \(p\mathcal R/2\), the bound is below
\(.998222\cdot2^{63}\). Hence z fits a signed word. Since
\(\mathcal R<3p\), one conditional addition or subtraction
centers it. The carry matrix below gives
\(|z|<.982294\cdot2^{31}\) before correction on every row.

For the final emission, write t for the centered input words
and z for the output of the carry matrix. The three summands are
\[
 t_j\operatorname{center}(\lambda M_j/\mathcal R,p_j)
 +z_{i,j}\operatorname{center}(-R_i,p_j)+(Jz)_{i,j},
\]
where division by \(\mathcal R\) uses the modular inverse and J
is the signed forward shift. The magnitude is at most
\(J_p^2+(2^{31}-1)(J_p+1)<p\mathcal R/2\), so a second signed
reduction returns a word of magnitude less than p with the digit
scaled by \(\mathcal R^{-2}\). The parity of each new digit
follows from c, the radix and the carry quotients modulo two.
The latter use the low bits of each whole row and its adjustment.
Maintaining those bits still costs operations, including when
some local radices are odd.

## Projection certificate

Put \(D=2^{59}\), \(W_j=\operatorname{round}(D/p_j)\),
\(T=\sum t_j W_j\), and
\[
 E=\sum_j J_{p_j}|D-p_jW_j|/(Dp_j).
\]
Center \(t_j=cM_j^{-1}\bmod p_j\) before pairing. Then
\(c=\sum t_j M_j-hQ\). Since \(|c|\le .99Q\) and
\(.99+E+2^{-32}<1\), the correct lift is one of
\(\lfloor T/D\rfloor\) and its successor. Its parity is
\(\sum t_j-c\bmod2\), using the known diagonal bit of c.
Consequently \(S=\operatorname{round}((T-hD)/2^{28})\)
fits a signed word and
\(|S/2^{31}-c/Q|\le E+2^{-32}\).
All h satisfy \(|h|\le(f+1)/2\) since the f input ratios
have magnitude below one half and \(|c/Q|<1\).
The audit bounds the T dot by its sum of absolute products
and checks \(hD\) separately. At the unshifted \(2^{60}\)
scale the 17- and 19-field cases have explicit even c within
their maximum phase bounds where the positive T exceeds
\(2^{63}\) by about 6.25% and 12.5%.

Append \(-h\) to the t vector and Q to the M vector.
For current radix \(R_i\) the whole row entries are
\(a_j=\operatorname{round}(\lambda M_j/R_i)\).
Quantize the residual fractions with denominator
\(F=2^{48}=UV\), \(U=2^{28}, V=2^{20}\), and split each
fixed integer as \(H_jV+L_j\) by nearest division by V.
Use the largest nonnegative u such that
\(K=\operatorname{round}(2^u A)<2^{31}\), with
\(A=\lambda Q/(R_i R_{i-1})\), at the lowest d of a band.
Recompute K at the current d keeping u fixed. Add
\[
 \delta=\operatorname{round}\left(
   \frac{t\cdot H+\lfloor(t\cdot L)/V\rfloor+
        \lfloor K(JS)_i/2^{3+u}\rfloor}{U}\right)
\]
to the whole dot. Before the final nearest rounding the
deviation from the exact combined projection is at most
\[
 \epsilon=A(E+2^{-32})+2^{-u-1}+2/U+
 \frac{\sum J_{p_j}+(f+1)/2}{2F}.
\]
These terms charge the recovered predecessor, multiplier,
both floors and fractional quantization. At a fixed fixture
the exact multiplier error can replace \(2^{-u-1}\).
For the strip the four uniform upper bounds in increasing
shift order are .046206, .035967, .052494 and .040732.
With \(H_*=2^s(2r-1)\) and \(L_*=\min R_i\), each passes
\[
 \epsilon < \beta-\tfrac12-(1+3\beta^2 H_*)/L_*.
\]
The [simultaneous carry identity](gfn_discovery_odd_twist.md#simultaneous-carries)
then restores \(|y_i|\le\beta R_i\) at every step. This
is a deterministic enclosure for correct inputs.

Write \(m_t=\sum J_{p_j}+(f+1)/2\). The low dot is at most
\(m_tV/2\) in magnitude. The upper dot, shifted low,
shifted predecessor and rounding bias together are bounded by
\[
 B=m_t(U/2+1)+\lfloor K2^{31}/2^{3+u}\rfloor+1+U/2.
\]
Both bounds are below \(2^{63}\). Use
\(\Delta=\lfloor B/U\rfloor+1\) to bound \(|\delta|\).
Each actual matrix numerator in field p has magnitude at most
\(m_t J_p+\Delta\). The strip passes
\(m_t J_p+\Delta+p\mathcal R/2<2^{63}\), proving both
signed widths regardless of the particular whole row.
The 11,520 endpoint output words matched the integer oracle,
including both shift signs, multipliers 1 and 3 and near-bound
synthetic coefficients. This replay tests the carry with
supplied coefficients. It does not exercise the full transform.

## Stress cases and a grouped repair

The k = 20 fixtures use d = 8,975,821,079,944,259,155,
6,802,400,354,452,382,913 and 29,012,830,773 in protocol
order. Each row uses centered weights \(a_j\bmod p\).
The two hit columns count rows with an explicit even,
in-range c and zero predecessor causing overflow in either
the exact signed numerator or the mathematical Montgomery
quotient, using exact nearest rounding. The two events
can overlap. The projection column is an upper bound before
rounding. A bound above .0625 leaves the guarantee unresolved.

| f | Bank | Largest field | Rows | 64-bit hits | 32-bit hits | Projection |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 17 | High | 2,146,959,361 | 68 | 39 | 66 | .018322 |
| 17 | First | 2,132,279,297 | 68 | 31 | 68 | .017795 |
| 9 | High | 2,130,706,433 | 36 | 0 | 12 | .509804 |
| 9 | First | 1,492,123,649 | 36 | 0 | 0 | .011239 |
| 19 | High | 2,146,959,361 | 76 | 65 | 74 | 1.074346 |
| 19 | First | 1,732,509,697 | 76 | 0 | 59 | .017317 |

Seed each row with \(\delta\). After every four columns,
including the final partial group, center the accumulator
modulo \(p\mathcal R\). A group adds less than
\(4(\mathcal R/4)(p/2)=p\mathcal R/2\) in magnitude.
The seed also lies inside this radius. Hence the sum before
centering has magnitude below \(p\mathcal R<2^{63}\), and
one signed comparison against each half-modulus boundary
and a conditional high-word correction suffice. The reduction
preserves the final residue. For two words x,y and weights
a,b use \((x+b)(y+a)-xy-ab=ax+by\) modulo \(2^{64}\).
Centering the t words ensures both operands fit signed 32 bits.
The shared xy sums must be available per group. Internal
unsigned wrapping is harmless because the true group sum fits
before interpreting it as signed.

All 3,060 adversarial row tests passed grouped recovery.
This version adds 85, 27 or 95 centering decisions per digit
at f = 17, 9 or 19 while keeping the same multiplier count.
The nine-field strip bypasses those decisions. It retains
input centering, low-bit traffic and terminal correction.
At the two [product prices](gfn_discovery_odd_price.md#products-with-a-full-paired-carry)
the nine-field layout has only 1.25 or 20.25 products per
digit of headroom. Product counts alone cannot establish
elapsed savings. The external layers need their own range
and cost audit. The [screening sensitivity](gfn_discovery_odd_price.md#equal-odds-sensitivity)
already projects a loss at the full per-position fee.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_odd_words.py
~~~

One low-priority M4 thread, .20 CPU / .21 elapsed seconds
for the final run, peak RSS 21,004,288 bytes. The pilot and
four audit invocations totaled .58 CPU / .65 elapsed seconds.
No device work, training, candidate tests or proofs. Independent
implementation of the word certificate is pending. Credit
0% end-to-end savings against the [funded 50% prices](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 112,524.691365 / 113,642.000729 T4-years at nominal / .99
density including proof and independent replay.
