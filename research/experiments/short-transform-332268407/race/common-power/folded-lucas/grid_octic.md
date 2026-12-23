# A Prime Grid family with eight forbidden positions per divisor

The [eight aligned layers](grid_octic_layers.md) screened divisors through **4,278,059,520** and eliminated **567,836** additional candidates. Independent sieves agreed on all **5,504,563** remaining inputs. Under the local model the median is now approximately **4.04 million** full tests. At pixel **(8,874, 14,202)** the eight aligned values are all prime. The second rules out the candidate at input 516,890,595.

[Eight aligned primes](<../../../../../figures/Eight aligned primes in Prime Grid.png>) · [Verified survivor mask](grid_octic_layers.bits) · [Load or reproduce the mask](grid_octic_layers.py)

Start at **323,473** in the upper half of [Prime Grid](<../../../../../../Explore Prime Grid.html>). Move diagonally up and right by **5, 3, 5, 3, 5** pixels. The six primes landed on by this pattern, including the start, eliminate 892 different 100-million-digit candidates that already passed trial division through 65,535.

[Marked diagonal](<../../../../../figures/Five then three in Prime Grid.png>) · [Picture and counts](grid_octic_view.py) · [Sieve, proof controls and estimates](grid_octic.py)

The first screen reduced 28,758,602 candidates to **8,803,028**. The [two-row diagonal](grid_octic_strips.md) extended it to every possible divisor in the viewer, leaving **6,072,399**. The modeled median fell from 6.46 million to 4.46 million full tests. One specified power modulo each candidate decides primality, at about 332 million consecutive squarings by binary powering. The full-size primality decisions remain open.

[Five prime pairs in the viewer](<../../../../../figures/Five prime pairs in Prime Grid.png>) · [Extended screen](grid_octic_strips.py)

## Sharing the remaining work

The [shared circle sweep](grid_octic_circle.md) reproduced 13,440 independent Proth decisions. Every binary spacing in this explicit scan takes at least 2 raised to the power 110,730,943 visits at full size. A [primitive theta coefficient](grid_octic_primitive.md) also gives the prime bit directly. The [level-21 study](grid_octic_transfer.md) bounds the width of linear digit readers on a broader progression. Computing the coefficients efficiently on the sparse octic family remains open.

On the separate Proth grid the [2,310-pixel diagonal](grid_circle_overlay.md) ranked first again on six additional stretches combined. Extending the divisor range with the same viewer removed **6,289** entries, leaving **4,792,240** eligible Proth labels.

The [16-prime straight run](grid_straight_runs.md) gave a step of 9,699,690. Testing sixteen fresh layers with that spacing left **4,790,479** eligible Proth labels.

The [ordinary divisor calculation](grid_octic_shift.md) counts hits in any subset on a common divisor list. For a single hit, a 26-bit value identifies its grid position. The replay checked all 5,504,563 possible locations. This simplifies the [quadratic-field weight](grid_octic_second.md). A [theta quotient](grid_octic_theta.md) computed the integer divisor row from small polynomial inputs without supplied components. Both explicit full-scale loops remain prohibitively large.

The [centered frequency experiment](grid_octic_centered.md) shared possible divisor positions across 14 smaller inputs. It recovered all five prime inputs with positive sums, but direct primality testing was faster.

The [divisor frequency calculation](grid_octic_frequency.md) converts a count over the whole grid into 29 logarithmic derivative samples. The [sampling calculation](grid_octic_frequency_noise.md) quantifies the precision loss in direct summation. An [integer alternative](grid_octic_weighted.md) encodes the count in two weighted sums. With one hit, 27 bits of their normalized ratio locate it. Evaluating these sums efficiently is the remaining cost.

The [divisor parity row](grid_octic_row.md) and [character masks](grid_octic_mask.md) provide another route. On the actual grid 29 ternary digits distinguish every surviving candidate. Computing the digits of a prime in the pool requires a weighted divisor query. A separate [cyclotomic construction](grid_octic_units.md) gives a small prime certificate, with a bound on the combined order for the full-size norms.

The [quadratic and cubic character study](grid_octic_characters.md) reduces the exponent to \((N-1)/6\) and shows that the tested characters together distinguish only nine classes of grid positions. The [regrouping experiment](grid_octic_regroup.md) applied those classes to the full screen and tested polynomial representations that can change their label groups at every step. In the fixed dense format studied there, a modeled median batch needs over 15 TB of formula data in at least one frame.

The [six-power calculation](grid_octic_powers.md) recovers the Euler tests from one chain modulo the least common multiple of a batch. A 108-bit slice of a related aggregate can detect a prime anywhere among the final survivors. Computing the slice efficiently is open. The [modulus width bounds](grid_octic_batch.md) quantify the cost of storing full shared residues. The [elliptic witness analysis](grid_octic_producer.md) measures the cost of producing the input to the faster verifier. The [root-count calculation](grid_octic_rank.md) gives a separate exact test and bounds the coverage of fixed matrix ranks.

## From a prime pixel to a polynomial

Of the 3,308 visible prime sources in the [extension experiment](grid_record_ternary_alignment.md), **68,591,527** at zero-based pixel \((6188,14290)\) was exceptional. Its point \((8282,1,8101)\) comes from twelve consecutive positive branches of the sphere tree. For each of the other 3,307 starting primes the replay finds an extension divisible by a prime congruent to 25 or 31 modulo 48. Eight small primes suffice as witnesses.

| First such witness | 31 | 73 | 79 | 127 | 223 | 271 | 313 | 367 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Paths | 2,389 | 663 | 184 | 55 | 6 | 3 | 6 | 1 |

On the exceptional path **every** prime divisor is 1 or 7 modulo 48. The reason is that the two consecutive coordinates \(y\) and \(x-y\) are squares \(A^2,B^2\), with signs on the roots chosen so \(B^2-AB+2A^2\) is a power of two. The [path calculation](grid_octic_origin.md) proves this and checks the depth classes independently.

To retain the restriction while supplying a free input, take
\[
  A=t(2-t),\qquad B=1-2t^2,\qquad B^2-AB+2A^2=(1-t+2t^2)^2.
\]
This choice also cancels the linear and quadratic terms in the original number, since \(A^2+B^2=1-4t^3+5t^4\). The resulting family is
\[
\begin{aligned}
 F(t)&=(A^2+B^2)^2+3A^4\\
     &=28t^8-64t^7+88t^6-96t^5+58t^4-8t^3+1 .
\end{aligned}
\]
For a visible example, \(F(4)=1062913\) is prime at \((2015,16351)\). Both coordinates and the prime flag are checked in the HTML.

## The only possible divisor classes

For any prime \(p>7\) dividing \(F(t)\), both \(A,B\) are units. A common zero of \(A,B\) would require \(t=2\bmod p\) and \(p\mid7\). Set \(r=B/A\). Then
\[
 r^4+2r^2+4=0,\qquad s=(r^2+2)/r,\qquad s^2=2.
\]
The four possible ratios are \(r=s(1\pm\sqrt{-3})/2\) for the two signs of \(s\). Both \(2,-3\) are squares, whence \(p=1,7\bmod24\). For each ratio the equation \(B=rA\) is
\[
 (r-2)t^2-2rt+1=0,\qquad
 t=\frac{r\pm\sqrt{r^2-r+2}}{r-2}.
\]
The denominator is a unit since \(r=2\) would give \(28=0\bmod p\).

Put \(\omega=-r/s\), a primitive cube root of unity and hence a square. Then \(r^2-r+2=-(2-s)\omega\). The two choices of sign of \(s\) have the same square character here since \((2-s)(2+s)=2\). The element \(2-s\) is a square exactly for \(p=\pm1\bmod16\). Indeed its square roots are traces of primitive sixteenth roots of unity, and Frobenius fixes such a trace exactly when it fixes or inverts the root. Thus the required equality of quadratic characters \((2-s\mid p)=(-1\mid p)\) selects exactly \(p=1,7\bmod48\) among the previous classes.

Conversely these classes give four ratios and eight distinct roots. Their discriminants are nonzero, and \(t\) determines its ratio. At 2, 3 and 5 there are no roots. At 7 the roots are 1, 2, 3 and 6. Factorization over the integers confirms that \(F\) is irreducible. The calculation above is also consistent with the degree-eight subfield of the 48th cyclotomic field fixed by \(\zeta\mapsto\zeta^7\). A root determines \(r,s,\sqrt{-3}\) and a square root of \(-(2-s)\). For one choice of sign the latter is \(\zeta_{16}^3+\zeta_{16}^5\), which generates a degree-four field fixed by 7 modulo 16. Adjoining \(\sqrt{-3}\) doubles the degree.

## A grid of inputs with a deterministic witness

Use the upper-half grid numbers as inputs \(v\), including composite pixels. Put
\[
 R=41524074,\quad D=2^R,\quad
 v=134217731+14j,\quad 0\le j<28758602,\qquad t=Dv,\quad N=F(t).
\]
The last input is 536,838,145, the upper-left corner. Since \(v=11\bmod14\) and \(3\mid R\), \(t=4\bmod7\) and \(N=5\bmod7\). Both \(A^2\) and \(B^2\) increase on this interval. Certified interval evaluation puts the endpoint base-ten logarithms in \((100000000.999003,100000000.999004)\) and \((100000005.815271,100000005.815272)\). Every candidate has **100,000,001 to 100,000,006 digits**.

For every input in this range the following equivalence holds.
\[
 \boxed{\qquad N\text{ is prime}\quad\Longleftrightarrow\quad
              7^{(N-1)/2}=-1\bmod N.\qquad}
\]
For a prime, \(N=1\bmod4\) and quadratic reciprocity gives \((7\mid N)=(5\mid7)=-1\). Euler's criterion gives the forward implication.

For the converse put \(Q=8D^3=2^{124572225},\ L=(N-1)/Q\). Expansion gives
\[
 L= \tfrac72D^5v^8-8D^4v^7+11D^3v^6-12D^2v^5+\tfrac{29}4Dv^4-v^3 .
\]
In particular \(L\) is odd. The least nonnegative residue of \(L\) modulo \(Q\) is
\[
 3D^3-12D^2v^5+\tfrac{29}4Dv^4-v^3>2D^3 .
\]
Here \(11v^6=3\bmod8\). The absolute sum of the last three terms is below \(D^3\) since \(v<2^{29}\). A pass forces the order of seven modulo every prime divisor to have 2-part exactly \(Q\), so every prime divisor is 1 modulo \(Q\). If \(N\) were composite, write it as \((1+Qa)(1+Qb)\) with positive \(a,b\). We would have
\[
 a+b=L\bmod Q,\qquad
 0<a+b\le ab+1<N/Q^2+1<2D^3,
\]
a contradiction. The last inequality follows from \(N<32t^8\) and the same input bound.

An independent run and the replay both checked 785 scaled inputs where the small-parameter inequalities hold. The 12 passes and 773 rejections agreed with FLINT. The first prime case was \(t=11\cdot2^{42}\), giving a 369-bit prime. A separate [elliptic verifier](grid_octic_point.md) checks a supplied residue in 221,461,884 modular products. Producing the residue still costs enough to favor the direct Euler test in the analyzed schedules.

## How the visual sieve works

The width of Prime Grid is 32,767. Each up-right step adds 32,766, or 30 modulo 48. Starting from class 1, five steps lead to class 7 and another three return to 1. On this stretch of the grid all six consecutive eligible positions are prime. For each prime \(p\) the eight roots \(u\) above remove the eight progressions
\[
       j=(uD^{-1}-134217731)14^{-1}\pmod p .
\]
For example 97 removes positions \(5,19,47,57,59,69,85,90\bmod97\), eliminating 2,371,842 candidates by itself. The six-prime run below starts with survivors through 65,535 and counts new exclusions in order.

| Steps | Prime | New exclusions | Example input \(v\) |
|---:|---:|---:|---:|
| 0 | 323,473 | 259 | 134,629,387 |
| 5 | 487,303 | 182 | 134,306,743 |
| 8 | 585,601 | 144 | 135,020,127 |
| 13 | 749,431 | 110 | 141,918,711 |
| 16 | 847,729 | 105 | 142,437,229 |
| 21 | 1,011,559 | 92 | 139,261,945 |

The HTML's progression sieve supplied 5,080 primes in class 1 and 5,133 in class 7 above seven through 1,048,575. Both halves were checked for correct coordinates. The full screen left **10,984,118** at 65,535 and **8,803,028** at 1,048,575. The six rows are included in those results. The first three surviving inputs are 134,217,759, 134,217,871 and 134,217,885.

An independent implementation used polynomial roots at every prime through the cutoff. It reproduced all the residue counts and the exact mask. In increasing \(j\), one byte per input with one for a survivor and zero for an exclusion, SHA-256 is

~~~text
61f9981847fa6cb86821a58c5354b3d13734efafbe96ed0d8da03bfc59cbe485
~~~

## Why the pattern gives little gain after the sieve

Only one eighth of the reduced prime classes participate, and each participating prime above seven removes **eight** residues. To measure the remaining effect, let \(B_0=1048575\) and \(\rho_p=8[p=1,7\bmod48]\) for \(p>B_0\). The conditional local factor for survivors is
\[
 C=\prod_{p\le B_0}(1-1/p)^{-1}
    \prod_{p>B_0}\frac{1-\rho_p/p}{1-1/p}.
\]
This product can be bounded without a prime-density conjecture. Interpreting \(C/\log N\) as a probability uses the Bateman–Horn local model. The median calculation further assumes independence across surviving inputs.

For \(p>3\), write \(h_p\) for the order of \(p\) modulo 48 up to multiplication by 7. These orders are 1, 2 or 4. Character orthogonality gives
\[
  \prod_{\chi(7)=1}(1-\chi(p)/p)=(1-p^{-h_p})^{8/h_p}
\]
over the eight characters modulo 48 trivial on 7. Separating the principal character yields
\[
 C=\frac{3}{\prod_{\chi\ne1,\ \chi(7)=1} L(1,\chi)}
     \prod_{3<p\le B_0}(1-p^{-h_p})^{-8/h_p}
     \prod_{p>B_0}\frac{1-\rho_p/p}{(1-p^{-h_p})^{8/h_p}} .
\]
The factor three accounts for 2 and 3. For \(h_p=1\) the tail logarithm is \(\log(1-8/p)-8\log(1-1/p)\). Its first-order terms cancel and the remaining magnitude is at most \(32/[p^2(1-8/p)]\). For \(h_p\ge2\) it is at most \(4/[p^2(1-1/p^2)]\). Summing gives an absolute tail bound of \(33/B_0\).

Ball arithmetic gives \(24.69429<C<24.69586\). The ordinary screened factor is 24.69229637 to eight places. This puts the extra multiplier below **1.00015**. The independent local model gives a median of **6,462,746 to 6,463,154** full tests. The full-size probability remains unverified. Using the smaller estimate with direct binary powering needs at least \(2.1468\cdot10^{15}\) modular squarings. Charging one full residue write per square at 320 GB/s alone would take over 8,827 device-years. This comparison applies to that direct schedule. It leaves the discovery speed target open.

## Replay

Use Python 3.12, python-flint 0.9.0, NumPy 2.5.5, Node for the viewer and Matplotlib 3.11.2 for the picture. To recover the one-byte mask call the replay's function `screen(viewer_primes())`.

~~~sh
python -B grid_octic.py
python -B grid_octic_view.py
python -B grid_octic_origin.py
python -B grid_octic_point.py
python -B grid_octic_batch.py
python -B grid_octic_producer.py
python -B grid_octic_rank.py
python -B grid_octic_powers.py
python -B grid_octic_strips.py
python -B grid_octic_strips_view.py
python -B grid_octic_layers.py
python -B grid_octic_layers_view.py
python -B grid_octic_centered.py
python -B grid_octic_theta.py
python -B grid_octic_second.py
python -B grid_octic_shift.py
python -B grid_octic_transfer.py
python -B grid_octic_primitive.py
python -B grid_octic_circle.py
python -B grid_circle_overlay.py
python -B grid_circle_overlay_view.py
python -B grid_octic_characters.py
python -B grid_octic_regroup.py
python -B grid_octic_row.py
python -B grid_octic_mask.py
python -B grid_octic_weighted.py
python -B grid_octic_frequency.py
python -B grid_octic_frequency_noise.py
python -B grid_octic_units.py
~~~
