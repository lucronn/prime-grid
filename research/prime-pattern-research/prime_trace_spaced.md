# Spaced observations of the second reduction

## Protocol · 2026-12-19

Test a different information set from the [neighbor
experiment](prime_trace_adjacent.md) on one [rounded
grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Fix any offsets before drawing the common anchor.
Give all prefix-29 indices for free. A query at slot
\(e\) chooses either current index \(j\) or its successor,
a shift \(\gamma\) on the unit circle, depth \(0\le r\le
32000000\) and word length \(1\le b\le16\). Read the
first \(b\) fractional bits of \(U_j/(2^rN_e)+\gamma\).
Require the effective scales \(j\log_2(2+\sqrt3)-r\)
to be pairwise separated by at least 80 on any path.
Allow adaptive anchor residues of combined lcm through
\(2^{100000}\), mixed with these queries, arbitrary
training independent of the anchor and six choices
with success or failure feedback. The fresh anchor
enters the policy only through the stated answers.

Try to bound the probability of at least one true prime
in the six by .00054 on each of the following menus.
Charge 400,000 one-bit queries, 180,000 eight-bit
queries or 120,000 sixteen-bit queries. Allow mixed
lengths under the same Fourier and leaf budget.
Use a fourth-derivative bound and a positive interval
majorant with integral inflation below 1.002 for the
whole product. Apply the prime sieve through \(2^{500000}\).
Price the unreused full-width arithmetic separately.
Reject the ranking as a one-draw solution if the bound
is below half. Do not infer a joint bound with arbitrary
unspaced answers.

Check against direct integer half-traces by two recurrences
and quotient/remainder division on toy labels \(2^d c-1\),
\(d=3,\ldots,8\), odd \(3\le c\le17\), indices 0 through
35, all depths through \(d\). Test negative representatives,
ties, shifts, normalized leading bits and a wrong-sign
control. Exhibit cancellation without the spacing condition.
Check adaptive CRT mass with overlapping moduli and a
query-dependent next word. Independently replay the
physical exponents, interval inflation, character norms,
all [prefix-28](prime_trace_feature.md) and neighboring
ceilings, and arithmetic costs using rational bounds.
These are mathematical controls without a new label set.

## A joint bound with arbitrary postprocessing

On each menu the chance of a prime among six proposals
is **below .00054**. This holds for every frozen grid
on the uniform anchor, with no distributional assumption
on primes. More generally allow \(t\le400000\) words of
total length \(B\) on a path with \(6t+B\le2800000\).
This includes a one-bit read at any 400,000 slots fixed
after seeing the indices. Sort them by nonincreasing
chosen index and take \(r_i=1+80i\), starting at zero.
If the same depth is wanted, an index gap of 43 suffices.
Adaptive slot choices must respect the scale condition.

Use \(H=332192808,\ X=2^H,\ n=166096853,\ K=2^n\),
\(D=2^{166094357}\). For \(N_e=A_e+ma\), \(0\le a<K\),
write \(Q=\lfloor U_j/N_e\rfloor\), \(R=U_j-QN_e\).
The [prefix formula](prime_trace_feature.md) has
\(j=\lfloor2^{29}(N_e+1)/X\rfloor\) or its successor.
For \(r\ge b\) and zero shift, the answer is the
\(b\)-bit block of \(Q\) ending at bit \(r-1\).
Shifting by \(U_j/2^r\) instead gives that block of
the actual Euclidean remainder, since
\(N_e=-1\bmod2^r\) and \(R=U_j+Q\bmod2^r\).
The term \(R/N_e\in[0,1)\) cannot push an integer
into a different block before division by \(2^{r-b}\).
At \(r=0\), zero shift gives the leading fractional
bits of \(R/N_e\). Each answer uses a half-open cell,
including exact ties at its left endpoint.

### One term controls the fourth derivative

The prefix vector is constant on at most \(2^{54}\)
intervals, by adding the cuts over the \(2^{24}\)
slots. Fix one interval and a transcript. Write
\(\alpha=2+\sqrt3\), \(U_j=(\alpha^j+\alpha^{-j})/2\).
For integers \(|h_i|<2^{76}\), not all zero, the
relevant phase up to constants and a linear twist is
\[
 f(a)=\sum_i h_i2^{-r_i}U_{j_i}/N_{e_i}(a),\qquad
 f^{(4)}(a)=24m^4\sum_i h_i2^{-r_i}U_{j_i}/N_{e_i}(a)^5.
\]
Take the nonzero term with largest effective scale.
Because \(\alpha^j/2<U_j\le\alpha^j\) here and all
labels lie in \((3X/4,7X/8)\), the absolute sum of the
other derivative terms relative to that term is below
\[
             \rho=2(7/6)^5\,2^{76}/(2^{80}-1)<.271 .
\]
The leading term keeps its sign. Its modulus varies by
a factor at most \((1+1/96)^5\) as \(mK<X/128\).
Thus the derivative varies by a factor at most
\((1+\rho)(1+1/96)^5/(1-\rho)<1.834\).

The [neighbor proof](prime_trace_adjacent.md) supplies
\(2^{15/8}<\alpha<2^{19/10}\),
\(402653184\le j_i\le469762049\) and
\(2^{-n-8}\le m/X<2^{-n-7}\).
With the largest permitted depth and the smallest
index, a lower bound for \(\log_2|f^{(4)}|\) is
\[
  (15/8)402653184-1-32000000-H-4(n+8)=-273605533 .
\]
Here \(24(1-\rho)>1\). At the other end use
\((19/10)469762049+76-H-4(n+7)+8=-104032270.9\).
The derivative thus fits a single range
\([\lambda,2\lambda]\) in absolute value between
\(2^{-300000000}\) and \(2^{-100000000}\).
By (4) of that proof any interval sum with any added
real linear phase has modulus below \(K2^{-4000000}\).
This estimate is for the original anchor, before
conditioning it on the residue answers.

### Charging every branch

For a cell of width \(p=2^{-b}\) use the nonnegative
Fejér kernel of length \(L=2^{b+60}\) and integral one.
Enlarge the cell at both ends by \(\delta=2^{-b-30}\),
convolve, then divide by \(1-2^{-31}\). The kernel
tail beyond distance \(\delta\) is at most
\(1/(2L\delta)=2^{-31}\). Thus the resulting polynomial
majorizes the answer, even at the endpoints. Its mean
is at most \(p(1+2^{-29})/(1-2^{-31})<p(1+2^{-28})\).
The product inflation is below 1.002, using
\((1+x)^t\le1/(1-tx)\) here. Its Fourier absolute
coefficient sum is at most
\[
       (1+(2/\pi)(1+\log L))/(1-2^{-31})<64
\]
by integrating each nonconstant interval character.
Each harmonic has magnitude below \(2^{76}\).

On a fixed prefix interval simulate each new word
with fresh fair bits, and all residue answers with
a single uniform integer modulo a common multiple
of every queried modulus in the finite tree.
A consistent leaf with path lcm \(q\le2^{100000}\)
has reference mass \(2^{-B}/q\) by CRT. These masses
sum to at most one, allowing early stopping. Freeze
any independent coins and follow the all-failure
list until its first actual prime, if any. It suffices
to bound the prime contribution at each of its six
positions, taking missing positions to contribute zero.

Use the [squared Ramanujan sum](selector_sieve.md) with
\(Z=2^z,\ z=500000\) and squarefree indices coprime
to \(mq\). Its constant term is \(1/G\), with
\(G=\sum_{d\le Z,\ \mu^2(d)=1,\ (d,mq)=1}1/\varphi(d)\).
The square is one on primes this large and has Fourier
absolute coefficient sum at most \(Z^2\), as shown in
the neighbor proof. By the [wheel estimate](prime_reflection.md),
\[
   1/G\le\frac{mq}{\varphi(mq)z\log2}
     <\frac{31}{z\log2},\qquad
   30\exp(100000/(24\cdot2^{24}))<31 .
\]
Expand the residue indicator as an average of \(q\)
characters. With all word frequencies zero, only the
constant sieve and constant residue terms can combine
to zero frequency, by coprimality. Every other linear
phase in this case has denominator at most \(qZ^2\),
giving normalized error at most \(qZ^2/K<2^{-4000000}\).
When any word harmonic is nonzero, the derivative
bound applies to the entire twisted phase.

If the interval has \(l\) integer anchors, the main
term at one leaf is at most
\(1.002(l/K)2^{-B}/(qG)\). Divide the remaining
error by the reference mass to bound it by
\(2^{6t+B+100000+2z-4000000}\). Sum with the reference
weights on the tree, then pay for all prefix intervals
on the error only. The result for six positions is
\[
  6\left(\frac{1.002\cdot31}{500000\log2}+
        2^{54+2800000+100000+1000000-4000000}\right)
       <.000538 .
\]

### Controls and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_trace_spaced.py
~~~

The [replay](prime_trace_spaced.py) agreed on 70,272
signed words including 18 exact endpoints. Reversing
the correction sign broke 51,278 answers. All 376
consistent adaptive leaves had the expected reference
masses, summing to one. Without separation, frequencies
1 and −2 at the same slot and index at consecutive
depths cancel identically. The replay also verified
all three first-reduction and six neighboring ceilings
by rational inequalities. The largest nonconstant
error bound in the latter table was \(2^{-392}\)
per position. A second prime-researcher independently
reviewed those two arguments.

Under the [full-width price proxy](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md),
28 updates per distinct slot cost .3746356544–.4866356544
T4 seconds. An unreused pass on 400,000 distinct slots
would charge 149,854–194,655 seconds for that arithmetic,
or 44,956–58,397 seconds at 120,000 slots. Truncated
early steps or repeated slots could reduce this. The
price omits generation, data movement, extraction,
ranking, retries, full proof and replay. The probability
bound grants all of those operations for free. The
replay used .06 M4 CPU seconds, .07 wall seconds
and 26,017,792 bytes peak RSS.

These bounds apply to the stated transcripts. Additional
unrestricted observations, feedback from failed proofs
beyond a binary answer, and selection among many fresh
draws require a different analysis.
