# One 75-bit read for three prime labels

The [mirror screen](proth_interval_mirror.md) used up to 44 reads in
characteristic three. By keeping a power of three as the modulus,
**one weighted coefficient** identifies zero to three primes. A 99-bit
version also gives the exact number of primes if there are more.
The probability of any composite contribution among the
[7,382,624 surviving labels](grid_proth_diagonal.md) is below
\(4.06\cdot10^{-13}\) over a fresh seed.

At the terminal step an exact identity removes \(E-r+1\) factorial
levels. The remaining binomial needs only 179 ternary digits of its top
argument in the 75-bit version. Computing those digits by the direct
method still costs one long modular power per label. The prize-size
coefficient remains unknown. [Arithmetic replay](proth_interval_kummer.py)

## Fixed inputs and one coefficient

Use the [interval](proth_binary_interval.md) with \(A_i=6i+5\),
\(n_i=1+Y/A_i,\ E=Y/2,\ B=3^E\). Every \(n_i\) is coprime to three
and lies between \(2^{332192815}\) and \(2^{332192842}\). At a prime
\(n_i\mid B+1\). At a composite \(\gcd(n_i,B+1)=1\).

Draw one uniform prime \(2^{159}\le P<2^{160}\) and one uniform
\(1\le U<P\). Write \(T_i=\lfloor n_i U/P\rfloor\), so \(0<T_i<n_i\).
Choose \(r=47\) or 62, then \(s=41+r-1,\ R=3^r,\ J=(3^s-1)B\).
The read is
\[
 Z=[X^J]\sum_i w_i(1+X)^{\alpha_i}\pmod R,\qquad
 \alpha_i=-\frac{(B+1)T_i}{n_i}.
\]
Use the binomial expansion over the 3-adic integers. The weights below
depend only on the index and precision. For a compact description put
\(b_i=[n_i U]_P=[U+UY/A_i]_P\) using modular division. Then
\(-T_i/n_i=-U/P+b_i/(Pn_i)\), with one shared term and short \(b_i\).
The series with exponents \(-T_i/n_i\) needs just the common substitution
\[
 X\ \mapsto\ (1+X)(1+X^{3^{E-r+1}})^{3^{r-1}}-1\pmod R .
\]
Indeed \((1+X)^{3^{E-r+1}}=1+X^{3^{E-r+1}}\bmod3\), and each
subsequent cubing gains a power of three.

## Why the coefficients separate

Write \(n=n_i,\ T=T_i\), and \(h=[T/B]_n\) for the least residue.
Since \(B>n\), the low block of \(\alpha\) modulo \(B\) is \((Bh-T)/n\).
The block above it is therefore the 3-adic integer \(-(T+h)/n\).
Subtracting \(J\) in base three subtracts \(s\) consecutive twos
starting at position \(E\). A mismatch in the first 41 positions starts
a borrow which continues through the end of the block, giving at
least \(r\) borrows. Kummer's theorem gives
\[
 \binom{\alpha}J=0\bmod R\quad\text{unless}\quad
              T+h-n=0\bmod 3^{41}.
\]
Apply the integer theorem to arbitrarily long nonnegative truncations
of \(\alpha\) and take the limit. The coefficient is continuous in the
top argument.

At a prime let \(L=(B+1)T/n\), a positive integer below \(B\). Since
\(J\) is even,
\[
 \binom{-L}J=\prod_{j=1}^{L-1}(1+J/j).
\]
Only multiples of \(3^{E-r+1}\) matter modulo \(R\). Their count equals
\[
 t=\left\lfloor3^{r-1}U/P\right\rfloor.
\]
In fact \((L-1)/B\) is below \(U/P\) by less than \(1/n+1/B\).
After scaling by \(3^{r-1}\) the gap is below \(1/P\), while the
fractional part of \(3^{r-1}U/P\) is at least \(1/P\). Each remaining
factor reduces to \(1-3^{r-1}/j'\) for \(1\le j'\le t<3^{r-1}\).
Thus all primes contribute **the same unit**
\[
 C=(-1)^t\binom{3^{r-1}-1}{t}\equiv 1\bmod3
\]
before weighting, taken modulo \(R\).

For a composite let \(q=3^{41}\), \(a=[(1+B^{-1})/q]_n\), a unit.
A nonzero coefficient requires \(\|aT/n\|<1/q\), where the norm
is distance to an integer. This follows by dividing \(T+h-n\) by \(q\)
and using \(|T+h-n|<n\). Use the [rounded-multiplier Fourier estimate](proth_interval_trits.md#one-common-seed-with-a-bound-for-all-the-fixed-labels)
for \(\lfloor nU/P\rfloor\) over all \(U\bmod P\). Dropping zero changes
each mean by at most \(2/(2^{159}-1)\), giving the nonzero-frequency bound
\[
 \eta=\frac{115\lfloor(332192842+161)/159\rfloor}{3\cdot10^{45}}
         +\frac{2}{2^{159}-1}.
\]
The interval indicator has mean at most \(2/q+1/n\) and normalized
Fourier absolute sum at most \(3+\ln n\). Multiplication by the unit
permutes frequencies. The union bound is
\[
 7382624\big(2/q+2^{-256}+(3+332192842)\eta\big)
       <4.06\cdot10^{-13}.
\]
The same event covers every subset read with this seed. This estimate
concerns the screening error, independently of the number of primes.

## Decoding

Let \(p=8388617\) be prime, \(D=3p,\ x=i+1\), and put
\[
 v_i=x+D[x^2]_p+D^2[x^3]_p .
\]
For \(r=47\) use \(w_i=v_i\). When there are at most three primes and
all composite coefficients vanish, \([Z/C]_R\) is the ordinary sum
of their tags. Each base-\(D\) digit fits without carry and \(D^3<3^{47}\).
Reducing the three digits modulo \(p\) gives the first three power
sums \(S_1,S_2,S_3\) of the labels \(x\) padded by zero roots. Put
\[
 e_2=(S_1^2-S_2)/2,\qquad
 e_3=(S_3-S_1 S_2+e_2S_1)/3 .
\]
The nonzero roots of \(X^3-S_1 X^2+e_2 X-e_3\) over \(\mathbb F_p\)
give the labels after subtracting one. Check their membership in the
mask and verify the sum. Four or more primes can alias at this precision.

For \(r=62\) take \(w_i=1+3^{15}v_i\). The low 15 trits of
\([Z/C]_R\) give the exact count since \(3^{15}>7382624\). At count
at most three the remaining 47 trits decode as above. For larger
counts read the left half, retaining a nonempty half and deriving
the right count by subtraction. At most 23 further reads give a
nonempty list of at most three. Each proposed prime still needs the
individual Proth proof \(3^{(n-1)/2}=-1\bmod n\) and independent verification.

## Removing the long factorial prefix

If \(3^r\mid 3k\) and \(0\le b<3\), then
\(\binom{3u+b}{3k}\equiv\binom uk\bmod3^r\). For nonnegative \(u\ge k\)
cancel the multiples of three. The remaining numerator and denominator
each contain the units of the same number of full residue periods.
Extend by continuity. Applying this \(E-r+1\) times gives
\[
 \binom{\alpha}J\equiv
 \binom{-(h'+3^{r-1}T)/n}{(3^s-1)3^{r-1}}\pmod R,\qquad
 h'=[T3^{r-1-E}]_n.
\]
The low block removed from \(\alpha\) equals
\((3^{E-r+1}h'-T)/n\). For index \(k'>0\), the top argument is needed
only modulo \(3^{r+\lfloor\log_3 k'\rfloor}\) by Vandermonde and
\(\nu_3\binom{3^a}j\ge a-\nu_3 j\) for \(1\le j\le k'<3^a\).
Here that precision is \(s+2r-2\) trits.

Both the short factorials and \(C\) use products of \(c+3j\) for
\(0\le j<N,\ 3\nmid c\). Normalize by \(c^N\) and write
\(F(N)=\sum_k b_k\binom Nk\). Then
\(\Delta F(N)=(3/c)NF(N)\), giving \(b_0=1,\ b_1=0\) and
\[
 b_{k+1}=(3/c)k(b_k+b_{k-1}).
\]
Induction gives \(\nu_3(b_k)\ge\lceil k/2\rceil\), so fewer than
\(2r\) terms suffice. For \(C\) separate the factors \(1-3^{r-1}/j'\)
by \(\nu_3(j')\), then split the unit part into its two classes modulo
three. This avoids a loop of length \(t\).

## Checks

The replay verified 1,093 normalizers and 8,580 integer binomials by
ordinary arithmetic. On 216 scaled inputs full and reduced coefficients
agreed, including 96 prime cases, 116 forced zeros and four nonzero
composite terms at deliberately short thresholds. Another 2,000
synthetic decodes used the checksum-verified refined mask.

For \(Y=2^{277}\operatorname{lcm}(5,11,\ldots,47)^2\) use the eight
labels \(0,\ldots,7\), \(P=2^{160}-47,\ U=2^{158}+129\). The 75-bit
read gave 19912338786755682008274 and the 99-bit read gave
117738645611214821432738436272. Both decoded indices 1 and 6, exactly
the two primes by FLINT and separate Proth tests. The chosen seed
illustrates the arithmetic. The error guarantee uses a fresh draw.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_interval_kummer.py
~~~
