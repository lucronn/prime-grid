# A single Bernoulli number encodes every prime position

For \(P=2^7-1=127\), put \(N_j=1+P2^j\). The low **466,410,531 bits of one ordinary integer part** determine all prime positions in the family through that exponent. The extracted data would occupy 55.61 MiB. Producing these bits at the required index remains open.

An exact smaller calculation recovered **520,193** from 13 bits. A full-width simulation recovered its supplied positions in 0.62 CPU seconds. The simulation measured decoding only. A cutoff theorem below shows why computing a short initial segment of the standard Stirling expansion loses the prize-size signal.

The separate trial screen through 65,536 left **13,842,364** unresolved positions between 100,000,001 and 140,403,562 digits. The rough-density model assigns this pool about 63.1% probability of containing a prime. Direct testing under the same assumptions would take about 727,544 T4-years to reach 50%. [Replay](grid_heritage_binary.py) · [Earlier Bernoulli counts](proth_divisor_count.md) · [Archived public primes](../../ll-prefix/primes.html.gz)

## Decoding from one ordinary floor

Set
\[
 L=332192803,\qquad H=L+2^{27}=466410531,\qquad n=P2^H .
\]
For even n, von Staudt–Clausen gives the integer
\[
 J=\mathcal B_n+\tfrac12+\sum_{p\text{ odd prime},\,p-1\mid n}1/p .
\]
Since P is prime, the odd terms are exactly the primes \(p=1+c2^j\) with \(c=1,P\) and \(1\le j\le H\). The reciprocal correction including one half exceeds \(1/2+1/3+1/5=31/30\) and is below \(1/2+1+1/P\). Thus \(J=\lfloor\mathcal B_n\rfloor+2\). Even an ordinary approximation with absolute error below \(1/32\) modulo \(2^H\) suffices. The dyadic expansion gives \(\mathcal B_n\equiv1/2\bmod2^H\). [Expansion proof](proth_wilson_signal.md#what-2-adic-interpolation-computes)

Combining the two formulas gives
\[
  U=\lfloor\mathcal B_n\rfloor+1
     \equiv\sum_{p\text{ odd prime},\,p-1\mid n}p^{-1}\pmod {2^H}.
\]

Subtract the nine odd terms below exponent 30. Their exponents are 1, 2, 4, 8, 16 at coefficient one and 2, 12, 18, 24 at coefficient 127. There is at most one term at each later exponent. Indeed \(2^j+1\) requires j a power of two by the odd-power factorization. For all 24 such exponents from \(2^5\) through \(2^{28}\), direct substitution finds a proper divisor of \(N_j\) among 11, 13, 19, 79, 269 and 24,071. The replay checks each using both the coefficient and its signed binary form.

Each remaining reciprocal is one modulo \(2^{30}\), and fewer than \(2^{30}\) terms remain. Take the low 30 bits to obtain their count and subtract it. The remaining residue is the sum of
\[
 \frac1{1+c2^j}-1=\frac{-c2^j}{1+c2^j}.
\]
Its lowest set bit identifies the least remaining j, because the term has exact valuation j and there is only one term there. The coefficient is one at powers of two and P elsewhere. Subtract the term and repeat. The endpoint H is odd and exceeds one, so both candidates there are composite. On small controls a possible term exactly at the upper endpoint contributes to the count alone and is recovered last. Unknown Fermat primality outside the target interval needs no advance assumption.

At \(H=13\) the index is 1,040,384. FLINT computed the exact rational in 15.96 CPU seconds. The ordinary floor gave 6,847 modulo 8,192. After adding one and removing the known primes 3, 5, 17, 257 and 509, the residue is 4,097. The count is one and the residual bit is 12. This gives \(1+127\cdot2^{12}=520193\). An independent base-three power gave −1 and FLINT confirmed primality. Direct testing was much cheaper in this control.

On 51 other reduced windows with eight prime coefficients, the decoder recovered all 66 prime occurrences, including repeats across nested windows. These controls subtract known small Fermat terms explicitly. The full-width synthetic test used the calibration primes, two artificial earlier marks and three artificial target positions. No full-size Bernoulli digits were assumed known for the actual search.

## A second readout with a large rounding tolerance

Write \(b_a=\mathcal B_{P2^a}\) and
\[
                 X=b_H-2b_{L-1}+b_L .
\]
The interval \([L,H]\) contains no power of two. At odd j, \(3\mid N_j\), so neither endpoint contributes. Comparing the three denominator lists gives
\[
 J'=X+\sum_{L<j<H,\ N_j\ {\rm prime}}\frac1{N_j}\in\mathbf Z .
\]
The dyadic expansion \(b_a\equiv1/2+C P2^a\bmod2^{2a+1}\) has a universal odd 2-adic slope C. The constant terms and the two lower linear terms cancel, and \(H<2L-1\). Hence \(X\equiv0\bmod2^H\). Since \(1/N_j\equiv1-P2^j\bmod2^H\), writing r for the prime count yields
\[
 J'\equiv r-P2^L V\bmod2^H,\qquad
 V=\sum_{L<j<H,\ N_j\ {\rm prime}}2^{j-L}.
\]
Both r and the reciprocal sum are below \(2^{L-2}\). Therefore the entire pattern is
\[
 V=-P^{-1}\left\lfloor X/2^L+1/2\right\rfloor\bmod 2^{H-L}.
\]
Take the low \(H-L+4\) bits of each \(\lfloor b_a/2^{L-4}\rfloor\). The weighted truncation error after division by 16 is below \(1/4\). This gives three ordinary windows of about 16 MiB each. Division by P needs only a short-word division after adding a suitable multiple of \(2^{H-L}\). Sixteen reduced comparisons recovered all eight prime occurrences even with separate truncations. The synthetic full-width final division took 0.011 CPU seconds.

## Where the signal first enters the expansion

Use the Stirling formula
\[
 \mathcal B_d=\sum_{m=0}^{d}\frac{(-1)^m m!}{m+1}
                      \left\{\begin{matrix}d\\m\end{matrix}\right\}.
\]
Truncate each of the three terms in X at the same m cutoff T, taking missing terms as zero. **For every \(T\ge2H\), the second readout returns exactly the marked positions with \(P2^j\le T\)**.

For \(m>2H\), the valuation of \(m!/(m+1)\) is at least \(m-2\lfloor\log_2(m+1)\rfloor-1\ge H\). Thus the truncated sum still vanishes modulo \(2^H\). For composite \(m+1>4\), the factorial is divisible by \(m+1\) by pairing proper factors, using a and \(2a\) for a square \(a^2\). At \(m+1=p\) prime the signed numerator is the finite difference
\[
 \sum_{a=0}^{p-1}(-1)^a\binom{p-1}a a^d
    \equiv\sum_{a=1}^{p-1} a^d\pmod p .
\]
This is −1 precisely for \(p-1\mid d\) and zero otherwise. The small exceptional terms are present at every tested cutoff and cancel in the weighted combination. Thus the ordinary fractional contribution is exactly the prefix of the reciprocal sum. The same readout proof applies.

The literal recurrence with \(P=7,L=5,H=7\) verified all **883 cutoffs** from 14 through 896. The readout changed only at 448, for the prime 449. The complete expansion agreed with exact rational Bernoulli arithmetic. At prize size every cutoff below \(127\cdot2^{332192804}>2^{332192810}\) in this range returns an empty bitmap. Even selecting only the potentially relevant indices leaves an individual primality decision at each surviving position by the factorial identity. This rules out early truncation of this expansion. An algorithm evaluating a whole group of terms together could behave differently.

## Trial screen and price of direct testing

There are 67,108,864 even exponents strictly between L and H. For a trial prime q, the residues of \(127\cdot2^{L+1+2i}\) repeat every \((q-1)/2\) positions for odd q. Mark every residue equal to −1. A second sieve uses \(2^{j+7}-2^j\) and blocks of 16 shifts. Both masks agreed through 4,096. The larger sieve continued through 65,536. The compressed mask has bit i for exponent \(L+1+2i\), one for a pass and low bit first. Its SHA-256 is 99cb260091e1b16d8aa53d610cac895fbfe7cda9c6361481b38f353081ca03b5.

| Screen | Survivors | Modeled chance over pool | Tests for 50% | Projected T4-years |
|---|---:|---:|---:|---:|
| 4,096 | 18,153,439 | 62.51% | 12,174,720 | 974,190 |
| 65,536 | 13,842,364 | 63.11% | 9,112,366 | 727,544 |

Each remaining \(N_j\equiv5\bmod12\) is Proth since \(P<2^j\). The congruence \(3^{P2^{j-1}}\equiv-1\bmod N_j\) is necessary by Euler's criterion and sufficient by Proth's theorem. From seed three this takes \(j+5\) updates of the form \(x\mapsto x^2\) or \(3x^2\). For screen depth b bits use independent probabilities \(e^\gamma b/(j+\log_2 P)\) in increasing j. The deeper screen gives a total of 0.99736 for the negative log probability of no hits. Multiplying those contributions by 0.69498 drops the full pool to 50%. Neither density nor independence is established for these fixed inputs.

The 50% direct schedule after deeper screening takes 3,429,611,525,673,732 updates. The timing uses the [archived 6.689922 ms Mersenne rate](grid_census.md), extrapolated beyond its measured size and to a different modulus. The available one-year budget would be 3.46 seconds per direct test. The motivation for digit extraction is to select a candidate before paying for a single full proof.

## Reproduction

The default run checks the saved 13-bit value, the other exact small cases, both sieves and the models. The two flags below also regenerate the 13-bit value and run the full-width synthetic readouts. All checks run locally.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_binary.py --example --full
~~~
