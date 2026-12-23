# Three-bit Mersenne tests and a new sieve pass

The sieve found **72,390 additional verified composites** among the [7,499,997 earlier inputs](principal_triangular.md). This leaves **7,427,607** exponents in the range 335,544,235 through 500,000,000. These factors are within the trial division already assumed in the [discovery estimate](../../broad-screen/cuda/summary.json).

A separate calculation evaluates every three-bit probe for the multiplier \(-1\) directly, using no known divisors. At \(p=23\) it used 3.17 ms of CPU time, about 60 times faster than the previous implementation of these probes and 3,899 times slower than Lucas–Lehmer. The representative count is still exponential.

[Direct calculation](principal_mersenne_triples.py) · [Boundary checks](principal_mersenne_triple_boundary.py) · [Small multiplier theorem](principal_mersenne_triple_small.md) · [Sieve replay](principal_mersenne_triple_sieve.py) · [Fourier cost](principal_mersenne_run_spectrum.md) · [Sampling bounds](principal_mersenne_triple_samples.md)

## Direct calculation

Let \(p\ge5\) be prime and \(M=2^p-1\). For a unit u and distinct positions \(0,i,j\), let \(T_{i,j}(u)\) be the parity of the occurrences of three ones at these positions across all cyclic rotations of both \(y=[x^2]_M\) and \(z=[ux^2]_M\), taking one x per orbit under rotation and complementation. Brackets denote the least nonnegative residue. Rotation corresponds to multiplication by two, and squaring permutes the phases since p is odd. By the [square-count argument](principal_mersenne_runs.md#crt-calculation), the prime answer is the negative Jacobi bit \(\lambda_M(u)\) because the number of positive residues with these positions set is \(2^{p-3}-1\).

### Generating just the required inputs

Take the odd-weight member of a complement pair. The sum of its occupied bit positions increases by its weight modulo p under a one-step rotation. A nonconstant word has weight between 1 and \(p-1\), so exactly one rotation has position sum zero. Generate the two halves of a word separately, grouping by weight parity and position sum modulo p. Join opposite parities with cancelling sums, and skip the all-ones word. The join emits precisely \((M-1)/(2p)\) words. The bounded replay uses unsigned 64-bit squares through \(p=29\).

For \(u=-1\) the two outputs for nonzero y are complements. Define \(C_h\) as the XOR of \(\sum_k y_k y_{k+h}\bmod2\) over the representatives, with indices cyclic modulo p. Let N be the parity of the number with \(y\ne0\). Expanding a triple and its complement gives
\[
 T_{i,j}(-1)=N\oplus C_0\oplus C_i\oplus C_j\oplus C_{j-i}.
\]
The three linear terms each sum to popcount parity and the constant contributes p times. Only lags through \((p-1)/2\) are needed since \(C_h=C_{-h}\). A zero square contributes nothing.

### All spacings reduce to adjacent probes for any unit

For \(d\mid M\) let \(F_{i,j}(d)\) count modulo two the \(0<k<d\) having ones at positions \(0,i,j\) in the binary fraction \(k/d\). Put \(F_j=F_{1,j}\), allowing repeated positions at \(j=0,1\), and \(\delta(d)=[d\equiv7\bmod8]\). All divisors are \(1,7\bmod8\) since two has odd order at each prime divisor. Then \(F_0=F_1=F_3=\delta\), by counting the last quarter and using the floor formula below. The CRT argument gives
\[
 T_{i,j}(u)=\bigoplus_{q^e\parallel M}\lambda_q(u)
              \bigoplus_{a=1}^e F_{i,j}(q^a).
\]

Pair k with \(d-k\), using the representative \(1\le k<d/2\). Let \(b_i(k)\) be its bit at i. The leading bit is zero, so each pair contributes \((1+b_i)(1+b_j)\) over the binary field. Each \(b_i\) has even sum by Gauss's lemma for \(2^i\), since \((2/d)=1\). Consequently \(F_{i,j}=\delta+\langle b_i,b_j\rangle\).

On these representatives let P send k to the absolute value of the centered residue of \(2k\bmod d\). It permutes opposite pairs. Write \(t=b_1\) and let P act on functions by composition. Tracking the sign in each doubling gives \(b_i=\bigoplus_{r=0}^{i-1}P^r t\), with indices periodic modulo p. Thus \(P^{-h}b_j=b_{j-h}+b_{-h}\). Expanding the first argument of the inner product now gives
\[
 \boxed{F_{i,j}=F_3\oplus\bigoplus_{h=0}^{i-1}
                    (F_{j-h}\oplus F_{-h})}.
\]
Also \(F_j=F_{1-j}\) because \(\langle t,P^r t\rangle=\langle t,P^{-r}t\rangle\) and \(\langle t,t\rangle=0\). The same formulas hold for the total parities and their discrepancies by linearity, using the offset-three value for indices zero and one. Arbitrary spacings therefore add no independent checks beyond the adjacent probes through \((p+1)/2\).

### Experimental scope

At prime exponents 5 through 19, the centered generators agreed with the earlier necklace enumeration after canonical rotation. Literal triples for 24 multiplier inputs matched the adjacent formula in all 1,620 comparisons. The complement calculation also agreed for \(u=-1\). At \(p=23,29\) the direct calculation used 182,361 and 9,256,395 representatives and first rejected at offset eight in both cases. At 29 it took 0.138 CPU seconds.

For all 29 prime exponents from 5 through 127, the [factor formula](principal_mersenne_runs.py) gave the following discrepancy ranks. Lucas–Lehmer checked the labels.

| Count | Rank | Rejection probability for a uniform unit |
| ---: | ---: | ---: |
| 10 primes | 0 | 0 |
| 11 composites | 2 | 75% |
| 7 composites | 3 | 87.5% |
| 1 composite | 5 | 96.875% |

The fixed multiplier \(-1\) rejected all 19 composites in these controls. The full-range guarantee of at least 50% for a random unit belongs to the [longer run test](principal_mersenne_runs.md). For three bits alone, the [small multiplier theorem](principal_mersenne_triple_small.md) covers simple proper divisors with 5 or 27 in \(\pm\langle 2\rangle\), including \(q=2p+1\) and \(q=6p+1\). The general case remains open.

## What the offsets can distinguish

For odd d and \(j\ge2\), put \(D=2^{j+1}=4L\). Reflect the last quarter of the fractions to the first quarter and interchange the order of counting lattice points. This gives
\[
 F_j(d)=\lfloor d/4\rfloor+\sum_{k=1}^{\lfloor d/4\rfloor}\lfloor Dk/d\rfloor
       =\sum_{\ell=1}^{L-1}\lfloor d\ell/D\rfloor\pmod2 .
\]
The second formula extends to negative odd arguments. Negation toggles the bit. It has period D in d for \(j\ge3\), and period 16 at \(j=2\). Directly \(F_2(d)=\lfloor d/8\rfloor\bmod2\).

### Complementary divisors have opposite answers

Let E be an inverse of d modulo the stated period. For every odd d,
\[
 F_j(d)+F_j(E)=[d\equiv3,5\bmod8]\pmod2.
\]
For \(j=2\) check the eight odd residues modulo 16. Otherwise write \(dE=1+4Lt\). Permute \(1\le\ell<L\) by \(d\ell=2Lk+\epsilon\ell'\) with \(\epsilon=\pm1\) and \(1\le\ell'<L\), using opposite pairs modulo \(2L\). Then \(E\ell'=2Lk'+\epsilon\ell\) with \(k'=\epsilon(2t\ell-Ek)\). The signed remainder corrections in the two floors cancel since k and \(k'\) have the same parity. The difference of the floors equals \((k-k')/2\), which contributes \((1+\epsilon E)k/2-\epsilon t\ell\). The last terms sum to zero modulo two because \(4\mid L\).

If \(d=1\bmod4\), the first terms count \(d\ell\bmod4L\) in \((2L,3L)\). For \(d=3\bmod4\) they count \((L,2L)\). Each interval is preserved under \(\ell\mapsto L-\ell\) in its case. The fixed index \(L/2\) contributes precisely for \(d=5,3\bmod8\), respectively.

For \(dB=M\), \(B\equiv-E\) modulo the period when \(j<p\), and the inverse correction vanishes. Thus \(F_j(d)\oplus F_j(B)=1\). Equivalently the following two bitwise XORs coincide,
\[
 \bigoplus_{k=1}^{\lfloor d/4\rfloor} Bk
 =
 \bigoplus_{k=1}^{\lfloor B/4\rfloor} dk.
\]
Indeed the repeating binary fraction \(k/d\) has block Bk. Its bit at j contributes \(F_j(d)\oplus\delta(d)\) after summation over the first quarter. The leading two positions vanish, and the complementary divisors have opposite \(\delta\).

### First possible rejection and a shorter recursion

Let \(d=aT-1\), \(T=2^w\), \(w\ge4\), a positive odd. Then
\[
 \boxed{F_j(d)=1\quad(2\le j<2w),\qquad
 F_{2w}(d)=1\oplus[a\equiv3,5\bmod8].}
\]
For \(j<w-1\) every summand in the transposed floor sum is odd. At \(j=w-1\) the sum is \(\sum_{\ell=1}^{L-1}(a\ell-1)\), also odd. For \(j\ge w\) set \(R=D/T\), \(H=T/4\). For \(1\le t<RH\),
\[
 \lfloor dt/D\rfloor=\lfloor at/R\rfloor-[t>T[at]_R].
\]
The first floors sum to even over H blocks of R entries, including zero, as H and R are both even. The correction for \([at]_R=0\) contributes \(H-1\). Only \(0<\ell=[at]_R<R/4\) can contribute further, so \(j=w,w+1\) already give one.

For \(j\ge w+2\), let c invert a modulo \(2R\). There are \(H-\lfloor T\ell/R\rfloor-[[c\ell]_R\le[T\ell]_R]\) corrections at each such \(\ell\). Equality of these residues is impossible since \(c-T\) is odd. The floor subtraction identity gives
\[
 F_j(d)=1\oplus F_{j-w}(c)\oplus F_{j-w}(c-T).
\]
For \(j<2w\) the two smaller terms coincide by periodicity. For \(j=2w\), \(R=2T\). The difference of floors at each \(\ell\) is \(\lfloor\ell/2\rfloor\) plus the indicator that \(\ell\) is odd and \([c\ell]_{2T}<T\). The first terms sum to even and there are evenly many odd indices, so the difference reduces to
\[
 \chi(c)=\sum_{0<\ell<T/2,\ \ell\ \mathrm{odd}}\lfloor c\ell/T\rfloor\bmod2.
\]
This is a character on odd units modulo T. Odd multiplication permutes opposite pairs, and folding an upper-half remainder r to \(T-r\) preserves the parity of \(\lfloor br/T\rfloor\) for odd b. Thus composition adds the parities. We have \(\chi(-1)=0\) and \(\chi(3)=1\) by counting the odd indices between \(T/3\) and \(T/2\), using \(T=4,8\bmod12\). Since \(-1,3\) generate the units modulo T, this gives \([c\equiv3,5\bmod8]=[a\equiv3,5\bmod8]\).

For a proper divisor d of M, write \(B=M/d=bT+1\). Then \(b\) is odd, \(2w<p\) since \(d\ge3T-1\) and \(B\ge T+1\), and \(d\ne T-1\) by coprimality. In fact \(a-b+Tab=2^{p-w}\). Choose c as an inverse of a modulo \(2^{p-w+1}\), covering every \(2R\) above for \(j<p\). Then \(c-T\) is an inverse of b modulo \(2^{p-w}\). For \(w+2\le j<p\) the smaller periods divide this modulus. The two inverse corrections agree since \(a\equiv b\bmod8\), giving the paired form
\[
 F_j(d)=1\oplus F_{j-w}(a)\oplus F_{j-w}(b).
\]

For \(q=aT-1\) and multiplicity e the local answer is the XOR over \(q,\ldots,q^e\). Offset three already detects \(e=2,3\bmod4\). At offset \(2w\) the remaining classes \(e=1,0\bmod4\) give respectively \(1\oplus[a\equiv3,5\bmod8]\) and \([e=4\bmod8]\). Odd powers i replace a by \(ia\bmod8\). For even i choose a large positive representative of \(-q^i\bmod 2^{2w+1}\). It equals \(-1\bmod 2T\), so the early-offset formula gives one there and negation gives zero at \(q^i\). The character on odd i cycles through \(0,1,1,0\).

The boundary replay checked 17,920 early bits, 13,888 recursions, 8,064 repeated-power cases, 32,768 inversions, 20 literal complementary XORs and 747 paired recursions.

## A shift-and-add multiplier and the sieve

Put \(s=2^{(p+1)/2}\) and \(v=1+s\). Then \(s^2=2\bmod M\) and \(v^{-1}=s-1\bmod M\). Multiplication by v takes one rotation and an addition. For a prime divisor q of M,
\[
 \lambda_q(v)=[q\equiv7,9\bmod16].
\]
Indeed s is a square since two has odd order. Thus v has the square class of \(sv=2+s\). Choose a primitive sixteenth root \(\zeta\) over the algebraic closure of the residue field with \(\zeta^2+\zeta^{-2}=s\), choosing the sign of the trace by a change of primitive root. A square root of \(2+s\) is \(\zeta+\zeta^{-1}\). Frobenius fixes this sum exactly when \(q\equiv\pm1\bmod16\).

Let A, B, C be the parities of the counts of prime divisors in classes 15, 7, 9 modulo 16 respectively, weighted by \(\lceil e/2\rceil\). Powers of even index are 1 modulo 16. The first two probes are
\[
 (T_{1,2}(-1),T_{1,3}(-1),T_{1,2}(v),T_{1,3}(v))=(A,A+B,C,B)
\]
over the binary field. At squarefree M, \(A+B=1\) and \(B=C\) from the product modulo 16. Thus the shift-and-add multiplier repeats the same first discrepancy in this case. It rejected nine of the 19 small composites at offset three. The first two probes were checked by literal arithmetic through \(p=23\).

For \(q=24p+1\) prime in the surviving interval, q is 25 modulo 48 and 9 modulo 16. We sieved the q progression and marked two representations,
\[
 q=x^2+27y^2,\qquad q=z^2+64t^2,\quad t\ \text{odd}.
\]
The first forces \(4\mid y\) by reduction modulo eight. An initial implementation omitted the oddness condition on t and failed the power comparison. After correction the intersection agreed exactly with \(2^p=1\bmod q\) over **every** prime pair in the input. The criterion combines the cubic and octic checks since \(\gcd(8p,3p)=p\). The full comparison establishes the finite list independently of those criteria.

| Stage | Count |
| --- | ---: |
| Eligible prime pairs | 868,980 |
| Cubic representation | 290,277 |
| Octic representation | 217,390 |
| Both, verified by powering | 72,390 |
| Remaining exponents | 7,427,607 |

Every hit also passed primality checks on p and q and exact multiplicity one by exponentiation modulo \(q^2\). The first three exponents are 335547829, 335548277 and 335549393. For each hit Euler's criterion confirmed \(\lambda_q(v)=1\), and \(F_2(q)=1,\ F_3(q)=0\). Thus v activates a nonzero local discrepancy at offset three. Other divisors can cancel it. The exclusions use actual factors. The full three-bit aggregate was computed only at the small sizes above.

This extends complete small-factor coverage to \(q<26p+1\). On the last replay the new q sieve took 0.419 CPU seconds, both form tables 0.282 and direct powering 0.259. Reconstructing and checking the entire chain took 6.68 user CPU seconds and peaked at 424 MB resident memory. The sorted little-endian unsigned 32-bit lists have the following checksums.

| List | SHA-256 |
| --- | --- |
| Additional exclusions | 91b3e1fdf96da5e91a99f13b8b8b395873adc3722d32de236894ba8d36b1e857 |
| Remaining exponents, sum 3,101,282,602,778,797 | 8602bb2d4940d790482175e26c76102db81f51ebeca3fbfab6305bd14b794ead |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_triples.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_triple_boundary.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_triple_sieve.py
~~~
