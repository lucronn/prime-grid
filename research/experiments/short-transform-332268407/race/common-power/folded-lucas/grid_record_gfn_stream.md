# An eight-factor proof from one screening run

For the 100,000,007-digit candidate, saving 36 residues during a base-three Fermat screen lets us finish a successful primality proof with **85,948 additional modular products and one gcd**. The same method covers every multiplier \(1\le w<2^{30}\), including the [8,855,345 survivors through 67,108,864](grid_record_gfn_sieve.md). The screen itself still needs at least 332,193,376 products in this schedule. The primality of the prize-size candidates remains open.

[Executable checks](grid_record_gfn_stream.py) · [Original certificate and listed prime inputs](grid_record_gfn.md) · [Prime multipliers](grid_record_gfn_supply.md) · [Base-two alternative and limits of powering](grid_record_gfn_seed.md)

## A single check for all the multipliers

Use the 23 Proth primes \(P_i=1+k_i2^{e_i}\) listed in the original certificate, in descending order of e. Take S to be the product of entries 11 through 18, counting from one. Let B be the product of the other 15. Only the primality of the eight selected inputs is required for this proof.

\[
  D=S^4,\qquad K=(2B)^4,\qquad N=1+DKw^4 .
\]

No proper divisor of N larger than one can be 1 modulo D. To see this, write \(K=QD+r,\ 0\le r<D\). The replay computes D, K and the division exactly. D has 115,377,726 bits and Q has 101,437,380. These integers m and h satisfy
\(\gcd(m,h)=1,\ 2^{121}<h<2^{192},\ h|hr-mD|<D\).

~~~text
m = 25069026156834408585269001894166137037361056229161349966
h = 4831907136033732993430751681997749592109635502292099534441
~~~

For \(t=w^4<2^{120}\), the distance of \(tm/h\) to the nearest integer is at least \(1/h\). Replacing \(m/h\) by \(r/D\) moves it by less than \(t/h^2<1/(2h)\). Thus
\[
 Kt\bmod D > D/(2h) > (Q+1)2^{120}+1 > \lfloor Kt/D\rfloor+1.
\]
If a divisor is 1 modulo D, so is its complement. A split \(N=(1+aD)(1+bD)\) with positive a and b would give
\[
 Kt=abD+a+b,\quad Kt\bmod D\le a+b\le ab+1\le\lfloor Kt/D\rfloor+1,
\]
a contradiction. The use of a rational approximation to the fractional part permits one calculation to cover all 1,073,741,823 multipliers.

## Order proof and retry behavior

Take \(U=3^{Kw^4}\bmod N\), \(X=U^{S^3}\bmod N\). Check \(X^S=1\bmod N\). This is the full Fermat test because \(3\) is coprime to N. A failure proves compositeness. For each selected prime p, check a positive multiple of the complementary exponent by forming
\[
  Z_p=X^{d_p S/p},\qquad \gcd\big(N,\prod_{p\mid S}(Z_p-1)\big)=1 ,
\]
where \(d_p\) is coprime to p. For every prime divisor q of N, U has order dividing \(S^4\) and that order cannot divide \(S^4/p\). Hence it contains \(p^4\) for each p, so \(D\mid q-1\). The split exclusion forces \(q=N\).

If the Fermat test passes but the gcd equals N, the certificate is inconclusive. A new base may be needed. For a uniform unit at a prime, the probability of all required orders is \(\prod_{p\mid S}(1-1/p)\) by cyclicity. This probability concerns a random base. The fixed base three can miss primes.

A separate verifier can accept U as the sole supplied residue. The order argument works for any U. Three passes over S followed by the final pass and the gcd check cost **115,463,880 products plus one gcd**, in addition to checking the inputs and the split bound. The earlier 23-witness proof uses fewer verification products and a larger certificate.

## Reusing the last pass

Renumber the selected primes from 1 to 8. Let \(A_j=\prod_{\ell\le j}P_\ell,\ A_0=1\). The last pass computes \(X^{A_j}\) from \(X^{A_{j-1}}\) by \(e_j\) squarings, a small power \(k_j\), and multiplication by the input. Save each input. The proof reads other intermediate powers from these same squaring runs.

For each omitted index i, start with \(C_{i,i}=A_{i-1}\). If there is a next factor, form \(C_{i,i+1}=A_{i-1}P_{i+1}\) in the exponent, using the power at squaring \(e_{i+1}\) of pass i. This works because the exponents decrease. Start the scale \(d_{i,i+1}=1\). For \(j\ge i+2\), let
\[
 a=k_i2^{e_i-e_j},\quad b=k_j,\quad
 d_{i,j}=a d_{i,j-1},\quad
 C_{i,j}=(a-b)C_{i,j-1}+b d_{i,j-1} A_{j-1}.
\]
The identity \(aP_j=(a-b)+bP_i\) proves \(C_{i,j}=d_{i,j}A_j/P_i\) by induction. Every factor a is coprime to \(P_i\). The final \(X^{C_{i,8}}\) therefore supplies the required \(Z_{P_i}\). For the last omitted factor its saved input already suffices.

The shift in \(d_{i,j-1}\) is \(\sum_{i+2\le l<j}(e_i-e_l)\). Every required shift fits inside pass j. The replay verifies the offsets. The remaining coefficient is \(b k_i^{j-i-2}\). In total the run saves eight inputs, seven adjacent powers and 21 further powers, about 1.49 decimal GB at the candidate size. The cost excludes memory copies, the modulus and arithmetic workspace.

The correction exponent \(k2^\delta-b\) is positive. For \(h=\operatorname{bitlength}(b)<\delta\), use
\[
 k2^\delta-b=\big(k(2^{\delta-h}-1)+k-1\big)2^h+2^h-b .
\]
A run of m one-bits can be doubled by m squarings and a multiplication. Recursing on the binary expansion of the run length avoids both modular inversions and a multiplication per one-bit.

## Measurements and scale

| Products for \(w=1\) | Balanced binary tree | Saved powers |
|---|---:|---:|
| Before the last pass | 303,348,893 | 303,348,893 |
| Last pass, complementary powers and endpoint | 90,135,364 | 28,930,424 |
| Multiply eight gcd inputs | 7 | 7 |
| Complete positive case | 393,484,264 | 332,279,324 |

The tree uses half-sized subgroups recursively to compute complementary powers and one final power for the endpoint. The saved-powers method uses 28,844,483 products in the last ordinary screening pass and 85,941 for all the additional powers. The 85,948 products including the gcd input are **0.0259%** of the screen. Candidates that fail the Fermat test exit before the additional arithmetic. The one-time integer split calculation, gcd and independent proof verification are outside the table.

* The exact exponents and all scaled complementary powers agreed in four small prime fields, including the first and last surviving prime multipliers. The replay reduced long squaring runs by the field order for these checks.
* On 1,000 smaller candidates the original all-factor base-three projection certified 29 of the 34 primes. Each miss arose from the extra small multiplier. Using the selected group certified all 34. The other 966 failed Fermat. FLINT independently checked every primality outcome. Direct powers agreed in all 3,875 comparisons including those at composite inputs.
* A 2,783-bit prime used all eight selected positions in a scaled construction with a 1,143-bit D. A separate Pocklington proof used base two and 60 disjoint factors giving a known order multiple of 1,621 bits. Removing any one required prime from the supplied residue's order invalidated the eight-input check.
* Timing used the 2,783-bit prime as modulus, the eight original coefficients and shifts divided by 64 with rounding down. For three bases the median final-stage CPU time was 2.481 seconds for the tree and 0.797 seconds for saved powers, a **3.11×** improvement. The final replay measured 3.659 and 1.183 seconds respectively, or **3.09×**. This measures the two powering schedules at reduced scale. The complete replay took 19.87 CPU seconds on a low-priority Mac process with one arithmetic thread.

Under the [rough-number model at the original 16,381 cutoff](grid_record_gfn_supply.md), 9,225,781 independent trials would give 50% discovery odds. The [updated estimate through 67,108,864](grid_record_gfn_density.md) gives 4,972,309 trials and 6.342 seconds per trial for a one-year budget. Charging the optimistic Mersenne rate of 6.69 ms per modular product gives about 350,400 T4-years for this family. The faster last stage only affects candidates reaching the proof step.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_gfn_stream.py
~~~
