# A 48-bit filter and the cost of pairing square residues

The new filter keeps every prime. It compares two lists of modular squares using only their trailing zeros. On 1,666 small inputs the resulting word agreed each time with a separate calculation from the prime factors. On 102 small Proth inputs it retained all 25 primes and rejected all 77 composites. A larger constructed composite passes the 48-bit version.

The direct evaluation gets slower relative to Proth as the numbers grow. At exponent 17 it cost about 15,400 times as much CPU time as the direct test. Even the best unit multiplier leaves more than 33.25% of the pairs different on their first informative bit at prize size. A new way to evaluate the parity of many terms at once would be needed.

[Checksum, counterexample and probability controls](principal_xor.py) · [Pairing bounds and measurements](principal_xor_mirror.py) · [Previous eight tests and the list definition](principal_quadratics.md)

## Computing the word

Let \(n>1\) be 5 modulo 6, \(H=(n-1)/2\), and \([a]_n\) the least nonnegative residue. For a width \(B\) put
\[
 W_B(r)=(r\mathbin{\mathrm{XOR}}(r-1))\bmod 2^B,\qquad
 W_B(0)=2^B-1.
\]
Its bit \(b\), counting from 0, is \([2^b\mid r]\). Compute one word
\[
 C_B(n)=\bigoplus_{x=1}^H
   \left(W_B([x^2]_n)\oplus W_B([-3x^2]_n)\right).
\]
It has the exact identity
\[
 \boxed{ C_B(n)=
  \left(1\ \oplus
  \bigoplus_{\substack{p\mid n\\p\equiv2\bmod3}}
  \ \bigoplus_{j=1}^{v_p(n)}p^j\right)\bmod 2^B .}
\]

To prove it, take the parity of the number of appearances of each residue r in the two lists. The zero residue contributes evenly. For \(r\ne0\), let \(d=n/\gcd(r,n)\). At a prime \(p^e\parallel n\) with \(p\nmid d\), solving either quadratic congruence gives \(p^{\lfloor e/2\rfloor}\) roots. If \(p^i\parallel d\) with \(i>0\), there are no roots unless \(e-i\) is even and the unit part is a square after dividing by the corresponding multiplier. In that case there are \(2p^{(e-i)/2}\) roots. Pairing opposite roots halves the global count. Hence a nonzero parity requires \(d=p^i\). The two square conditions give different answers exactly when \((-3/p)=-1\), or \(p=2\bmod3\).

Over the binary field the residue histogram is consequently the sum of the singleton at zero and one copy of each list
\[
 0,\ n/p^j,\ 2n/p^j,\ \ldots,\ (p^j-1)n/p^j
 \quad(p=2\bmod3,\ 1\le j\le v_p(n)).
\]
Indeed an element of additive order \(p^i\) occurs \(e-i+1\) times. The number of lists is odd since \(n=2\bmod3\), so zero cancels. At bit \(b\ge1\) a list of length \(p^j\) contributes \(\lceil p^j/2^b\rceil\bmod2\), since the step is odd. This is one XOR bit b of \(p^j\). Bit zero cancels separately, proving the formula.

For a prime, \(C_B(n)=(n-1)\bmod 2^B\). On the fixed Proth list \(n=1+k2^m\), \(m=332192807\), every prime has zero low 48 bits. A nonzero checksum rigorously rejects a candidate. A zero requires the final base-three Proth test and independent verification.

Two other consequences locate the difficulty of computing the word.

* For a product of two distinct primes it returns the low B bits of the factor that is 2 modulo 3, with bit zero cleared. This gave the correct factor on all 740 semiprimes in the small controls at \(B=16\).
* At the full sieve cutoff every prime factor exceeds \(2^{34}\), and \(k<2^{28}\). Proper prime powers are impossible as inputs. Even powers fail modulo three. For an odd exponent \(e>1\), \(n=a^e\) would give \(2^m\mid a-1\) from the odd geometric quotient, hence \(a^e>n\). Each prime power dividing a composite input is therefore below \(2^m\). The single bit at \(b=m+v_2(k)\) is exactly one for primes and zero for composites. The nonzero residues divisible by \(2^b\) number just \(k/2^{v_2(k)}\), but counting their modular roots is still expensive.

## Controls

The general checks cover every \(5\bmod6\) integer from 5 through 10,000, including 140 with repeated factors. A separate scalar implementation checked those through 2,000. For timing, take \(k=2,5,\ldots,50\) and \(B=m\). Compare one blocked checksum run to the average of 500 direct base-three runs for the same batch. FLINT independently checked primality and supplied the factors for the oracle.

| m | Inputs | Primes | Passes | Checksum CPU ms | Proth CPU ms |
|---:|---:|---:|---:|---:|---:|
| 7 | 17 | 5 | 5 | 0.182 | 0.00342 |
| 9 | 17 | 5 | 5 | 0.483 | 0.00523 |
| 11 | 17 | 4 | 4 | 2.13 | 0.00585 |
| 13 | 17 | 6 | 6 | 6.74 | 0.00592 |
| 15 | 17 | 4 | 4 | 25.91 | 0.00642 |
| 17 | 17 | 1 | 1 | 104.21 | 0.00676 |

For a separate 48-bit counterexample, take
\[
  1+70931694310916105\cdot 2^{131}
  =7881299347898369\cdot24500330480422448780546204527126420389889.
\]
The first prime is 2 modulo 3 and 1 modulo \(2^{48}\). The second is 1 modulo 3. The identity gives zero and the direct Proth test fails. This example uses the factor-side identity. The blocked implementation explicitly restricts inputs to below \(2^{31}\).

## What a sufficiently cheap checksum would allow

Use the [4,798,585 eligible labels](proth_diffusion_cm.md) and the [earlier cost assumptions](proth_eta_stages.md). One year less 1,000 seconds setup and two 2,256,001-second slots for the proof and its repeat permits **5.63145 seconds per input** for the entire checksum. The measured small-case performance gives no reason to expect that budget from enumeration.

The following calculation models how often a zero could occur. For a squarefree composite fix its number of factors and each factor's residue modulo three. Model the low B bits of the factors as independent uniform odd words conditioned on their product being one modulo \(2^B\). This is an assumption about unseen prime factors. Forced congruences of the thin progression or the sieve may affect the distribution.

If any prime is 1 modulo 3, its word can absorb the product constraint. The XOR of the selected words is then uniform odd, giving probability \(2^{1-B}\) of a pass. Otherwise all s factors are selected, with s odd and at least three. Both events 'product equals one' and 'XOR equals one' have unconditional probability \(2^{1-B}\), so the conditional probability can be calculated in reverse.

Given XOR one, each row of bits above bit zero is independently uniform on the even-weight vectors of length s. Negate all factors whose bit 1 is set. There are evenly many. Negation of an odd word flips every bit above zero, so this preserves both product and XOR. All factors are now 1 modulo four and the higher rows remain independent uniform even vectors.

For \(j=2,\ldots,B-2\), row j changes product bit \(j+1\) by half its weight modulo two. To see this, reduce the product modulo \(2^{j+2}\). Terms using the new row twice vanish and each old multiplier is one modulo four. Row \(j+1\) itself has even weight and cancels. For three factors every row must be zero by induction, giving exact probability \(4^{3-B}\). For odd \(s\ge5\), the mean sign of half the weight on even vectors is
\[
  \frac{\operatorname{Re}(1+i)^s}{2^{s-1}}
    =\pm2^{-(s-1)/2}.
\]
Each next bit thus has probability at most \(5/8\) of being correct, conditional on the lower rows. The product bound is \((5/8)^{B-3}\). Direct enumeration verified the calculation on 65,536 triples of nine-bit words, 65,536 quintuples of five-bit words and 262,144 seven-factor tuples of four-bit words, all with product one.

Use the earlier independent prime incidence estimate \(e^\gamma 34/(m+28)\), giving a 58.3033% chance of a prime in the list. Separately assume a repeat probability per label of at most \(2^{-34}\), motivated by the tail \(\sum_{j>2^{34}} j^{-2}\). Subtract the union bounds for repeats and squarefree false passes. These numbers are conditional on the probability assumptions and the cost target.

| Width | Maximum modeled squarefree false passes in expectation | Modeled lower bound for a prime and no composite passes |
|---:|---:|---:|
| 42 | 0.052534 | 53.02% |
| 48 | 0.003132 | 57.96% |
| 64 | 0.00000170 | 58.27% |

## A limit on mirror cancellation

Permute the second list by an odd integer polynomial \(P(x)\) inducing a permutation modulo n. Opposite inputs still pair, so it suffices to work on the full residue ring. The first informative bit of \(W\) differs if the ordinary parities of \([x^2]_n\) and \([-3P(x)^2]_n\) differ. For every eligible n the following bounds apply to that mismatch fraction.

| Pairing | Lower bound |
|---|---:|
| \(P(x)=ux\) with u a unit | 33.25% |
| Same, when neither u nor \(3u\) squares to \(-1\) | 39.92% |
| Nonlinear modulo n of degree at most 511 | 42.49% |

When u or \(3u\) squares to \(-1\), the fraction is below 33.42%. Thus a pairing of these types with less than 37% mismatch exists exactly when the first [primitive sum of squares test](principal_quadratics.md) passes. Finding such a multiplier already supplies a modular square root. The bounds concern cancellation between individual paired terms. They allow other ways of combining entire groups of terms.

### Derivation

Put \(f(t)=\operatorname{sign}\sin(2\pi t)\), with \(f(0)=1\). At \(t=[2^{-1}x^2]_n/n\) it gives the sign of the parity of the square residue. The second argument is \(t'=[-3\cdot 2^{-1}P(x)^2]_n/n\). Use the Fejér average
\[
 S(t)=\frac4\pi \sum_{1\le j<W,\ j\ {\rm odd}} a_j\sin(2\pi jt),
 \qquad a_j=1/j-1/W.
\]
It is bounded by one by positivity of the Fejér kernel. It has the required sign by summation by parts, since \(\sum_{k=1}^r\sin((2k-1)y)=\sin^2(ry)/\sin y\). Consequently \(|f-S|\le1-S^2\) on the sample grid.

Let \(L=4\sum a_j/\pi\) and \(E=8\sum a_j^2/\pi^2\). Each of the two mean squares differs from E by at most \(L^2/2^{17}\), by the quadratic Gauss bound, permutation of the inputs, and the sieve floor. In the cross product the phases have polynomials proportional to
\(h x^2\pm3jP(x)^2\), of degree at most \(2d\) for \(d=\deg P\). Except for zero polynomials modulo n their normalized complete sums have modulus at most \((2d-1)/2^{17}\). Choose a prime power dividing n on which some coefficient is nonzero and remove the common power of that prime from the coefficients and modulus. At a prime use the Weil bound, with degree below the prime. At higher powers sum over the last digit first. Only roots of the derivative modulo the prime survive, at most \(2d-1\). The other CRT factors have modulus at most one after normalization.

A zero polynomial requires \((P(x)/x)^2\) to be a unit constant. The constant coefficient of \(P(x)/x\) is then a unit, and successively comparing coefficients forces all its higher coefficients to vanish. For nonlinear P there is no resonance. For \(P(x)=ux\) the positive resonances satisfy \(h=-3u^2 j\bmod n\), and the negative ones have the other sign. As \(2W^2<n\), at most one signed reduced ratio occurs. A positive ratio \(r/s\) contributes at most \(1/(rs)\) by summing the odd multiples. Ratio one is impossible because \((-3/n)=-1\). Ratio three or one third requires exactly the two root conditions above. All other positive contributions are at most \(1/5\).

Combining the errors, the difference between the true correlation and its resonant part is at most
\[
 2(1-E)+(2d+1)L^2/2^{17}.
\]
At \(d=1,W=65536\), interval arithmetic gives an upper bound of 0.001504 and a 3-to-1 resonant term above 0.333236. At \(d=511,W=256\) the error is below 0.150141. Mismatch equals half of one minus correlation. Removing the matched zero input multiplies mismatch by \(n/(n-1)\), immaterial to the stated rounded bounds.

The replay also tests all unit scalings up to sign on nine smaller controls. On 32,768 random inputs per larger control, the observed mismatch for the two supplied root pairings was 33.15% and 33.12% at the prime 17,179,869,209. At the product of this prime and 17,179,879,489 it was 33.55% and 33.20%. Sampling variation applies to these measurements. The fifth-power permutation gave 50.31%, 50.02% and 50.05% on the two controls and a product of two primes that are 3 modulo four. All three controls have least prime factor above \(2^{34}\). The checksum and mirror runs each used one low-priority CPU thread for under one second elapsed and peaked below 55 MB.
