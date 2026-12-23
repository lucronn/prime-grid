# A 20-trit filter for six million Proth candidates

A fresh random draw gives **fewer than 0.0098 expected composite matches**
across the first 6,000,000 [surviving labels](proth_divisor_band.md).
All primes match. Efficient extraction of the exact 20 trits remains open.
The tested approximation missed all 24 primes in the scaled controls.

[Main replay](proth_floor_window.py) · [Independent triangular check](proth_floor_window_check.py)

## Predicting a prime's digit block

For the [26-factor family](proth_divisor_order.md), let \(m=332192816\),
\(B=2^m\), and \(H\) be the 3,225-bit product of the factors. Put
\(n=1+Bh\) for \(h\mid H\), \(E=2^{m-1}H\) and \(F=3^E+1\).
A prime \(n\) is 17 modulo 24, so \(3^{(n-1)/2}\equiv-1\bmod n\).
Raising to the odd power \(H/h\) gives \(n\mid F\). Every odd prime
\(p\mid F\) has \(2^m\mid\operatorname{ord}_p(3)\), hence \(p\equiv1\bmod B\).
If \(p\mid n\) then \(n/p\equiv1\bmod B\) too. Since \(n<(B+1)^2\),
this forces \(p=n\). Thus every composite candidate has \(\gcd(n,F)=1\).

Choose \(q\) uniformly among primes in \([2^{63},2^{64})\).
Draw independent uniform \(U,V\) in \(\{0,\ldots,q-1\}\), redrawing the
pair at fixed \(q\) until they differ. Use \(t=|U-V|\) for every label.
Reject \(q\mid n\) immediately. Write \([a]_q\) for the least residue,
\(c=[Fn^{-1}]_q\), \(L=3^{20}\) and \(\theta=(F/n-c)/q\). Compare
\[
 X=\left\lfloor L\left\{\frac{t3^E}{qn}\right\}\right\rfloor,\qquad
 Y=\left\lfloor L\frac{[tc]_q}{q}\right\rfloor .
\]
Here \(X\) reads the first 20 ternary digits after shifting \(t/(qn)\)
by \(E\) places. The prediction \(Y\) uses only small modular powers.
For a prime, \(\theta\) is integral. Since \(q<B\) and \(q\nmid F\),
\([tc]_q\ne0\). Its fraction over \(q\) lies at least \(1/(qL)\)
above the preceding block boundary. Subtracting \(t/(qn)<1/(qL)\)
preserves the block. For any match, distance to the nearest integer
satisfies \(\|t\theta\|<1/L+1/n<1/(L-1)\).

## Bounding composite matches

Take \(D=(L-1)/2=1743392200\) and
\(K(x)=|D^{-1}\sum_{j=0}^{D-1}e^{2\pi ijx}|^2\).
For \(\|x\|\le1/(2D)\), the sine quotient gives \(K(x)\ge4/\pi^2\).
Before conditioning on \(U\ne V\), each frequency \(1\le b<D\) has
cosine mean \(A_{b,q}=|q^{-1}\sum_{u=0}^{q-1}e^{2\pi ibu\theta}|^2\).

For a composite put \(r=[F]_n\), \(w=br/n\), and choose \(k\equiv
brn^{-1}\bmod q\) closest to \(w\). Then \(q\|b\theta\|=|w-k|\).
With \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\),
\[
 A_{b,q}=\frac{\sin^2(\pi w)}{q^2\sin^2(\pi(w-k)/q)}
 \le\frac{\pi^2}{4}\operatorname{sinc}^2(w-k).
\]
For any fixed \(k\) that occurs, \(q\mid br-kn\), a nonzero integer
since \(b<n\) and \(\gcd(r,n)=1\). Its magnitude is at most \(nq/2\),
so at most \(J=\lfloor(m+3225+65)/63\rfloor=5272954\) primes in the
interval can select that \(k\). Parseval applied to \(e^{2\pi iwx}\)
on \([0,1]\) gives \(\sum_{k\in\mathbb Z}\operatorname{sinc}^2(w-k)=1\).

The Rosser–Schoenfeld bounds \(x/\log x<\pi(x)<1.25506x/\log x\)
at the endpoints give a population above \(P=1.5\cdot10^{17}\).
Counting immediate rejections as zero, each frequency contributes
at most \(CJ/P\) on average with \(C=(22/7)^2/4\).
The constant term of \(K\) is \(1/D\) and the other coefficients are
nonnegative with total \(1-1/D\). Conditioning costs at most
\(2^{63}/(2^{63}-1)\). The expected number of composite matches is at most
\[
 6{,}000{,}000\, C\left(\frac1D+\frac{CJ}{P}\right)
 \frac{2^{63}}{2^{63}-1}<0.009785 .
\]
The same bound covers the chance of any false match by the union bound.
It allows one shared draw. With exact extraction and the
[shared-residue model](proth_divisor_band.md), the probability of a prime
and zero false matches exceeds \(0.50723(1-0.0098)>50.22\%\).
Prize eligibility remains conditional on a Proth proof, independent
verification and the award rules.

## Testing a dyadic approximation

Replace \(1/n\) by \(\lfloor2^{m+s}/n\rfloor/2^{m+s}\).
For \(a_j=(3^{2^{j+1}}-1)/2^{j+3}\), squaring gives
\(a_0=1\) and \(a_{j+1}=a_j+2^{j+2}a_j^2\). Thus \(a_j\bmod2^s\)
stabilizes within \(s\) steps. Expanding the odd power \(H\) gives
\((3^E-1)/2^m\equiv2Ha_s\bmod2^s\) for \(m\ge s+2\).
Combining this residue with the one modulo \(q\) supplies the shared
192-bit phase prefix. The replay checks its rounding error against each
block boundary. The reciprocal replacement loses the desired digits.

| Replay | Observed result |
|---|---|
| Expanded powers, two trits | 264 prime passes, 409 composite rejections, 71 composite matches |
| 1,024 scaled inputs, 20 trits | All 24 primes passed, zero composite matches |
| Same scaled inputs, dyadic replacement | Missed all 24 primes, reproduced zero of 1,024 exact blocks |
| Independent triangular sampling, widths 3–5 | 180,288 digit checks, 2,467 composite matches, 30,000 Fourier checks |

The fixed replay uses \(q=12595762810509136963\) and
\(t=4272285900443374790\) for the scaled and full inputs.
The full pass computed predictions and dyadic approximations only
for 6,000,000 labels through index 34,728,356 in **9.142 CPU seconds**.
The exact blocks and candidate verdicts remain unresolved.
SHA-256 of the paired four-byte little-endian words in replay order

    35e1193e77e771ebd8dfe684fa7d4746ab3ed16794105e9a68ecedf84e458a4b
