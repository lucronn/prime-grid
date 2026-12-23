# How far can a predicted prime-test result take us?

Two terms suffice to predict a required residue for all **12,971,634** survivors in the [fixed-shift](grid_phi10_shift.md) and [four-input](grid_phi10_supply.md) lists. The prediction also exists for composites. Testing it requires the long modular power. It removes 20 final squarings relative to the ordinary sign test, about 0.000006% of the roughly 332 million main steps. The [five-term rule](../../phi10/orientation.md) already removed those steps where it applied.

The old rule requires \(2^{23}\mid B\) and \(3\nmid B\). Counting the two saved masks gives 5,597,956 qualifying shifted bases and 674 qualifying four-input bases. The new comparison therefore extends to **7,373,004** more inputs. All of them already had an ordinary sign test. At the older 5.218 ms per plain square the gross difference is 0.104 s per newly covered test. Seed multiplications and comparisons differ, and the new method has no measured GPU time. The [best mixed schedule](grid_phi10_supply.md#how-sensitive-is-the-time-estimate) projects to 148,732 T4-years under its optimistic assumptions, before verification.

## What the reduced tests establish

I classified each distinct integer with FLINT. I kept the 12 existing prime controls first, then the multiples of 16 through 16,384 at \(s=5\), then the same range at \(s=4\). Two known primes reappeared at bases 1,488 and 12,624. Eight \(s=4\) bases equal the squares of \(s=5\) bases from 16 through 128 in steps of 16. Those pairs give identical integers. Removing the ten repeats leaves **57 primes and 1,993 composites**. At least one rule applies to 55 primes and 1,885 composites. Some inputs qualify for both rows of their group.

| Group | Source | Prime comparisons | Composite comparisons | Full order on first try | Full order by last try |
|---|---:|---:|---:|---:|---:|
| Known, s = 5 | 5 | 11 | 0 | 10 | 11 |
| Known, s = 5 | 11 | 12 | 0 | 9 | 12 |
| Sweep, s = 5 | 5 | 13 | 805 | 12 | 13 |
| Sweep, s = 5 | 11 | 12 | 731 | 9 | 12 |
| Sweep, s = 4 | 5 | 24 | 789 | 18 | 24 |
| Sweep, s = 4 | 11 | 20 | 718 | 15 | 20 |

All 92 prime comparisons matched. All 3,043 composite comparisons missed after evaluating the actual power. For \(s=5\) both order verifiers also rejected the composite witnesses. At \(s=4\) the descent theorem is outside its scope and FLINT supplies the primality proof. A separate replay using Python integer powers on five independently certified \(s=6\) primes of 2,015 to 2,231 bits matched all eight applicable predictions. Across all three levels 60 distinct primes had an applicable prediction. [Sweep and verifiers](grid_phi10_binomial.py) · [Additional checks](grid_phi10_jump.py) · [Independent prime certificates](../../phi10/check_orientation.py)

For instance, at \(B=16,s=4\), source 11 gives a seed with Jacobi symbol −1 and predicts 1,048,576. The actual residue is 252338081249537927109748637672391101765. This composite demonstrates the need for the comparison.

**Trying to skip the preparation.** On the 57 primes of the first sweep I tried 11 and the expressions \(a+b(-X)^k\), for \(1\le a,|b|,k\le4,\ \gcd(a,b)=1\). Deduplication within each modulus and the necessary negative Jacobi symbol left 2,250 seeds. For a direct witness \(g^r B^i\) of order \(X\), we need \(g^{5Xr}=1\) since \(B^{5X}=1\). All 128 positive odd r through 255 failed for every seed, **zero successes in 288,000 attempts**. These attempts share inputs and are dependent. The bound below covers a different set of proposed formulas.

## The two starting values

Write \(H=2^s,\ s\ge4,\ M=H/2,\ 16\mid B,\ B>0,\ X=B^M\). Define
\[
 N=\Phi_{5H}(B)=X^4-X^3+X^2-X+1,\qquad Q=(N-1)/H.
\]
We have \(5\mid Q\) since \(X=0,1\bmod5\). Every prime divisor of N is coprime to \(5H\), so B has order \(5H\) at each. Also \(B^{5M}=-1\bmod N\). The prediction is
\[
 N\text{ prime }\Longrightarrow g^Q=B^j\bmod N,\qquad 5\mid j,\quad j\text{ odd}.
\]

At \(s=21,\ B=2^{49}d\) the source 11 rule gives the following values.

| d mod 11 | Surviving bases | g | j |
|---:|---:|---|---:|
| 3 | 2,099,447 | \(1+2X^2\) | 4,217,525 |
| 5 | 2,099,672 | \(2+X^2\) | 4,217,525 |
| 6 | 2,099,029 | \(2+X^2\) | 9,460,405 |
| 8 | 2,100,018 | \(1+2X^2\) | 9,460,405 |

Source 5 uses \(g=1+X\) when \(5\nmid B\). For B modulo 5 equal to 1, 2, 3, 4 its exponents are respectively 2,324,065, 10,188,385, 4,945,505, 7,566,945. It covers 6,717,451 shifted survivors. All 4,573,468 four-input survivors permit both rules.

### Derivation

In \(K=\mathbb Q(z)\) with z primitive of order \(5H\), put \(e=5(5^{-1}\bmod H),\ t=z^e,\ v=z^{1-e}\). These have orders H and 5 respectively and \(z=tv\). The ideal of \(\lambda=1-B/z\) has norm N and gives \(z\mapsto B\bmod N,\ X=-v^M\). For prime N the H-th power symbol of g at this ideal is the required residue. Exchange g and \(\lambda\) by [Hilbert reciprocity](../../quartets/characters/README.md#reciprocity-including-the-dyadic-place). All infinite places are complex.

The local correction at 2 is trivial for these seeds. The extension by v is unramified of degree four at 2 and the extension by t is totally ramified, so there is one place. In the local integer ring \(\mathcal O\), let \(f(x)=(g,\exp(4x))_H\) with \(g\in\mathbb Q(v)\) a unit at 2. This is an additive-to-multiplicative homomorphism killing \(H\mathcal O\). Under \(t\mapsto t^r\) with r odd and v fixed it is equivariant, so the output is raised to r. For \(x=v^a t^b\) let \(D=\operatorname{ord}(t^b)\). If \(D\ge4\), \(r=1+D/2\) negates x. Thus \(f(x)^{r+1}=1\) and \(v_2(r+1)\le2\). For \(D\le2\) inversion of t fixes x, so \(f(x)^2=1\). The monomials span \(\mathcal O\) over \(\mathbb Z_2\), hence \(f(4\mathcal O)=1\). Now \(\log(\lambda)/4\in4\mathcal O\) by \(16\mid B\).

**Source 11.** Let \(b=B\bmod11\) be outside \(0,\pm1\), and \(u=b^5=\pm1\bmod11\). Choose \(1\le r\le4\) with \((ub)^r=-2\bmod11\). The norm of \(g=2+v^r\) from \(\mathbb Q(v)\) is 11. Above its ideal are two primes with \(v\mapsto ub\) and \(t\mapsto a,a^{-1}\), with a of order H. Indeed 11 has order \(H/4\bmod H\) and inversion lies outside its subgroup by reduction modulo 8. With \(h_l=(l^{H/4}-1)/H\), pulling the second symbol back by inversion gives
\[
 \left(\frac{1-u/a}{1-ua}\right)^{h_{11}}=(-u/a)^{h_{11}}.
\]
Both \(h_{11}\) and \(h_5\) are odd by the 2-adic valuation of \(l^{H/4}-1\). The first target lifts to \((-u/t)^{h_{11}}\). Express \(v^r\) as \((-X)^k\) and, for \(k>2\), multiply the seed by \(v^{-r}\) to keep degree at most two. This preserves its Q-th power.

**Source 5.** The seed \(1-v^M\) has norm 5 from \(\mathbb Q(v)\). Now \(v\mapsto1\), and the two primes give \(t\mapsto a,a^{-1}\), choosing \(a^{H/4}=2\). Write \(u=B\bmod5=2^\ell\) with \(0\le\ell<4\). For \(u^2=1\) the same ratio gives \((-u/a)^{h_5}\). For \(u^2=-1\) the extra factor is \(((1+ua)/(1-ua))^{h_5}\). Frobenius to the power \(H/8\) negates a, and \(v_2(5^{H/8}-1)=s-1\). Thus the factor is the quadratic character of \(1-ua\). Its norm to \(\mathbb F_5\) is \(1-(ua)^{H/4}=-1\), a square. This gives \(j=e((2+\ell)H/4-1)h_5\bmod5H\).

### Verifying a supplied witness

Use the [proved ranges](../../phi10/uniform.md) with \(16\mid B\). Let D now be the product of the distinct odd primes dividing B. A candidate witness is \(w=(g a^H)^{(N-1)/X}\bmod N\) with a unit a. For any supplied w compute \(Y=w^{X/(HD)}\). Require
\[
 Y^D=B^j,\qquad
 \prod_{p\mid D,\ p\ \mathrm{prime}}
 (Y^{D/p}-B^{j(p^{-1}\bmod H)})\ne0\pmod N .
\]
Some prime power dividing N sees a nonzero product. At the underlying prime, w has the full 2-part of order X by the first equality. If an odd component p is deficient then \(Y^{D/p}\) is in the H-subgroup and equals the indicated p-th root. This equality lifts uniquely to the prime power because p divides B and is coprime to N. That contradicts the nonzero product. Thus one prime divisor is 1 modulo X and the descent proves primality. The proof of a successful certificate uses only the order checks. At a prime an odd component can require retrying a. [Verifier](grid_phi10_binomial.py) · [Shared endpoint checks](../../phi10/orientation.py)

## Working backward from the predicted residue

Suppose integer polynomials F,G with G(B) invertible give \(Y=F(B)/G(B)\) and \(Y^w=B^j\bmod N\), where \(w=2^k,\ k\ge1\) and j is the predicted odd multiple of 5. Since \(G(B)\) is a unit, \(G(z)\ne0\). In K the integer \(F(z)^w-z^jG(z)^w\) is nonzero. Otherwise K would contain a primitive \(2H\)-th root, whereas adjoining one doubles its degree. Its norm is divisible by N by reduction modulo \(\lambda\). Put \(E=\operatorname{avg}_\sigma(|F^\sigma|^2+|G^\sigma|^2)\) over the \(4M\) complex embeddings. The triangle inequality, the power inequality for \(w\ge2\) and AM–GM give
\[
 (B-1)^{4M}<N\le|\operatorname{Norm}(F^w-z^jG^w)|\le E^{2Mw}.
\]
For coefficients collected using \(z^{5M}=-1\), sum over all roots of that equation and remove the roots of \(z^M=-1\). Orthogonality gives
\[
 E_F=\frac{5\sum f_i^2-\sum_{r=0}^{M-1}
 (f_r-f_{r+M}+f_{r+2M}-f_{r+3M}+f_{r+4M})^2}{4},\qquad E=E_F+E_G .
\]
Both lists have \(B\ge694797704281480178434048\). With two polynomials of degree below \(4M\) and coefficients bounded by C, \(E\le10MC^2\). The following limits therefore exclude a match.

| Squarings reversed | Excluded representations |
|---:|---|
| 1 | Both arrays with absolute coefficients at most 257,412,261 |
| 2 | Both arrays with absolute coefficients at most 281 |
| 3 | At most 730,389 signed unit coefficients in total in distinct slots after collecting powers |

For one fixed pair of arrays and fixed j with \(w=2\), even 80-bit coefficients give \(E<2^{184}<(B_{\min}-1)^3\). Three distinct prime hits would require their product to divide the same norm. Thus at most two are possible for that formula. The [earlier sparse bound](../../phi10/reverse.md) handles other coefficient sizes.

For \(3\mid B\), an exact-order witness also gives a primitive sixth root by raising it to \(X/6\) at a prime. K lacks such a root. Apply the same norm argument to \(F^2-FG+G^2\), bounded at each embedding by \(3(|F|^2+|G|^2)/2\). This excludes arrays with coefficients up to 210,176,231 for this root on 2,800,210 shifted survivors. FLINT resultants on three reduced primes checked 12 actual residues and 12 excluded expressions.

A formal identity \(Y(z)^D=-1\) for the ordinary sign check can give only order 2 or 10 in K. Every listed B has an odd prime divisor \(p\ne5\). The only integer in the shift interval supported on 2 and 5 is 1,250,000,000, excluded modulo 11. Then \(Y(z)^{D/p}=-1\) as well, making the ordinary odd-component test fail after valid specialization.

Consider only binary multiplication, inverses and free powers of B, starting from the nonresidue g at a prime N. The 2-part of its order is \(2^A\) with \(A=Mv_2(B)\). Any \(g^r=B^j\) with j odd and divisible by 5 needs \(v_2(r)=A-s\). Even allowing a free B monomial, every nonzero r producing a B power must be divisible by \(2^{A-s}\). Its absolute value at most doubles per multiplication layer, giving at least **51,380,203** layers on the shifted list and **4,194,283** on the four-input list.

Separately, suppose a division-free polynomial circuit uses the starting value as its input, constants, additions and binary multiplications. A nonzero polynomial over the prime field vanishing at every twist \(g a^H\) needs degree at least \((N-1)/H\) by counting distinct roots. Degree at most doubles per multiplication layer, requiring roughly 332 million layers. This last bound depends on accepting all twists. A formula tailored to one start requires separate analysis.

## Offline replay

Run in this directory with the cached dependencies and assertions enabled.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phi10_binomial.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phi10_jump.py
~~~
