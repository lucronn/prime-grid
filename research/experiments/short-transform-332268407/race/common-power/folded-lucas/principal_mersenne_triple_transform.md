# Exact transform support for all three-position Mersenne probes

For the [adjacent triple parities](principal_mersenne_triples.md), every nonzero projection uses **more than 49.998%** of the binary field in the transform below at prize size. This includes projections chosen after seeing the exponent. Subtracting the prime prediction reduces the calculation to an exact correction on a different set. On the 7,427,607 screened inputs that set occupies **less than \(1.16\cdot10^{-8}\)** of the nonzero elements. Finding those elements requires information about their multiplicative orders.

For short lags, even the correction can have exponentially many contributing orbits. A small case shows how they cancel. At \(p=23\), the subgroup of order 178,481 contributes 1,938 of its 3,880 inverse orbit pairs at offset 2, giving parity zero. When the subgroup is supplied, one small floor sum recovers that parity. The counts here describe explicit summation in this transform. A cost bound for arbitrary methods of taking the final parity remains open.

[Replay](principal_mersenne_triple_transform.py) · [Small-field arithmetic](principal_mersenne_run_spectrum.py) · [Separate support bound as a function of the multiplier](principal_mersenne_run_spectrum.md)

## Transform and prime correction

Let p be an odd prime at least 5, \(M=2^p-1\), \(m=(p-1)/2\), and \(K=\mathbf F_{2^p}\). Use \(2\le j\le m+1\), the nonredundant adjacent offsets. Take a binary projection \(b=(b_2,\ldots,b_{m+1})\), set \(c=\sum b_j\bmod2\), and let \(T_b(u)=\sum b_j T_{1,j}(u)\) for a unit u modulo M. The predicted bit at a prime is \(c\lambda_M(u)\), where \(\lambda_d(u)\) is the negative Jacobi bit.

For a p-bit word y, define \(f_j(y)=\sum_\ell y_\ell y_{\ell-1}y_{\ell-j}\) in the binary field, using cyclic subscripts and position 0 for the least significant bit. Its transform at \(z\in K^*\) is \(\widehat f_j(z)=\sum_{y=0}^{M-1} f_j(y) z^y\). For \(z\ne1\) put \(W=z/(1+z)\). Factoring the sum over all p bits gives
\[
 \widehat f_j(z)=1+\operatorname{Tr}\big(W^{1+2^{j-1}+2^j}\big).
\]
Indeed \(\prod_{r=0}^{p-1}(1+z^{2^r})=(1+z)^M=1\). Fixing a bit r to one multiplies the product by \(W^{2^r}\). Summing the rotations takes the absolute trace, and the omitted all-ones word contributed one. Inversion of z sends W to \(W+1\), hence
\[
 D_j(W)=\widehat f_j(z)+\widehat f_j(z^{-1})
 =1+\operatorname{Tr}\big(W+W^3+W^{1+2^{j-1}}+W^{1+2^j}\big).
\]
Write \(D_b=\sum b_jD_j\). The formulas on the right extend to \(W=0,1\), with \(D_b(0)=D_b(1)=c\).

The square sum \(G(z)=\sum_{x=1}^{(M-1)/2}z^{x^2}\) lies in the binary field. Its square is \(G(z^2)=G(z)\) since multiplication by \(2^{(p+1)/2}\) permutes the opposite pairs of x and its square is two modulo M. More precisely, for \(d=\operatorname{ord}(z)\),
\[
 G(z)+G(z^u)=\lambda_d(u).
 \tag{1}
\]
To see this, reduce the opposite pairs modulo d. Each nonzero pair occurs \(M/d\) times, an odd number, and zero terms cancel. By the [CRT root count](principal_mersenne_runs.md#crt-calculation), only one nonzero prime-power component can contribute at a time. For \(q^e\parallel d\) the surviving terms have the form
\[
 \lambda_q(u)\sum_{\substack{0\le i<e\\ i\ \mathrm{even}}}
 \sum_{\substack{1\le k\le q^{e-i}\\q\nmid k}} z^{(d/q^{e-i})k}.
\]
The inner sum over units is the full geometric sum minus the sum on multiples of q. It equals one exactly at \(e-i=1\), proving (1).

Let \(\Gamma\) act on \(K^*\setminus\{1\}\) by squaring and inversion. Each orbit contains \(2p\) elements. An orbit under squaring has length p, and inversion cannot be a power of that odd-order permutation on this orbit. The invariant \(D_b(W)\) is constant on the combined orbit. Fourier inversion uses normalization \(1/M=1\) in characteristic two. Summing over the half range of x repeats the cyclic statistic p times per original orbit, preserving its parity. Thus pairing inverse frequencies in (1) and collapsing the odd number of Frobenius copies gives
\[
 T_b(u)=\bigoplus_{z\in(K^*\setminus\{1\})/\Gamma}
       D_b\!\left(\frac z{1+z}\right)\lambda_{\operatorname{ord}(z)}(u).
 \tag{2}
\]
The support calculation below gives \(\bigoplus_{z/\Gamma}D_b=c\). Consequently the exact discrepancy is
\[
 \boxed{T_b(u)+c\lambda_M(u)=
   \bigoplus_{z\in(K^*\setminus\{1\})/\Gamma}
   D_b\!\left(\frac z{1+z}\right)\lambda_{M/\operatorname{ord}(z)}(u).}
 \tag{3}
\]
Only elements of proper order matter. For \(u=-1\) the multiplier bit in (3) is one exactly at orders congruent to 1 modulo 8, since all divisors of M are 1 or 7 modulo 8.

## Weight of every projection

Use \(\operatorname{Tr}(W^{1+2^h})=\operatorname{Tr}(W^{1+2^{p-h}})\) to write
\[
 D_b(W)=c+\operatorname{Tr}\left(cW+\sum_{h=1}^m a_h W^{1+2^h}\right).
\]
Each offset adds the three lags \(1,j-1,j\), folded into \(1,\ldots,m\), with duplicates cancelling. In particular \(\sum a_h=c\). Offset \(m+1\) gives lag 1 alone. Offsets \(j=2,\ldots,m\) then introduce lag j using only earlier lags otherwise. The map from b to a is invertible.

Let \(r\) be the binary rank of the polar form \(D_b(x+y)+D_b(x)+D_b(y)+c\). Its linear map in the nondegenerate trace pairing has symbol
\[
 A(X)=\sum_{h=1}^m a_h(X^h+X^{p-h}),\qquad
 r=p-\deg\gcd(A(X),X^p-1).
 \tag{4}
\]
Here X acts as Frobenius. Its minimal polynomial is \(X^p-1\), since any lower degree annihilator would give a nonzero polynomial in W of degree less than \(2^p\) vanishing throughout K. The roots are distinct and each occurs once. For one offset the symbol modulo \(X^p-1\) is
\[
 X^{-j}(1+X)(1+X^{j-1})(1+X^j),
\]
so \(r=p-1\).

The weight of \(D_b\) on K is either balanced or \(2^{p-1}\pm2^{p-1-r/2}\). Indeed, squaring \(\sum_W(-1)^{D_b(W)}\) and grouping pairs by their difference gives \(2^p\) times the sum of the signs of \(D_b(x)+c\) on the radical. This last bit is linear there. Frobenius orbits show that the weight is \(2c\bmod p\), since the only fixed points are 0 and 1. Balanced weight would give \(1\bmod p\). This fixes even the sign. Removing the two endpoints, the number of supported nontrivial frequencies is
\[
 \boxed{S_b=2^{p-1}+\epsilon 2^{p-1-r/2}-2c,\qquad
 \epsilon\in\{-1,1\},\quad
 \epsilon\equiv(2c-1)2^{r/2}\pmod p.} \tag{5}
\]
In particular each individual offset has \(S_b=2^{p-1}+(2/p)2^{(p-1)/2}-2\) by Euler's criterion. The number of supported combined orbits is \(S_b/(2p)\). It has parity c, since \(p-1-r/2\ge2\). This proves the step used in (3).

### Minimum and multiplicities, including small orders of two

Put \(f=\operatorname{ord}_p(2)\), \(l=\operatorname{lcm}(2,f)\), \(J=(p-1)/l\). The nonidentity p-th roots in an algebraic closure of the binary field form J sets of size l under squaring and inversion. These are roots for the symbol (4), distinct from the frequency variable z in (2). Within one set the value of A on one root determines all the others and lies in \(\mathbf F_{2^{l/2}}\). Indeed inversion is a half-turn under squaring if f is even, and pairs two distinct squaring orbits if f is odd. The evaluation map realizes every choice of J values in this field because it is injective by (4) and the dimensions agree since \(Jl/2=m\).

A nonzero choice on t sets gives \(r=tl\). Moreover c is the sum of the absolute traces of the chosen values. Inverse Fourier expansion on the p-th roots gives this by summing the coefficients \(a_1,\ldots,a_m\) and pairing roots \(\omega,\omega^{-1}\). Each pair contributes \(A(\omega)\) since \(\sum_{h=1}^m(\omega^h+\omega^{-h})=1\). A nonzero field choice has \(2^{l/2-1}-1\) possibilities of trace zero and \(2^{l/2-1}\) of trace one. Thus the number of masks at rank \(tl\) and constant c is
\[
 \binom Jt\frac{(2^{l/2}-1)^t+(-1)^{t+c}}2 .
\]
Both constants occur at rank l because \(l\ge4\). If f is even use \(c=1\) at that rank to get the minus sign in (5). If f is odd then \(2^{r/2}=1\bmod p\) for all possible ranks, and \(c=0\) gives the minus sign. Increasing rank shrinks the absolute bias. It follows that the **exact minimum over nonzero projections** is
\[
 2^{p-1}-2^{p-1-l/2}-2[f\text{ even}].
\]
For example \(p=31\) has \(f=5,\ l=10\). The minimum is 1,040,187,392, compared with 1,073,774,590 for any single offset. For \(p\ge335544235\), \(2^f\ge p+1>2^{28}\), so \(l\ge30\). This gives the 49.998% bound even for the best mask.

## Size of the correction

Every z of proper order belongs to a subgroup of order \(M/q\) for some prime \(q\mid M\). Thus the fraction of possible exceptional elements among \(K^*\) is at most \(\sum_{q\mid M}1/q\), counting distinct primes. For the [screened interval](principal_mersenne_triples.md#a-shift-and-add-multiplier-and-the-sieve), each such q is \(2pk+1\) with \(k\ge13\), and the condition \(q=\pm1\bmod8\) permits two k residues per block of four. Write \(B=\lceil\omega(M)/2\rceil\). Bounding successive pairs by the smallest index in each possible block gives
\[
 \sum_{q\mid M}\frac1q
 <\frac1{4p}\sum_{t=3}^{B+2}\frac1t
 \le\frac{\log((B+2)/2)}{4p}
 <1.16\cdot10^{-8}.
\]
Here \(\omega(M)<p/\log_2(2p+1)<500000000/29\), so the natural logarithm is below \(31/2\). This upper bound counts all possible exceptions together, including ones where the two bits in (3) give zero.

### A lower bound for direct summation at short lags

Let \(H=\max\{h:a_h=1\}\) for a nonzero projection. Suppose a prime \(q\mid M\) has \(\lambda_q(u)=1\) and \(q\le2^{p/2-H-3}\). In the screened interval (3) then has **more than \(M/(6pq)\) contributing orbits** of order exactly \(d=M/q\). For at least three prime factors counted with multiplicity the smallest q is at most \(2^{p/3}\), which suffices whenever \(H\le p/6-3\). A uniform unit activates that q with probability \(1/2\).

To prove the bound put \(Q=2^p\) and let \(P(W)=c+cW+\sum a_h W^{1+2^h}\), so that \(D_b(W)=\operatorname{Tr}(P(W))\). The power map \(t\mapsto t^q\) covers the subgroup \(\mu_d\) with multiplicity q. The Artin–Schreier curve
\[
 Y^2+Y=P\left(\frac{t^q}{1+t^q}\right)
\]
has q simple locations of poles, each of odd order \(2^H+1\). Thus it is geometrically irreducible. Each pole is totally ramified, with different exponent \(2^H+2\), and all other places are unramified. Indeed for pole order a and base parameter v, \(v^{(a+1)/2}Y\) is a local uniformizer and translation \(Y\mapsto Y+1\) changes it by an element of valuation \(a+1\). Riemann–Hurwitz gives \(2g=q(2^H+2)-2\). Each pole contributes a single rational point. Away from poles the fiber contains one plus the trace sign many points. At 0 and infinity this sign is \((-1)^c\). Hasse–Weil on the smooth projective curve therefore gives
\[
 \left|\sum_{z\in\mu_d\setminus\{1\}}(-1)^{D_b(z/(1+z))}\right|
 \le\frac{2g\sqrt Q+2}{q}\le(2^H+2)\sqrt Q\le Q/(4q).
\]
At least \((d-1-Q/(4q))/2\) elements contribute. Removing those of order strictly smaller than d loses at most \(1.16\cdot10^{-8}d\) by the same subgroup bound, leaving more than \(d/3\) elements. Divide by \(2p\) for the orbit count.

When q is supplied the XOR of \(D_b\) on **all** nonidentity orbits in \(\mu_{M/q}\) is simply \(\sum b_j(1+F_j(q))\). Indeed summing the unpaired transform on this subgroup keeps precisely the word indices divisible by \(M/q\). Their fractions are \(k/q\), and each rotation permutes them. Removing the frequency 1 subtracts one per selected offset. This is an example of why the support bounds are specific to enumerating terms.

## Controls

The replay checks every mask for \(p=5,7,11,13,17,23,31\) by direct binary matrix rank. Through 17 it also checks the weights by enumerating words in the self-dual normal basis form, where \(\operatorname{Tr}(W^{1+2^h})\) is the binary dot product with a cyclic shift by h. Such a basis exists for odd-degree extensions of the binary field.

At \(p=11\) the replay computes the literal field transforms on all 93 combined orbits and checks (3) against direct square counts for all 1,936 units. At \(p=23\) it enumerates the 3,880 combined orbits of order 178,481 in the binary field. Offsets 12 and 2 have highest lags 1 and 2 and give 1,904 and 1,938 contributing orbits respectively. Both parities match the separate quarter sums at 47.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_triple_transform.py
~~~
