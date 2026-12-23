# How many tests can two base-three digits save?

Even a free read of the first two base-three digits of the [theta coefficient](grid_parallel_sqjointgoldeta.md) can eliminate **at most 2.441%** of the [full progression](grid_parallel_sqjointgoldhold.md) after the ordinary sieve through \(2^{22}\). This bounds the reduction in direct test count by a factor of **1.02502** under uniform sampling. It applies to the original coefficient G alone. The fixed first \(2^{22}\) addresses, extra filters such as parity, and the [companion series](grid_parallel_sqjointgoldtrit.md) require their own analyses.

[Reproducible calculation](grid_parallel_sqjointgoldlambda.py) · [Prime Grid check](grid_parallel_sqjointgoldsanity.md)

## A limit that includes the cost-free case

Write \(a=105852409,\ b=167772092,\ P=3^a,\ N=2^{167772089}\). Choose i uniformly in \([0,N)\), and set
\[
 m=1+4P(3\cdot 2^b+1+2i),\quad k=(m-5)/8,\quad
 G_k=-\frac1{24}\sum_{d\mid m}\chi(d)d^2,\qquad \chi=(-8/\cdot).
\]
Condition on having no prime divisor through \(B=2^{22}\). A prime gives \(G_k=(m^2-1)/24=0\bmod9\). When two distinct primes with \(\chi(p)=-1\) each divide m exactly once, a third prime with negative character must occur to odd exponent because \(\chi(m)=-1\). Each of the three local divisor sums \(1-p^2+\ldots-p^{2e}\) for odd e is divisible by three. Thus **both digits are zero even at these composites**. On the fixed prefix, divisibility tests through 1,000 alone proved this for 753,803 positions already eliminated by the sieve.

### A finite supply of negative-character primes

Put \(X=2^{6400000}\), \(c=1.5\), \(s=1+c/\log X\). Euler products give
\[
 \sum_{\chi(p)=-1}\operatorname{atanh}(p^{-s})
 =\frac12\log\frac{(1-2^{-s})\zeta(s)}{L(s,\chi)}
 >\frac12\log\frac{\log X}{2c\cdot1.2}.
\]
Indeed \(\zeta(s)>1/(s-1)\). The terms of L alternate in decreasing pairs starting with \(1+3^{-s},-(5^{-s}+7^{-s}),9^{-s}+11^{-s}\). These first three pairs sum to less than 1.2.

For \(p\le B\) the sum on the left is less than 1.26 by explicit addition of \(1/p+1/(3p(p^2-1))\) rounded upward. For \(p>X\), the Rosser–Schoenfeld inequality \(\pi(x)<1.25506x/\log x\) and partial summation bound the tail by
\[
 \frac{1.25506s}{1-B^{-2}}\int_c^\infty e^{-v}\frac{dv}{v}.
\]
The replay integrates the exponential on ten half-unit intervals and the remaining tail, bounding \(1/v\) by its value at each left endpoint. Replacing atanh by \(p^{-s}\) for \(p>B\) costs at most \(\sum_{n>B}1/(3n(n^2-1))<B^{-2}\). This gives
\[
 \sum_{B<p\le X,\ \chi(p)=-1}1/p>5.6115.
\]
Take an initial subset of these primes with reciprocal sum \(\lambda\in[5.6,5.6+1/B]\), stopping when the lower endpoint is reached. The proof uses its existence and needs no enumeration of primes up to X.

### Finite-range dependence

Let Y count divisors in this subset. Rejection implies \(Y\le1\) or at least one squared subset prime divides m. To bound the first event, use
\[
 P_r(y)=\sum_{j=0}^r(-1)^j(1-j){y\choose j}.
\]
At zero and one this equals one. For \(y\ge2\), binomial summation gives
\[
 P_r(y)=(-1)^{r-1}\left(y-\frac{y-1}{r}\right){y-2\choose r-1}.
\]
Hence \(P_{26}(Y)\le 1_{Y\le1}\le P_{25}(Y)\).

Let D be the product of primes from 5 through B, with rough density \(\delta=\prod_{5\le p\le B}(1-1/p)\) over primes. There are exactly \(\delta D\) admissible residues. For a product d of j distinct subset primes, or the square of one, the slope \(8P\) is invertible modulo Dd. Counting each admissible residue by the Chinese remainder theorem gives
\[
 \left|\Pr(\text{sieve pass and }d\mid m)/\delta-1/d\right|\le D/N.
\]
This includes \(d=1\). The total error in the upper polynomial and the square union bound before dividing by the normalized pass probability is at most \((301X^{25}+X)D/N<2^{-500}\), since \(\log_2 D<6510834\). The denominator differs from one by less than \(2^{-500}\).

Under independent divisibility with rates \(1/p\), the probability for at most one is \(\prod_p(1-1/p)(1+\sum_p1/(p-1))\), at most \(e^{-5.6}(1+\lambda/(1-1/B))\). The upper polynomial exceeds this by at most the expected difference \(25\mathbb E{Y\choose26}\le25\lambda^{26}/26!\). The square union contributes at most \(1/B\). Therefore
\[
 \Pr(9\nmid G_k\mid\text{sieve pass})\le
 \frac{e^{-5.6}(1+\lambda/(1-1/B))+25\lambda^{26}/26!+1/B+2^{-500}}
 {1-2^{-500}}<0.024408 .
\]
This is a bound on the actual finite fraction. It requires no prime-density heuristic.

## Testing a jump over the repeated ternary digits

Work modulo three. Use \(\theta(q)=\sum_{x\in\mathbb Z}q^{x^2}\), \(\psi(q)=\sum_{y\ge0}q^{y(y+1)/2}\), \(G_k=[q^k]\theta\psi^5\). Set
\[
 t=q(\psi/\theta)^8,\quad q=q(t),\quad U(t)=(\psi/\theta)(q(t)),\qquad
 W(t)=\frac{U(t)}{(1-t)\sqrt{1+t}}.
\]
All roots have constant one. Here \(16t\) is the classical elliptic lambda. Write \(\mathcal E_4\) for the normalized weight-four Eisenstein series. Jacobi's identities \(\mathcal E_4(q^2)=\theta^8(1-16t+(16t)^2)\) and \(qt'/t=(1-16t)\theta^4\), with \(\mathcal E_4=1\bmod3\), give
\[
 \theta^4=1/(1+t),\qquad qt'/t=(1-t)/(1+t).
\]
Changing variables in the formal residue for \(G_k\) therefore gives
\[
 G_k=[t^k]\frac{U(t)^{8k+5}}{(1-t)\sqrt{1+t}}.
\]
Write \(m=1+4P(2h+1)\), so \(k=Ph+(P-1)/2\). The last a ternary digits of k are all ones. With \(Sf=\sum_{n\ge0} f_{3n+1}t^n\), Frobenius gives
\[
 G_k=[t^h](S^aW)(t)\, U(t)^{8h+4}.
\]
The remaining index in the fixed prefix is \(h=3\cdot2^{167772091}+i\). The use of Frobenius here computes the first digit only.

### Why the first simplification stops

For \(\partial=t\,d/dt\), the logarithmic derivative \(\partial U/U=-t/(1-t)\) gives \(U=(1-t)V(t^3)\). Hence \(W=(1+t)(V/\sqrt{1+t})^3\). The three subsequences indexed by \(0,1,2\bmod3\) are identical in the first two cases and zero in the third. Across 8,190 coefficients the ranks over \(\mathbb F_3\) of the subsequences at steps 3, 9, 27 and 81 were respectively **1, 3, 9, 27** for W and **3, 9, 27, 81** for G. Each W rank attains the maximum allowed by the initial collapse.

There is a degree-three equation at the next step. Let \(E_j=\prod_{n\ge1}(1-q^{jn})\), \(Z(q)=\sum_{n>0}\sigma_1(n)q^n\) and \(v=1/(1+t)\). The theta products give \(U=E_1 E_4^2/E_2^3\), \(1-t=E_1^{16}E_4^8/E_2^{24}\) and \(V=U\theta^2/E_1^2\), where the subscript on E here denotes an Euler product. Then
\[
 A=\frac{1-t}{1+t}\frac{\partial V}{V}=(1-v)^2-Z(q(t)),\qquad
 A^3-A=v^4-v^2=\frac{t(1-t)}{(1+t)^4}.
\]
Indeed \(qZ'=Z-Z^3\) by the divisors of \(3n\) and cancellation for \(n=2\bmod3\). Jacobi's four-square identity \(\theta^4=1+8(Z(q)-4Z(q^4))\) gives \(qZ'(q)-(q^4)Z'(q^4)=t(1-t)/(1+t)^3\) by differentiation modulo three. The products give the same difference for \(\Delta(q)=qE_1^{24}=t(1-t)^4\theta^{24}\) and \(\Delta(q^4)=t^4(1-t)\theta^{24}\). Thus \(qZ'=\Delta\), since a series fixed by substitution of the fourth power is constant. Substituting \(\Delta=v-v^3+v^4-v^6\) proves the equation for A. A rational \(A\) would give only pole orders divisible by three in \(A^3-A\), whereas the displayed pole has order four.

### No repeated state for the entire jump series

The series \(S^jW\) for \(j\ge0\) are linearly independent over \(\mathbb F_3\). For any finite selection of depths, isolate one a. Apply the same linear functional \([t^h]U^{8h+4}\cdot\) to every series, obtaining the G values at \(m_j=1+4\cdot3^j(2h+1)\). Require \(m_a=5\ell\), where \(\ell\) is prime. For each other j choose two new primes r with \(\chi(r)=-1\) avoiding \(2,3,5\) and \(3^{|j-a|}-1\). Require \(m_j=r\bmod r^2\) for each chosen r. These are separate linear conditions on h. They force \(m_a\ne0\bmod r\). Together with \(5\mid m_a\) they give a progression for \(m_a/5\) coprime to its step, so Dirichlet's theorem supplies \(\ell>5\). Now \(\ell=1\bmod8\), giving \(G=(1+\ell^2)=2\bmod3\) at depth a. The other G values vanish by the two exact factors. This isolates each series in any proposed dependence.

At a fixed depth d the original G subsequences \(G_{3^dn+r}\), \(0\le r<3^d\), are also independent. To isolate r put \(e=\min(d,\nu_3(8r+5))\). Require \(8\cdot3^dn+8r+5=3^e5\ell\). For every other residue force two exact factors as above avoiding primes dividing its difference from r. After dividing out \(3^e\) and arranging divisibility by 5, the prime progression again has coprime intercept and step. Here \(\ell=1\) or \(3\bmod8\) and the local factor at 3 equals one modulo three. The isolated value remains two. These arguments exclude a finite cycle or a fixed linear recurrence for the complete jump series. They allow large witness indices and give no time bound for a fixed short window.

## Replay

The jump, direct theta multiplication and divisor sum agreed on all 44 complete-progression inputs at \(a=2,3,4,5\). The first digit rejected 23 composites and kept all 15 primes along with six composites. At \(a=5\) the explicit reversion and extraction took about 127 ms for 30 inputs. Direct FLINT primality took 0.002 ms in the same run. The projection still requires building the relevant series. The rejection bound above holds even if this setup cost is removed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldlambda.py
~~~
