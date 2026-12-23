# Uniform prime counts for random products of large primes

Set \(N=332192810,\ X=2^N\), and define
\[
 \theta(Y;m,a)=\sum_{\substack{r\le Y,\ r\ {\rm prime}\\ r\equiv a\bmod m}}\log r .
\]
Logs are natural unless a base is specified. Let q be a product of
55,296 distinct primes chosen uniformly without replacement in
\([2^{2047},2^{2048})\). For this distribution define
\[
 E(q)=\frac1X\max_{(a,120q)=1}\sup_{0\le Y\le3X}
 \left|\varphi(120q)\theta(Y;120q,a)-32\theta(Y;120,a)\right|.
\]
Then
\[
                         \boxed{\mathbb E_q E(q)<2^{-1790}} .
\]
In particular, the proportion of products with \(E(q)>2^{-k}\)
is below \(2^{k-1790}\) for \(0\le k<1790\). For any other q in
the sample, both endpoints of an interval may depend on q, as may
the reduced residue. Subtraction incurs an error at most
\(2^{1-k} X/\varphi(120q)\) relative to the interval count in its
class modulo 120 divided by \(\varphi(q)\). This is an **absolute**
error in the log-weighted prime count. The separate prime estimates
modulo 120 control the main term.

The argument uses the following three properties of the sampling law.

* Each q is squarefree, coprime to 120, and \(q\le X^{0.35}\).
* Each divisor \(d>1\) of q satisfies \(d\ge2^{2047}\).
* For each integer \(d>1\), \(\Pr(d\mid q)\le d^{-0.98}\).

The first size bound follows from
\(0.34N<113190912\le\log_2 q<113246208<0.35N\).
For the last property, if the prime pool has size B and d is the
product of j distinct pool primes, the probability is at most
\((55296/B)^j\). Thus \(B\ge55296\cdot 2^{0.98\cdot2048}\)
suffices. The probability is zero for other d. This condition allows
the distribution calculation to be checked separately from the prime
estimate below.

To bound B, put \(T=2^{2047}\). Both endpoints T and \(2T\) are
composite, and each prime between them is coprime to 120. Sum the
explicit estimate \(|\theta(y;120,a)-y/32|<y/(840\log y)\) over
the 32 reduced classes at both endpoints. Since
\(\log T>1400\) and \(\log(2T)<1500\), this gives
\[
 B\log(2T)\ge
 \sum_{(a,120)=1\bmod 120}
       \bigl(\theta(2T;120,a)-\theta(T;120,a)\bigr)
 >T\left(1-\frac{96}{840\log T}\right)>0.99T .
\]
Consequently \(B>0.99T/1500>2^{2036}>55296\cdot 2^{0.98\cdot2048}\).
Both endpoints exceed the required threshold \(8\cdot10^9\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

## A maximal estimate on one scale

Let \(\ell=2+\log(4X)\), \(U=X^{1/12}\). For a character
\(\eta\bmod120\) and an integer \(1<D\le X^{0.35}\), write
\(\sum^*_{d,\chi}\) for the sum over \(D\le d<2D,\ (d,120)=1\)
and primitive multiplicative characters \(\chi\bmod d\).
The following bound allows a separate endpoint for each character:
\[
 \begin{aligned}
 \sum^*_{d,\chi}\sup_{0\le Y\le3X}
 \left|\sum_{\substack{r\le Y\\r\ {\rm prime}}}
            \eta(r)\chi(r)\log r\right|
 &\le 4096\ell^6\left(
 D^3X^{1/6}+X+D X^{23/24}+D^2\sqrt X\right).
 \tag{1}
 \end{aligned}
\]
The fixed-modulus character \(\eta\) may be principal or imprimitive.

### Mean square for linear sums

For a complex sequence \(a_j\) supported on integers in
\([H,2H)\), \(H\ge1\), one has
\[
 \sum^*_{d,\chi}\left|\sum_j a_j\chi(j)\right|^2
 \le32(H+D^2)\sum_j|a_j|^2 .                                      \tag{2}
\]
Write \(e(t)=\exp(2\pi i t)\), \(S(t)=\sum_j a_j e(jt)\).
For primitive \(\chi\),
\[
 \sum_{b\bmod d}\overline{\chi(b)}e(jb/d)
       =\chi(j)\tau(\bar\chi),\quad |\tau(\bar\chi)|^2=d.
\]
For unit j the formula follows by substitution. For nonunit j,
primitivity gives a unit t congruent to 1 modulo \(d/(d,j)\) with
\(\chi(t)\ne1\), since otherwise the character would descend to that
proper divisor. Multiplying b by t shows that the sum vanishes.
Finite Fourier Parseval summed over j now gives the squared norm d
of the Gauss sum.

For each d use the Gauss formula, enlarge the resulting sum of
squares to all characters on the units, and apply orthogonality.
The result is at most
\(\varphi(d)d^{-1}\sum_{(b,d)=1\bmod d}|S(b/d)|^2\),
where b runs through reduced residues. All the reduced fractions
occurring across d are separated on the unit circle by at least
\(\delta=1/(4D^2)\). Center disjoint arcs of length \(\delta\) at
these fractions. Each central value of \(|S|^2\) is bounded by its
average on that arc plus the integral of its absolute derivative
there. Summing and using Parseval gives
\[
 \delta^{-1}\|S\|_2^2+2\|S\|_2\|S'\|_2
 \le (4D^2+8\pi H)\sum_j|a_j|^2 ,
\]
which proves (2). The norms are on the unit circle with mass one.

### Short sums in Vaughan's identity

Let \(\Lambda\) be the von Mangoldt function, \(\mu\) the Möbius
function, \(\mathbf1\) the constant arithmetic function one, and
\(*\) Dirichlet convolution. Subscripts restrict support.
The identity \(\log=\mathbf1*\Lambda\) and Möbius inversion give
\[
 \Lambda=\Lambda_{\le U}+\mu_{\le U}*\log
    -\mu_{\le U}*\mathbf1*\Lambda_{\le U}
    +(\mu_{>U}*\mathbf1)*\Lambda_{>U}.                              \tag{3}
\]
Indeed the second and third terms combine to
\(\mu_{\le U}*\mathbf1*\Lambda_{>U}\).

For each \(\eta\chi\) the sum over a complete period \(120d\)
vanishes by the Chinese remainder theorem and nonprincipality of
\(\chi\). Every initial partial sum has magnitude at most
\(120d\le240D\). With a logarithmic weight, partial summation bounds
it by \(480D\ell\) up to \(3X\). Hence the first three terms of
(3) in the twisted partial sum are bounded respectively by
\(U\ell,\ 480DU\ell,\ 240DU^2\ell\). These bounds are uniform in Y.
Their total over the fewer than \(2D^2\) characters is at most
\(1442D^3\ell X^{1/6}\).

Replacing the full \(\Lambda\)-sum by the prime sum costs at most
\(\sqrt{3X}\log_2(3X)\log(3X)\le4\ell^2\sqrt X\)
per character by summing the prime powers of exponent at least two.
The correction over the scale costs at most \(8D^2\ell^2\sqrt X\).

### The long bilinear sum with movable endpoints

In the last term of (3), put \(A=\mu_{>U}*\mathbf1\) and
\(B=\Lambda_{>U}\). Split the two variables into dyadic boxes
\(H\le j<2H,\ K\le k<2K\), with \(H,K\) powers of two.
Only \(H,K>U/2\) and \(HK\le3X\) matter. There are at most
\(4\ell^2\) boxes. In a box the coefficient energies satisfy
\[
 \sum|A(j)|^2\le2H\ell^3,\qquad \sum|B(k)|^2\le2K\ell^2.
\]
For the first, \(|A(j)|\le\tau(j)\), the divisor count, and
\(\tau(j)^2\le\tau_4(j)\), the number of ordered factorizations
into four positive factors. This follows prime by prime from
\((e+1)^2\le\binom{e+3}{3}\). Sum over the first three factors
using the harmonic sum bound \(1+\log(2H)\le\ell\) when \(2H\le4X\).
If \(2H>4X\), truncate the support at \(3X\) before applying that
bound. The same truncation applies to the second energy. Multiplication
by \(\eta\) cannot increase either energy.

To separate the cutoff \(jk\le Y\) with a common set of twists for
all Y, put
\[
 R=\lceil32X\rceil,\quad J(v)=\lfloor R\log v\rfloor,\qquad
 P=\lceil2R\log(12X)\rceil .
\]
All box products are below \(12X\). For successive positive integers
\(v,v+1\le12X\),
\(R\log((v+1)/v)\ge R/(v+1)>2\). Since rounding two logarithms loses
less than two, for \(Y\ge1\) we have exactly
\[
     jk\le Y\quad\Longleftrightarrow\quad
     J(j)+J(k)\le J(\lfloor Y\rfloor).
\]
Both sides of the latter comparison lie in \([0,P)\), so use
Fourier expansion of the initial-interval indicator modulo P.
For \(Y<1\) all coefficients can be taken as zero.
The normalized coefficient at frequency zero has magnitude at most
one. At \(1\le h<P\) the geometric sum gives the uniform majorant
\(1/(2\min(h,P-h))\).
The sum of these majorants is at most \(2+\log P\le2\ell\),
using \(P\le66X\log(12X)\).

Each twist factors as \(e(hJ(j)/P)e(hJ(k)/P)\), independent of Y.
For each character first take absolute values with the common
majorants, then take the supremum over Y. Cauchy–Schwarz in
\((d,\chi)\) and (2) for the two twisted coefficient sequences
bound the whole box by
\[
 \begin{aligned}
 128\ell^{7/2}\sqrt{HK(H+D^2)(K+D^2)}
 &\le128\ell^{7/2}
   (3X+9D X^{23/24}+2D^2\sqrt X).
 \end{aligned}
\]
For the last step use
\(HK(1+D/\sqrt H)(1+D/\sqrt K)\) and \(H,K>U/2\).
Summing over boxes introduces at most \(4\ell^2\).
Since \(4608\ell^{11/2}\le4096\ell^6\) and the prime-power
and short-sum bounds fit the other coefficients, this proves (1).
The Fourier sum in this proof is an estimate only for the distribution
of the sample.

## Averaging the conductors

Use character orthogonality modulo \(120q\). Every character modulo q
has a unique primitive conductor \(d\mid q\). Here this follows directly
by selecting precisely the primes where its local character is
nonprincipal. For each d every primitive character modulo d lifts
exactly once. Replacing all the lifted characters in the prime sums by
their primitive characters can change a summand only at primes dividing
q, for total error at most \(\varphi(120q)\log q\) before dividing by X.
The conductor-one contribution after replacement is
\(32\theta(Y;120,a)\). Taking absolute values gives
\[
 XE(q)\le \varphi(120q)\log q+
 \sum_{\eta\bmod120}\sum_{\substack{d\mid q\\d>1}}
 \sum_{\chi\bmod d}^{*}\sup_{0\le Y\le3X}
 \left|\sum_{\substack{r\le Y\\r\ {\rm prime}}}
                \eta(r)\chi(r)\log r\right|.
\]
This holds for the maximum over all reduced residues because the
factors depending on a in the character expansion have modulus one.

For each dyadic scale \(D\le d<2D\), apply the inclusion probability
bound and (1). The expected contribution divided by X per character
\(\eta\) and scale is at most
\[
 4096\ell^6
 \left(D^{2.02}X^{-5/6}+D^{-0.98}+
        D^{0.02}X^{-1/24}+D^{1.02}X^{-1/2}\right).
\]
Here \(2^{2047}\le D\le X^{0.35}\). Each of the four terms in
parentheses is below \(2^{-2006}\).
Indeed \(0.98\cdot2047=2006.06\), and the three remaining base-two
log bounds, divided by N, are
\(2.02\cdot0.35-5/6,\ 0.02\cdot0.35-1/24,\ 1.02\cdot0.35-1/2\),
all below \(-0.03\). There are 32 characters \(\eta\), fewer than
\(2^{27}\) scales, and \(\ell<2^{28}\). The sum is therefore below
\(2^{5+27+12+168+2-2006}=2^{-1792}\).
The correction \(32X^{-0.65}\log X\) is below \(2^{-1793}\),
which completes the asserted bound.
