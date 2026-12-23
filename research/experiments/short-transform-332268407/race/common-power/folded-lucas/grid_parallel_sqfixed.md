# Two ways to take a third power on the sphere

The [fixed candidate](grid_parallel_sqfamily.md) at \(e=209592651\) is coprime to every earlier odd-index label through 4,095. Its prime divisors must split a cubic and satisfy one of two quadratic forms. The seed polynomial is irreducible even at this composite exponent. Its primality remains open.

A different seed gives **44,739,243 candidates** with an exact single-base proof. For the first,
\[
 R=2^{110730951},\qquad N=1+12R-3R^2+2R^3 ,
\]
the decimal length is **100,000,014**. It passed all 283,146 trial primes through four million. A supplied witness needs 91,190,196 modular squarings for verification. Producing it by ordinary powering brings the combined cost back to roughly 332 million squarings. [Single-thread replay](grid_parallel_sqfixed.py)

## What happens at the original seed?

Put \(w=1+\sqrt{-2}\), \(w^e=a+b\sqrt{-2}\), \(N_e=a^2+4b^2\), and \(U=3+2\sqrt2\). We have
\[
        4N_e=6\cdot 3^e-w^{2e}-\bar w^{2e}.
\]
More generally start with \(w=X+Y\sqrt{-2}\), replacing 3 by \(X^2+2Y^2\). For every odd e the homogeneous polynomial \(N_e(X,Y)\) is irreducible over the rationals. Indeed over \(K=\mathbb Q(i,\sqrt2)\) its two factors up to constants are
\[
                    w^e-U^{\pm1}\bar w^e.
\]
The coordinates \(w,\bar w\) are independent linear forms. If \(U\) were a p-th power in K at an odd prime p, taking norms to \(\mathbb Q(\sqrt2)\) would make \((1+\sqrt2)^4\) a p-th power there. This is impossible since the units are \(\pm(1+\sqrt2)^j\). One can see the generator by noting that a positive unit strictly between 1 and \(1+\sqrt2\) has conjugate of absolute value below one and its \(\sqrt2\) coefficient has absolute value strictly below one, using the norm \(+1\) or \(-1\). For a monic factor of degree d of \(Z^e-U\), the product of its roots raised to e equals \(U^d\). Bézout then forces \(e\mid d\), since otherwise U is an odd prime power. Thus both factors are irreducible over K. Conjugating i while fixing \(\sqrt2\) interchanges them up to constants, proving irreducibility over the rationals. This excludes a uniform polynomial split in the two seed coordinates. A specialization can still have arithmetic divisors.

For the original \(e=3\ell,\ \ell=69864217\) the replay also checked
\[
 N_e=29\bmod\ell,\qquad N_e=2\bmod9,\qquad
 \gcd(N_e,N_j)=1\quad(j=1,3,\ldots,4095).
\]
The first congruence follows directly from Frobenius at \(\ell\) applied to \(w^3\). The last check uses modular powering separately at the 2,048 smaller labels.

### A cubic condition on every prime divisor

Let q be a prime dividing this \(N_e\), so \(q>3\). Since \(\gcd(a,b)=1\), we have \(q=1\bmod4\). Indeed a common prime divisor would divide \(3^e\), and \(w^e\) is a unit at one prime above three. Also \(2\cdot 3^e=a^2\bmod q\), so 6 is a square modulo q. Over a field containing the roots put \(H=w/\bar w\). The displayed identity gives \(H^e=U^{\pm1}\). The sum \(z=H^\ell+H^{-\ell}\) belongs to the prime field since conjugation inverts H. Therefore
\[
 z^3-3z-6=0,\qquad
 g=(z^2-z-2)/2,\qquad g^3+3g-2=0\bmod q .
\]
The second cubic has square discriminant \(-216\bmod q\), so one root gives all three. This and splitting in \(\mathbb Q(i)\) define a set of primes of density \(1/12\) by Chebotarev. The cubic is irreducible by the rational root test, has Galois group \(S_3\), and its only quadratic subfield in the splitting field is \(\mathbb Q(\sqrt{-6})\).

Equivalently, the two allowed forms are
\[
              q=x^2+216y^2
              \quad\text{or}\quad
              q=2x^2+27y^2,\quad x,y\ \text{odd in the second form}.
\]
For this equivalence, the cubic field discriminant is \(-216\). Translating by \(-1\) gives an Eisenstein polynomial at three. An index divisible by two would then give field discriminant \(-54\), impossible modulo four. The conductor-discriminant formula for the two-dimensional representation induced from the cyclic cubic over \(\mathbb Q(\sqrt{-6})\) gives conductor norm \(216/24=9\), hence ideal (3). Rational integers coprime to three are congruent to a sign modulo three, so this cubic lies in the ring class field of conductor three. The reduced primitive forms of discriminant \(-216\) are
\[
 [1,0,54],\ [2,0,27],\ [5,\pm2,11],\ [7,\pm6,9].
\]
The order-six group has a unique subgroup of order two, given by the first two classes. For a split prime these are exactly the classes trivial in the cyclic cubic quotient. Imposing \(q=1\bmod4\) makes the second coordinate of the principal form even or both coordinates of the other form odd. The first branch then has \(q=1\bmod24\) and the second \(q=5\bmod24\). In particular a prime hit uses the second branch. The replay checks all primes through 10,000 directly. It finds 41 and 50 in the two branches. Only 31 of those occur as factors at odd multiples of three through 512.

### A length check on the order

If \(p=N_e\) is prime, the order d of H must exceed **13,618,014,599,494,418**. If \(d\le0.31e^2\), write \(d=ke+r\) with \(|r|\le e/2\). For \(k=0\), p divides the nonzero \(\sqrt{-2}\) coefficient of \(w^d\), smaller than \(3^{d/2}\). It is nonzero since the two primes over three have different valuations. For \(k>0\), p divides the integer
\[
       3^{|r|}(U^k+U^{-k})-(w^{2|r|}+\bar w^{2|r|}).
\]
This is positive since \(U^k+U^{-k}>2\). Its upper bound \(4\cdot3^{e/2}U^{0.31e+1/2}\) is below \(3^e<p\) by interval arithmetic. This proves the order condition, which falls far short of the size of the label.

## Move the large power into the seed

Keep the third power but let \(V=2^{(m-1)/2}h\), with m odd, h positive odd and \(3\nmid h\). Define
\[
 \begin{split}
 R&=2V^2=2^m h^2,\qquad
 (1+V\sqrt{-2})^3=1-3R+V(3-R)\sqrt{-2},\\
 N&=(1-3R)^2+2R(3-R)^2=1+12R-3R^2+2R^3.
 \end{split}
\]
The fixed-point identity still holds. The earlier single-fixed-point count used a pure power of three and needs its own justification for any new seed. Here primality follows instead from the order criterion below.

At \(m=110730951,\ 1\le h<2^{27},\ \gcd(h,6)=1\), the 44,739,243 labels are distinct by monotonicity. Since \(R^3<N<2R^3\), they have 100,000,014 to 100,000,063 digits. For \(h=1\), the previous seven odd m starting at 110,730,937 gave divisors 5,021, 28,813, 17, 32,569, 329,009, 13 and 17. The new m survived both direct cubic substitution at each prime through four million and a gcd with the primorial using the unreduced two squares.

### Excluding a proper factor in the order class

Suppose \(h\le2^b\). Choose
\[
 s=\left\lceil\frac{14m+28b+21}{17}\right\rceil,\quad
 c=m-s,\quad d=2^s,\quad C=2^c h^2 .
\]
Assume \(c>16b,\ s\le6c+2\). These bounds hold for both choices \(b=0,27\) above. Then
\[
 R=dC,\qquad d\ge128 C^{14/3},\quad d\mid4C^6,\quad C>h^{18}.
\]
I claim that no proper divisor greater than one of N is 1 modulo d. Otherwise both factors are 1 modulo d. Write \(N=(1+da)(1+da')\) with \(1\le a\le a'\). Matching the first digit gives
\[
           a+a'=12C+kd,\qquad aa'=2dC^3-3C^2-k.
\]
Here \(k\ge0\) since \(12C<d\). A zero k would give product above the square of half the sum, so \(k>0\). The bound \(a+a'\le aa'+1\) implies \(k\le2C^3\), and \(a\le2aa'/(a+a')\le4C^3/k\). Put \(r=ka-2C^3\). Then
\[
                 dr=a^2-12Ca-3C^2-k.                         \tag{1}
\]
If \(k>C^{2/3}\), the right hand side has magnitude below \(69 C^{14/3}<d\), giving \(r=0\). Substituting \(k=2C^3/a\) into (1) forces the rational number \(a/C\) to solve \(X^3-12X^2-3X-2=0\), impossible by the rational root test.

Now \(k\le C^{2/3}\). Equation (1) gives \(|r|\le69C^6/d<C^{4/3}\). Expanding it after multiplication by \(k^2\) gives
\[
 drk^2-4C^6=r(4C^3+r-12Ck)-24C^4k-3C^2k^2-k^3 .
\]
The right hand side has magnitude below \(45 C^{14/3}<d\). The left hand side is divisible by d, hence \(rk^2=4C^6/d\) and
\[
                r(4C^3+r-12Ck)=24C^4k+3C^2k^2+k^3.            \tag{2}
\]
In particular r is positive and its odd part divides \(h^{12}\). Let \(j=v_2(k)\). We have \(j<c\), since \(k\le C^{2/3}<2^c\) by \(c>16b\). The right side of (2) has valuation \(3j\). If \(v_2(r)\ge2+c+j\) the left side has higher valuation, so \(v_2(r)<2+c+j\) and \(2v_2(r)=3j\). Consequently
\[
                r/k\le h^{12}2^{j/2}\le C^{2/3}\sqrt k\le C.
\]
The left hand side of (2) is now at most \(5C^4k\), below \(24C^4k\), a contradiction.

### Verification and generation

We have \(N=17\bmod24\) and \(v_2(N-1)=m+2\). A supplied y satisfying \(y^{2^{s-1}}=-1\bmod N\) forces every prime factor into the excluded order class, proving primality. At a prime, \(y=3^{(N-1)/2^s}\) works by quadratic reciprocity. Thus the ordinary Euler congruence with base three alone is exact. More generally \(\gcd(y^{2^{s-1}}+1,N)\) can only be one or N for any supplied y.

The verification uses \(s-1=91190196\) squares for \(h=1\) and 91,190,240 for the full range. Producing y by binary powering and then checking it uses the same number of squarings as evaluating the Euler exponent in one pass. Complete reduced runs on 110 labels agreed with FLINT, including two primes. The replay additionally factored 13 smaller labels and checked all 96 proper divisors, including controls outside the stated parameter bounds.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqfixed.py
~~~
