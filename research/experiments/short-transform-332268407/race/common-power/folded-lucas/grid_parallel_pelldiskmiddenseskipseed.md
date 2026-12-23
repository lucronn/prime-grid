# Fixed terminal powers on ternary and Proth candidates

The candidate
\[
       N=3159^{2\cdot3^{15}}+3159^{3^{15}}+1
\]
has **100,429,425 digits** and is **composite**. The
[extended screen](grid_parallel_pelldiskmiddenseconductor.md) found the divisor
22,423,983,996,763 beyond the first cutoff of 8,609,344,200,001.
The divisor also excludes seven addresses on the larger row.
The exact base-two test saves **24 of 333,619,324 binary squarings**
before checking the endpoint. This reduces the squaring count by
about 0.0000072%. The remaining long power dominates the cost.

Put \(K=3^{15}\). The candidate is prime exactly when the least
nonnegative residue satisfies
\[
           2^{(N-1)/(3K)}\bmod N=3159^{11463922}.
\]
The target's low 64 bits equal **8460810987619327249**.
The [fixed-index proof](#a-fixed-terminal-index-across-the-entire-row)
predicts this value before computing the long power.
The [Proth version](#fixed-proth-endpoint-by-the-same-method)
also fixes the terminal value and saves 25 squarings.

On 444 reduced candidates the new test agreed with FLINT, and the
bit length and low 64 bits of the checkpoint rejected all 428
composites. Every match needs one exact comparison. The additional
1,440 root controls exercised all three branches of the comparison.
For a row of 134,217,728 larger candidates, reciprocity fixes the
same endpoint index **303661** in advance. The long power is
still needed to compare with this predicted value.
[Single-threaded replay](grid_parallel_pelldiskmiddenseskipseed.py)
· [Earlier binary recognition](grid_parallel_roottower.md)
· [Eisenstein argument](grid_eisenstein_monomial.md)

## The fixed base and terminal rule

Let \(K=3^k\) with \(k\ge1\), \(B=3^r d\) with \(r\ge1\) and
\(d>0\) odd, coprime to three, \(d^2<3^r\). Put
\[
 A=B^K,\qquad N=A^2+A+1,\qquad
 Y=2^{(N-1)/(3K)}\bmod N .
\]
Here \(3K\mid A\) since \(rK\ge k+1\). The criterion is
\[
 N\text{ prime}\quad\Longleftrightarrow\quad
  Y=B^j\bmod N\quad
  \text{for some }0\le j<3K,\quad j=1\bmod3 .
\]

First suppose N prime. For a primitive cube root \(\omega\) in the
Eisenstein integers, \(\pi=1-A\omega\) has norm N. The primary
associates \(2,-\pi\) are both 2 modulo 3. Cubic reciprocity gives
\[
        (2/(-\pi))_3= ((-\pi)/2)_3
         =1+\omega=\omega^2\bmod2 ,
\]
since A is odd and the residue field at two has four elements.
Modulo \(\pi\) we have \(\omega=A^{-1}=A^2\), so the result is
\(2^{(N-1)/3}=A\bmod N\). At every prime divisor q of N, A has
order three, as \(q\ne3\). Thus B has order \(3K\). At a prime N
the K displayed powers of B exhaust all solutions of \(Y^K=A\).

Conversely a match forces \(Y^K=A\), so the order of two at every
prime divisor q is divisible by \(F=3^{rK}\). Indeed
\(\nu_3(N-1)=rK\) and \(2^{(N-1)/3}\) has order three.
Consequently \(q=1\bmod F\). For a composite N write
\(N=(1+Fu)(1+Fv)\) with positive u and v. Put \(D=d^K\). Then
\[
             u+v+Fuv=D+FD^2,\qquad D^2<F .
\]
This implies \(uv\le D^2\), hence \(u+v\le uv+1\le F\).
Reducing modulo F gives \(u+v=D\), then \(uv=D^2\), impossible
for positive u and v. This uses the
[earlier sum argument](grid_eisenstein_early.md) at coefficient one.

## Reading the index without a search

Use the least nonnegative Y. Reject zero. If \(Y<N/2\) a match
must be \(Y=B^j\) for \(j<2K\). If \(Y>N/2\) a match must have
\(N-Y=(A+1)B^{j-2K}\) for \(2K\le j<3K\), since
\(A^2=-A-1\bmod N\). The largest magnitudes on the two branches
are \(A^2/B\) and \(A(A+1)/B\), both below \(N/2\).

Set \(Z=\min(Y,N-Y)\) and let L be its bit length. In a match,
\(Z=B^m\) or \(Z=(1+1/A)B^m\), with \(m=j\) on the positive
branch and \(m=j-K\) on the negative branch. As
\[
      B^m<2^L\le 2Z\le (8/3) B^m ,
\]
we recover \(m=\lfloor L\log_B2+1/16\rfloor\).
The offset keeps a valid value more than \(1/32\) away from either
rounding boundary, using \(\log_3(8/3)<29/32\). The replay bounds
the expression with interval arithmetic. Check the index range,
its residue modulo three, and the low word using arithmetic modulo
\(2^{64}\). Only a surviving match needs the integer power and exact
comparison. The low word alone confers no certificate.

## Prize-width arithmetic

For \(B=3159=3^5\cdot13\), \(13^2<3^5\). Since every prime divisor
is \(1\bmod 3K\) and odd, all possible divisors in the stated screen
are among \(1+6Kt,\ 1\le t\le100000\). Exactly 10,323 are prime.
For each such q the replay reduced \(B^K\bmod q\) and checked
\(A^2+A+1\bmod q\). No full exponentiation at N was performed.

Interval arithmetic gives 333,619,300 binary squarings for
\((N-1)/(3K)\) versus 333,619,324 for \((N-1)/3\). The counts use
ordinary left-to-right binary powering and exclude the multiply-by-two
steps and endpoint check. The test replaces 15 terminal cubings if
the longer exponent instead uses a ternary tail.

A larger set uses \(k=12,\ r=197,\ d=5+6i,\ 0\le i<2^{27}\).
Its labels range from 100,646,271 through 109,369,334 digits.
The d values are nonsquares modulo three, so neither B nor \(3B\)
is a square. Also B cannot be a nontrivial perfect power since
197 is prime and \(1<d<2^{197}\). The construction gives a
criterion for each label. The initial screen covers the single
3159 candidate.

## A fixed terminal index across the entire row

For \(r\ge2\) the predicted index is
\[
          J=\frac{2^K+1}{3K}\bmod 3K .
\]
In particular \(J=303661\) for every one of the \(2^{27}\)
addresses above. Thus on that row it suffices to compare Y with
\(B^{303661}\), first modulo a machine word and then exactly if
necessary. In 1,077 reduced tests with \(k=1,2,3\) the fixed-index
criterion recovered all 27 primes, and a control using \(J+1\)
accepted nothing. For \(B=3159\) the predicted index is 11463922,
below K, so its power needs no reduction.

To prove the prediction suppose N prime, put \(M=3K\), take
\(\zeta\) primitive of order M, and set \(\pi=1-B\zeta\) in
\(\mathbf Q(\zeta)\). Its norm is \(\Phi_M(B)=N\).
The lifting-the-exponent identity
\(\nu_3(2^{3^t}+1)=t+1\) shows that 2 has order \(2K\)
modulo M. Hence 2 is inert with residue field of size \(2^{2K}\).

Apply the M-th Hilbert symbol product formula to \(2,\pi\).
At the place above three the symbol is trivial for \(r\ge2\),
as proved below. Away from two, three and \(\pi\) the finite
symbols are trivial since both arguments are units. The infinite
places are complex. The tame symbols at two and \(\pi\) therefore
identify the M-th roots of unity given by
\(2^{(N-1)/M}\bmod\pi\) and
\(\pi^{(2^{2K}-1)/M}\bmod2\).
[Hilbert product formula](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

At two, \(\pi=1+\zeta\) and the \(2^K\)-power map inverts
\(\zeta\), giving
\[
       \pi^{2^K-1}=(1+\zeta^{-1})/(1+\zeta)=\zeta^{-1} .
\]
The common symbol is therefore \(\zeta^{-J}\), which at \(\pi\)
becomes \(B^J\). One modular exponentiation modulo \(M^2\) suffices
to compute J. The index is 1 modulo three since
\((2^{3L}+1)/(2^L+1)=2^{2L}-2^L+1=3\bmod9\) for odd powers
\(L=3^t\). Thus matching this predicted endpoint still implies the
original order condition.

### The place above three

Let \(\mathcal O=\mathbf Z_3[\zeta]\) be the local integer ring.
For \(x\in\mathcal O\) define \(f(x)\in\mathbf Z/M\) by
\[
          (2,\exp(3x))_{M,3}=\zeta^{f(x)} .
\]
Here the 3-adic exponential maps \(3\mathcal O\) isomorphically
onto \(1+3\mathcal O\), with inverse the 3-adic logarithm.
The Hilbert symbol is multiplicative and equivariant under
\(\sigma_a(\zeta)=\zeta^a\), so f is additive and
\(f(\sigma_a x)=a f(x)\) for \(3\nmid a\).

I claim \(3f=0\). It suffices to check powers of \(\zeta\)
since they span \(\mathcal O\) over \(\mathbf Z_3\) and the
additive map kills \(M\mathcal O\). If \(K\mid j\), then
\(\sigma_4\) fixes \(\zeta^j\), giving \(3f(\zeta^j)=0\).
Otherwise put \(w=K/\gcd(K,j)\), a positive power of three.
Then \(\zeta^{jw}\) is a primitive cube root, giving
\[
       \zeta^j+\zeta^{j(1+w)}+\zeta^{j(1+2w)}=0 .
\]
Applying f gives \(3(1+w)f(\zeta^j)=0\), with \(1+w\) a unit.
This proves the claim. Since \(r\ge2\), the element
\(\pi=1-B\zeta\) belongs to \(1+9\mathcal O\), hence is
\(\exp(9x)\) for some integral x. Its symbol is
\(\zeta^{3f(x)}=1\).

## Fixed Proth endpoint by the same method

For \(N=1088^{2^{25}}+1\) the exact criterion is
\[
 N\text{ prime}\iff
 3^{(N-1)/2^{26}}\bmod N=1088^{22758851}.
\]
The right side has exactly **136,553,106 trailing zero bits**.
This saves 25 final Proth squarings. The 101,892,358-digit candidate
passed the 7,015 eligible trial primes through 6,710,886,400,001
and the [extended screen](grid_parallel_pelldiskmiddenseconductor.md)
through 281,474,976,710,657. The [earlier search under the squared base](grid_parallel_pelldiskmiddensequarter.md#reused-screening-work)
already covered divisors through \(2^{56}\). Its primality is open.
All 845 reduced tests agreed with FLINT
including 58 prime cases.

Here use \(K=2^k,\ k\ge2,\ M=2K,\ B=2^a d\) with \(a\ge4\),
positive odd \(d<2^a\) and \(3\nmid d\). Put \(N=B^K+1\),
\(D=(3^{K/2}-1)/M\). The index for \(3^{(N-1)/M}\) is
\[
 J=-D\begin{cases}K+1 & B=1\bmod3,\\1&B=-1\bmod3\end{cases}
 \pmod M .
\]
Lifting the exponent gives D odd. A match with \(B^J\bmod N\)
implies the full Proth criterion on raising to K, since J is odd.
Every prime divisor of N sees B of order M, so the screen checked
all primes \(1+Mt\) with \(1\le t\le100000\).

For necessity use the same product formula with \(3,\pi\),
\(\pi=1-B\zeta\), now in the M-th cyclotomic field. The local
symbol at two is trivial. Indeed define f by
\((3,\exp(4x))_{M,2}=\zeta^{f(x)}\) on the local integers.
As before f is additive and equivariant. If \(K\mid j\), then
\(\sigma_3\) fixes \(\zeta^j\), giving \(2f(\zeta^j)=0\).
Otherwise \(w=K/\gcd(j,K)\) is even and
\(\zeta^j+\zeta^{j(1+w)}=0\), giving
\((2+w)f(\zeta^j)=0\). Since \(v_2(2+w)\le2\) for these
powers of two, \(4f=0\). This covers \(\pi\in1+16\mathcal O\).

Three has order \(K/2\) modulo M and its powers exclude minus
one modulo eight. The two primes above three are conjugate.
Identify their residue fields by conjugation, which inverts
the roots of unity. Thus the product of the two power residue
symbols reduces at the first prime to
\[
 \left(\frac{1-B\zeta}{1-B\zeta^{-1}}\right)^D.
\]
The ratio is \(-\zeta\) for B congruent to one modulo three,
and \(\zeta\) otherwise. Reducing this predicted symbol at
\(\pi\), where \(\zeta=B^{-1}\), gives exactly \(B^J\).
