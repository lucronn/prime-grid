# One binary series for all dyadic levels of the Mersenne count

Let \(p\ge3\) be odd, \(M=2^p-1\), and work over \(\mathbf F_2\).
Use the unary series
\[
 E(q)=\prod_{n\ge1}(1+q^n)=\sum_{k\in\mathbf Z}q^{k(3k-1)/2},
 \qquad H_j(q)=\sum_{k\in\mathbf Z}q^{2^j k^2-k}.
\]
The total parity, **including the pair with divisor one**, is
\[
 \boxed{\frac{\tau(M)}2\bmod2=
   [q^{(2^{p-3}-1)/3}]\,E(q)H_2(q)H_2(q^3).}
\]
Thus the XOR of all the nontrivial levels is one plus this bit.
The right side has three fixed sparse factors, no division and no
level parameter. An alternative with the index written in all ones is
\[
 \frac{\tau(M)}2\bmod2=
 [q^{2^{p-2}-1}]\,E(q)^3 E(q^3)^5 .
\]
A zero proves compositeness. A one also allows a single prime with
exponent 1 modulo four and other primes to even exponents. Computing
the displayed coefficient quickly at prize size remains open.
[Arithmetic replay](grid_inspector_mersenne_total.py)

## Making opposite orientations add to one

First let \(N=R t-1\equiv1\bmod3\), with \(R=4\) or 8. Count
positive pairs \(d e=N\) oriented as
\[
 d=Ra+1,\quad e=Rb-1,\quad a\ge0,\ b\ge1,\qquad
                      Rab+b-a=t .
\]
For \(R=4\) this counts every unordered pair once. For \(R=8\)
it requires both members to be \(1\) or \(-1\bmod8\). This holds
on every Mersenne input above, since 2 has odd order at each prime
divisor, so it is a square there. Also \(M=1\bmod3\).

Let \(\omega\) be a primitive cube root in \(\mathbf F_4\).
The crucial point is \(3\nmid a+b\). Otherwise \(d+e=0\bmod3\)
would force \(d^2=-1\bmod3\). Consequently
\(\omega^{a+b}+\omega^{-a-b}=1\).

Use \((z;Q)_\infty=\prod_{j\ge0}(1-zQ^j)\) and
\(J(z;Q)=(z;Q)_\infty(Q/z;Q)_\infty\). The Kronecker identity is
\[
 \sum_{a\in\mathbf Z}\frac{w^a}{1-xQ^a}
 =\frac{(Q;Q)_\infty^2 J(xw;Q)}{J(x;Q)J(w;Q)}.
\]
For instance, in the annulus \(|Q|<|w|<1\) both sides have the
same pole at \(x=1\) with principal term \(1/(1-x)\) and transform
by \(w^{-1}\) under \(x\mapsto Qx\). Their holomorphic difference
on the punctured plane has zero Laurent coefficients by this
transformation. The specializations used below have integral
formal expansions before reduction modulo two.

Put \(Q=q^R,\ x=\omega q,\ w=\omega q^{R-1}\), and multiply by x.
For \(a\ge0\) expand the denominator in nonnegative powers of
\(xQ^a\). This gives weight \(\omega^{a+b}\) on the displayed
pairs. For \(a<0\) expand in negative powers. The second index
then satisfies \(b\le0\), and the substitution
\((a,b)\mapsto(-b,-a)\) preserves the exponent and gives weight
\(\omega^{-a-b}\) on the same pairs. The two expansions therefore
count exactly what is needed on the stated progression.

## Removing the quotient

Define
\[
 \Theta_R(q)=E(q^R)\prod_{n\equiv\pm1\bmod R,\ n>0}(1+q^n)
 =\sum_{k\in\mathbf Z}q^{R k(k-1)/2+k}
\]
by the Jacobi triple product. Since
\((1+\omega z)(1+\omega^2z)=(1+z^3)/(1+z)\) and
\(xw=\omega^2Q\), the preceding product becomes
\[
               q\,\Theta_R(q)\frac{E(q^{6R})}{\Theta_R(q^3)} .
\]
For \(R=4\), \(\Theta_4=E(q^4)/E(q)=E(q)^3\).
This gives the all-ones-index formula for every \(N=7\bmod12\)
with index \((N-3)/4\).

For \(R=8\), \(t=1\bmod3\). In \(\Theta_8(q)\) only terms
\(4k^2-3k=0\bmod3\) can contribute, so take \(k=3j\).
After removing the leading q and dividing all remaining indices by
three, the requested series is
\[
     H_2(q^3)\frac{E(q^{16})}{\Theta_8(q)} .
\]
The products in \(\Theta_8 H_2\) use all four odd classes modulo
eight. Hence
\[
           \Theta_8(q)H_2(q)
      =E(q^8)^2\prod_{n\ {\rm odd}}(1+q^n)=E(q)^{15}
\]
by Frobenius. This eliminates the denominator and proves the first
formula at \((t-1)/3=(M-7)/24\).

## Independent check of the individual levels

For a nontrivial pair on M, orient \(d=1\bmod8,\ e=-1\bmod8\).
The valuations of \(d-1,e+1\) at two agree since
\((d-1)e+(e+1)=2^p\), e is odd and both valuations are below p.
Write \(r=2^j\) for this common
power, \(d=1+ra,\ e=rb-1\), with a,b positive odd. The least value
of \(rab+b-a\) is r. Thus \(3\le j\) and \(2j+1\le p\).

Write \(a=2m+1,\ b=2n+1\). Half of \(rab+b-a\) is
\[
                 2rmn+(r-1)m+(r+1)n+r/2 .
\]
In the Kronecker identity take \(Q=q^{2r}\), apply
\(w\,\partial/\partial w\) before specializing
\(w=q^{r-1},\ x=q^{r+1}\), and multiply by \(q^{r/2}\).
The nonnegative quadrant now has weight m. The negative quadrant
is its reflection \((m,n)\mapsto(-1-n,-1-m)\), giving the
combined weight \(m+n+1\). This is one modulo two at every even
half-cost.

Here \(xw=Q\). Only the derivative of the vanishing factor
\(1-Q/(xw)\) survives on the product side. The resulting series is
\[
 q^{r/2}\frac{E(q^{2r})^6}{H_j(q)^2}
       =q^{r/2}\frac{E(q^{4r})^3}{H_j(q^2)} .
\]
Dividing even indices by two and using
\(\Delta(q)=\sum_{u>0\ {\rm odd}}q^{u^2}=qE(q^8)^3\)
gives \(b_j=[q^{2^{p-j-2}}]\Delta(q)^{r/4}/H_j(q)\).

## Checks

The replay compared the fixed products to independent enumeration
by the smaller divisor on 131,072 successive inputs \(24i+7\)
with the modulo-eight restriction and 174,763 inputs \(12i+7\)
without that restriction. It also compared 524,296 coefficients
of the division formulas at levels 3 through 10 to direct odd-pair
counts. Every check agreed. Among odd Mersenne exponents 3 through
21 the nonempty sets of odd levels were as follows.

| p | Unordered pairs | Odd levels |
|---:|---:|---|
| 9 | 2 | 3 |
| 11 | 2 | 3 |
| 15 | 4 | 5 |
| 21 | 6 | 7 |

On one low-priority CPU run, generating the packed product through
index 131,071 took 4.469 ms. The all-ones-index product through
524,287 took 24.671 ms. The bounds differ. Both arrays still grow
exponentially with the exponent p.

~~~sh
rtk proxy nice -n 19 python3 -B grid_inspector_mersenne_total.py
~~~
