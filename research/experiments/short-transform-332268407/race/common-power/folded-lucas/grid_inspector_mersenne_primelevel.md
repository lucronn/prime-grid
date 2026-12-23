# A prime-exponent theta section and exact triangular rows

For an odd prime p the parity of \(C=\tau(2^p-1)/2\) is a single
coefficient at an index about **p/3 times smaller** than in the
[fixed product](grid_inspector_mersenne_total.md). The new expression
uses three sparse unary factors and one sparse denominator.
At \(p=23\) the packed calculation took 0.615 ms compared with
9.796 ms for the fixed product. Lucas–Lehmer averaged 0.759 µs.

A second formula counts C itself by two triangular and square supports
with signed exponents. Their surviving rows have a common step of
\(8p^2\) in the pair center. At \(p=332192831\) the explicit split
below still takes between \(2^{162966381}\) and \(2^{162966384}\)
final position checks. This rules out extending that enumeration to
the [13.28-second target](grid_inspector_mersenne_budget.md).
A fast direct calculation of the coefficient is still needed.

[Replay](grid_inspector_mersenne_primelevel.py) · [Parity criterion and exceptions](grid_inspector_mersenne_cutoff.md)

## A single sparse quotient

Write \(M=2^p-1\). At every prime divisor the order of two is p.
Consequently every divisor of M is one modulo \(2p\). Since two
is a square there, all these divisors are also \(\pm1\bmod8\).
Use the orientation
\[
  d=4pa+1,\qquad e=4pb+2p+1,\qquad a,b\ge0.
\]
Every pair occurs exactly once. Put
\[
 I=\frac{M-2p-1}{4p},\qquad \epsilon=I\bmod2,\qquad
 N=\frac{I-\epsilon}{2}.
\]
Over the binary field define
\[
 T_i=i(i+1)/2,\quad \psi(q)=\sum_{i\ge0}q^{T_i},\quad
 \theta_{r,L}(q)=\sum_{k\in\mathbb Z}q^{Lk(k-1)/2+rk}.
\]
Then
\[
 \boxed{\quad C\bmod2=[q^N]\,
   \frac{\psi(q^p)\theta_{p+1,2p}(q)\theta_{p+1-2\epsilon,4p}(q)}
        {\theta_{1,2p}(q)}.\quad}
\]

Use the [Kronecker identity](grid_inspector_mersenne_total.md#making-opposite-orientations-add-to-one)
with \(Q=q^{4p}, w=q^{2p+1}, x=q\). Its positive quadrant has cost
\(4pab+(2p+1)a+b\), equal to I exactly when \(de=M\).
The negative quadrant at that index would give a product
\((4pa-1)(4pb-2p-1)=M\) for \(a,b>0\). Both factors would be
minus one modulo p, impossible. This is the step using the prime
exponent. Both quadrants occur at other indices.

Write \(E(q)=\prod_{j\ge1}(1+q^j)\). By the Jacobi triple product
the complete two-quadrant series is
\[
    \frac{E(q^{4p})^3\theta_{2p+2,4p}}
         {\theta_{1,4p}\theta_{2p+1,4p}}.
\]
The two denominator products together cover exactly the classes
\(\pm1\bmod2p\). They multiply to
\(E(q^{4p})^2\theta_{1,2p}/E(q^{2p})\). The numerator theta is
\(\theta_{p+1,2p}^2\). Using \(E^3=\psi\) in characteristic two,
the ratio becomes
\[
       D\left(\frac{\psi(q^p)\theta_{p+1,2p}}{D}\right)^2,
                 \qquad D=\theta_{1,2p}.
\]
The parity of the exponent \(pk(k-1)+k\) in D is the parity of k.
Taking \(k=2i+\epsilon\) and removing the low bit gives
\(\theta_{p+1-2\epsilon,4p}\), reversing i in the odd case.
This yields the claimed coefficient.

The packed replay divides by D via
\(1/D(q)=D(q)D(q^2)D(q^4)\cdots\), truncated at the desired index.
At \(p=332192831\) the index has 332,192,800 bits, down 27 bits.
The factor of approximately 110.7 million in index size still leaves
an exponentially long coefficient array. The factors also change
with p, which limits reuse of a single prefix across exponents.

## Which triangular rows occur?

In the positive quadrant put \(m=a+b\). The remaining exponent
satisfies
\[
            I=m+2pn,\qquad n=a(2b+1).
\]
For fixed m the possible n occur once each and form the row
\[
     \sum_{a=0}^m z^{a(2m-2a+1)}
           = \sum_{h=0}^m z^{T_m-T_{m-h}} .
\]
Indeed \(h=\min(2a,2b+1)\) runs through the even and odd positions
respectively from the two ends. Equivalently the row polynomials
satisfy \(F_0=1,\ F_m=1+z^m F_{m-1}\). The first nonconstant
degree in row m is m. Hence \(n=0\) contributes the known pair
and every other row has \(m\le n\le T_m\). Also \(a\) is even
at M since \(d=1\bmod8\), so n is even. Thus the indices
\(l=n/2\) of nontrivial rows are confined to
\[
           \frac{I}{4p+2}\le l\le\frac{I}{4p}.
\]
The interval has length \(I/(4p(2p+1))\), about \(2^p/(32p^3)\).
This discards all other rows by arithmetic alone.

For the pair center and half-difference we have
\[
 S=(d+e)/2=2^{p-1}-8p^2 l,\qquad
 |d-e|/2=pw,\qquad w\text{ positive odd}.
\]
Conversely, \(0<S\le2^{p-1}\) in this class and
\(S^2-p^2w^2=M\) give one positive pair, since \(pw<S\).
Let c be the least nonnegative residue of \(2^{p-1}\) modulo
\(8p^2\). This proves the integer identity
\[
 C=[q^{(M+p^2-c^2)/(8p^2)}]
 \left(\sum_{\substack{k\ge0\\c+8p^2 k\le2^{p-1}}}
              q^{8p^2 k^2+2ck}\right)
 \left(\sum_{i\ge0}q^{-T_i}\right),
\]
using \(w=2i+1\). The first polynomial is finite, so the requested
convolution is finite. The index at the first prize exponent has
332,192,772 bits. The support of the positive factor reaches much
higher, of order \(2^{2p}/p^2\), so reducing the index alone
overstates the saving here.

## Skipping the long tail

Choose a boundary J. For \(1\le h\le J\), the triangular equation
has at most one m, explicitly
\[
                  m=\frac{I+ph(h-1)}{1+2ph}.
\]
Count it if integral and at least h. The smaller pair member is
\(1+2ph\), so only \(h=0,-p\bmod4\) need checking by the
modulo-eight condition. The separate case \(h=0\) gives one.

For all other rows let \(H=1+2p(J+1)\). If \(H^2>M\) there are
none. Otherwise restrict the center exactly to
\[
                  \sqrt M<S\le (H+M/H)/2 .
\]
This uses the decreasing function \((x+M/x)/2\) through \(\sqrt M\).
Any known minimum divisor from a previous screen can also be used
as a lower bound on x when omitting the corresponding initial layers.
The remaining l interval has at most \(1+M/(8p^2H)\) positions.

For each odd prime \(\ell<p\), testing \(S^2-M\) for membership in the
squares modulo \(\ell\) admits exactly
\((\ell+\chi_\ell(M))/2\) classes of l. Indeed \(8p^2\) is invertible
and \(\ell\nmid M\). The two coordinates of
\(x^2-y^2=M\bmod\ell\) have \(\ell-1\) solutions by the invertible
change to \(x-y,x+y\). Exactly \(1+\chi_\ell(M)\) of them have
\(y=0\). Pairing the other y signs gives the stated count. Combine
the surviving classes by the Chinese remainder theorem and check
the remaining triangular indices exactly.

### Scale of this finite computation

At \(p=332192831\) take the first \(k=6260000\) odd primes.
All are below \(2^{27}\) by \(\pi(x)>x/\log x\) at that x.
[Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807)
The period W is below \(2^{169020000}\). Its admitted fraction
satisfies, using \(\ell_i\ge i+2\),
\[
    \delta\le 2^{-k}\prod_{i=1}^{k}\left(1+\frac1{i+2}\right)
        =2^{-k}(k+3)/3 < 2^{-6259978}.
\]
Take \(J=2^{162966382}\). Since \(p>2^{28}\), the remaining interval
length in l is less than \(2^{169226361}\). A residue class meets
a real interval of length L in at most \(1+L/W\) places, so the
last stage checks fewer than
\(2^{162760022}+2^{162966383}\) positions. The first stage prescribes
\(J/2\) checks. These bounds count final positions only. Even the
number of distinct classes to construct can be as high as the
bound \(W\delta\), and the arithmetic at each position involves
very large integers. The replay only constructs small periods.

## Checks

Independent enumeration of both quadrants verified 1,179,648
coefficients over nine prime exponents through 29. Every Mersenne
bit there matched direct counting. Direct signed convolution also
gave the right integer count through \(p=31\). The replay checked
256 triangular row identities and 207 complete counts with different
boundaries and auxiliary moduli, through \(p=41\). At 41 and J of 511,
the boundary took 255 positions. The remaining 1,838 rows reduced to
19 after the seven prime moduli through 19. The integer count was two.

| p | New index | Fixed index | New packed ms | Fixed packed ms | Lucas–Lehmer µs |
|---:|---:|---:|---:|---:|---:|
| 19 | 3,449 | 21,845 | 0.058 | 0.218 | 0.625 |
| 23 | 45,590 | 349,525 | 0.615 | 9.796 | 0.759 |
| 29 | 2,314,098 | 22,369,621 | 163.762 | — | 0.922 |

Times are single low-priority CPU observations. Lucas–Lehmer used
the mean of 1,000 calls. The complete replay used 0.48 CPU seconds.

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_inspector_mersenne_primelevel.py
~~~
