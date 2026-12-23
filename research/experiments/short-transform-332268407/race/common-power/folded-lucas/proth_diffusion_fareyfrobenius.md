# A powered Lucas quotient with an exact sign and an obstruction to reading it

For \(P,Q\in\mathbb Z\) let \(\alpha,\beta\) be the roots of
\(Z^2-PZ+Q\). Write \(U_0=0,\ U_1=1,\ U_{k+2}=PU_{k+1}-QU_k\)
and let \(C_N(P,Q)=\Phi_N(\alpha,\beta)\) be the homogeneous
cyclotomic polynomial evaluated at the pair. For \(N>1\) it
is symmetric in \(\alpha,\beta\), hence an integer.
Put \(N=n^j,\ j\ge1\), where \(n\) is a
[quadratic pool](proth_diffusion_fareypool.md) candidate.
The identity
\[
             C_{n^j}=\Phi_n(\alpha^{n^{j-1}},\beta^{n^{j-1}})
\]
follows by taking primitive root orders, since \(n\) and \(n^j\)
have the same prime divisors.

For \(P=1,\ Q=37\) the following hold for every candidate.

* At a prime \(n\), \(C_N=-1\bmod N\).
* At a composite \(n\), \(C_N=1\bmod N\) except possibly at
  the largest prime divisor. Always \(\gcd(C_N-1,N)>1\).
* The Jacobi symbol \(((C_N-1)/n)\) is exactly the primality
  bit. Even \(C_N\bmod12\) alone gives \(-1\) at primes and
  \(+1\) at composites.

Computing \(C_N\) at prize size remains open. The basic quotient
\(U_{n^j}/U_{n^{j-1}}\) has residue \(-1\bmod12\) on **every**
label. Even a formal perturbation of both Lucas parameters gives
identical raw data modulo four through degree \(2^{332192809}-1\).
The obstruction includes arbitrary integer polynomial indices
in \(n\) and certain exact divisions. [Replay](proth_diffusion_fareyfrobenius.py)

## Frobenius lifts at primes and composites

For a prime \(n\) in this family \(n=2\bmod3\), and the discriminant
\(-147=-3\cdot7^2\) is a nonsquare. In the quadratic extension
Frobenius interchanges the roots. Thus
\[
   \alpha^{n^j}\equiv\beta^{n^{j-1}}\pmod {n^j}
\]
and conversely. This lifts the initial congruence by repeated
\(n\)-th powers, gaining at least one power of \(n\) per step
by binomial expansion. The difference of the two lower powers
is invertible modulo \(n\) since the two reductions are distinct.
Dividing the differences proves the claimed \(-1\bmod n^j\)
for \(C_{n^j}\).

The composite calculation works for **all** integer Lucas pairs
with \(\gcd(n,P,Q)=1\). Each composite in the pool has at least
two distinct prime factors by the
[prime-power exclusion](proth_diffusion_fareyfirst.md).
Take \(p^e\parallel n,\ m=n/p^e>1,\ b=ej,\ d=m^j\).
The following quotient is a polynomial identity after clearing
the denominator:
\[
 C_N \,\Phi_d(\alpha^{p^{b-1}},\beta^{p^{b-1}})
       =\Phi_d(\alpha^{p^b},\beta^{p^b}).                       \tag{1}
\]
The last two evaluations of \(\Phi_d\) are congruent modulo \(p^b\).
Indeed this holds for every symmetric integer polynomial in the
two powers. The elementary symmetric functions of the powered
pair evolve by the map
\[
                  (x,y)\longmapsto (D_p(x,y),y^p),
\]
where \(D_p(X+Y,XY)=X^p+Y^p\) is the Dickson polynomial.
Modulo \(p\) this map is \((x^p,y^p)\) as a polynomial identity,
so its first iterate at integers agrees with its input modulo \(p\).
On arguments congruent modulo \(p^a,\ a\ge1\), its values agree
modulo \(p^{a+1}\), by the binomial theorem and the factor \(p\)
in every remaining coefficient. Induction proves the claim.

If the denominator in (1) is a unit, \(C_N=1\bmod p^b\).
If it vanishes modulo \(p\), so does \(C_N\). Indeed modulo \(p\)
the polynomial quotient is
\(\Phi_d(X,Y)^{p^b-p^{b-1}}\), by Frobenius and cancellation
in the polynomial ring. This exceptional case occurs exactly when
both reduced roots are nonzero and distinct, and
\[
                    {\rm ord}(\alpha/\beta)=m^j.               \tag{2}
\]
Here \(p\nmid d,\ d>1\), so \(\Phi_d\) has exactly the primitive
\(d\)-th roots in the algebraic closure. One zero coordinate
cannot give a zero of \(\Phi_d(X,Y)\), and both cannot vanish
by the gcd hypothesis. Since Frobenius either fixes or swaps
the roots, \(m^j\mid p-1\) or \(m^j\mid p+1\). Any larger
prime factor of \(n\) would exceed \(p+1\) and divide \(m\).
Thus only the largest prime can be exceptional, and exactly
\[
 \gcd(C_N-1,N)=
 \begin{cases}
      N & \text{no exceptional prime},\\
      m^j & \text{exception at }p .
 \end{cases}                                                    \tag{3}
\]
For the specific pair \((1,37)\) the Jacobi claim follows from
(3) and \((-2/n)=1\) at the primes, which are one modulo eight.

### What an unshifted factor probe could find

At every original survivor of the
[extended sieve](proth_diffusion_fareyshift.md), \(m>2^{20}=B\).
Since \(m^j\) is odd, divisibility of \(p\pm1\) requires
\(p\ge2m^j-1>m^j\). Thus \(n>m^{j+1}\).
For \(j\ge16\,609\,643\), this contradicts \(n<2^{332192870}\).
At these powers the composite value is exactly \(1\bmod N\)
for every pair under the gcd hypothesis.

For smaller powers, any exception at **any** \(j\ge J\)
and any such pair requires
\[
                        n\equiv\pm m\bmod m^{J+1}.              \tag{4}
\]
This follows by raising \(p=\pm1\bmod m^J\) to the exponent
\(e\) and multiplying by \(m\). In particular all these unshifted
\(\gcd(C_N,n)\) probes can reveal a proper factor only on the
same sparse set of local events. Taking the gcd with \(C_N-1\)
in (3) is a different observable.

To estimate the size of (4), assume the expected incidences of
each sign at a fixed \(m\) among \(A=16\,670\,169\) unresolved labels
are at most \(A\,2^{\omega(m)}/\varphi(m^{J+1})\).
At a prime dividing \(m\), the polynomial \(1+58S^2\mp m\)
has at most two unit roots and they are simple, so this holds
in a comparison with \(S\) uniform among units modulo \(m^{J+1}\).
The actual pool consists of fixed powers and this incidence cap
is an extra assumption. Summing over all \(m>1\) whose prime
factors exceed \(B\), both signs together cost at most
\(2A(\exp(R_J)-1)\) in expectation, where
\[
 R_J=\sum_{q>B,\ q\ {\rm prime}}
       \frac{2q}{(q-1)(q^{J+1}-1)}
 \le \frac{2(1+2/B)}{J B^J}.
\]
The sum comes from the geometric series on each prime followed
by \(1+x\le e^x\). For the bound,
\(q/(q-1)\le1+1/B\), \(1/(1-q^{-J-1})\le1+1/(B^2+2B)\),
and summing \(q^{-J-1}\) over all integers costs at most
the integral from \(B\). No independence across labels or
queries is needed for this sum.

| All powers from \(J\) onward | Modeled upper expected number of exceptional labels |
|---:|---:|
| 1 | 63.592 |
| 2 | \(3.033\cdot10^{-5}\) |
| 3 | \(1.928\cdot10^{-11}\) |
| 4 | \(1.379\cdot10^{-17}\) |

## An exact sign modulo twelve

For \(P=1,Q=37\), the Lucas sequence modulo twelve is the
period-six sequence \(0,1,1,0,-1,-1\), since \(37=1\bmod12\).
For indices coprime to six this is \(\chi_3(k)\), the nontrivial
character modulo three. As \(N\) is coprime to six, all the
\(U_k\) with \(k\mid N\) are units modulo twelve. Möbius
inversion of \(U_k=\prod_{d\mid k,\ d>1}C_d\) gives
\[
             C_N\equiv\prod_{k\mid N}\chi_3(k)^{\mu(N/k)}
             =\chi_3(\Phi_N(1))\pmod{12}.
\]
Indeed \(\prod_{k\mid N} k^{\mu(N/k)}=\Phi_N(1)\), equal to
\(p\) at a prime power \(p^e\), and one otherwise, by taking
the limit of the cyclotomic product at one. This uses the
[earlier primitive-root identity](<../../../../../prime-pattern-research/primitive.md>).
The new powered quotient therefore gives a sign in a small ring,
but calculating the Möbius factors directly already requires
the prime divisors. The unfiltered quotient
\(U_{n^j}/U_{n^{j-1}}\equiv\chi_3(n)=-1\bmod12\) uses only
the supplied index.

## How much formal precision does the raw quotient need?

Let \(P(T),Q(T)\) be any fixed integer power series with odd
constant terms and
\[
             A(T)=\begin{pmatrix}P(T)&-Q(T)\\1&0\end{pmatrix}.
\]
Work modulo \(2^b\) through degrees below \(D\). We have
\(A^3=I\bmod(2,T)\). In characteristic two, raising this
identity to the power \(2^r\) removes terms below \(T^{2^r}\)
in the difference from \(I\), by Frobenius on \(I+(A^3-I)\).
Squaring a matrix congruent to \(I\bmod2^a\) for \(a\ge1\)
then gains a bit of precision. Thus
\[
 A^{3\cdot2^{r+b-1}}=I\bmod (2^b,T^{2^r}).
\]

For \(M=332\,192\,807\), all \(n=1+29s^2 2^M\) in the pool
are equal modulo \(3\cdot2^{M+3}\), since \(s=1\bmod6\)
and \(s^2=1\bmod8\). Consequently the entire matrix
\(A^{f(n)}\), for any fixed integer polynomial \(f\), is
identical across the pool modulo
\[
                    (2^b,T^{2^{M+4-b}}),\qquad 1\le b\le M+4 .
\]
This covers the entry \(U_{f(n)}\) in the lower left, the trace
and arbitrary common arithmetic on these truncated matrices.
It also holds for choices made adaptively from such common data.
At \(b=2\), the degree cutoff is \(D=2^{M+2}\).
All \(U_{n^j}\) have odd constant terms by the order-three
matrix modulo two, so formal division by any of them preserves
the agreement. This statement concerns computations whose
candidate dependence enters through the indicated indices.

### Exact division by a nonunit

Suppose \(R_i=A_i/B_i\) is integral as a series at each label,
and the numerator and denominator are formed by common additions
and multiplications of the preceding raw data. Suppose \(2^v\)
divides every coefficient of one denominator \(B_i\), with
\(v\le M+2\), and the first odd coefficient of \(B_i/2^v\)
has degree \(\ell\). Compare with any second label \(j\).
The identity
\[
 B_i(R_i-R_j)=A_i-A_j+(B_j-B_i)R_j
\]
makes the product zero modulo \((2^{v+2},T^{D'})\), where
\(D'=2^{M+2-v}\). Divide through by \(2^v\). Reduction
modulo two shows \(R_i-R_j\) even below degree \(D'-\ell\),
since multiplication by a series of order \(\ell\) adds exactly
\(\ell\) to the order of a nonzero product over the field.
Halving the difference in that shorter truncation and applying
the same argument again gives agreement modulo four through
degrees below \(D'-2\ell\). In particular the constant term
cannot distinguish these labels if \(2\ell<D'\).

### Sharpness of the cutoff for raw series

Set \(P=1+T,\ Q=37\). Modulo two,
\(A^3=(1+T)I+T^2 A\). Thus
\(B=A^{3\cdot2^{M+2}}-I\) has first nonzero coefficient
modulo two equal to \(I\) in degree \(D\). In \(2B+B^2\)
all terms below \(D\) vanish modulo four. The constant term
of \(B\) is even, so \(B_0B_D+B_DB_0=0\bmod4\) and other
products in degree \(D\) are also zero modulo four. Hence
\[
           A^{3\cdot2^{M+3}}=I+2T^D I\bmod(4,T^{D+1}).
\]
Labels zero and two have difference of candidate values equal
to an odd multiple of \(3\cdot2^{M+3}\). Multiplying by the
smaller power and using its odd lower-left constant term
gives a difference of two in degree \(D\) of \(U_n\).
This is the first possible difference in the raw data.
Distinguishing two labels at that degree does not evaluate
their primality.

## Controls and cost

The replay used the actual integer cyclotomic polynomials and
homogeneous Horner evaluation in a quadratic algebra. The input
list consists of \(5\le n<384\) coprime to six, plus \(755\)
and \(5\cdot151^2\), with \(j=1,2,3\). Seven Lucas pairs
include a repeated root and a zero root. The final larger case
uses only the designated pair with its repeated prime absorbed
into the arguments. There were 1,938 local checks at prime
powers of the composite inputs with multiple prime divisors,
three exceptional orders, 114 prime lifts and 195 checks of
the specified pair on inputs with the required sign condition.
For example, \(n=755=5\cdot151\) gave the following exact values.

| \(j\) | \(C_{n^j}\bmod n^j\) | \(\gcd(C_{n^j}-1,n^j)\) |
|---:|---:|---:|
| 1 | 1 | 755 |
| 2 | 151 | 25 |
| 3 | 1 | 430,368,875 |

Independent truncated Lucas doubling modulo four compared one
prime and one composite at each exponent \(u=1,2,3,4\), using
\(s=3073+6i\). The first difference for \(U_n\) and \(U_{n^3}\)
was exactly at degrees 32, 128, 512 and 2,048 respectively.
For \(U_{n^2}\) the indicated coefficient still agreed, as
the index difference gains an extra factor of two.

The final low-priority one-thread M4 replay took 0.3476
internal CPU seconds, 0.62 elapsed and 43,859,968 peak resident
bytes. Small pilots were additional. GPU and Colab use was zero.
The [screening budget](proth_diffusion_fareybalance.md) after the
latest exclusions is about 1.616 seconds per label with one
terminal proof and its repeat. The missing operation is evaluating
the primitive sign from the index alone at that scale.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyfrobenius.py
~~~
