# One dyadic root per squarefree part of a collision

The [central collision equation](proth_diffusion_fareycentral.md)
can be searched in reverse. One root modulo \(2^{u+100}\)
handles **all** label pairs for one squarefree part of its parameter
\(Q\). Its highest 72 bits often suffice for rejection. A surviving
root determines one generalized Pell equation. Two solutions of
that equation determine the missing scale, so a separate loop
over square multiples is unnecessary. [Replay](proth_diffusion_fareygaps.py)

At \(u=166\,096\,403\) the first possible interior squarefree part,
**37**, fails the high-bit test. This one calculation excludes
73,754,044 values of \(Q=37r^2\) satisfying the elementary size,
dyadic and modulo-29 conditions, simultaneously over the pool.
These are possible collision parameters. The primality count is
unaffected.

The elementary filters below put the number of potential root
calculations below \(2^{55}\). A separate packing argument bounds
the number of squarefree parts actually producing collisions below
\(20\,700\,000\,000\,000\,000\). It does not identify them.
The root for 37 alone took 0.5461 CPU seconds including its check.
A practical way to locate all occupied classes remains open.

## A rational reconstruction with a short test

Take \(N=2^{u-1}\), \(s,t\) from \(3073+6i,\ 0\le i<2^{26}\),
\(n_s=1+232N^2s^2\), \(s_*=402\,656\,251\), and
\(X_*=29(2s_*)^2=18\,807\,318\,550\,447\,500\,116\).
For two signed points \((X,j),(X',j')\) in the same coarse
class define \(X'-X=8NH,\ j'-j=NB\). For an interior collision
the preceding identities give
\[
 \begin{aligned}
 Q&=8H^2+29B^2=z r^2,\qquad z\text{ squarefree},\quad r>0,\\
 D&=(29(s+t)^2-Q)(Q-29(s-t)^2)>0,\\
 E&=BX-8Hj,\qquad 29E^2=Q+2N^2D.                              \tag{1}
 \end{aligned}
\]
Here \(Q\le X_*<2^{65},\ D<2^{127},\ |E|<2^{62}N\) at the
target. In particular \(r<2^{33}\), \(z\equiv5\bmod8\) and
\(\nu_2(E)=\nu_2(r)\). The case \(z=29\) gives only endpoints
by the spacing argument in the central calculation.

Write \(E/r=Y/f\) in lowest terms, \(f>0\). Both integers are
odd. Reflect both second coordinates if necessary to make
\(Y/f\equiv1\bmod4\). Put \(b_0=u+100\), \(J=2^{b_0}\), and
take the unique \(0\le W<J\) satisfying
\[
        W\equiv1\bmod4,\qquad 29W^2\equiv z\bmod 2J.
\]
A unit equal to one modulo eight has two square roots up to sign
modulo \(2J\) differing by \(J\) on the same branch. This gives the
stated uniqueness. Dividing (1) by \(r^2\) loses at most 64 dyadic
bits, so \(\nu_2((29E^2-Q)/r^2)\ge2u-65\ge b_0+1\).
Consequently
\[
          Wf-Y=kJ,\qquad \gcd(k,f)=1,\qquad |Y|<2^{u+61}.
\]

Let \(T=\lfloor2^{72}W/J\rfloor\). Then
\[
   |Tf-2^{72}k|
   \le f+2^{72}|Y|/J < 2^{34}.                                  \tag{2}
\]
Thus \(k/f\) is the **unique nearest fraction** to \(T/2^{72}\)
of denominator below \(2^{33}\). Indeed its distance is less than
\(2^{-38}/f\), whereas any other such fraction differs from it by
more than \(2^{-33}/f\). Compute the nearest fraction by continued
fractions. Reject if (2) fails. Otherwise recover \(Y=Wf-kJ\)
and check its size, parity and coprimality with \(f\).

### Full-sized calculation for 37

The replay lifts an inverse square root of \(29z\) from \(v=1\)
at precision three. At precision \(k\) with \(29zv^2\equiv1\bmod2^k\)
use \(v'=v(3-29zv^2)/2\). The new error is
\((29zv^2-1)^2(29zv^2-4)/4\), giving precision \(2k-2\).
To reach a prescribed \(k'\le2k-2\), only the low \(k'-k\) bits
of \(v(1-29zv^2)/2^k\) are needed for the correction at bit
\(k-1\). The final \(W=zv\bmod J\) is checked by squaring and
testing the full congruence.

At \(z=37\) and \(b_0=166\,096\,503\) the values were
\[
 T=2\,768\,405\,361\,028\,124\,149\,457,\qquad
 \frac{k}{f}=\frac{4\,972\,086\,017}{8\,481\,421\,358},\qquad
 |Tf-2^{72}k|=888\,674\,586\,226>2^{34}.
\]
The prospective \(Y\) also needs 166,096,471 bits, seven too many.
The bound \(Q\le X_*\) gives \(r\le712\,955\,753\).
Equation (1) modulo 29 requires
\(Q\equiv0\) or \(Q\equiv(2N^2)^{-1}=12\).
The three classes \(r\equiv0,4,25\bmod29\) give the stated
73,754,044 possibilities by counting positive representatives.
Obtaining the prefix here still used a full-length lift.

## A single Pell equation recovers the scales

For any surviving \(z,Y,f\) write
\[
 F=29Y^2-zf^2,\quad
 a=\max(0,\lceil(2u-1-\nu_2(F))/2\rceil),\quad
 Q_0=z(2^a f)^2,\quad D_0=4^a F/(2N^2).
\]
Reject first if \(F\le0\). Since \(D\) must be integral,
\(r/f=\gcd(E,r)\) is a multiple of \(2^a\). Thus for an integer
\(m>0\)
\[
 r=2^a f m,\qquad E=2^a Y m,\qquad Q=m^2Q_0,\qquad D=m^2D_0 .
\]
Reject if the bounds on \(Q,D\) already fail for \(m=1\).

With \(L=HX+29Bj\) the identities
\(2L=N(29(t^2-s^2)-Q)\) and \(8L^2+29E^2=Qn_s\) imply
\[
 V_s=\frac{29(t^2-s^2)-Q}{m},\qquad
 V_t=\frac{29(t^2-s^2)+Q}{m},\qquad
 V_\ell^2=116Q_0\ell^2-D_0\quad(\ell=s,t).
\]
Both \(V\)'s are integers since their squares are integers.
In particular **one generalized Pell equation** with
\(|V_\ell|<2^{65}\) covers all matching labels. The coefficient
\(116Q_0\) is nonsquare since \(z\ne29\).
For a pair of solutions the necessary positive integer
\(m=(V_t-V_s)/(2Q_0)\) is fixed. All pairs can be found by
grouping solutions by \(V_\ell\bmod2Q_0\). This calculation
still needs the Pell solutions in the label interval.

## How many integral directions are left?

Let \(w=\gcd(H,B)\), \(h=H/w,\ b=B/w\).
Then \(w\mid E\) and \(w^2\mid Q\), so \(w\mid r\).
In fact \(b\) is odd. Otherwise \(h\) is odd and \(4\mid b\)
would give \(\nu_2(8h^2+29b^2)=3\), impossible. If
\(b\equiv2\bmod4\), dividing this norm by four leaves
\(2h^2+29(b/2)^2\equiv7\bmod8\), also impossible.
Thus \(\nu_2(w)=\nu_2(r)\).

The two linear forms \(L,E\) in \(H,B\) are divisible by \(m\)
and have determinant \(n_s\). At the other point they become
\(L+NQ,E\) with determinant \(n_t\). Therefore \(m\mid n_s w\)
and \(m\mid n_t w\). It follows that
\[
        w=2^a m/g,\qquad g\mid\gcd(m,n_s,n_t),\qquad
        8h^2+29b^2=q'=z(fg)^2 .
\]
Indeed \(g=\gcd(E,r)/w\) is odd. For distinct labels the common
factor is accessible through \(\gcd(n_s,s^2-t^2)\).
On the [current survivors](proth_diffusion_fareybelt.md) all
prime factors exceed \(2^{20}\). Since \(m<2^{33}\), there are
at most two choices of \(g\). Even for a self-pair one can
compute \(\gcd(n_s,m)\) using small modular powers.

Set \(M=N/2^{a+1}\). Solving the linear equations recovers
\[
       X=\frac{8hM V_s+29bY}{z f^2 g},\qquad
       j=\frac{bM V_s-hY}{z f^2 g}.                              \tag{3}
\]
Since \(\gcd(b,q')=1\), the residue \(R=8h/b\bmod q'\)
satisfies \(R^2\equiv-232\bmod q'\).
For a prime power \(p^e\parallel q'\) with \(p\nmid\gcd(n_s,n_t)\),
we have \(p\nmid g\) and \(p\nmid Y\). Indeed if \(p\mid Y\)
then \(p\nmid f\) and \(p\mid z\). From
\[
                  zf^2n_\ell=29Y^2+8M^2 V_\ell^2
\]
we obtain \(p\mid V_\ell\), so \(p^2\) divides the right side
and squarefreeness of \(z\) gives \(p\mid n_\ell\) for both
labels. Hence away from common factors (3) fixes
\(R=8M V_s/Y\bmod p^e\). At a remaining odd prime there are at
most two roots, including at 29 where there is at most one.
The remaining prime support is computable by
\(\gcd(q',n_s,n_t)\), so this argument requires only small moduli.

For each root \(R\), the primitive vector \((8h,b)\) in
\(x\equiv R y\bmod q'\) has squared length \(8q'\) in the metric
\(x^2+232y^2\). An independent vector has length at least
\(q'\sqrt{232}/\sqrt{8q'}=\sqrt{29q'}\), by the lattice
determinant. Gauss reduction therefore recovers the only possible
direction up to simultaneous sign. The condition \(X\equiv1\bmod4\)
chooses that sign. Check (3) at both labels, including integrality,
and allow simultaneous reflection of both second coordinates.

For coprime norms this gives **one candidate direction**. For
distinct survivors, the common primes divide
\(|s^2-t^2|<2^{58}\), so at most two occur. With the choices of
\(g\) this gives at most eight directions. For a self-pair,
\(q'\le Q<2^{65}\) allows three such primes, hence at most
sixteen directions.

## Counting potential kernels before the root test

Only split odd primes and 29 can divide \(z\). Indeed each prime
of \(z\) divides the primitive \(q'\), so the root congruence
above applies. In terms of the character
\(\chi(n)=(-232/n)=(-8/n)(n/29)\), a split prime has \(\chi=1\).

* If \(29\nmid z\), there is a unique \(1\le i\le14\) with
  \(zi^2\equiv12\bmod29\). This follows from \(z\equiv5\bmod8\)
  and \((z/29)=-1=(12/29)\). Then \(r\ge i\), even if
  \(29\mid r\), and \(z\le X_*/i^2\). Each \(i\) gives one
  class modulo 232.
* For \(29\mid z\), put \(z=29z'\). Then \(z'\equiv1\bmod8\),
  \((z'/29)=1\) and \(z'\le X_*/29\), giving fourteen more
  classes modulo 232.

The smallest possible \(z\) other than 29 is 37.
To bound the full list take the 460 smallest moduli \(d\)
of the form \(p\) for inert primes or \(p^2\) for split primes,
excluding 2 and 29. These are pairwise coprime, with maximum
7,237. A surviving \(z\) or \(z'\) avoids divisibility by each.
Let \(c_j=[x^j]\prod_d(1-x/d)\). Bonferroni inclusion-exclusion
through even order six gives the following upper bound. Each
intersection in a residue progression differs from its length
divided by the combined modulus by at most one.
\[
 \frac{X_*}{232}\left(\sum_{i=1}^{14}\frac1{i^2}+\frac{14}{29}\right)
       \sum_{j=0}^6 c_j
       +28\sum_{j=0}^6\binom{460}j
       <35\,262\,000\,000\,000\,000<2^{55}.
\]

## Four distinct active kernels cannot multiply to a square

Call \(z\) active if it occurs in an actual interior collision.
The squarefree parts of \(D\) for distinct active \(z\)'s must
be distinct. If \(D_i=d v_i^2\) for the same squarefree \(d\),
put \(Y_i=29|E_i|,\ a_i=29Q_i<2^{70},\ b_i=58D_i<2^{133}\).
Then \(Y_i^2=a_i+b_iN^2\). The difference
\((Y_1v_2)^2-(Y_2v_1)^2=a_1v_2^2-a_2v_1^2\) has magnitude
below \(2^{197}\). Both squared bases exceed \(N\), forcing
equality. Thus \(Q_1v_2^2=Q_2v_1^2\), giving the same \(z\).

Suppose four distinct active kernels multiply to a square. Write
\(Q_1Q_2=k r^2,\ Q_3Q_4=k s^2\) with \(r,s<2^{65}\), using
local letters \(r,s\) in this argument. Set \(U=sY_1Y_2\) and
\(V=rY_3Y_4\). Their squares agree modulo \(2N^2\).
Each has dyadic valuation at most 128, by \(\nu_2(E_i)\le32\).
Hence one of \(U\pm V\) is divisible by \(N^2/2^{128}\),
since the smaller valuation is at most 129.
For this sign \(\epsilon\), the integer
\(I=2^{128}(U+\epsilon V)/N^2\) differs from
\[
       \alpha=2^{128}\big(s\sqrt{b_1b_2}+\epsilon r\sqrt{b_3b_4}\big)
\]
by less than \(2^{332}/N^2\). Indeed
\(0<Y_i-N\sqrt{b_i}<2^{70}/N\) and \(Y_i<2^{67}N\).
But \(\alpha\) is an algebraic integer of degree at most four
with all conjugates below \(2^{327}\) in magnitude. If \(I-\alpha\)
is nonzero, its integer norm has absolute value at least one,
giving \(|I-\alpha|>2^{-3\cdot329}\). This exceeds the previous
bound at the target. Thus \(I=\alpha\).

Both radicals are irrational by distinctness of the squarefree
parts of \(D_i\). Their signed sum with rational coefficients
can be rational only by cancellation, as seen by squaring.
Therefore \(U=V\) and \(s^2 b_1b_2=r^2 b_3b_4\).
The quadratics
\[
 s^2(a_1+b_1x)(a_2+b_2x),\qquad
 r^2(a_3+b_3x)(a_4+b_4x)
\]
agree at \(0,N^2\) and have the same leading coefficient.
Their roots coincide. Some \(b_i/a_i=b_j/a_j\) across the two
pairs, so \(Q_i/Q_j=Y_i^2/Y_j^2\), contradicting distinct kernels.

### A packing bound

Put \(L=2^{43}\), \(T=\lceil X_*/L\rceil=2\,138\,145\), so
\(T^2\le L\). If an active \(z\) has a prime \(p>L\), write
\(z=pc\) with \(c\le T\). For each \(p\), any two of its
cofactors cannot both occur at another such prime, since the
four kernels would multiply to a square. The number of kernels
beyond the first per prime is therefore at most \(\binom T2\).

Each \(p\) lies in one of 56 split classes \(i\bmod232\).
Writing \(Q=p h\), the possible \(h\)'s have even dyadic and
inert valuations, \(i h\equiv0,12\bmod29\) and
\(ih/2^{\nu_2(h)}\equiv5\bmod8\).
Let \(h_i\) be the minimum under these conditions.
The replay finds every minimum by 911. The Brun–Titchmarsh
inequality for primes in a reduced progression gives an upper
bound on the number of these primes of
\[
        \sum_i\frac{2X_*}{112 h_i\log(X_*/(232 h_i))}
                   <20\,442\,000\,000\,000\,000.
\]

For all remaining kernels choose one factorization \(z=ab\),
\(a\le b\le L\). If a prime factor is at least \(T\), take
it and the complementary divisor. Otherwise multiply prime factors
to reach \(T\), or take all if smaller. The product is at most
\(T^2\) and its complement is at most \(L\).
Group the resulting edges by \(2^j\le a<2^{j+1}\), cutting off
at \(\sqrt{X_*}\). Let \(A_j\) be an upper bound on the number
of odd integers in this interval and
\(B_j=\min(L,\lfloor X_*/2^j\rfloor)\).
For each odd class of \(a\bmod8\), \(b\) has one prescribed class
since \(z\equiv5\bmod8\). Any two left vertices have at most
one common neighbor by the four-kernel result. With \(a_0,b_0\)
vertices on the two sides this gives
\(\sum_v\binom{\deg(v)}2\le\binom{a_0}2\) on the right.
Cauchy–Schwarz bounds the edge count by \(b_0+a_0\sqrt{b_0}\).
Summing the four residue classes and then all \(j\), use
\[
    \sum_j\left(\left\lceil B_j/2\right\rceil+
       A_j\sqrt{\lceil B_j/8\rceil}\right)
         \le221\,432\,167\,447\,711 .
\]
Including the extra large-prime edges gives the stated packing
bound. All numerical upper bounds use integer comparisons or
128-bit Arb intervals.

## Controls and cost

The two [known collisions](proth_diffusion_fareycentral.md) check
the Pell and direction reconstruction from their known ratios.
At \(u=13\) the kernel is 360,797 and the scale is one.
At \(u=19\) the kernel is 1,196,149 and the scale is 58.
Both primitive directions agree with Gauss reduction.
The replay also checks 409 synthetic rational recoveries.
At each of \(u=256,1024,4096\) it tries 300 small eligible
kernels. Respectively one, six and one pass the numerator and
odd-denominator tests, with none surviving normalization.

The final low-priority one-thread M4 replay took 0.6052 internal
CPU seconds, 0.70 seconds elapsed, 0.61 user seconds, 0.07 system
seconds and 590,692,352 peak resident bytes. An earlier small
replay used 0.0700 CPU seconds and the lift pilots through
33,554,432 bits took about 0.18 CPU seconds in total. GPU and
Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareygaps.py
~~~
