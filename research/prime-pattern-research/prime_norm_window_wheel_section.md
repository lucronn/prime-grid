# An exact cyclic lift of the wrapped replies

## Protocol · 2026-12-20

Use the [long affine line](prime_norm_window_wheel_wrap.md)
without upper-wheel screening. Retain all signed sites, the
original clips, \(n=2^{24}\) ranks and the same two adaptive
replies. Split both coordinates by their residues modulo
\(H=AP\), and divide the common exponent difference by \(H\).
Try a cyclic product of the two resulting unary sections and
the rank mask at period \(2^{28}J\). Compare direct integer
parity with the lifted convolution, a root-only period \(J\)
and the lifted period using unwrapped rank exponents. Test
nonunit and zero slopes, repeated labels, negative quotient
indices, both clips, and all degree-three address monomials
on miniature lines. Reject the identity on one mismatch.

The [previous normalized sections](prime_norm_window_joint_sections.md)
work with the infinite series and a theta extension. Here test
the actual finite clipped products, including all their internal
cancellations. Predict that with probability above \(1-2^{-1000}\)
over the lower residue and slope, more than half of all fine
residue pairs retain every primitive \(h^k\)-th root after
any nonempty rank mask. Use the two independent estimates below.

* Count collisions of divided quadratic sums modulo \(h^{k-1}\)
  before drawing the lower residue. Include the case of equal
  horizontal indices. Then charge intersections with translated
  copies for every possible rank pair under one random slope.
* Check the degree of the repeated-prime cyclotomic field by
  lifting the order of two. For a small repeated prime test
  nonvanishing in the binary polynomial ring, as well as a
  deliberate dependence with all terms in the same low class.
  Test exact collision incidence bounds over small complete
  residue sets and slopes.

Price literal sections, dense field arithmetic and an explicit
transform after grouping by binary Frobenius. Check the
previous \(2^{67}\)-bit annual traffic allowance and the
acquisition margin on the 24-bit line. A rank or degree bound
must specify which representations it excludes. No change of
prime rate or proof budget. Use tiny low-priority single-thread
controls only. No target candidate, training, holdout, GPU
or cloud calculations.

### Alternative odd period before the first replay

For \(J=2^m-1\) with prime \(m\) in the indicated bit range,
the orbit length at a nontrivial \(J\)-th root is just \(m\).
Count active orbits rather than the field size. Try freeing
every odd residue in the two unary sections, retaining only
the dyadic pair, or freeing some low bits as well. Keep \(P\)
in the target exponents. At twice the lift length bound the
whole Laurent span, then use the rank of all cyclic translates
of the resulting product against its number of terms. Check
the repeated-root rank formula and the loss from counting
each orbit at full multiplicity on tiny binary products.
Keep this calculation separate from the parity after summing
all residue pairs.

### Scalar correction after the first replay

The first run verified the cyclic identities and the rank controls.
Nonzero field values can still have zero trace at the requested
coefficient. Test explicit cancellation of the primitive trace on
a nonzero low residue. As a different pruning test, retain the true
annulus and all low repeated-prime digits through the largest power
at most \(2^{6300000}\). Predict that every eligible fine class
still has admissible points for each rank, by a unit derivative in
at least one direction. Check all local maps at three small prime
powers including singular directions and a retained real rectangle.

## Result

One dyadic lift makes the cyclic product exact. On the original
period a support search using the real annulus and up to
6,300,000 bits of the repeated prime **keeps every eligible
residue pair**. With draw failure below \(2^{-20000000}\),
more than half the pairs retain every primitive repeated-prime
Fourier value for every nonempty mask. One such field element
in a full binary basis requires over \(2^{69615682}\) bits.

For \(J=2^m-1\) with prime \(m\), a different obstruction
survives after merging all odd residue classes in both inputs.
Even when retaining just 80,000,000 of the dyadic bits, one
such product has **more than \(2^{268952}\) active binary
orbits** in the exact lifted ring. Both results price explicit
representations of section inputs. A direct scalar identity
could avoid them.

### Exact constant term

Take \(r=166096404,\ T=2^r,\ X=T^2,\ a=110730963,\ A=2^a\).
Write \(P\) for the product of primes from 5 through \(2^{25}\)
and \(W\) for the extension through 105,250,000. In the
[wrapped sampler](prime_norm_window_wheel_wrap.md) put
\[
 h=33554393,\quad M=Wh^k,\quad 2^{221461813}\le M<2^{221461838},
 \qquad H=AP,\quad J=M/P .
\]
Choose \(c<P\) uniformly among the passing residues and \(v,w\)
independently uniform modulo \(J\). Define
\[
 B=(X+12A-16)/72+Ac,\qquad
 r_i=(v+wi)\bmod J,\qquad t_i=B+Hr_i,\quad i<2^{24}.
\]
Here \(i\ge0\) and the remainder is nonnegative. The signed
site functions \(f(x)=2x^2+x,\ g(z)=9z^2-2z\) are individually
clipped to \([0,X/32)\). Each mark is the parity of all sites
at \(f+g=t_i\). A query uses arbitrary binary \(\mu_i\),
including the two affine column masks and their selected row
bit products. No low-degree assumption is needed for the lift.

Fix \(0\le x_0,z_0<H\) with \(f(x_0)+g(z_0)=B\bmod H\).
Let \(I,K\) consist of all integer shifts keeping the
respective unary in its clip, including negative shifts. Put
\[
 \begin{aligned}
 b_0&=(f(x_0)+g(z_0)-B)/H,\\
 F(t)&=(4x_0+1)t+2Ht^2,\\
 G(u)&=(18z_0-2)u+9Hu^2,\\
 C(Z)&=Z^{b_0}
       \left(\sum_{t\in I} Z^{F(t)}\right)
       \left(\sum_{u\in K} Z^{G(u)}\right)
       \left(\sum_i\mu_i Z^{-r_i}\right).
 \end{aligned}
\]
Compute over the binary field modulo \(Z^{2^{28}J}-1\).
Each term has exponent \((f+g-t_i)/H\), strictly between
\(-X/(16H)\) and \(X/(16H)\). Since \(HJ\ge X/2^{32}\),
only genuine equalities contribute to the constant term.
Summing over the eligible pairs gives the exact reply. The
rank exponent requires the factor
\[
             Z^{-v-wi} Z^{J\lfloor(v+wi)/J\rfloor}.
\]
The second factor can be dropped at period \(J\), where
the real annulus must instead be imposed separately. The
larger period enforces the ordinary equality and retains
the carry. This includes zero slopes and repeated labels.

### No support pruning at early powers

Write \(Q=h^\ell\le2^{6300000}\). On a passing class
\(72B+17\) is a unit at \(h\), and
\[
 72(f(x_0)+g(z_0))+17
       =9(4x_0+1)^2+8(9z_0-1)^2 .
\]
Thus \(4x_0+1\) or \(18z_0-2\) is a unit at \(h\).
In the corresponding variable the divided quadratic permutes
the residues modulo \(Q\), since each difference is its
index difference times a unit. This proof allows the other
derivative to vanish.

The real rectangle
\[
 T/12\le x<T/12+T/2^{35},\qquad 0\le z<T/2^{20}
\]
lies inside both clips and \(B\le f+g<B+HJ\). Indeed
\(B-X/72<H<T/12\), and \(f(T/12)=X/72+T/12\).
The upper excess over \(X/72\), divided by \(X\), is below
\[
  (1/12+2^{-35})/T+2^{-35}/3+2^{-69}+9\cdot2^{-40}
       <2^{-32}.
\]
Each side exceeds \(2^{65000}HQ\), by
\(P<2^{49000000}\). Choose either allowed shift in the
other direction, then solve in the unit direction for any
desired \(r_i\bmod Q\). For **every** eligible residue pair
and **every** rank, there are points in the true annulus
passing this congruence. The points need not have the right
full level. An emptiness test at this precision eliminates
zero pairs. Counting their parity would require more information.

By the [unit-conic count](prime_norm_window_wheel_ranktag.md)
there are \(H\Gamma_P\) pairs at each passing \(c\), where
\(\Gamma_P=\prod_{p\mid P}(1-(-2/p)/p)>1\) by the
[small-wheel coefficient](prime_norm_window_annuli.md).
Indeed the dyadic horizontal polynomial permutes the residues
given the other coordinate. The odd prime counts multiply
by CRT. Since \(P>2^{48397931}\), even one bit per retained
pair exceeds \(2^{159128894}\) bits.

### Distinct support on the repeated-prime factor

Put \(E=h^{k-1}\). From \(W<2^{151846106}\) and \(h<2^{25}\),
\[
                       E>2^{69615682}.
\]
All clipped coordinates have absolute value below \(T/2\).
For each direction put every possible shift in the common
integer interval \([-2^{6967511},2^{6967511})\) of length
\(L=2^{6967512}\), using \(H>2^{159128894}\).

First count over all \(x_0,z_0<H\) with
\(f(x_0)+g(z_0)\equiv B\bmod A\). Each pair determines
a unique \(c\bmod P\), which may fail the screen. Fix two
different shift pairs \((t,u),(t',u')\). Equality
\[
 F(t)-F(t')+G(u)-G(u')=0\bmod E
\]
holds on at most \(H\) base pairs. If \(t\ne t'\), fixing
\(z_0\) fixes \(x_0\bmod A\). The displayed equation then
fixes at most one class modulo \(E/\gcd(E,t-t')>E/L>P\).
Since this modulus is odd, at most one \(x_0<H\) works.
If \(t=t'\), the equation instead fixes \(z_0\) modulo
\(E/\gcd(E,u-u')>P\), as \(h\) is prime to 18. At most
\(A\) values of \(z_0\) remain, each allowing \(P\) choices
of \(x_0\).

There are fewer than \(L^4\) shift quadruples, and
\(\varphi(P)>P/16\) choices of a passing \(c\). Therefore
the expected fraction of bad eligible pairs at a random
passing \(c\) is less than
\[
          HL^4/(\varphi(P) H\Gamma_P)<2^{-20527879}.
\]
This counts collisions even outside the clips. For different
ranks \(i,j\), the difference \(r_i-r_j=w(i-j)\bmod E\)
is uniform modulo \(E\), since \(0<|i-j|<h\).
Regardless of \(v\), a union bound over all ordered rank
pairs and all shifts adds less than
\[
                   L^4\,2^{48}/E<2^{-41745586}.
\]
Markov's inequality now puts the probability of at least
half the eligible pairs being bad below \(2^{-20000000}\).
On every good pair the complete three-factor expansion has
all its exponents distinct modulo \(E\) even with every
rank present. Taking any nonempty subset preserves this,
so adaptive queries require no union over masks.

### Every primitive value survives on a good pair

Trial division verifies primality of \(h\), and
\[
                2^{h-1}\bmod h^2=223428166907599\ne1 .
\]
For \(d=\operatorname{ord}_h(2)\), this implies
\(h\parallel 2^d-1\). The binomial expansion on raising
to \(h\) increases the valuation by exactly one. Raising
to any positive exponent coprime to \(h\) leaves it fixed.
Consequently \(\operatorname{ord}_{h^k}(2)=dE\).
For any primitive \(h^k\)-th root \(\alpha\) in characteristic
two, the binary field degrees of \(\alpha,\alpha^E\) are
\(dE,d\). The powers \(1,\alpha,\ldots,\alpha^{E-1}\)
are independent over the field generated by \(\alpha^E\).
Distinct exponents modulo \(E\) thus give a nonzero sum
at every such \(\alpha\), including for negative exponents.
Every unary section is nonempty by the rectangle argument.

One complete coordinate vector in this field costs
\(dE>2^{69615682}\) bits. This rules out materializing
even one full-basis value on a good pair. Compressed
expressions and the trace at a single coefficient have
different costs. For instance a primitive 25th root
\(\alpha\) gives a nonzero \(\alpha^j\) for every \(j\),
yet the binary trace vanishes for 21 of the 25 exponents.
The replay computes these cancellations explicitly.

### Short binary orbits on a different period

Now suppose \(J=2^m-1\) with \(172461813\le m<2^{28}\)
prime. Keep \(H=AP\) and the same rank construction, within
the label and clip bounds. Every prime divisor of \(J\)
has order \(m\) for 2 and hence exceeds \(m\). Thus
\((J,P)=1\), and for any nonzero slope the \(r_i\)'s
are distinct. The exceptional slope has probability \(1/J\).

Merge all odd residue classes and optionally some dyadic
bits. Fix only \(x_0,z_0\bmod S\) with \(S=2^s\mid A\)
and \(f(x_0)+g(z_0)=B\bmod S\). Replace \(H\) in the
two unary sections and in \(b_0\) by \(S\), and replace
the rank exponents by \(-(H/S)r_i\). The intended scalar
again uses the constant term. Take a power of two \(q\)
with \(q HJ\ge X/8\), for instance \(2^{29}\) when
\(HJ\ge X/2^{32}\). Use the cyclic ring of length
\[
                  N=q(H/S)J=2^b P J.
\]
The entire Laurent span is less than \(N\), since the
original differences lie strictly between \(-X/16\)
and \(X/16\) before dividing by \(S\).
The product in this ring is nonzero for every nonempty
mask. Each unary polynomial is nonempty and has distinct
exponents by the factorizations of \(f(x)-f(y)\) and
\(g(x)-g(y)\) over integers. Each has a unique leading
term, as does the rank polynomial. The Laurent product
therefore has a unique leading contribution which cannot
wrap into another. The number of occupied coefficients
is at most the number of terms
\[
                  D_*=2^{2(r-s)+24},
\]
using the signed interval \([-T/2,T/2)\) before the clips.

For a nonzero cyclic polynomial of support \(D\), let
\(\rho\) be the binary rank of its translates. A basis
of \(\rho\) translates covers all positions, giving
\(\rho D\ge N\). This uses no Fourier inversion at even
length. Also \(\rho=N-\deg\gcd(C,Z^N-1)\) by polynomial
division. The distinct irreducible factors of
\(Z^{P J}-1\) are the binary Frobenius orbits. Each
appears with multiplicity \(2^b\) at length \(N\).
Call an orbit active when its factor to full multiplicity
does not divide \(C\). This includes vanishing root values
with some nonzero higher coefficient. Each degree is at
most \(mP\), since the order of 2 modulo \(J\) is \(m\)
and the order at the odd wheel divides \(\varphi(P)\).
Each active orbit contributes at most \(2^b mP\) to
\(\rho\). Thus the number \(V\) of active orbits obeys
\[
      V\ge\frac{J}{m D_*} > 2^{172461813-1-28-2(r-s)-24}.
\]
The exponents
are 61,730,878 for \(s=110730963\) and 268,952 for
\(s=80000000\). These bounds apply even after all
cancellations inside one such dyadic pair. They do not
assert that the sum across different dyadic pairs has
the same support, or that a selected trace needs all
active orbits.

### Cost and checks

The [two-reply calendar](prime_norm_window_wheel_wrap.md)
allows 20,052,321.88 seconds including mask preparation,
transfers, empty answers and decoding after 75 reserve
days, 9,400 setup seconds, .0010003 per rank, one CPU
second and 4,999,094.86 projected T4 seconds for the
proof and independent replay. Even a full year at
320 GB/s transfers fewer than \(2^{67}\) bits. Both
the early class walk and explicit orbit expansions miss
this limit. The lift gives no credited discovery-time
reduction. Neither experiment uses a predictive model.
The scalar operation still worth testing is a direct
trace contraction before storing the orbit values or
separating the coordinate residues.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_section.py
~~~

The [replay](prime_norm_window_wheel_section.py) matched
5,136 monomial replies on 728 miniature draws, counting
both section choices, with 36 nonzero nonunit and 88
zero slopes. The toy lift was eight at the smaller
clip ratio. Dropping it changed 2,360 replies. Omitting
the wrap correction changed 1,856. Of 100 base pairs,
49 passed the complete low collision test. One fixed
shift quadruple hit at most two pairs. The 150 slope
equations, 381 primitive-root checks, 1,032 direction
maps and 130 cyclic ranks passed. The latter included
62 instances where a simple root vanished but its
full repeated factor survived. Two timed local runs
used .27 CPU and .70 wall seconds in total, with peak
RSS 17,973,248 bytes. The physical bounds are analytic
and await independent review.
