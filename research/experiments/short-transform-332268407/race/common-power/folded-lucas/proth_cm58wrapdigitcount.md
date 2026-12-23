# Three residue bits and the size of a digit algorithm

For the [bit-length count](proth_cm58wrapbitlength.md), reducing
the original \(d=8\) count modulo **seven** rejects every label
with exactly two distinct prime divisors. On 64 smaller inputs
this caught 26 of 27 composites. A related count modulo a 24-bit
prime gives an exact individual decision on the screened family.
The factor-free implementation took **2.197 CPU ms** for those
64 decisions, versus **0.0304 ms** for Proth. [Replay](proth_cm58wrapdigitcount.py)

Two reduced groups below have identical small residues and
opposite presence decisions. There is also an exponential
lower bound for uniform linear digit transitions computing
these residues on general odd integers. The fixed quadratic
progression is a narrower problem.

## Reducing the dimension and time

For \(a=M+l-4,\ M=332192807,\ l=28,46\), we have
\(a=2\bmod3\). Put
\[
 Z_{d,t}(n)=\prod_{q=p^b\parallel n}(q^d-1+2^t)
\]
with one maximal prime power per distinct prime. At \(d=8\),
\(t=8a=1\bmod3\). Over the field of seven elements,
\(2^t=2\) and \(q^8=q^2\), including at zero. Consequently
\[
 f(n)=Z_{8,8a}(n)\bmod7
   =\prod_{q\parallel n}(q^2+1)
   =\sum_{\substack{u\mid n\\(u,n/u)=1}}u^2\pmod7.
\]
A coprime divisor pair allocates each maximal prime power to
one side. This proves the last equality and gives a direct
evaluation with no factors supplied. For odd \(n>1\) visit
odd trial divisors through the square root, checking coprimality
before including both members of a pair. An equal pair fails
the coprimality check.

If \(7\nmid n\), let \(A\) count the \(q\) congruent to
\(\pm1\bmod7\) and \(B\) the remaining \(q\). Then
\[
                f(n)n^{-4}=2^A(-1)^B\bmod7 .
\]
For \(q^2=1\) the local ratio is two. For \(q^2=2,4\) the
identity \(q^4+q^2+1=0\) gives minus one. The prime prediction
\(f(n)=n^2+1\bmod7\) has normalized value two or minus one.
With two distinct prime divisors the only possible values are
four, minus two and one, so all fail the prediction.
Three or more distinct divisors can give a false pass.

The residues modulo 3, 5 and 17 collapse to \(n^d\) at the
original times for both dimensions since the order of two
divides eight. At \(D=2^{36}\), the two large counts reduce
modulo seven to \(\prod_q(q^4+3)\) and \(n^4\) respectively.

## An exact alternative on a single label

Take \(\ell=16776989,\ d=\ell-1,\ t=da+1\). Here
\(\ell-1=4\cdot4194247\). FLINT proved both primes and the
replay checks the two powers excluding every proper order for
two modulo \(\ell\). On the [screened inputs](proth_cm58wrapkernel.md)
all factors exceed \(\ell\). Thus
\[
       Z_{d,t}(n)=2^{\omega(n)}\bmod\ell,\qquad
                 \omega(n)\le\lfloor(M+63)/29\rfloor
                            =11454926<\ell-1 .
\]
The count is two modulo \(\ell\) precisely for one distinct
prime divisor. A label cannot be a proper power. It is nonsquare
modulo three, and for an odd power \(n=p^b\), \(b\ge3\), the
odd quotient \((n-1)/(p-1)>\sqrt n\) would have to divide the
odd multiplier \(k<\sqrt n\).

The small replay counts both members of each coprime pair as
one each, giving exactly \(2^{\omega(n)}\). On a product of
several labels this counts distinct primes across all labels.
The allocation of those factors among labels matters to
the original presence decision.

## A collision in the group readout

Take \(M=15\), \(a=17\), \(t=136\) and the following triples of
pairwise coprime labels \(n_i=1+k_i2^M\). Every prime divisor
exceeds 64. Write \(H\) for a triple's product.

| Multipliers | Prime labels | \(\lfloor\log_2 Z_{8,t}(H)\rfloor\) | Reduced modulo \(t\) |
|---|---|---:|---:|
| 65, 95, 149 | 4,882,433 | 857 | 41 |
| 77, 101, 215 | None | 816 | 0 |

Both products have six distinct prime factors and give 64 in
the alternative 24-bit test. At the three original parameter
choices the CRT observations below agree as well.

| Value | Residue modulo \(3\cdot5\cdot7\cdot17\) | Low binary digits |
|---|---:|---|
| \(H\) | 1,193 | 15 digits equal to the encoding of 1 |
| \(Z_{8,136}(H)\) | 1,546 | 30 zeros |
| \(Z_{D,17D}(H)\) | 511 | 228 zeros |
| \(Z_{D,18D}(H)\) | 256 | 228 zeros |

For an odd \(q\), \(q^8-1\) has at least five factors of two,
and \(q^{2^{36}}-1\) has at least 38 by repeated squaring.
The six local factors give the indicated precision. The replay
constructed the \(d=8\) integers by the divisor-class polynomial
and checked the CRT values independently by modular powers on
the verified prime powers. This collision concerns the displayed
residues and leaves open other choices of measurements.

## A lower bound for Cartier sections

For an integer base \(c\), write \(Q=c^e\).
A Cartier section at depth \(e\) is a function
\(j\mapsto f(Qj+b)\), \(0\le b<Q\). In a linear digit algorithm
of dimension \(s\) with one fixed transition matrix per digit,
these sections span a space of dimension at most \(s\).
Indeed each input splits into the digits of \(j\) and the
\(e\) low digits of \(b\) padded with zeros. The matrix of
outputs factors at this cut, in either digit order. The same
bound holds for a deterministic finite automaton with \(s\)
states by using its transition matrices. Use positive \(j\)
to avoid ambiguity in the leading digit.

Take \(c=7\) and work over \(\mathbf F_7\). The function \(f\)
is multiplicative on coprime arguments and is everywhere nonzero
because minus one is a nonsquare. For an odd prime \(p\ne7\)
with \(2p^2<Q\) take \(b=1,3,\ldots,2p-1\). At even \(j\) form
\[
    g_b(j)=f(p(Qj+b))-f(p)f(Qj+b).
\]
This vanishes unless \(p\mid Qj+b\). At exact valuation one
its value is
\[
       (f(p^2)-f(p)^2) f((Qj+b)/p)=-2p^2 f((Qj+b)/p)\ne0.
\]
Every \(b\) has such a witness among the positive even
\(j\le4p\). The two solutions there modulo \(p\) differ by
\(2p\), so at most one gives divisibility by \(p^2\).
Distinct \(b\) give disjoint supports. These \(p\) functions
therefore have rank \(p\). Since \(pb<Q\), all belong to
\(V+(V\circ[p])\), where \(V\) is the section space and
\([p]\) multiplies \(j\) by \(p\). Thus \(s\ge p/2\).

All needed arguments are odd and below \(3Q^2\).
Take \(e=59000000\). The elementary bounds
\(2^{14}<7^5,\ 7^{100}<2^{281}\) give \(3Q^2<2^M\) and
\(\sqrt Q>2^{82600000}\). By Bertrand's postulate choose a
prime between \(\sqrt{Q/2}/2\) and \(\sqrt{Q/2}\). A uniform
linear base-seven algorithm correct on odd numbers below
\(2^M\) consequently needs **more than \(2^{82599997}\) states**.
The replay checks all 7,921 matrix entries for \(p=89,Q=7^5\),
obtaining rank 89.

For the alternative residue take \(c=\ell\), working over
\(\mathbf F_\ell\). On general inputs the function is
\(2^{\omega(n)-[\ell\mid n]}\bmod\ell\), which is nonzero.
Here \(f(p^2)-f(p)^2=-2\) for \(p\ne\ell\), giving exactly
the same section argument. Neither residue has a bounded
linear representation of this type over all lengths.

## Computing just the three-bit test's pass bit

Even the binary sequence \(P(n)=[f(n)=n^2+1\bmod7]\) admits
no such bounded base-seven representation on all
\(n=17\bmod24\). The following rank argument works over
any coefficient field. Fix \(r=673\) and take arbitrarily
large primes \(p=1\bmod168,\ p>r\). Choose \(Q=7^e>168rp^2\)
and offsets \(b_j=1+168rj,\ 0\le j<p\). For each \(i\) choose
a prime \(u_i\) distinct from \(p,r,113\) with
\[
 u_i=1\bmod24,\qquad u_i=b_i(113p)^{-1}\bmod Q .
\]
The classes are coprime to the moduli, so Dirichlet's theorem
gives the required primes, chosen sufficiently large. Write
\(Qj_i+b_i=113p u_i\). Every \(u_i\) equals one modulo seven.

Put \(X_{ij}=Qj_i+b_j\). The arguments \(pX_{ij},rX_{ij}\)
are 17 modulo 24. Off the diagonal \(X_{ij}\) is coprime to
both \(p,r\), since the offsets agree modulo \(r\) and differ
modulo \(p\). Both multipliers act identically on the test.
On the diagonal \(pX_{ii}\) has three distinct prime divisors
and \(rX_{ii}\) has four, all one modulo seven. Their values
of \(f\) are one and two, while both prime predictions are two.
Consequently
\[
          P(pX_{ij})-P(rX_{ij})=-[i=j].
\]
Both \(pb_j\) and \(rb_j\) are below \(Q\), giving the dimension
bound \(s\ge p/2\) by two copies of the section space.
For \(p=1009,\ Q=7^{14}\), the replay found suitable \(u_i\)
with every input at most 77 bits. It checked all 1,009 diagonal
entries and one off-diagonal entry per row by factorization and
verified the offset conditions for the remaining entries.
This is an obstruction to uniform digit transitions. It permits
a method using extra relations of one fixed quadratic family.

## Computation

Across odd inputs below 5,000 the divisor formulas agreed with
factorization. The two-distinct-prime assertion covered 1,113
inputs coprime to seven. On the 64 [smaller controls](proth_cm58wrapmoment.md),
the sole false pass modulo seven was
\(2129921=73\cdot163\cdot179\). All 37 primes passed.
The timings used the common residue laws with no supplied
factors. Each is the median of three CPU samples, averaging
three sweeps per sample for the residue tests and fifty for
Proth. The modulo-seven test took 2.521 ms. A second run with
all matrix row indices strictly positive gave 5.266 ms for
modulo seven, 5.343 ms for the exact test and 0.07072 ms for
Proth, with identical ranks and decisions. This full replay
used 0.320 internal CPU seconds, 3.68 seconds elapsed and
57,262,080 peak resident bytes on one low-priority thread.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapdigitcount.py
~~~
