# Contracting the cubic from both ends

## Protocol · 2026-12-19

Use the [one-pole family](quadratic_line_radius_strip_singular_port.md)
and the full [decoder input](quadratic_line_radius_strip_singular_descent.md).
Test the following predictions before extrapolating any savings.

* A single ternary section per interior edge, computed by binary
  Pascal transforms, a permutation and shifts, should give all
  endpoint seeds. Dropping either the Jacobian or the second
  endpoint term should give some errors. Check every seed by
  a separate odd-square calculation and every output against
  complete Lucas composition. Check the scalar by direct row
  parity. Reject a proposed equality on its first discrepancy.
* Use all centers \(A=1792\bmod2304\) with \(3^s+13\le A\le 25000\)
  and \(3^{s-2}2^{v_2(A)}>(A-3^s-13)/3\). Use \(s=3,5\)
  then held-out \(s=7,9\). A second unfiltered pass tests
  where removing the large endpoint unit can change the answer.
  These are comparisons of exact functionals. No prime ranking,
  training, wheel or extrapolation from the frequency of ones.
* Predict a linear-space all-output transform by splitting
  the low binary digit of the index. Test against independent
  submask sums on arbitrary inputs of every length through 257,
  then near powers of two through 4097, seed 194023. Test the
  exact unused input positions through 65,536 by a separate
  reachability recurrence. Estimate production bounds by integers
  and charge all data needed to initialize the transform. Use
  one low-priority local thread. No production-sized powers.

Before the first replay add a comparison at every edge with a
second recurrence proposed by the independent Fermat-kernel
researcher. Strip a known power of \(1+x\) to leave only
one class modulo eight. Require agreement including the end
of the cone. Independently check the tilted triangular
transform on the same arbitrary vectors with a contiguous
in-place masked shift at each bit, and verify the unused
positions by the binary weight of their index plus three.

## One coefficient at the bottom

Use the notation of the [elliptic change](quadratic_line_radius_strip_singular_curve.md)
and the [two-step identity](quadratic_line_radius_strip_singular_fermat.md).
Work over the binary field with
\[
 B=3^s,\quad s=209590315,\quad R=B/9,\quad r=s-2,
 \quad 2^K>A,\quad L=0\bmod 2^K,\quad M=(L-A)/B,
 \qquad d=(L-13)/3.
\]
Here \(M\) is a positive integer, \(2^{48}\mid M\)
and \(A=1\bmod3^{69863447}\). Put
\[
 z=P^3,\quad H(z)=1+(1+z)^{1/3},\quad
 h(x)=H^{\langle-1\rangle}(x)=x(1+x+x^2),\quad
 f(z)=H(z)^3,\qquad W=f^{\circ r}(z).
\]
The four prefactor terms at the top give \(P^8(1+z)^{12}\).
At the other end \(g(T^{\circ2}(P))=P^9(1+P^3)\).
Consequently for every required \(j\)
\[
 C_j=[z^d](1+z)^{12}\left(W^3(1+W)\right)^{M+1+8j}.
\]
The order of \(W\) is \(R\), and the maximum slack is
\[
 N_0=d-3R(M+1)=(A-B-13)/3 < R2^{48}.
\]
Thus \((1+W)^M\) contributes only its constant. The
predicted need for two consecutive powers at the endpoint
was too pessimistic. Since \(d\) is odd, the extra term from
\(1+W\) vanishes. Its exponent of \(W\) is even and the
remaining factor is a square. The shortened problem is
\[
 E_v=[z^d](1+z)^{12}W^{3(M+1)+8v},\quad
 V=\left\lfloor\frac{3(A-B-13)}{8B}\right\rfloor,\quad
 \boxed{C_j=\bigoplus_{k\subseteq j}E_{3j+k}} .
\]
Set \(E_v=0\) above \(V\). The sum uses the binary
submasks of \(j\) by Lucas. A scalar needs just \(E_0\).
For \(J=\lfloor(A-B-5)/(8B)\rfloor\) one has
\(3J\le V\le3J+2\) in production. In fact the remainder
\(A-B-5-8BJ\) is \(-4\bmod3^{69863447}\), hence at least
eight. The transform has full row rank on arbitrary input
bits, since the distinct first terms are \(E_{3j}\).

## Obtaining the seeds by a transposed cubic

Write \(d_i=\lfloor d/3^i\rfloor\),
\(\gamma_i=3^{r-i}3(M+1)\) and \(N_i=d_i-\gamma_i\).
Keep a series \(\ell_i\) through degree \(N_i\) with
\[
 [z^d](1+z)^{12}G(f^{\circ i}(z))
       =[z^{d_i}]\ell_i(z)G(z)
 \qquad\text{for }\operatorname{ord}G\ge\gamma_i .
\]
Initially \(\ell_0=(1+z)^{12}\). Let \(\Lambda_{3,a}\)
retain degrees \(3j+a\) and send them to \(j\).
Changing variables by \(z=h(x)\), including \(h'=1+x^2\),
gives exactly
\[
 \ell_{i+1}=\Lambda_{3,d_i\bmod3}
  \left[(1+x^2)(1+x+x^2)^{-d_i-1}\ell_i(h(x))\right].
\]
Indeed the remaining test function becomes \(G(x^3)\)
in this change of variable. Missing terms of order above
\(N_i\) stay outside the new precision
\(N_{i+1}=\lfloor N_i/3\rfloor\).

### Only one class modulo eight is needed

The independent Fermat-kernel calculation suggested
the following stronger invariant. Let
\[
 \delta_i=N_i\bmod8,\quad n_i=\lfloor N_i/8\rfloor,\qquad
 (u_i,p_i,q_i)=
 \begin{cases}
 (1,4,1)&i\ \mathrm{even},\\
 (3,6,0)&i\ \mathrm{odd}.
 \end{cases}
\]
Since \(\gamma_i=u_i\bmod8\), define
\(b_i=(d_i-\delta_i-u_i)/8\). Then
\[
 \ell_i(z)=z^{\delta_i}(1+z)^{p_i}A_i(z^8)
         \pmod{z^{N_i+1}},\qquad
 A_0(t)=1+t,\quad b_0=(L-16)/24 .
\]
The starting residue is zero since \(A-B-13=0\bmod8\).
Use the following recursion at precision \(n_i\), inclusive.
\[
 \begin{aligned}
  3b_{i+1}+\rho_i&=b_i-q_i,\quad 0\le\rho_i<3,\\
  A_{i+1}(t)&=\Lambda_{3,\rho_i}
     [(1+t)^{2-q_i}(1+t+t^2)^{-b_i-1}A_i(h(t))].
 \end{aligned}
\]
To check it, put \(D=1+x+x^2\). The factor outside
\(A_i(h(x)^8)\) before the section is
\[
 x^{\delta_i}(1+x)^{2+3p_i}D^{\delta_i-d_i-1}
   = x^{\delta_i}(1+x^3)^{p_{i+1}}
       [(1+x)^{2-q_i}D^{-b_i-1}]^8 .
\]
Now \(\rho_i=n_i\bmod3\), since
\(\gamma_i=3\gamma_{i+1}\) and \(3u_{i+1}-u_i=8q_i\).
The low factor \(x^{\delta_i+8\rho_i}\) becomes
\(x^{\delta_{i+1}}\) after taking the required section.
The remaining powers of eight commute with extraction
at the indicated residue. This proves the invariant.
At the odd last index \(r\) the whole stream is
\[
                  E_v=[t^{V-v}]A_r(t),\qquad n_r=V .
\]
The coefficients are consecutive in reverse order.
Only the last coefficient is needed until the first odd row.

### Exact cost of a dense implementation

For a power of two \(w>n_i\), the unit exponent can be
reduced modulo \(w\) by Frobenius, and each remaining
set bit needs just two shifted additions for the trinomial.
For the substitution, shift the input polynomial by one
using the [packed Pascal transform](quadratic_line_radius_strip_difference.py),
permute the coefficients by \(j\mapsto3j\bmod w\) and
shift by one again. Indeed the intermediate variable
is \(1+t\), whose \(w\)-th power equals one modulo \(t^w\).
Shifting twice without the permutation gives the identity.
The implementation truncates at \(n_i\) before the section.

Taking the smallest such \(w\) at each step costs
\(O((n_0+1)\log(n_0+2)+s)\) binary operations for this
dense circuit with the exponent digits supplied. This
counts two Pascal sweeps, reindexing, shifts and thinning.
The scalar and vector both face the initial width
\(n_0+1=\lfloor(A-B-13)/24\rfloor+1>2^{332192822}\).
Here \(B>2^{332192789}\) and
\(A/B>(2^{19}-1)^2+3^{13}/2\). The eightfold reduction
does not make the initial allocation feasible. Constructing
the exponents and feeding the circuit are additional costs.
The [common-link algorithm](quadratic_line_radius_strip_singular_bridge.md)
accounts for those inputs in a different representation.

## An independent interpretation of every seed

At the formal cusp define \(P(q)\) by \(g(P(q))=F(q)\)
with \(F(q)=\sum_{u>0,\ u\ {\rm odd}}q^{u^2}\). Then
\[
 P(q)=\sum_{u>0,\ 3\nmid u}q^{u^2},\qquad
 D_0=P+P^4=F(q)+F(q^9).
\]
The second equality follows by adding \(g(P)\) and
\(P^9(1+P^3)=F(q^9)\). The first follows by summing
the fourth powers of \(D_0\) and using the unique odd
part of each positive integer. Also \(T(P(q))=P(q^3)\),
and \(qP'(q)/P(q)=1+P(q)^3\).

Apply this substitution to the original seed with the
permitted extra factor \(1+W\). Lifting from \(z=P^3\)
to \(P\) and including the logarithmic derivative produces
\(D_0^{13}\), since \(3d=L-13\) and the large unit to
power \(-L\) drops out. The remaining
\(P(q^R)^{9M}\) can be replaced by \(q^{BM}\) since
the first possible relative correction is at least
\(3R2^{48}>A-B-13\). Thus
\[
            E_v=[q^A]D_0^{13}F(q^B)P(q^R)^{24v}.
\]
On exponents \(1\bmod3\), \(F^5\) is precisely
\(D_0^{13}\). To see this, write \(F=D_0+F(q^9)\)
and use \(F(q^9)=P^8D_0\). Only the two cross terms
survive the projection and their sum is
\(D_0^5(P^{32}+P^8)=D_0^{13}\).

With \(t=q^{24R}\), the last factor in the formula
is the \(v\)-th power of
\(\tau(t)=\sum_{3\nmid u,v',\ u,v'>0}t^{(u^2+2v'^2)/3}\).
Its leading term is \(t\). For \(0\le k\le V\) put
\[
 D_k^*=[q^{A-B-24Rk}]F(q)^5,\qquad
 T_0(t)=\sum_{a\ge0}t^{3a(a+1)/2}.
\]
Then \(E_v=\sum_k D_k^*[t^k]T_0(t)\tau(t)^v\).
This matrix is triangular with all diagonal entries one.
Thus the entire seed vector encodes all \(V+1\) staggered
marker bits. It is a costly input to obtain from individual
markers. The scalar is a single sum over the original
262,144 positions. This argument makes no independence
assumption on the markers, and yields no lower bound on
an algorithm that evaluates only the required sums.

## Synthesis from a supplied seed stream

At stride \(D=2^b\), simultaneously make the updates
\[
 E_v\ \gets\ E_v+E_{v+D}
 \quad\text{if}\quad (3^{-1}v\bmod 2D)\ge D.
\]
Proceed from the least significant bit up to the highest bit
of \(J\). The source condition is complementary to the
destination condition, so one can update in place. In each
block of \(2D\) positions, for \(0\le h<D\), select offset
\(h\) if \(3\mid h+D\), and \(h+D\) otherwise. This follows
by lifting the offset by zero, one or two multiples of \(2D\)
to a multiple of three. Thus contiguous word masks suffice.

Gather positions \(3j\) at the end. In the reverse expansion
at bit \(b\) every address equals \(3j\) plus a multiple
of \(2D\) from higher bits. Thus the optional increment
\(D\) occurs exactly when bit \(b\) of \(j\) is one.
This proves the formula for \(C_j\). Equivalently, split
on the least significant bit of \(j\), supply the even
branch with \(E_{2v}\) and the odd branch with
\(E_{2v+3}+E_{2v+4}\), then interleave the results.

### Exactly 359 unused seed positions

An index \(v\le V\) occurs somewhere if and only if
\(v=3j+k,\ k\subseteq j\). Any representation already
has \(j\le J\). For \(n=v+3\), the missing values of \(n\)
are exactly
\[
          2^a,\qquad 2^a(1+4^b),\qquad a\ge0,\ b\ge1
\]
within \(3\le n\le V+3\). For the proof extend the missing
set to \(n=1,2\). An even \(n\) is missing exactly when
\(n/2\) is missing. For \(n=2m+1\ge3\) both \(m\) and
\(m+2\) must be missing, by the low-digit choices \(0,3,4\)
for \(v\). Check \(n=3\) directly. In the proposed set two
odd numbers cannot differ by two. For even \(m\) we therefore
need consecutive missing numbers \(m/2,m/2+1\). The pairs
are \(1,2\) and \(4^b,4^b+1\) for \(b\ge1\). Indeed the
other even neighbor \(4^b+2\) has two binary ones at odd
distance. These pairs produce exactly \(1+4^b\) for \(b\ge1\),
proving the list by induction.

The [replay](quadratic_line_radius_strip_singular_pascal.py)
counts 359 holes at both ends of the production interval,
hence everywhere between. Their number is negligible for a
method reading individual \(E_v\) bits. If the full stream
is supplied, packed storage is at most **12,884,927,470
bytes**, plus buffer space. At most 36 passes scan
432.001 logical GiB of destinations before the stride-three
gather. At an assumed .25 logical GiB/s that is about
1,729 seconds plus setup, gather and transfer. This is
a sensitivity for native streaming, and must be included
in the vector price. The test code uses small Python
integers and constructs the masks explicitly.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_pascal.py
~~~

| Heights | Rows | Odd | Interior steps | Seeds | Seed ones | Outputs | Output ones |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3, 5 | 12 | 7 | 32 | 271 | 125 | 94 | 43 |
| 7, 9 | 13 | 5 | 71 | 29 | 11 | 16 | 6 |

Every compressed step agreed with the uncompressed step.
All seeds matched the independent odd-square formula and
all outputs matched Lucas composition. Every scalar matched
the direct row sum. Dropping the Jacobian changed 139 seed
bits. Dropping the second endpoint term changed **zero**,
leading to the parity proof above. On the ten rows outside
the stated slack bound, dropping the large unit produced
159 wrong outputs. Both synthesis methods matched all
18,821 outputs of 269 arbitrary inputs, with 9,308 ones.
The reachability check found exactly 72 holes at width
65,536. The M4 run took .24 CPU seconds, .27 wall seconds
and 32,669,696 bytes peak RSS. No production powers, GPU,
training or cloud computation.

The [annual model](quadratic_line_radius_strip_singular_descent.md)
still requires all 50 scalar calls and the extra vector
inside 16,144,112–17,158,332 seconds including seed
acquisition. This experiment supplies no measured price for
the initial contraction and no increase in discovery odds.
