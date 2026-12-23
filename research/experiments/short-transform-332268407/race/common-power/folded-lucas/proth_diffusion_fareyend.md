# Removing both endpoints of the four-height triangle

At \(L=83\,048\,203,\ Y=2^L\) consider the
[unshifted coordinate below \(28N\)](proth_diffusion_borrowtheta.md)
in one candidate's calculation. All endpoints and mixed terms
in the [layer expansion](proth_diffusion_fareylayers.md) can be
evaluated or absorbed into symmetric corrections. Only sums of
the following form remain. Use hexadecimal masks with bits in
order of the absolute odd residues \(1,3,\ldots,15\bmod32\).
Write \(b_*(a)\) for the mask of \(a\) and use
\(\langle x,y\rangle\) for parity of intersecting bits.
[Endpoint and whole-triangle replay](proth_diffusion_fareyend.py)

For positive odd \(b,D\), put \(A=(b^2+pW^2)/D\) and take
\[
 S_p(g,W;m)=
 \bigoplus_{\substack{D\mid b^2+pW^2\\2b<gD,\ gb<A}}
           \langle b_*(A-gb),m\rangle .
\]
The sum runs over both \(b,D\). Equivalently these are positive
definite forms with diagonal \(A,D\), off-diagonal \(-b\)
and determinant \(pW^2\). The two inequalities imply \(b^2<pW^2\).

For \(p=1,3,5,7\) write
\[
 U_p(Y)=S_p(4,Y/16;\mathtt{81})\oplus S_p(8,Y/32;\mathtt{66})
                 \oplus S_p(4,Y/32;\mathtt{66}).
\]
The target coordinate is exactly
\[
 \boxed{1\oplus\mathcal T(8T)
     =\bigoplus_{p\in\{1,3,5,7\}}
        \left(U_p(Y)\oplus
        \bigoplus_{r=2}^{55\,365\,462}
           S_p(2^r,Y/2^r;\mathtt{01})\right).}                 \tag{1}
\]
The first layer of a direct divisor replay alone scans on the
order of \(2^{83\,048\,201}\) possible numerators. A fast
evaluation of this coordinate and the complete screening bit
remain open.

## The mixed formula holds at every absolute label

In the [eight-translation proof](proth_diffusion_fareycorrelate.md)
the expression for a mixed row's label is bilinear in the two
edge index pairs. Testing the absolute label \(a\) amounts to
testing label one after dilating the first pair by \(a^{-1}\)
modulo 32. Normalizing an edge by signed rotation preserves
the crossing table. Thus the translated form at this label is
\(\mathscr B_p(\sigma_{a^{-1}}x,y)\). The certificate proves
that the subspace is closed under every odd dilation and both
dual functionals are invariant. The translated pairing therefore
has the same value at every absolute label. Any even number of
selected labels gives zero when \(256\mid W\). If \(W\mid2g\),
exchange of the two product factors gives zero at every label
directly.

## Inverting an endpoint

Let \(R_s\) permute absolute labels by multiplication by the odd
unit \(s\). For \(V=(1,0)\) and the
[self crossing masks](proth_diffusion_fareycross.md) at height \(p\),
define
\[
 F_p(W;f)=
 \bigoplus_{\substack{0<u<W\\u\equiv1\bmod4}}
     \langle H(V,(u,W)), f(u)\rangle,
 \qquad
 f_j(u)=b_*((1+ju)^{-1})\oplus b_*((1-ju)^{-1}).
\]
The original endpoints at \(g=4,8\) are \(F_p(Y/j;f_j)\)
for \(j=4,8\). The only other weight needed is the constant
\(f_*=\mathtt{66}\). All further original endpoints vanish
since \(1+ju\equiv1-ju\bmod32\) for \(16\mid j\).

Exchange the first product factors in the positive count
\(ab+cd=pW^2\), with \(c/a=u\bmod W\) and \(W\mid c+d\).
This takes \(u\) to its inverse and \(a\) to \(b\equiv u^2a\bmod W\).
In this step \(32\mid W\). In a nonfixed pair choose the unique
\(u=1+gt\) with \(g=2^i,\ i\ge2,\ 0<t<W/g,\ t\equiv1\bmod4\).
Measured at the absolute label of \(ua\), the combined weight is
\[
                 m=R_u f(u)\oplus R_{u^{-1}} f(u^{-1}).
\]
The following table depends only on arithmetic modulo 32.

| Source | \(g=4\) | \(g=8\) | \(16\mid g\) |
|---|---|---|---|
| \(f_4\) | 81 | 66 | 00 |
| \(f_8\) | 66 | 00 | 00 |
| \(f_*\) | 00 | 00 | 00 |

Apply the [same cut](proth_diffusion_fareylayers.md) at
\((t,W/g)\) to each nonzero entry. The symmetric term gives
\(S_p(g,W/g;m)\). The mixed term vanishes because both masks
have even weight and \(W/g\ge Y/32\ge256\) for \(L\ge13\).
After the second endpoint's substitution \(t'=t/(1+gt)\)
modulo \(W/g\), the new endpoint weight at index \(t\) is
\[
       R_{(1+gt)^{-1}}m\oplus R_{(1-gt)^{-1}}m.
\]
For \(g=4,\ m=\mathtt{81}\) this is \(f_*\). For \(m=\mathtt{66}\)
it is zero at both \(g\)'s. Hence only fixed residues can
contribute to the next endpoint sum.

## Fixed residues for an arbitrary endpoint mask

The fixed residues in \(u\equiv1\bmod4\) are \(1,1+W/2\).
At each, \(a\ne b\) cancels in pairs by exchange since
\(a\equiv b\bmod W\). Put \(M=W/2\ge32\). On the diagonal use
\[
       a=b=AM+e,\quad c=CM+e,\quad d=DM-e,\quad
       0<e<M,\quad e\text{ odd},\quad A,C\ge0,\quad D\ge1 .
\]
As in the [original fixed count](proth_diffusion_fareyfixed.md),
\[
        2A+D-C=\lambda M,\qquad A^2+CD+\lambda e=4p.
\]
The first equation implies \(C+D\) even. The fixed residue
is \(1+(C-A)M\bmod2M\).

* At \(\lambda=0\) one has \((A+D)^2=4p\). For each such
  solution every absolute odd class occurs \(M/16\) times,
  an even number.
* At \(\lambda>0\), if \(C>0\) then
  \(2A+D-C\le A^2+CD+1\le28<M\), impossible. Thus
  \(C=0,\ D=\lambda M-2A,\ \lambda e=4p-A^2\).
* At \(\lambda<0\) put \(e'=M-e,\ A'=A+1,\ C'=C+1,\ D'=D-1\)
  and \(\lambda'=-\lambda\). Then
  \(C'-2A'-D'=\lambda'M\) and
  \(A'^2+C'D'+\lambda'e'=4p\). Since \(C'\ge M\), this forces
  \(D'=0,\ C'=\lambda'M+2A',\ \lambda'e'=4p-A'^2\).

The last two branches pair at \(A=A'>0,\ e=e',\ \lambda=\lambda'\).
Indeed \(A\le5,\ e\le28\) make both solutions valid, with the
same fixed residue and absolute mark. What remains is \(A=0\)
in the positive branch at \(u=1\), once for each odd divisor
of \(4p\). Thus the two masks in order are \(D_p,0\), where
\(D_p=\mathtt{01},\mathtt{03},\mathtt{05},\mathtt{09}\) in
height order. At one, \(f_4\) selects 11 and 13, \(f_8\)
selects 7 and 9, and \(f_*\) selects 3, 5, 11 and 13.

## Constants and checks

Together these give
\[
 \begin{aligned}
 E_{4,p}&=[p\in\{3,5\}]\oplus S_p(4,Y/16;\mathtt{81})
                          \oplus S_p(8,Y/32;\mathtt{66}),\\
 E_{8,p}&=[p=7]\oplus S_p(4,Y/32;\mathtt{66}).
 \end{aligned}
\]
For \(L\ge13\) the original fixed contribution is one at each
height. The original mixed term contributes only at \(p=1,g=8\).
Indeed \(W<256\) implies \(W\mid2g\) there. Across the four
heights the fixed, mixed and endpoint constants XOR to zero.
Hence \(\mathcal T(8T)\) at a general such scale is the right
side of (1) with the upper limit \(L-2\). At the target, the
[large powers](proth_diffusion_fareylayers.md) beginning at
\(r=55\,365\,463\) give one, cancelling the outer one in (1).

The replay exhausts 96 weight transitions modulo 32 and checks
24 fixed masks, 24 direct endpoints and 24 symmetric counts.
It also compares the four triangle bits against direct factorization
of each positive two-square argument by the ordinary representation
formula, independently of the crossing calculation.

| \(L\) | Arguments | Bits at \(p=1,3,5,7\) |
|---:|---:|---|
| 13 | 183,491 | 0, 0, 0, 0 |
| 14 | 378,363 | 0, 1, 1, 1 |

The final low-priority single-thread M4 replay used 1.4453
internal CPU seconds, 1.71 seconds elapsed and 34,504,704 peak
resident bytes. Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyend.py
~~~
