# Removing the signed triangle and identifying the remaining divisor cutoff

For the [zero-key coordinate below \(28N\)](proth_diffusion_borrowtheta.md)
of \(1+29\cdot2^{332192807}\), set \(k=L+1=166096402\) and
\(D_c=c2^k\). Its contribution is exactly
\[
 \boxed{\displaystyle
 1+\sum_{c=1,3,5,7}
 \#\left\{(i,m,v)>0:\ i^2+mv=D_c,\quad
              v>4m,\quad v-4m\equiv\pm1\bmod32\right\}\pmod2 .}
\]
The variables are integers. The remaining parity and the rest of
the candidate's screening calculation are open.
[Replay](proth_diffusion_unfold.py)

## A spacing identity

Work over the binary field. For odd \(0<a<16\) write
\[
 \psi_{m,a}=\frac{q^{am}+q^{(32-a)m}}{1+q^{32m}},
 \qquad h_a=\sum_{m>0}\psi_{m,a},\qquad
 G_{A,a}=\sum_{m>0}q^{Am^2}\psi_{m,a}.
\]
The first index of \(G\) is the slope. Let
\(\Theta(Q,z)=\sum_{\ell\in\mathbb Z}Q^{\ell^2}z^\ell\) and
\(K(B;Q,z)=\sum_{b>0,\ B\mid b}\sum_{-b<j\le b}Q^{b^2-j^2}z^j\).
For each divisor \(r\) of 16 put \(A=16/r\). For every positive
spacing \(B\),
\[
 \Theta(q^A,q^a)K(B;q^{16r},q^{ar})
 =G_{A,a}+\sum_{m>0}\psi_{m,a}\sum_{u\in\mathbb Z}q^{A(m-rBu)^2}.       \tag{1}
\]

Indeed set \(m=\ell+rj\) and \(d=a+32(b-j)\). The exponent is
\[
 A\ell^2+a\ell+16r(b^2-j^2)+ra j=A(m-rb)^2+md.
\]
There are \(2b\) equal terms when \(m=0\), which cancel. For each
\(m>0\) the original positive sign gives exactly \(0<d<64b\)
with residue \(a\) modulo 32. For negative \(m\) replace \(m\)
by its absolute value and \(d\) by \(64b-d\), preserving the
exponent and giving the opposite residue. Thus both residues
occur once.

Extend \(b\) to all signed multiples of \(B\) and \(d\) to
all positive integers in the two classes. The extra points with
\(b>0,d>64b\) pair exactly with the points with \(b<0\) by
\((b,d)\mapsto(-b,d-64b)\). Equality \(d=64b\) is impossible.
The unpaired correction at \(b=0\) is \(G_{A,a}\), proving (1).
For each fixed coefficient the extended sum bounds \(m,d\) and
then \(|b|\). Possible negative theta degrees on the left require
only a finite shift in the direct check.

At \(B=1\) a [second theta multiplication](proth_diffusion_multtheta.md)
also gives the left side as
\[
 \frac{\Theta(q^A,q^a)}{\Theta(q^{16r},q^{ar})}
 (h_a+G_{16,a})^r .
\]
In particular for \(r=16\), pairing \(\ell\) with \(-\ell-a\)
annihilates the numerator. This determines the whole slope-one
series by residue sums, but taking every fourth coefficient of
\(G_{1,a}\) loses the side of the divisor cutoff. Indeed if
\(4\mid n(n+d)\) for odd \(d\), exactly one factor is divisible
by four. Its two possibilities give \((n,n+d)=(4m,v)\) or
\((v,4m)\) with \(v\) odd. After division by four both give
index \(mv\), one with \(v>4m\) and one with \(v<4m\).
Only the former is needed in the boxed expression.

## The correction at spacing one

Take \(r=4,a=1,B=1\), and omit the index \(a\) below. Put
\(S=\sum_{i>0}q^{i^2}\), \(t=\Delta(q)=\sum_{i>0,\ i\ {\rm odd}}q^{i^2}\)
and \(X=h+h^2=tA_5^2\) as in the [even triangle](proth_diffusion_trunc.md).
Then (1) reads
\[
 \Theta(q^4,q)K(1;q^{64},q^4)=G_4+h^4+t^4X .
\]
For \(m\equiv0\bmod4\) pairs of opposite squares leave the
central term one, giving \(h^4\). At \(m\equiv2\bmod4\) they
all cancel. For odd \(m\), each positive odd square occurs
once with the required sign, giving \(t^4\), and the sum of
\(\psi_{m,1}\) on odd \(m\) is \(X\).

The [first scales](proth_diffusion_borrowedge.md) contribute
one and the [upper boundary](proth_diffusion_borrowtheta.md)
contributes zero. Thus the requested coordinate equals
\(1+\mathcal T(8T)=\mathcal T(2)\) with the notation of those
calculations. Since \(16N=2^{L+1}\), its four coefficient indices
are \(D_c\). The difference between using all \(b\) and just
even \(b\) after multiplying by \(S\) is
\[
 S\frac{\Theta(q^4,q)}{\Theta(q^{64},q^4)} X^4
       = S t^4 A_3 A_4 A_5^6 ,
\]
by the [odd triangle](proth_diffusion_sumhigh.md) and the
[theta roots](proth_diffusion_highdigits.md). Each of its four
coefficients vanishes, as checked next. Hence \(\mathcal T(2)\)
equals \(\mathcal T(1)\).

## Exact coefficient masks

Apply the [symbolic even section](proth_diffusion_trunc.md) repeatedly
in the variable \(t\). Substitution commutes with even sections
because all exponents of \(\Delta(q)\) are odd. The final indices
\(1,3,5,7\) read identically in either variable since
\(t=q+O(q^9)\) and all series here have nonnegative order.
Use bit \(c\) for index \(c\) in each mask.

| Initial series | Masks starting at step zero | First repeated state begins | Period |
|---|---|---:|---:|
| \(S t^4 A_3 A_4 A_5^6\) | 20 20 a0 28 8a a8 80 82 2a 02 00 | 10 | 1 |
| \(S(h^4+t^4X)\) | 20 28 00 a0 a2 2a a8 aa 88 28 a2 2a | 10 | 2 |

The cycles use equality of entire monomial sets. At the actual
even step \(k\), the masks are 00 and a2, of parities zero and
one. This leaves \(1+\sum_c[q^{D_c}]SG_4\), which gives the
boxed formula by writing \(v=4m+d\).
The [uniform recurrence bound](proth_diffusion_multtheta.md)
applies to generating the whole product. Evaluating just the
four indices may admit a different approach.

## Checks and cost

Independent direct triangles and signed shifts in (1) agreed on
204,800 coefficients at all five slopes, all eight offsets,
and spacings 1, 2, 3, 5, 8. Direct series in \(q\) agreed on
all 92 mask entries for the two finite orbits. A third check
enumerated \(i\) and divisors \(m\) at \(4\le k\le13\). The
strict-cutoff masks in order were 08 80 aa 28 82 28 20 a2 aa a8.
After adding the correction, the four-height XOR matched the
original shifted two-square divisor count at all ten sizes.

The low-priority single-thread M4 replay took 0.1263 internal CPU
seconds, 0.52 seconds elapsed and 41,500,672 bytes peak resident
memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_unfold.py
~~~
