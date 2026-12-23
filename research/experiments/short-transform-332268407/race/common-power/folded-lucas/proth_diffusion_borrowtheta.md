# One remaining triangle for the zero key below \(28N\)

Use \(R=2^{166096401},\ N=R/8=1024T^2,\ T=2^{83048194}\).
In the [grouped formula](proth_diffusion_mixed.md) consider only
the unshifted state \((0,0,0,0)\) at scale \(G=1024R\), after
the fifth-window removal and at \(X<28N\). For \(r\ge0\)
let \(J(r)\) be the parity of the positive odd/even two-square
count at \(1+16r\). Define
\[
 \mathcal T(B)=
 \bigoplus_{\substack{n>0,\ B\mid n\\ -n<j\le n\\
            c\in\{1,3,5,7\}\\ r=16Nc-64(n^2-j^2)-4j\ge0}} J(r).
\]
The exact contribution of this coordinate and weight range is
\[
                   \boxed{1+\mathcal T(8T)\pmod 2.}
\]
The constant comes from [summing the first 83,048,196 scales](proth_diffusion_borrowedge.md).
All 36 upper boundary terms have arithmetic certificates.
Direct expansion of the remaining triangle still leaves
\(2048T+5\) distinct odd-multiplicity arguments in just the
residue class \(1\bmod512T\) after matching indices.
The value of the triangle is open.
[Replay and certificates](proth_diffusion_borrowtheta.py)

## Contracting each scale

Write \(\Delta=\Delta(q)\), \(S=\sum_{i>0}q^{i^2}\),
\(Q=q^{64},\ z=q^4,\ \mathcal X=X(Q,z)\) for the Lambert
function, and
\[
 K_w=\sum_{n>0,\ n\equiv w\bmod 2w}
                   \sum_{-n<j\le n} Q^{n^2-j^2}z^j .
\]
For \(y=w-e,\ 0\le y<w\), the total binary weight in the
[borrowed sum](proth_diffusion_borrowedge.md) is \(28N-w+y\).
The lowbit of this weight divides the digit cost \(\delta\)
because \(w\mid28N\) and \([z^\delta]D_y\ne0\), including the
case \(y=\delta=0\). Use the [compatible formula](proth_diffusion_lowzero.md)
before its two even sections. At offset one the
[theta ratios](proth_diffusion_highdigits.md) give
\[
  A_3 A_4/A_5^2=\Theta(q^4,q)/\Theta(Q,z),\qquad
  \mathcal X=\Delta^4 A_5^8 .
\]
Taking constant terms after the substitution \(t=\Delta(q)\)
and summing the costs exactly gives
\[
 Q_w=\operatorname{CT}_q S\frac{\Theta(q^4,q)}{\Theta(Q,z)}
       \mathcal X^{-(28N-w)}
             \sum_{0\le y<w} D_y(\Delta^{64})\mathcal X^{-y}.
\]
The [finite triangle identity](proth_diffusion_sumhigh.md)
replaces the sum by \(\Theta(Q,z)\mathcal X^{-w} K_w\).
Here \(\mathcal X=q^4/(1+q^4)^2+O(q^{124})\).
With \(28N=7\cdot4N\), Frobenius raises the relative error
order at least to \(480N>112N\), so
\[
     \mathcal X^{-28N}=q^{-112N}(1+q^{32N})^7
                      +\text{terms of positive order}.
\]
Only four negative powers can contribute. The coefficient of
degree \(r\) of \(S\Theta(q^4,q)\) is \(J(r)\), since the
odd coordinate has exactly one sign congruent to one modulo
eight and the even coordinate is divisible by four.
Consequently \(Q_w\) uses precisely the terms in the displayed
triangle with \(\nu_2(n)=\log_2 w\).

Summing powers of two \(8T\le w\le N/4\) gives
\(\mathcal T(8T)+\mathcal T(N/2)\). All sums are locally
finite, since the minimum triangle degree at fixed \(n\)
is \(4n\).

## Removing the upper boundary

For \(n=hN/2\), the endpoint \(j=n\) permits \(1\le h\le8c\)
and yields \(1+32N(8c-h)\). Equal arguments cancel except
for \(1+32Nb\) with \(8\le b\le23\) or \(40\le b\le55\).
The first interior shifts at \(j=\pm(n-1)\) have costs
\(132n-68,\ 124n-60\). Only \(h=1,\ c=5,7\) can contribute.
At distance two the smaller cost is \(252n-248>112N\).
The four additional integers are therefore
\[
       33^2+32Nb\quad (b=7,23),\qquad
       31^2+32Nb\quad (b=9,25).
\]
Enumeration at \(N=1024,4096,16384\) independently checks all
36 boundary arguments.

Here \(32N=2^{166096403}\). In 34 cases the replay checks a
prime divisor of valuation one and a nonsquare cofactor.
This forces even representation parity by the two-square
divisor formula. The [existing witnesses](proth_diffusion_heat.md)
are supplemented by 227 for the last pair at \(b=9\) and
51,203 for the preceding pair at \(b=23\). A short odd-prime
scan found both by 51,203.

At \(b=52\) with offset one, the valuation at three is five.
At \(b=16\) put \(v=2^{(166096401+6)/3}\). The integer
\((v+1)(v^2-v+1)\) has factors of gcd three. The second
factor has valuation one at three and equals one modulo eight.
After dividing by three it is three modulo eight, hence has
a prime other than three, congruent to three modulo four,
of odd valuation. That prime cannot divide the other factor.
These two cases preclude a sum of two squares.
Thus \(\mathcal T(N/2)=0\).

## Counting the surviving endpoint indices

For \(n=8Tb\) the endpoint \(j=n\) asks for the integer
\(1+512T h\) with \(h=512cT-b\ge0\). XOR over \(c\)
leaves
\[
 h\in[512T,1536T)\ \cup\ [2560T,3584T).
\]
To include all interior collisions write \(j=\pm(n-k)\) with
\(k\ge1\) and use only the plus sign for \(k=n\). An integer
in the endpoint residue class must have
\((32k\pm1)^2\equiv1\bmod512T\). Since \(16k\pm1\) is odd,
this is equivalent to \(8T\mid k\). Put \(k=8Tu\). Then
\[
      h=128T(4c-2bu+u^2)\mp(b-u).
\]
At fixed \(k\) the cost is at least \(64k^2\), so \(1\le u\le5\).
For \(b\ge16\), \(2bu-u^2\ge2b-1\) makes \(h<0\).
Thus \(u\le b\le15\). Equality and interval membership
can be checked at \(T=1\) since all remainders have absolute
value at most 14 and separated multiples of \(128T\) cannot
overlap. After cancelling identical interior arguments,
87 remain, 41 inside the endpoint intervals. This gives
\(2048T+87-2\cdot41=2048T+5\) surviving arguments.
Full enumeration at \(T=1,2,4,8\) confirms the count.

## Checks

For nonsquares \(1+16r\), \(J(r)=\tau(1+16r)/2\bmod2\).
For a square use \(\sum_{p\equiv1\bmod4}\nu_p(1+16r)/2\bmod2\).
An initial trial used the nonsquare expression on squares and
failed the first control. The corrected calculation matched all
2,048 direct square counts and used 915,958 divisor requests to
check the following triangle parities.

| \(w/T\) | \(T=1\) | 2 | 4 | 8 | 16 | 32 | 64 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 1 | 1 | 1 | | | |
| 8 | 0 | 1 | 0 | 1 | 0 | 0 | 1 |

At \(w=8T\) the independent path sum had 1,480 hits at \(T=32\)
and 5,373 at \(T=64\). The first five outcomes suggested an
alternation that the next two contradict.

The low-priority M4 replay used 0.5777 internal CPU seconds,
0.77 elapsed seconds and 45,400,064 bytes peak resident memory.
Factor discovery and exploratory runs were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_borrowtheta.py
~~~

