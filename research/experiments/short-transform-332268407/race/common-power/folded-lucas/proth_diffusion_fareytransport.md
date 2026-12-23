# Transporting the square count through any block of odd slopes

For \(h\ge7,\ P=2^{h+1}\), keep the eight square-height residue
bits from the [midpoint shear](proth_diffusion_fareyshear.md).
Put \(g=2^j\) with \(1\le j\le\lfloor h/2\rfloor\),
\(W=P/g,\ R=W/g\). A whole layer consists of odd \(0<z<W/2\)
at folded slopes \(\pm g/z\bmod P\). All other layers have zero
strict square count. Here \(W\ge32\).

Each aligned block of \(2^k\) successive odd \(z\)'s, \(k\ge3\),
is the XOR of the crossing events inside the block. At every
further split an event goes to exactly one child. Arbitrary even
block boundaries need two additional prefix terms that telescope.
A reciprocal sum over a whole layer eliminates square roots
and visits \(W/2\) crossing indices plus \(O(R)\) rational bins.
The \(g=2\) loop alone still has \(2^{83\,048\,200}\) indices
at the actual height. [Replay](proth_diffusion_fareytransport.py)

At \(h=83\,048\,201,\ g=2\), the events defined below with
odd \(b\le255\) and \(a(4b^2+1)<P\) have combined hexadecimal
mask **80**, hence selected bit zero. This is a sum of endpoint
contributions. The remaining events and the full strict count
are open.

## A common basis for the whole layer

Use columns \((z,g),(W,0)\). These are the same shear family
as in the midpoint construction but keep the horizontal column
throughout. In this basis the primitive second row is \((1,0)\).
By the [ambient determinant identity](proth_diffusion_fareydual.md)
the strict side counts integral forms
\[
       Q=\begin{pmatrix} n&s\\s&(s^2-1)/n\end{pmatrix},
       \qquad n>0\ \text{odd},\qquad s^2\equiv1\bmod n
\]
with negative trace \(\rho\) in ambient coordinates. This orientation
works for either parity of the shortest vector. Explicitly
\[
 n\rho=(nz+sW)^2+g^2n^2-W^2,\qquad
 \rho\equiv n(z^2+g^2)\bmod32.
\]
Thus \(n<R\) and each row uses the interval
\(|nz+sW|<L_n\), where \(L_n=\sqrt{W^2-g^2n^2}\).
There are no integral endpoints, since \(R^2-n^2\equiv3\bmod4\).

For odd \(n\), let \(\mu_n(z)\) be the bit for the absolute
residue of \(n(z^2+g^2)\bmod32\). Set
\[
       B_n(t)=\bigoplus_{\substack{0<z<t\\z\ {\rm odd}}}
                         \mu_n(z)
\]
for nonnegative \(t\) away from odd integers. Extend this function
periodically by 16. This is consistent because the two opposite
residues in each odd pair modulo 16 have equal marks. It also gives
\(B_n(-t)=B_n(t)\).

## One event per ordered coprime factorization

As a real coordinate \(x\) varies, let
\[
          J_n(x)=\#\{s\in\mathbb Z:s^2\equiv1\bmod n,\
                          |nx+sW|<L_n\}\pmod2.
\]
It is even in \(x\) and has period \(W\). Modulo \(W\), right
endpoints are \((sW+L_n)/n\) with \(s\) running over all roots
of one, after negating the original \(s\). Left endpoints are
their reflections. Each right endpoint therefore contributes
once after folding to \((0,W/2)\). Retain multiplicities.

For odd \(n\), each root has a unique ordered coprime factorization
\(n=ab\), with \(s=-1\bmod a,\ s=1\bmod b\). Indeed every odd
prime power divides exactly one of \(s-1,s+1\). Put \(\bar a\)
for the inverse modulo \(b\), with value zero when \(b=1\).
Then \(s+1\equiv2a\bar a\bmod n\), so the right endpoint and
its folded location are
\[
 Z_{a,b}=\frac{2W\bar a}{b}-\frac{W-L_n}{ab},\qquad
                X_{a,b}=\operatorname{dist}(Z_{a,b},W\mathbb Z).
\]
Its event mask is \(B_n(X_{a,b})=B_n(Z_{a,b})\).

For even \(0\le l<r\le W/2\), the exact block mask is
\[
 \boxed{\displaystyle
 \mathcal T(l,r)=H(l)\oplus H(r)\oplus
   \bigoplus_{\substack{ab<R,\ (a,b)=1,\ ab\ {\rm odd}\\
                  l<X_{a,b}<r}} B_{ab}(Z_{a,b}),\qquad
 H(x)=\bigoplus_{\substack{0<n<R\\n\ {\rm odd}}}J_n(x) B_n(x).}    \tag{1}
\]
For each \(n\), the product \(J_nB_n\) changes at odd integers
by \(J_n\mu_n\) and at interval endpoints by \(B_n\) per event.
XOR these changes across the block to prove (1). Computing
\(J_n(x)\) uses just \(\lfloor-nx/W\rfloor\) and its successor
as \(L_n<W\).

An internal boundary contributes twice and cancels. At multiples
of 16 the boundary term is itself zero. In particular a block
centered at \(2^k d\), \(d\) odd, of half-width \(2^k\) contains
\(2^k\) odd slopes. At \(k\ge4\) its children are the blocks with
parameters \((k-1,2d-1)\) and \((k-1,2d+1)\). Their event lists
are disjoint and all three masks need only their own events.

## Reciprocal summation without radicals

For the whole layer, both boundary terms vanish. Choose the
least power of two \(B\ge\sqrt R\), so \(B^2\le2R\).
For each odd \(b<B\) set
\[
 A_b=\min(B-1,\lfloor(R-1)/b\rfloor),\qquad
 Q_b(d)=\frac{2Wd}{d^2+g^2b^2}.
\]
Use the following three sums.

1. For odd \(a\le A_b\) coprime to \(b\), add
   \(B_{ab}(2W\bar a/b)\).
2. For odd \(0<d<gb\) coprime to \(b\), add the progression
   of marks below over \(Q_b(d)<a\le A_b\).
3. For odd \(0<d<2W/B\) coprime to \(b\), add the same
   progression over \(B<a<Q_b(d)\).

The progression always takes odd \(a\) with
\[
       a\equiv2W/d\bmod b,\qquad
       \text{mark}\quad
       \operatorname{bit}\big(a(d^2+g^2b^2)/b\bmod32\big).       \tag{2}
\]
Division here uses the indicated modular inverse. Along a step of
\(2b\) the odd mark argument advances by twice a unit. Every
16 consecutive entries cancel in pairs of absolute residues.
Thus a progression takes at most 15 individual marks.

To prove the first two sums, write
\[
          t_\pm=(W\pm L_n)/a,\qquad
          Z_{a,b}=(2W\bar a-t_-)/b.
\]
The baseline in step 1 moves through odd integer crossings \(z\)
with \(d=2W\bar a-bz\) satisfying \(0<d<t_-\).
One has \(t_-<gb<t_+\), and \(t_\pm\) are the two roots of
\(a(d^2+g^2b^2)=2Wd\). On \(0<d<gb\) the condition \(d<t_-\)
is exactly \(a>Q_b(d)\). Integrality of \(z\) gives the progression
in (2). Since \(bz\equiv-d\bmod32\), the mark there is \(\mu_n(z)\).

At most one factor exceeds \(B\). For such a pair write \(a>B>b\)
and combine both orders. The inverse relation
\(\bar a/b+\bar b/a\equiv1/(ab)\bmod1\) follows upon clearing
denominators. It gives
\[
                 -Z_{b,a}\equiv(2W\bar a-t_+)/b\bmod 2W .
\]
By reflection the two baselines cancel, leaving precisely
\(t_-<d<t_+\), equivalent to \(a<Q_b(d)\). This implies
\(ab<R\) and \(d<2W/B\). There are no ties since
\(a(d^2+g^2b^2)\) is odd. This proves step 3.

The two progression ranges can share the same \(d\)-loop since
\(gb<2W/B\). Its \(B/2\) outer and \(W/B\) inner indices give
exactly \(W/2\) probes before gcd filtering. The initial rational
prefix list has at most \(B^2/4\le R/2\) entries. Summing over
all \(g\) costs \(O(P)\) arithmetic operations at the scale of
the inputs, excluding the bit cost of division and inversion.

## An aggregated family at the target

Take ordered endpoints with \(a(1+g^2 b^2)<2W\). This gives
\(ab<R\) since \(1+g^2b^2\ge2gb\); also \(t_-<1\).
The radical moves past no odd crossing. Consequently the exact
mark is just \(B_{ab}(2W\bar a/b)\). At fixed \(b\) it has
period \(32b\) in \(a\), treating even and noncoprime entries
as zero. The reversal \(a\mapsto32b-a\) preserves the absolute
labels, reflects the argument of the prefix and pairs every
permitted entry. Complete periods cancel.

Only the cap
\[
         \left\lfloor\frac{2W}{1+g^2b^2}\right\rfloor\bmod32b
\]
is needed. The denominator is odd and greater than one.
Reduce \(2W\) modulo \(32b(1+g^2b^2)\) before division. By using
the shorter of the final prefix and its reflected complement,
the cost at each \(b\) is \(O(\min(b,2W/(g^2b^2)))\).
Over the whole family this takes \(O((2W/g^2)^{2/3})\) visits
for \(2W/g^2\ge1\), splitting at \(b=(2W/g^2)^{1/3}\).

For \(g=2,\ h=83\,048\,201\), the two implementations gave
these cumulative eight-bit masks for odd denominators.

| Last \(b\) | 3 | 7 | 15 | 31 | 63 | 127 | 255 |
|---|---|---|---|---|---|---|---|
| Mask | 34 | 3e | ab | f4 | 14 | b3 | 80 |

At \(b=3\) the rational endpoint modulo 16 is \(16/3\)
or \(32/3\). The prefix is the same, from \(z=1,3,5\), since
the extra terms 7 and 9 cancel. Its selected bit is one precisely
when \(3a\) times one of \(5,13,29\) is \(\pm1\bmod32\).
These are six disjoint residues of \(a\) modulo 32. Excluding
multiples of three leaves 12 per period of length 96.
The cap \(\lfloor P/37\rfloor\bmod96\) is 76, with ten marked
entries. Thus exactly \(12\lfloor P/3552\rfloor+10\) active
selected-bit events at this denominator give zero parity.

## Controls

Direct strict divisors agreed on all eight bits for 953 aligned
dyadic blocks and 108 additional intervals with boundary terms.
The radical routing used 9,535 ordered events. The rational
progressions independently agreed on all 27 full layers. The
last column gives one byte per layer in increasing order of \(j\).

| \(h\) | Aligned blocks | Events | Layer masks |
|---:|---:|---:|---|
| 7 | 11 | 103 | 2a 2c 05 |
| 8 | 26 | 226 | 79 a7 67 11 |
| 9 | 56 | 508 | 67 dd 6f 61 |
| 10 | 119 | 1,103 | 73 10 45 c7 99 |
| 11 | 243 | 2,409 | 26 02 a6 8f 35 |
| 12 | 498 | 5,186 | 4f c3 31 70 a0 01 |

All small rational families matched the radical endpoint list.
At the target a second calculation used inverse classes modulo
\(b\) up to sign and recovered the cap by solving a congruence
modulo \(32b\). It agreed for all 128 individual denominators.
The low-priority single-thread replay took 0.5413 internal CPU
seconds, 1.84 seconds elapsed and 41,074,688 bytes peak resident
memory. Earlier trials were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareytransport.py
~~~
