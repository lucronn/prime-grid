# Fourth sections with a weighted theta numerator

For the [strict divisor count](proth_diffusion_unfold.md) take
\(D=c2^{2H}\), \(H=83\,048\,201\), \(c\in\{1,3,5,7\}\).
Every admissible residue class of \((i,m,v)\) modulo \(2^h\),
for \(5\le h\le13\,841\,363\), occurs at this exact \(D\) on
**both** sides of \(v=4m\), with the same positive integer \(i\).
Consequently even a filter using \(i\) in full and this many low bits
of \(m,v\) cannot implement the inequality term by term. Parity
identities across different triples are still possible.
[Replay](proth_diffusion_stricthecke.py)

## Fixed-index Jacobi reflection

For odd \(1\le a<16\), allow any binary weight \(\lambda\) of
power-of-two period on the signed index \(n=\ell+16j\). Use the
slope-one specialization of the unfolded identity, with weighted left side
\[
 T_\lambda=
 \sum_{b>0}\sum_{-b<j\le b}\sum_{\ell\in\mathbb Z}
 \lambda(\ell+16j)
 q^{\ell^2+a\ell+256(b^2-j^2)+16aj}.
\]
For period dividing 16 this is a weighted theta numerator times
the original triangle. The unfolded identity holds for all periods
if the two numerator terms in \(\psi_{n,a}\), for positive \(n\),
get weights \(\lambda(n)\) and \(\lambda(-n)\) respectively.
Indeed in the unfolding the extra points pair at fixed absolute \(n\)
and fixed residue of \(d\) modulo 32, so they have equal weights.
The zero-index terms all have weight \(\lambda(0)\).

Write \(U_4\) for extraction of every fourth coefficient with indices
divided by four. Only \(\ell\equiv0,-a\bmod4\) survive. Pair
\(\ell=4u\) with \(-4u-a\) to get
\[
 U_4T_\lambda=\sum_{b>0}\sum_{-b<j\le b}\sum_{u\in\mathbb Z}
 [\lambda(4u+16j)+\lambda(-4u-a+16j)]
 q^{4u^2+au+64(b^2-j^2)+4aj}.
\]
Cancellation by this reflection at each fixed \(b,j\) is equivalent to
\(\lambda(n)=\lambda(32j-n-a)\) on \(n\equiv0,-a\bmod4\)
for every integer \(j\). Composing neighboring reflections gives
period 32 on these active residues. The remaining condition is
\(\lambda(n)=\lambda(-n-a)\). Thus there are eight independent
active labels at any power-of-two period at least 32, and four at 16.

In the central shift of the unfolded sum a product \(n(n+d)\)
divisible by four has either \((n,n+d)=(4m,v)\) or
\((n,n+d)=(v,4m)\). Put \(v-4m\equiv s a\bmod32\)
with \(s=\pm1\). The weights are respectively
\(\lambda(4sm)\) for \(v>4m\) and \(\lambda(-sv)\) for \(v<4m\).
Since \(-sv\equiv-4sm-a\bmod32\), the reflection condition
assigns the same label to both sides for a given \(s,m\bmod32\).
Choosing instead \(\lambda(n)=[2\mid n]\) selects exactly the strict
side. The bracket in \(U_4T_\lambda\) is then identically one,
returning the original slope-four triangle
\(\Theta(q^4,q^a)K(1;q^{64},q^{4a})\).

## Representatives at the requested heights

Use \(M=2^h\), \(h\ge5\), and \(H\ge6h+21\). Fix any residues
\(i_0,m_0,v_0\) modulo \(M\) satisfying
\[
 i_0^2+m_0v_0\equiv0\bmod M,\qquad v_0-4m_0\equiv\pm1\bmod32 .
\]
In particular \(v_0\) is odd. Use least nonnegative representatives.
Set \(e=\gcd(i_0,M)\), write \(i_0=e j_0\) if \(i_0>0\), and
take \(j_0=1\) if \(i_0=0\). In both cases \(j_0\) is odd and
\(e j_0\equiv i_0\bmod M\). Put \(u=-j_0^2/v_0\bmod M\), so
\(e^2u\equiv m_0\bmod M\).

**Auxiliary divisors.** For any odd residue \(w\) there is a positive
\(p<2^{10}M^2\) congruent to \(w\bmod M\) such that \(c\) has
an invertible square root modulo \(p\). Choose \(\sigma=\pm1\)
with \(\sigma w\equiv1\bmod4\). Start with \(y=4\) for
\(\sigma w\equiv1\bmod8\), otherwise \(y=2\). If \(\sigma=-1\),
multiply \(y\) by three repeatedly until \(4M<y\le12M\).
In each case \(\sigma w+cy^2\equiv1\bmod8\), hence it has an odd
square root modulo \(M\). Starting at modulus 8, adding half the
current modulus to an odd root toggles the next bit of its square.

For a root \(x_0\) in \((0,M)\), choose one of \(x=x_0+jM\),
\(j=1,2,3\), coprime to \(3c\). Each distinct prime dividing \(3c\)
excludes at most one of these choices, and there are at most two.
Then \(x\) is coprime to \(y\). The integer
\[
 p=\sigma(x^2-cy^2)
\]
is positive by \(M<x<4M\) and the choice of \(y\).
It is bounded by \(\max(16,7\cdot12^2)M^2<2^{10}M^2\).
Its residue is \(w\), and \(x/y\) is a unit square root of \(c\)
modulo \(p\) since \(x\) is also coprime to \(c\).

**Simultaneous roots.** Apply the construction to \(u,v_0\) to obtain
\(p,r\) respectively. Even if they share factors, \(c\) has a root
modulo \(pr\). Indeed at each odd prime dividing \(pr\) the root
is a unit and lifts to any prime power, then the Chinese remainder
theorem combines the lifts. The replay avoids factoring by lifting a
root modulo \(p\) to modulus \(p\gcd(p,r)\), transferring this factor
from \(r\) to \(p\), and iterating until the moduli are coprime.

Choose \(0<j<prM\) by the Chinese remainder theorem with
\[
 j\equiv j_0\bmod M,\qquad
 j\equiv (2^H/e)\sqrt c\bmod pr .
\]
Then \(i=ej\equiv i_0\bmod M\) and
\(i<2^{20}M^6\le2^{H-1}\). The integer
\[
 F=\frac{c2^{2H}-i^2}{e^2pr}
\]
satisfies \(F\equiv-j_0^2/(u v_0)\equiv1\bmod M\), since
\(M\mid (2^H/e)^2\). Moreover
\[
 F>\frac{2^{2H-1}}{2^{20} M^6}\ge2^{21}M^6
   >\max(4e^2p,r).
\]
Thus the following two pairs give \(i^2+mv=D\), the prescribed
residues and opposite strict inequalities:
\[
 (m,v)=(e^2p,rF),\qquad (m,v)=(e^2pF,r).
\]
In fact \(j\) may be increased by \(nprM\) for
\(0\le n<2^{H-21-6h}\) while retaining \(i<2^{H-1}\),
giving that many distinct common values of \(i\) per class.

## Checks

Direct weighted theta sums agreed with signed shifts, and independent
divisor enumeration agreed with the central shift, each on 1,048,576
bits (eight offsets, 1,024 coefficients, 128 labels). The even-label
projection also agreed with the original slope-four triangle. Orbit
counts at periods 16, 32, 64, 128 and 256 were \(4,8,8,8,8\) at all
eight offsets.

For \(h=5,6,7\) the replay exhausted all 5,376 admissible classes
across the four heights. It checked another 144 selected classes at
\(h=12,32,128\). Each check constructed both triples explicitly at
\(H=6h+21\) and verified divisibility and the congruence of \(F\)
by modular arithmetic at \(H=83\,048\,201\). The full bit bound
comes from the inequalities above.

The low-priority single-thread replay used 0.098 internal CPU seconds,
0.31 seconds elapsed and 41,140,224 bytes peak resident memory.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_stricthecke.py
~~~
