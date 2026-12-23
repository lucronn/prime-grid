# First three children of the nonzero classes modulo three

## Protocol · 2026-12-19

Split the [primitive Hecke parity](quadratic_line_radius_strip_primitive_hecke.md)
into \(u=\pm1,\pm2,\pm4\bmod9\). If \(r\mid u\), the
index on the smaller row is \(u/r\), so the required comparison
permutes the children by \(r\). Test the equalities at exact
valuations three for 7, two for 31 and six for split primes
\(p=37\bmod144\), including the first such prime 37.
Reject an identity on one failed coefficient. Use a single
small local process and exact coefficient arithmetic.

For a cubic character \(\chi(4)=\zeta_3\) modulo nine, the
twisted row is a translated eta product of weight seven,
level 243 with Sturm bound 189. Together with the unweighted
answer it determines all three children modulo two. Check
the first terms separately using direct positive-square
counts. Investigate stronger local conditions only if these
three tests identify a concrete obstruction.

## Result

Use the [previous notation](quadratic_line_radius_strip_primitive_hecke.md).
Let \(p=13\bmod24\) be prime, \(0<v<p/2\) odd, \(3\nmid v\),
\(e\ge1\), and put \(A_e=p^{2e}(p+3v^2)\). Mark
\(N=A_e-3u^2>0\) by \(f(N)=\tau(N)/2\bmod2\).
On positive odd \(u\) with \((u,3p)=1\), consider the three
parities for the sign classes \(\pm1,\pm2,\pm4\bmod9\).
The parity is one **only in the class**
\[
                u=\pm p^e v\bmod9
\]
and zero in the other two in each of these cases.

* Take \(e=3\).
* Take any \(e\), require \(v_7(p+3v^2)=6\) and also remove
  \(7\mid u\).
* Take any \(e\), require \(v_{31}(p+3v^2)=3\) and also
  remove \(31\mid u\).

In the retained class \(N=p^{2e+1}\bmod27\).
In particular \(e=5,\ p=1\bmod27\) gives an odd mark sum
at \(N=1\bmod27\) with either auxiliary screen. The lower
valuations three at 7 and two at 31 suffice for the combined
parent parity but fail to cancel each child in general.

## Twisted generating series and level

Write \(\zeta=e^{2\pi i/3}\), and take the even cubic
character \(\chi\) modulo nine with \(\chi(4)=\zeta\).
Modulo two we work in \(\mathbb F_4=\mathbb F_2[\zeta]\).
If \((c_1,c_2,c_4)\) are the three binary parities,
then their ordinary sum and
\(c_1+\zeta^2 c_2+\zeta c_4\) recover them uniquely.
Indeed a zero twisted sum forces all three equal.

At \(A=8n,\ A=1\bmod3\) the raw parity weighted by \(\chi(u)\)
is the \(n\)-th coefficient of
\[
 H(z)=\eta(3z)^{13} q^{3/8}E(\zeta q^9)
     =q^2 E(q^3)^{13}E(\zeta q^9).
\]
This follows from the parent Euler projection. For
\(u=|6k-1|\) we have \(\chi(u)=\zeta^k\) and
\((u^2-1)/24=(3k^2-k)/2=k\bmod3\), giving exactly the twist.
In complex characteristic \(H\) is a scalar times
\(\eta(3z)^{13}\eta(9z+1/3)\).

Here is a level check for the translation. The ratio
\(L(z)=\eta(9z+1/3)/\eta(9z)\) transforms on
\(\Gamma_0(243)\) with character \(\chi\). For
\(\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\)
first take \(c>0\) odd, put \(B=9b,\ C=c/9,\ h=C/3\).
The matrix acting on \(9z\) has entries \(a,B,C,d\).
On \(9z+1/3\) they become
\[
  a'=a+h,\quad B'=B+(d-a-h)/3,\quad C'=C,\quad d'=d-h.
\]
They are integral since \(27\mid C\) and \(d=a\bmod3\).
The square-root factors agree. In the odd-\(C\) eta
transformation law the multiplier is
\[
  (d/C)\ \zeta_{24}^{(a+d)C-Bd(C^2-1)-3C}.
\]
The Jacobi symbols agree since every prime of \(C\) divides
\(h\). The exponent difference is
\((1-C^2)(B'd'-Bd)\), zero modulo eight and
\((d^2-1)/3\bmod3\) since \(ad=1\bmod9\). Thus the ratio
is \(\zeta^{2(d^2-1)/3}=\chi(d)\). Signs are harmless by
evenness. For even \(c\), multiply on the left by
\(\left(\begin{smallmatrix}1&0\\243&1\end{smallmatrix}\right)\)
to get an odd lower left entry, and use the ratio law twice.
The parent eta product times \(L\) is cuspidal because it
is a product of positive powers of rational translates and
dilates of eta, each vanishing after the corresponding
weight slash at every rational cusp. Therefore
\[
 H\in S_7(\Gamma_0(243),\chi_{-3}\chi).
\]

Normalize again by \(G=H\otimes\chi\), i.e.
\(b(n)=[q^n]G=\chi(n)[q^n]H\). Now \(G\) has the **real**
character \(\chi_{-3}\) at the same level. To check this
without a level estimate, expand the twist as a Gauss sum
of the translates \(H(z+j/9)\) weighted by \(\bar\chi(j)\).
Moving \(\gamma\) past each translation puts
\(j'=d^2 j\bmod9\) on the right, and changes the lower
right entry to \(d-cj'/9\equiv d\bmod9\). Indeed the
upper right entry is \(b+(jd-aj')/9-cjj'/81\), integral.
Reindexing gives the factor \(\chi(d)^2\) that cancels
the cubic part.

Write \(G=G_0+\zeta G_1\) with integral Fourier coefficients
in each \(G_i\). Both are modular with this same real
character by coefficient conjugation. The index is 324
and the weight-seven Sturm bound is 189. Squaring any
difference also reduces the check to trivial character
at weight 14 and bound 378. This permits binary linear
algebra on the two components simultaneously.

## Uniform sixth-power identity

Write \(T_n\) for the ordinary Hecke operators on \(G\).
For \(n=1\bmod3\), the Sturm vector consists of both binary
components at \(r=2,5,\dots,188\). Its field entries are
\[
 [q^r]T_nG=\sum_{\substack{d\mid(n,r)\\d\text{ odd}}}
 b(nr/d^2).
\]
The even terms vanish via the weight factor \(d^6\). On \(H\)
the corresponding operators \(S_n\) include an extra
\(\chi(d)\) in this sum, and
\[
 [q^r]T_nG=\chi(n)\chi(r)[q^r]S_n H,
\]
since \(\chi(d)^{-2}=\chi(d)\) for units.

For any prime \(p=1\bmod3\), the vector \(T_pG\) is a
**binary** linear combination of \(T_nG\) with
\(n=1,4,\dots,187\). To see this use the joint binary
span of \(T_rG_i\) for \(i=0,1\) and \(r=2,5,\dots,188\).
These forms are supported on \(1\bmod3\). By Sturm the
coefficient at \(p\) on this span is a single binary
combination of the 63 indicated coefficient functionals.
Symmetry in \(r,n\) proves the assertion on both components
through 189, hence at every index.

The [exact finite computation](quadratic_line_radius_strip_hecke_children.py)
gives the following seven basis operators on \(G\). Encode
coordinates by bit masks in the displayed order, with the
first operator as the low bit.
\[
\begin{array}{c|rrrrrrr}
 n&1&4&7&10&13&16&22\\ \hline
 T_n^2G\text{ mask}&1&32&57&0&24&32&0
\end{array}
\]
The table uses \(T_n^2=\sum_{d\mid n,\ d\ {\rm odd}}T_{n^2/d^2}\)
modulo two. Each square mask maps to itself under another
squaring, by XOR of the indicated columns. This is valid
because the operators commute, and equality on the cyclic
generator \(G\) persists after any commuting operator is
applied. The same holds on the entire binary span.
Consequently \(t=T_p\) satisfies \(t^4G=t^2G\), hence also
\(t^6G=t^2G\). The recurrence
\(T_{p^j}=tT_{p^{j-1}}+T_{p^{j-2}}\) yields
\[
   T_{p^6}G=(t^6+t^4+1)G=G=(t^4+t^2+1)G=T_{p^4}G.
\]
Transferring back to \(H\) gives
\(S_{p^6}H=\chi(p)S_{p^4}H\). At any \(n\) prime to \(p\),
this is precisely the weighted comparison between the
two raw rows after multiplying the smaller parameters
by \(p\). The unweighted comparison was proved in the
[parent calculation](quadratic_line_radius_strip_primitive_hecke.md).
Together they prove equality child by child, including
the permutation. This applies equally at 7.

At 31 the masks of \(T_{31^j}G\) for \(j=0,1,2,3\) are
\(1,43,0,43\). The unweighted operator at 31 gives zero
on the parent, hence so does its cube. Thus the third
and first powers match under scaling for all children.

## Removing known composites

For \(3\nmid v,\ 0<v<p/2\), the primitive comparison at \(p\)
has the same unique correction as in the parent calculation.
At its bottom, \(3w^2+py^2=p+3v^2\) implies \(w\le v\)
and \(w=\pm v\bmod p\), so \(w=v,\ y=1\). Thus
\(p\nmid(p+3v^2)\) and the correction belongs to the
single class \(u=\pm p^e v\bmod9\). At \(e=3\) the two
raw rows cancel in each class by the sixth-power identity.

For \(r=7,31\), the exact stated valuation of \(p+3v^2\)
is unchanged on both \(A_e\) and \(A_{e-1}\). Since
\(f(r^2M)=f(M)\) for these primes, removing \(r\mid u\)
cancels each raw row in each class by the corresponding
operator identity. The correction survives as \(r\nmid v\).
Finally \(u=\pm p^e v\bmod9\) is equivalent to
\(u^2=p^{2e}v^2\bmod9\) for units, which gives exactly
\(N=p^{2e+1}\bmod27\). For \(p=1\bmod7\), the initial
root \(v=\pm3\bmod7\) lifts to \(7^6\), with six choices
for a nonlifting digit modulo \(7^7\). At 31 start with
\(v=\pm14\bmod31\) if \(p=1\bmod31\) and lift to \(31^3\)
with any nonlifting next digit.

## Independent controls and scope

Run `/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_hecke_children.py`.
A direct positive-square count agreed with the twisted
Euler series at all 63 possible Sturm positions. All 128
elements of the binary operator span passed the square
test. The 82 split primes through 1,024 also passed.
The following direct checks at \(A=16r^j\) give the
sign classes with odd parity for the upper row and the
scaled lower row, respectively.

* \(7^3\) gives \(\{1,4\}\) and \(\{1,2\}\).
* \(31^2\) gives \(\{1,2,4\}\) and \(\{4\}\).
* \(7^6\) gives \(\{1\}\) on both rows.
* \(31^3\) gives \(\{1,2\}\) on both rows.

The two positive identities also matched for \(A=8mr^j\)
at \(m=5,11\). Direct screening at \(p=13,\ v=1,\ e=3\)
left precisely the predicted odd class \(\pm1\bmod9\).
The counterexamples reject the lower-valuation raw
cancellations. They do not classify all double screens.

### Failure one level deeper

At \(A=16r^j\), split by \(u=\pm s\bmod27\) and again
multiply the lower parameters by \(r\). The discrepancy
supports are \(\{7,11\}\) at \(7^6\) and
\(\{2,8,10,11\}\) at \(31^3\). A direct computation with
\(r\nmid u\) gives the same supports.

These initial centers are \(7\bmod9\). To test the actual
next target \(N=1\bmod81\), use \(A=40r^j\), which gives
\(A=4\bmod9\) and \(A=8\bmod16\). For the scaled lower row
require \(r^2N'=1\bmod81\). At both centers the upper raw
sum is even and the scaled lower sum odd. The discrepancy
is the sign class 13 modulo 27 at \(A=4\,705\,960\) and
class 4 at \(A=1\,191\,640\). Thus the auxiliary-prime
cancellation by itself fails even on the specific next
target. A further cancellation involving both primes of
a constructed center would require a separate argument.

The final Apple M4 replay on Python 3.14.6 used 0.30 CPU
seconds, 0.36 wall seconds, 18,759,680 bytes peak RSS.
Including exploration used 1.16 CPU seconds and 1.39
wall seconds on one low-priority thread, peak RSS
19,202,048 bytes. No fitting or cloud runs. The identity
isolates a congruence modulo 27, with no cost credit for
locating individual marks, proving primality or extending
to higher powers. The order-nine twist modulo 27 would
test extra cancellations involving both primes.
