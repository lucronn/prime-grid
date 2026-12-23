# Extracting odd sections of the two-layer theta product

## Protocol · 2026-12-19

Extend the [two-layer mark](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md)
to the additive series on all \(n=7\bmod8\) selected at five.
Use the [ordinary series](quadratic_line_radius_strip_singular_grid_cmordinary.md)
at each square dilation. Predict a single binary theta seed with
the multiples of five removed, and \(U_s F=V_{s^7}F\) for
squarefree \(s\) supported away from five and the eligible prime
classes. Test whether multiplication by a fixed selector can
remove the large gap in this extracted series. Clear the selector
by all \(s\) conjugates, first at three, then symbolically. Price
any resulting fixed-level modular quotient for a full prefix,
including the normalized restricted selector. Distinguish the
single requested coefficient from full prefix matching.

Compare direct divisor counts, ordered factorizations, the
theta seed and the dilated sum through degree 8192 and then 65536.
Use disjoint coefficient intervals with complete integer controls.
Check all addressed powers \(2^{2K+3}\) in these windows.
Compare the cubic conjugate product to a direct section including
its first nonzero term for the unrestricted selector and a
restricted one. Test larger odd sections sparsely using exact
factored exponents, including a composite \(s\). Try omitting the
correction at five, using a core prime, and using the incorrect
shift \(s\) in place of \(s^7\). Reject identities on any error.
One low-priority thread, no production powers or fitted models.

## The global seed and the odd sections

Work over \(\mathbb F_2\). Let \(\Delta=\sum_{x>0,\ x\ {\rm odd}}q^{x^2}\),
\(\Delta_j=\Delta(q^j)\), \(V_jf=f(q^j)\), and
\([q^n]U_jf=[q^{jn}]f\). The selected series \(F\) has coefficient
\(\tau_8(n)/8\bmod2\) on \(n=7,23\bmod40\), zero elsewhere.
For a signed selector
\[
 \Theta_{m,w_0}=\sum_{w=w_0\bmod 2^{m+2}}q^{w^2},
 \qquad w_0=1\bmod4 ,
\]
including both positive and negative integers in that class, the
requested answer is \([q^{2^H}]\Theta_{m,w_0}F\).
The unrestricted signed selector is \(\Theta_{0,1}=\Delta\).

Define \(B\) by the same selection with coefficient
\(\tau(n)/2\bmod2\). Then
\[
 \boxed{\displaystyle
 B=\Delta_5(\Delta+\Delta_{25})^2,\qquad
 F=\sum_{\substack{a,b\ge1\\(ab,10)=1}} V_{a^2b^4}B .}       \tag{1}
\]
Equivalently \(B\) is the selection at five of the
[ordinary Lambert quotient](quadratic_line_radius_strip_singular_grid_cmordinary.md)
\(A^8/\Delta\). To verify the theta version, the right side
for \(B\) counts positive \(2u^2+5v^2=n\) with both variables odd
and \(5\nmid u\). This last condition matters globally, since
\(55=2\cdot5^2+5\) passes the bare theta product.

For \(n=7\bmod8,\ 5\nmid n\), the two reduced positive forms of
discriminant \(-40\) are \((1,0,10),(2,0,5)\). The first cannot
represent this odd class modulo eight. Thus in
\(\mathbb Z[\sqrt{-10}]\) all ideals of norm \(n\) lie in the
other class. Multiplying by the prime above two gives the principal
ideal of \(2u+v\sqrt{-10}\), with the two possible unit signs.
Hence the positive representation count is
\(\tfrac12\sum_{d\mid n}\chi_{-40}(d)\). The selection at five is
necessary for a representation. If an inert prime occurs to an odd
power the count vanishes, and two split primes of odd exponent give
even parity. On selected \(n\) with a single odd exponent, its prime
\(P\) is seven modulo eight and nonsquare at five, so it splits.
All even exponents contribute odd factors, and the bit is precisely
that of \(\tau(n)/2\).

Odd squares prime to five preserve selection. If there are several
odd exponents, every square removal still leaves several and all
terms in (1) vanish. For a single odd exponent, the local generating
series for the other primes and for its prime \(P\), respectively,
after the two dilations are
\[
 \frac{1}{(1+x^2)^2(1+x^4)}=\frac1{1+x^8},\qquad
 \frac{x}{(1+x^4)^2(1+x^2)}
       =\frac{x+x^3+x^5+x^7}{1+x^{16}} .
\]
These give exactly the [eight-factor bit](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md).
Combining equal scales \(c=ab^2\) keeps \(V_{c^2}B\) once when
each \(v_p(c)\) is zero or one modulo four.

If \(s\) is odd and squarefree, prime to five and with no prime
factor in \(7,23\bmod40\), it follows that
\[
                  \boxed{U_sF=V_{s^7}F.}                      \tag{2}
\]
Indeed any such prime in a marked integer must occur to exponent
divisible by eight. Requiring \(s\mid n\) is therefore equivalent
on marked integers to pulling out \(s^8\), with the remainder
having exactly the same mark. In particular (2) has first term
\(q^{7s^7}\). The corresponding equation for \(B\) has \(s\)
instead of \(s^7\). For \(s=7\) the core itself violates (2)
at index one. For \(s=9\) use the marked integer \(7\cdot3^8\)
at index \(7\cdot3^6\).

## Clearing the theta selector

For any nonzero selector \(Q\), set \(P=QF\). Use
\(x=q^{1/s}\) and a primitive \(s\)-th root \(\zeta\). Write
\(Q_i=Q(\zeta^i x)\) and similarly for \(P_i\). Then
\[
 \sum_{i=0}^{s-1} P_i\prod_{j\ne i}Q_j
   = \left(\prod_{i=0}^{s-1}Q_i\right) V_{s^7}F .              \tag{3}
\]
Filtering by the roots gives \(sU_sF=U_sF\), as \(s\) is odd.
In particular at \(s=3\), the unrestricted identity reads
\[
 U_3\big[(\Delta F)(\Delta^2+\Delta\Delta_9+\Delta_9^2)\big]
       =\frac{\Delta^4}{\Delta_3}F(q^{3^7}).                  \tag{4}
\]
The components of \(\Delta(x)\) have exponents zero or one
modulo three. Their quadratic conjugate product is the parenthesis
in (4). The product of all three translates is
\(\Delta^4/\Delta_3\) by applying them to
\(q\prod_{n\ge1}(1+q^n)^{24}\). The same filter works with a
restricted selector by retaining its own two components.
This identity is sparse on the extracted series. At the physical
shell \(2^H-w^2\) is never divisible by three, so (2) at three
does not directly answer its coefficient.

## A finite obstruction after additive projection

Consider holomorphic modular forms \(P,Q\) on \(\Gamma_1(\ell)\)
with integral Fourier coefficients and integral weights bounded by
\(k\). Their weights may differ. Suppose \(\bar Q\) is nonzero
modulo two of order \(\nu\), and \(\bar P=\bar QF\) through
degree \(\nu+7s^8\), where \(s\) satisfies (2). Then
\[
                         \boxed{k\ell^2\ge84s^4.}               \tag{5}
\]
In fact form the **left** side of (3) with the characteristic-zero
forms evaluated at \((z+i)/s\), \(q=e^{2\pi i z}\). Each translate
is modular on \(\Gamma(\ell s)\) by conjugating its matrices by
\(\left(\begin{smallmatrix}1&i\\0&s\end{smallmatrix}\right)\).
It is holomorphic at the cusps since this is a positive determinant
rational change. Translation by one permutes the translates, so the
sum is modular on \(\Gamma_1(\ell s)\) with weight at most \(sk\).
Its coefficients are integral by the cyclotomic symmetry. Modulo two
the order of \(\prod Q_i\) is \(\nu\). The first omitted input term
in any \(P_i\) gives order strictly above
\((\nu+7s^8+(s-1)\nu)/s=\nu+7s^7\) in the sum. By (2) and (3)
the latter order is attained. The Sturm bound and
\([\mathrm{SL}_2(\mathbb Z):\Gamma_1(\ell s)]\le(\ell s)^2\)
give \(\nu+7s^7\le sk(\ell s)^2/12\), proving (5).

For arbitrarily large \(s\) this excludes a fixed such quotient
for \(F\). It also excludes a fixed congruence modular product
for \(\Theta F\) when \(\Theta\) is an unrestricted or a fixed
dyadic theta selector. For the latter, raise the product and
selector to the fourth power to clear the half-integral weight.
The fourth power of the selector is the rank-four theta series
of a coset of \(2^{m+2}\mathbb Z^4\) with integral exponents.
The shifted lattice theta transformation gives a congruence
subgroup, and period one permits \(\Gamma_1\) at a common level.
The same proof applies to \(F^4\), since \(U_s(F^4)=(U_sF)^4\)
for odd \(s\), multiplying the leading order by four.

### Explicit witnesses at the scheduled height

For \(X\) a power of two at least \(2^{1024}\), take
\(s=n^2+1\) with \(n\) a multiple of ten in \([X,4X/3)\).
One can choose \(s\) squarefree. Every possible prime divisor
is one modulo four, prime to ten. Each \(p^2\) excludes at most
two residue classes of \(n/10\). Among the \(A>X/31\)
possible values, the fraction lost is at most
\[
  2\sum_{j\ge7}j^{-2}+\frac{2\pi(2X)}A
     \le \frac13+\frac{372}{\log(2X)} < 1 .
\]
Here \(\pi(y)<3y/\log y\) at these sizes follows for example
from \(\sum_{p\le y}\log p\le y\log4\) by splitting at
\(\sqrt y\). All remaining \(s\) satisfy (2) and
\(X^2<s<2X^2\). This is an existence argument requiring no
large witness search.

At \(K=166490646,\ H=2K+3\), set \(X=2^{20811330}\).
Then \(7s^8<2^{11}X^{16}=2^{2K-1}\) and
\(84s^4>84X^8>2^K\). Any such quotient matching \(F\)
through the full target prefix therefore requires
**\(k\ell^2>2^{166490646}\)**. For a modular form matching
\(\Delta F\) through the same prefix take \(Q=\Delta\),
\(\nu=1\) and count the denominator's weight 12.

For a restricted selector, first remove its leading monomial,
so merely having a long initial gap is free. Let \(T=2^{m+2}\)
and \(w_*\) be the least absolute representative. The normalized
selector is one up to its next exponent
\[
                G=(T-|w_*|)^2-w_*^2=2T(T/2-|w_*|).
\]
Thus the normalized product agrees with \(F\) through \(G-1\).
On the [actual roots](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md)
we have \(T\ge2^{K-23},\ 0<w_0<2^{K-60}\) and \(G>2^{2K-47}\).
Using \(X/8\) above gives **\(k\ell^2>2^{K-24}\)** for a
quotient matching that normalized prefix. At an adaptive descendant,
\(T/2\) is a multiple of the original stride, hence the gap to
the half-stride is at least \(w_0\ge2^{K-W+3}\). Now
\(G\ge2^{2K-W-19}\). With \(W=37000000\), using
\(X/2^{W/16+2}\) gives **\(k\ell^2>2^{147990630}\)**.
The root depths are \(K-25,K-24,K-23\). At every occupied
descendant the nearest representative belongs to the original
window. The [endpoint bound](quadratic_line_radius_strip_singular_grid_cmlength.md)
gives \(2^H-w_*^2>2^{H-25}\), above the short witness prefixes
used in both restricted claims.

These bounds concern matching a full series prefix with integral
holomorphic congruence forms or their quotients. They limit a dense
implementation sized by weight and level. A succinct formula for
a high-weight form, or one coefficient without its prefix, need
not incur that cost. The 7.0209 T4-day allowance per answer
therefore remains a target for a separate evaluator.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspindiltheta.py
~~~

The [check](quadratic_line_radius_strip_singular_grid_cmspindiltheta.py)
matched the seed and two-layer ordered bit through degree 65,536.
The first interval had 171 ordinary and 130 two-layer ones with
43 changes. The second had 900 and 697 with 205 changes. All 501
addressed totals matched, 165 odd. The two cubic products started at
15,310 and 15,334 as predicted. The larger odd-section probes
covered 3,876 local exponent combinations. Cost **.42 M4 CPU
seconds**, .48 elapsed and 21,233,664 bytes peak RSS. No production
powers, model fitting, GPU or cloud. The next test is a sparse
section identity acting on the requested coefficient after the
selector, without matching all earlier coefficients.

## Follow-up protocol · the four-factor mark and the seven mask

Use the permutation of the \(s\) translates to improve the index
bound in (5). Predict a common subgroup
\(\Gamma_1(\ell)\cap\Gamma_0(s)\) even when \(s,\ell\) share
primes. Check the conjugating matrices directly at \(s=3,13\)
and then \(17,39\), including nontrivial diagonal classes
modulo \(s\). Require the permutation and full congruence at every
tested matrix. Check both extracted orders for the four-factor
and eight-factor marks before and after excluding multiples of
seven in the seed. Compare a mask in the seed to the same
exclusion in the offset selector at each addressed power through
\(K=7\). Reject on any mismatch. Time only the new checks.

### The smaller index

For \(L=4,8\) put \(F_L=\sum_{n=7,23\bmod40}
(\tau_L(n)/L\bmod2)q^n\), so \(F_8=F\). The
[four-factor population](quadratic_line_radius_strip_singular_grid_cmspinfourprice.md)
can use \(F_4=\sum_{(a,10)=1} V_{a^2}B\). Indeed its two
local series from (1) are now \(1/(1+x^4)\) and
\((x+x^3)/(1+x^8)\). In both cases the only possible core
primes are seven or 23 modulo 40.

Write \(J\) for \(F_L\) or its restriction to \(7\nmid n\).
Its first exponent \(c_0\) is **7** without that restriction,
**23** with it. Take \(s\) as in (2), in particular prime to
seven. Both choices have
\[
                  U_s J = V_{s^{L-1}}J .
\]
The main term of the cleared sum consequently has order
\(\nu+c_0s^{L-1}\) as soon as \(\bar P=\bar QJ\) through
\(\nu+c_0s^L\). Denote the two integral weights by \(k_P,k_Q\).

Set \(\alpha_i=\left(\begin{smallmatrix}1&i\\0&s\end{smallmatrix}\right)\).
For \(\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)
\in\Gamma_1(\ell)\cap\Gamma_0(s)\), choose
\[
 j=(b+id)/(a+ic)\bmod s,\qquad
 \alpha_i\gamma\alpha_j^{-1}=
 \begin{pmatrix}
 a+ic & (b+id-j(a+ic))/s\\
 sc & d-jc
 \end{pmatrix}\in\Gamma_1(\ell).
\]
Here \(c=0\bmod s\) and both diagonal entries of \(\gamma\)
are units modulo \(s\), so this permutes the indices. The
automorphy factor of the translated form is \(cz+d\) to its
weight, independently of \(i\). Thus the symmetric cleared sum
is modular on the intersection even when \((\ell,s)>1\).
The index of the intersection is at most the product of the
two indices. Writing \(C_s=\prod_{p\mid s}(1+1/p)\) gives
\[
 \begin{split}
 12(\nu+c_0s^{L-1})&\le (k_P+(s-1)k_Q)\ell^2 s C_s,\\
 k\ell^2 &\ge \frac{12c_0s^{L-3}}{C_s}
     \ge\frac{12c_0s^{L-3}}{1+\log s},\qquad
 k=\max(k_P,k_Q).                                             \tag{6}
 \end{split}
\]
The last inequality uses squarefreeness and the harmonic sum
over divisors. For \(Q=1\) the first line improves the power
of \(s\) in the lower bound by one. The new index is what
makes the four-factor quotient bound grow with \(s\).

### Mask placement and scheduled lower bounds

At a fixed target \(D_0=2y^2\), suppressing multiples of
seven in the seed gives the same target coefficient as keeping
the seed and suppressing \(w^2=D_0\bmod7\) in the selector.
These two series need only agree **at that coefficient**.
Placing any further preliminary exclusions on offsets also keeps
the seed's leading exponent at seven. For instance the full
mask through \(2^{17}\) in the two-coordinate plan can be
implemented this way.

Let \(w_i=w_0+iT_0\) be the positions of a scheduled root before
any masks. Since \(0<w_0<T_0/4\), for \(i\ne j\)
\[
 |w_i^2-w_j^2|=|i-j|T_0\,|2w_0+(i+j)T_0|\ \ge 2T_0w_0 .
\]
This stays true for **every nonempty subset**, even when the
closest coordinate is struck. A singleton has no later term.
After removing the leading monomial, any such selector therefore
agrees with one through degree \(2T_0w_0-1\). The root bounds
\(T_0\ge2^{K-23},\ w_0\ge2^{K-W+3}\) give
\(2T_0w_0\ge2^{2K-W-19}\). For both the old and new populations
the surviving shifted target exceeds \(2^{H-25}\) by the
endpoint bounds. This argument only uses the actual finite
offsets for a single target, so the normalized prefix estimate
does not require a modularity assertion about that offset mask.

Use the squarefree witnesses above with \(X=2^x\). Both possible
leading exponents obey \(c_0s^L<2^{2Lx+L+5}\).
For the choices below \(C_s\le1+\log s<2^{26}\), so (6) gives
\(k\ell^2>2^{2x(L-3)-20}\). The last two columns are the
exponents of these strict lower bounds.

| Prefix matched | \(x\) at four | \(x\) at eight | Four factors | Eight factors |
|---|---:|---:|---:|---:|
| Whole seed through \(2^H\) | 41,622,660 | 20,811,330 | 83,245,300 | 208,113,280 |
| Normalized dyadic root, no offset mask | 41,622,654 | 20,811,327 | 83,245,288 | 208,113,250 |
| Any occupied normalized subset, \(W=37000000\) | 36,997,658 | 18,498,828 | 73,995,296 | 184,988,260 |
| Any occupied normalized subset, \(W=46000000\) | 35,872,658 | 17,936,328 | 71,745,296 | 179,363,260 |

The first row also applies to a modular form matching the
unrestricted product \(\Delta J\) by taking \(Q=\Delta\).
The second row uses the larger initial gap of the unstruck
root. Both masked rows allow the seven restriction either in
the seed or on the offsets. These conclusions price a method
that matches every coefficient in the relevant prefix. They
give no time lower bound for extracting the sole target bit.

### Additional replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'import quadratic_line_radius_strip_singular_grid_cmspindiltheta as test
test.refinement()'
~~~

The two ranges checked 58 and 166 matrices, including 204 in
total with nontrivial lower diagonal entry modulo \(s\).
All 5,378 conjugating matrices and their permutations passed.
The same run checked 2,352 sparse coefficient cases and 2,024
mask comparisons. Omitting the mask changed 53 bits. Additional
time **.06 M4 CPU seconds**, .07 wall, 18,923,520 bytes peak
RSS. Combined with the first checks this used **.48 M4 CPU
seconds**, .55 summed wall and 21,233,664 bytes peak RSS.
