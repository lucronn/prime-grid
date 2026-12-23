# Localizing the triangular collapse by ternary symmetries

## Protocol · 2026-12-19

For odd \(s>0,\ (s,6)=1\) use \(N=16s^2-3u^2>0\)
at positive odd \(u\). Seek a computable parity on a proper
progression after requiring \((u,s)=1\). Compare with the
[complete triangular mask](quadratic_line_radius_strip_triangles.md).
Require exact agreement with both positive-square markers.

* An exploratory census through \(s=105\) suggested sign classes
  modulo 16 and divisibility by three. Test the explicit formulas
  below at all fresh eligible centers \(107\le s\le343\).
  Include first powers, squares, cubes, mixed prime products
  and repeated roots. Test the odd and even \(16B\) extensions
  for \(1\le B\le4096,\ B=1\bmod3\), with all eligible wheel
  subsets of its prime divisors. Check the corrected special
  center 13, and look for failures when its correction is omitted.
* Test whether the same residue data determine the two children
  modulo 32, or a cut at \(u=s\). Count any nonprime parity
  contributions on toy odd progressions. Use tiny exact square
  tables and one low-priority local process. No inference about
  large prime densities from these controls.

## Orbit calculation

All counts below are modulo two. Let \(B>0,\ B\equiv1\pmod3\),
\(N=16B-3u^2>0\), with \(u>0\) odd. Then \(N\equiv13\pmod{24}\).
The [two norm markers](quadratic_line_radius_strip_other_forms.md)
and [divisor identity](quadratic_line_radius_strip_ternary_line.md)
give
\[
 f(N)=\#\{x,v>0\text{ odd}:x^2+12v^2=N\}
     =\#\{x,v>0\text{ odd}:x^2+4v^2=N\}
     =\tau(N)/2\bmod2 .
\]
A mark is equivalent to \(N=p z^2\) with \(p\) prime,
\(p\equiv13\bmod24\) and \(v_p(z)\) even. The parity on any
set of \(u\)'s is therefore the parity of the corresponding
positive ternary representations.

Choose signs of \(x,u\) with \(x\equiv u\bmod4\) and
\(A=(x+3u)/4>0\). This is unique since \(3\nmid x\). Put
\(L=(x-u)/4\). The inverse and equation are
\[
  x_{\rm pos}=|A+3L|,\quad u_{\rm pos}=|A-L|,\qquad
  A^2+3L^2+3v^2=4B.
\]
Modulo four, \(A\) is odd and \(L\) even. Modulo eight,
\(4\mid L\) for odd \(B\), while \(L=2\bmod4\) for even \(B\).
Reversing \(L\) is an involution on representations.

For odd \(T\equiv1\bmod3\) the same signed substitution on
\(A^2+3v^2=4T\) gives \(a>0,\ b\in\mathbb Z,\ a^2+3b^2=T\),
where \(a,b\) have opposite parity. Conversely
\(A=|a+3b|,\ v=|a-b|\). Each \(b>0\) gives two traces
\(|a\pm3b|\), while \(b=0\) contributes once exactly for a
square \(T\). Thus the odd positive pair count is \([T=\square]\).

### Elementary binary form count

For \(n>1,\ (n,6)=1\), primitive positive representations by
\(x^2+3y^2\) number \(2^{\omega(n)-1}\) if every prime divisor
is 1 modulo three, and zero otherwise. For the union of
\(x^2+6y^2\) and \(2x^2+3y^2\) the same count holds with
allowed prime classes \(1,5,7,11\bmod24\).

Indeed each root \(t^2=-d\bmod n\), \(d=3,6\), yields the
positive form \(nX^2+2tXY+(t^2+d)Y^2/n\). Reduce by an
oriented change of basis to \(AX^2+2B'XY+CY^2\) with
\(|2B'|\le A\le C\) by taking a shortest primitive first
vector and shifting its complement. Then \(A\le\sqrt{4d/3}\).
At \(d=3\) the only extra possibility has all values even,
impossible since the form represents \(n\). At \(d=6\) only
the two stated forms occur. Each has oriented stabilizer
\(\{\pm I\}\) by uniqueness of the shortest vector up to sign.
The first column in a basis giving the original leading
coefficient \(n\) is a primitive representation. Conversely
extend a primitive representation to an oriented basis.
Changing the complement shifts the mixed half-coefficient by
a multiple of \(n\), recovering a well-defined root. Thus roots
correspond to primitive signed representations modulo global
sign. Neither coordinate vanishes here, so each positive pair
accounts for two roots. The root count follows by quadratic
reciprocity, simple lifting and CRT.

### Sign classes modulo eight

Write \(\langle u\rangle_m=\min(u\bmod m,-u\bmod m)\).
For odd \(B\), reversing \(L\ne0\) preserves this class
modulo eight. At \(L=0\) the pair \(|a\pm3b|\) changes
class precisely when the even member of \(a,b\) is 2 modulo
four, equivalently \(B=5,7\bmod8\). For square \(B\) only the
singleton \(\langle\sqrt B\rangle_8\) survives. For nonsquare
\(B\) both classes have parity
\[
 [B=5,7\bmod8]\ \tau(B)/2.
\]
To see the divisor factor, strip the common square scales
from \(a^2+3b^2=B\). If every inert prime has even exponent,
the primitive count above sums to half the product of \(e+1\)
over split prime powers, equal modulo two to \(\tau(B)/2\).
An odd inert exponent forces another odd inert exponent since
\(B=1\bmod3\), so both counts then vanish modulo two.

For even \(B\), \(L=\pm2t\) with \(t>0\) odd gives one
contribution to each sign class. The odd pair count at
\(T=B-3t^2\) reduces this to counting odd positive pairs
\(a^2+3t^2=B\). Such pairs require \(B=4\bmod8\). The same
substitution at \(B/4\) leaves **both** classes with parity
\([B=4s^2,\ s\text{ odd}]\).

### Screening by a wheel

Let \(S\mid B\) be odd and squarefree. Call it protected if
each \(p\mid S,\ p=13\bmod24\) has a partner \(q\mid S\)
with \((-3p/q)=-1\). For **any** subset \(R\) of positive
odd parameters, write \(F(B,R)\) for the sum of marks there,
taking only positive \(N\). Then
\[
 F(B,\{u\in R:(u,S)=1\})=
 \bigoplus_{\substack{d\mid S\\ d^2\mid B}}
 F(B/d^2,\{w:dw\in R\}).
\]
In inclusion-exclusion a factor \(p\mid d,\ p^2\nmid B\)
forces \(v_p(N)=1\) since \(d\mid u\). A mark would have this
unique prime of odd exponent, \(p=13\bmod24\), and
\(3u^2+pz^2=16B\). The partner forces \(q\mid u,z\),
so toggling \(q\) in \(d\) cancels the term at this same \(u\).
If \(q^2\nmid B\) it is impossible.

For \(d^2\mid B\) set \(w=u/d,\ M=N/d^2\). The divisor
formula gives
\[
 f(d^2M)=f(M)\oplus
 \bigoplus_{\substack{p\mid d\\p=13\bmod24}}[M=pz^2].
\]
Only a single odd prime exponent in \(M\) can contribute.
Increasing that exponent by two toggles the parity. For each
correction with \(q\nmid d\) the equation
\(3w^2+pz^2=16B/d^2\) forces \(q\mid w,z\). Divide both by
\(q\) and replace \(d\) by \(dq\). The inverse multiplies both
by \(q\), and \(u\) is preserved. This proves the projection.

Consequently all protected wheels with at least two primes
give zero in both classes modulo eight. For a square or four
times an odd square, any wheel prime toggles the same scaled
answer. For odd nonsquare \(B\) a surviving summand requires
\(B=pz^2\). Any wheel prime other than \(p\) then toggles two
equal contributions, since its square is 1 modulo eight and
the odd exponent at \(p\) is unchanged.

## One progression at square centers

Take \(B=s^2,\ (s,6)=1\). At \(L=0\) we have \(3\nmid A\).
For \(L=\pm4t,\ t>0\), exactly one of \(|A\pm4t|\) is
divisible by three if \(3\nmid t\), and neither otherwise.
The odd pair count at \(T=s^2-12t^2\) proves
\[
 F(s^2,\{u=3\bmod6\})
 =\#\{a,t>0:a^2+12t^2=s^2,\ 3\nmid t\}\pmod2 .
\]
Strip the common scale, prime to three, leaving center \(n\mid s\)
and primitive \(a,t\). The coprime positive integers
\((n-a)/2,(n+a)/2\) have product \(3t^2\). Hence they are
\(\{c^2,3b^2\}\), \(t=cb\), giving a bijection with primitive
positive \(n=c^2+3b^2\) having \(3\nmid b\). Here \(3\nmid c\).

For a split prime \(p\) use its unique positive
\(p=c_p^2+3b_p^2\). Write \(H(1)=0\). For \(n>1\) set
\(H(n)=1\) exactly when **every** \(p^e\parallel n\) satisfies
\[
 p=1\bmod3,\qquad 3\nmid b_p,\qquad 3\nmid e.
\]
This is the preceding primitive count modulo two. For split
primes all primitive pairs arise from
\[
 \prod_{p^e\parallel n}(c_p+\sigma_p b_p\sqrt{-3})^e,\qquad
 \sigma_p\in\{-1,1\},
\]
up to simultaneous conjugation and signs of the coordinates.
Reduction at the two roots of \(-3\bmod p\) shows that
exactly one component vanishes at each \(p\), specifying
\(\sigma_p\). This proves primitivity and distinctness modulo
conjugation. The binary count proves exhaustion.
The slope \(b/c\bmod3\) adds under multiplication since
\((\sqrt{-3})^2=0\bmod3\). If one slope summand vanishes,
flipping its sign pairs all nonzero sums modulo simultaneous
negation, with no nonzero sum in the one-prime case. Otherwise
there are \((2^k-(-1)^k)/3\) conjugate pairs with nonzero sum
for \(k=\omega(n)\), an odd integer. This follows by the
three-residue recurrence for adding \(\pm1\), or a roots of
unity filter.

The raw answer is \(\bigoplus_{n\mid s}H(n)\). A protected
wheel \(S\mid s\) leaves
\[
  \bigoplus_{\substack{n\mid s\\ (s/n,S)=1}} H(n).
\]
For nonempty \(S\) this is the product of the required local
conditions on its prime powers, times
\(1+e-\lfloor e/3\rfloor\) for every optional split prime
power \(p^e\parallel s\) with \(3\nmid b_p\). For \(S=1\)
subtract one for the empty divisor. Full protected screening
leaves exactly \(H(s)\). Thus any product of powers of known
primes \(p=7\bmod24\) with supplied \(3\nmid b_p\) and
exponents prime to three gives an odd **primitive** progression.
For instance \(s=7\cdot19\) also works since both primes
satisfy their local conditions. The calculation needs certified
prime powers and their norm pairs supplied with the center.

The remaining ternary representation can itself give an
unmarked parameter. At \(s=67=8^2+3\cdot1^2\), the primitive
binary pair gives \(a=61,\ t=8\). The surviving
\(L=-32,\ A=v=61\) representation uses \(u=93\), yet
\(N=45\,877=13\cdot3529\) is unmarked because 3529 is
nonsquare and prime to 13. The odd parity belongs to the
whole progression.

## Four sign classes at square centers

For \(r=1,3,5,7\) the raw parity on
\(\langle u\rangle_{16}=r\) is
\[
 [r=\langle s\rangle_{16}]\oplus
 J(s)[\langle r\rangle_8\ne\langle s\rangle_8]\oplus K(s),
\qquad
 J=\sum_{\substack{p^e\parallel s\\p=7,13\bmod24}}\lceil e/2\rceil,
\quad K=\sum_{\substack{p^e\parallel s\\p=5,7\bmod24}}\lceil e/2\rceil.
\]

At \(L=0\) we have \(a^2+3b^2=s^2\), \(a\) odd, \(4\mid b\).
The singleton \(b=0\) gives the first term. For \(b>0\)
the two traces cancel when \(8\mid b\). Otherwise \(b=4z\)
with \(z\) odd. As \(a\equiv\pm s\bmod8\), the traces hit
both classes above the opposite class modulo eight. Thus
\(J\) counts positive \(a^2+48z^2=s^2\) with odd \(z\).

For \(L=\pm4t,\ t>0\), even \(t\) cancels. Odd \(t\) gives
\(T=s^2-12t^2=5\bmod8\), so the second substitution has
\(a\) odd and \(b=2w\) with \(w\) odd. The two traces
\(|a\pm3b|\) lie in opposite classes modulo eight. Each
trace gives \(|A\pm4t|\) in two distinct classes modulo 16
above a common class modulo eight. Thus each positive
\(a^2+12w^2+12t^2=s^2\), \(w,t\) odd, contributes to all
four classes. Exchanging \(w,t\) leaves the diagonal, so
\(K\) counts positive \(a^2+24z^2=s^2\) with odd \(z\).

After stripping common scales, at center \(n\mid s\) the
coprime pair \((n\pm a)/2\) has product \(12z^2\) or \(6z^2\).
For \(J\) it is \(\{x^2,3y^2\}\) with \(xy=2z\), equivalent
to a primitive positive \(n=x^2+3y^2\) in classes \(7,13\bmod24\).
For \(K\) it is \(\{x^2,6y^2\}\) or \(\{2x^2,3y^2\}\), with
\(x,y\) odd, giving classes \(7,5\bmod24\), respectively.
The converses follow by reduction modulo eight and three.
The binary count is odd only for a prime power, whose exponent
must be odd to land in these classes. Summing over \(n\mid s\)
gives the stated \(J,K\).

For a protected wheel, sum the raw answers at
\(s/d,\ \langle r/d\rangle_{16}\) over \(d\mid S\), using
modular inverses. Every term vanishes in the sum when
\(\omega(S)\ge2\) since the singleton and class comparison
are invariant, and \(J,K\) are additive over prime powers.

At \(s=p^e\), even for \(p=13\bmod24\), one can compute the
full primitive answer. A possible correction must satisfy
\(3w^2+pz^2=16p^{2(e-1)}\). Repeatedly divide \(w,z\) by \(p\)
to reach \(3w_0^2+pz_0^2=16\), forcing \(p=13,\ w_0=z_0=1\).
This correction occurs exactly at \(u=s\), prime to three.
Hence \(H(s)\) also holds for the primitive progression at
every prime power, and the primitive sign parity is
\[
 [2\nmid e]\big(
 [p=7,13\bmod24][\langle r\rangle_8\ne\langle s\rangle_8]
 \oplus [p=5,7\bmod24]\big)
 \oplus[p=13][r=\langle s\rangle_{16}].
\]
For \(p=5\bmod24,\ e\) odd, all four classes are odd.

## Reproduction and limits

Run [the tiny audit](quadratic_line_radius_strip_primitive_orbits.py)
with `/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_primitive_orbits.py`.
Both square tables agree on every \(N=13\bmod24\) through
\(16\cdot343^2\). The general check covered 1,366 centers,
67,303 positions and 4,029 wheel choices, including 823 with
at least two primes and 119 of those requiring a partner.
The 35 exploratory square centers gave 2,122 positions and
80 wheel choices. The 80 fresh centers gave 20,783 positions
and 216 choices, including 30 protected multi-prime wheels.
All asserted parities agreed. Omitting the \(p=13\) correction
fails at \(s=13,169\). Five multi-prime centers across the two
ranges lacked protection for their full wheel.

Of the 76 fresh centers with a covered primitive formula,
15 gave odd progression parity. The 2,169 primitive marks on
those 76 progressions included 138 composites by a separate
prime table. At \(s=61\), one of 13 marks is \(u=69\),
\(N=45253=13\cdot59^2\). These counts describe a finite
exhaustive check. The two square implementations cross-check
identities. Independent large-scale validation is open.

* At fresh primes \(s=127,223\) the residue modulo 96 is 31,
  the primitive classes modulo 16 are \(\{1,7\}\), and the
  progression parity is zero. The two supports modulo 32 are
  \(\{3,5,7,11,13,15\}\) and \(\{1,3,5,9,11,13\}\).
* At \(s=131,227\) the same data are \(35,\varnothing,0\).
  The primitive parity on \(u\le s\) is respectively zero and
  one. Thus those residue data alone cannot give either split.

One Apple M4 thread on Python 3.14.6 took 0.16 CPU seconds,
0.20 wall seconds, 26,378,240 bytes peak RSS in the replay.
The initial audit and exploration used 0.18 and 0.07 CPU
seconds, giving 0.41 total with peak RSS 27,230,208 bytes.
No model training, GPU or cloud runs. The formulas are exact
with supplied center data. No empirical enrichment is credited.

At the digit target \(16s^2>10^{99999999}\) requires
\(\log_2s>166096401\). Map each reduced residue in
\([1,s/2]\) to its odd part \(w\), then use \(u=3w\).
This stays primitive and \(u<4s/\sqrt3\). Each output
has at most \(1+\log_2s\) preimages. Since the \(i\)-th
distinct prime divisor is at least \(i+1\),
\(\phi(s)/s\ge1/(1+\omega(s))\). Thus the progression
still covers at least \(s/[2(1+\log_2s)^2]>2^{166096343}\)
positions, including some that can fall below the digit
threshold. The parity supplies no cheap child selection,
no guaranteed prime, and no fixed large divisor of \(N-1\)
for the trace certificate. End-to-end discovery, proof
and independent replay remain unpriced for this family.
The next test is to find an additional invariant for nested
children that distinguishes both counterexample pairs and
remains computable from supplied local center data.
