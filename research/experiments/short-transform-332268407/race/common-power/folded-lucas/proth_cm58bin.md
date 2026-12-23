# A determinant-58 factorial identity and the minimum Jacobi ratio

Write \(n=1+58S^2\), \(S>0\) even, \(m=232\), \(t=(n-1)/m=S^2/4\).
Set \(\chi(d)=(-232/d)\) in Kronecker notation and
\(H=\{1\le h<232:\chi(h)=1\}\). There are 56 elements. Then
\[
  \boxed{\quad -4\prod_{h\in H}(ht)!\equiv [n\text{ prime}]\pmod n.\quad}       \tag{1}
\]
For a prime there is also a ratio of **15 binomials to 13** with
predicted residue four. This number of factors is minimal for the
weight-two Jacobi-sum construction below, even allowing every
denominator dividing \(n-1\). Clearing denominators can make the
prediction hold on composites because both sides vanish.

The factorial product in (1) is equivalent to Wilson's test on
this family. At \(S=2^{166\,096\,403}s\), even the smallest
factorial index is at least \(2^{332\,192\,804}\). The identities
supply no fast evaluation for the [prize interval](proth_diffusion_fareypool.md).
[Proof checks and small experiments](proth_cm58bin.py)

## Prime prediction

For \(a,b>0,\ a+b<m\), put
\[
 B(a,b)=\binom{(a+b)t}{at},\qquad
 N=\prod_{\substack{1\le a<58\\ \chi(a)=1}} B(a,116-a),\qquad
 D=\prod_{\substack{1\le a<58\\ \chi(a)=-1}} B(a,116-a).
\]
At a prime \(p=n\) the assertion is \(N/D=4\bmod p\).

Take a generator \(g\) of \(\mathbf F_p^\times\) and the character
\(\lambda(g)=\zeta_m\), extending nontrivial characters by zero.
At the chosen prime of \(\mathbf Q(\zeta_m)\) over \(p\), reduce
\(\zeta_m\mapsto g^t\). Define
\[
 G_a=\sum_{x\ne0}\lambda^{-a}(x)\zeta_p^x,\qquad
 J(a,b)=\sum_x\lambda^{-a}(x)\lambda^{-b}(1-x).
\]
Character orthogonality gives \(G_aG_{m-a}=(-1)^{at}p\),
\(|G_a|=\sqrt p\), and grouping two summation variables by their
sum gives \(J(a,b)=G_aG_b/G_{a+b}\). The reduction of \(J(a,b)\)
is the sum of \(x^{p-1-at}(1-x)^{p-1-bt}\) over the field.
Only degree \(p-1\) contributes, so the residue is
\[
 -(-1)^{at}\binom{p-1-bt}{at}\equiv -B(a,b)\ne0\pmod p.
\]

Form \(Z\) from \(N/D\) replacing each \(B\) by \(J\).
The lower half of \(H\) consists of the 15 pairs \(a,116-a\)
in the numerator. The upper half consists of the 13 pairs
\(m-a,116+a\) from the denominator. Consequently
\[
 Z=p^{-27}\prod_{h\in H}G_h .
\]
Indeed \(G_{116}^2=p\), and each denominator pair contributes
\(p^{-2}\) after reflection. The signs in each pair cancel.

The subgroup \(H\) fixes \(Z\), so \(Z\in K=\mathbf Q(\sqrt{-58})\)
by the quadratic character of conductor 232. Here \(Z\) already
lies in \(\mathbf Q(\zeta_m)\) by its expression using the \(J\)'s.
It is integral away from \(p\), has norm \(p^2\), and is a unit at
the chosen prime since all the \(J\)'s are. Thus it generates the
square of the other prime over \(p\). The two prime generators are
\(1\pm S\sqrt{-58}\). Write \(\pi'\) for the one reducing to two
at the chosen prime. The only units of \(K\) are \(\pm1\), giving
\(Z=\pm(\pi')^2\).

Reduce the Gauss product at a prime above 29. The reduction of
\(\zeta_m\) has order eight. Each odd residue modulo eight occurs
14 times in \(H\), so pairing opposite residues gives \(p^{28}\)
for the product. Thus \(Z\equiv p\equiv1\bmod29\) in this residue
field. Also \(\sqrt{-58}\) reduces to zero, fixing the positive
sign. Now \(Z\equiv4\bmod p\), as claimed since \(15-13\) is even.

For \(f_a=(at)!\), Wilson reflection gives
\(f_a f_{m-a}=(-1)^{at+1}\bmod p\). The same pairing yields
\(\prod_H f_h=f_{116}^2D/N=-D/N\), proving (1) at primes.
For composite \(n\), the product includes \(f_{229}\) and hence
\(((n-1)/2)!\) as a factor. If \(n=uv\) with \(1<u<v\), both
\(u,v\) occur in this factorial. For \(n=u^2\) use \(u,2u\),
since \(n\ge233\). This proves (1) and
\(4\prod_H f_h=(n-1)!\bmod n\) throughout the family.

## Why no shorter Jacobi ratio works by this mechanism

Allow any \(d\mid p-1\) and \(a,b>0,\ a+b<d\), replacing \(m,t\)
in \(J\) with \(d,(p-1)/d\). Use characters from one compatible
generator convention. Let \(L\mid p-1\) be a common multiple of
232 and all denominators. The embeddings fixing \(K\) act through
\(H_L=\{h\in(\mathbf Z/L)^\times:\chi(h)=1\}\).
Write \([x]_d\) for the least nonnegative residue. At the chosen
prime the valuation after applying \(h\) is
\[
 C_{a,b}(h)=[\, [ha]_d+[hb]_d>d\,].
\]
The preceding polynomial sum gives a unit for no carry and zero
modulo \(p\) otherwise. The valuation in the latter case is exactly
one since \(J\overline J=p\) and \(p\) is unramified.

Over uniform \(h\in H_L\) the sharp bounds are
\[
                  13/28\le \mathbb E C_{a,b}\le15/28.             \tag{2}
\]
For \(d=232\) the count among 56 is exactly
\(28-\chi(a)-\chi(b)+\chi(a+b)\). At most two of these three
character values are nonzero, and both extremes occur.

For the general proof reduce \(x/d=c/r\) for \(x=a,b,a+b\).
The average of \(\{hx/d\}\) over \(H_L\) is \(1/2\) plus
\[
 \delta(x)=
 \begin{cases}
  -\dfrac{2\chi(c)}{\varphi(r)}
   \displaystyle\prod_{\ell\mid r,\ \ell\nmid232}(1-\chi(\ell))
       &232\mid r,\\[4pt]
  0&\text{otherwise},
 \end{cases}
\]
where the product is over primes. The unweighted mean on units
is \(1/2\) by reflection. The character-weighted term vanishes
unless \(\chi\) factors through \(r\), by primitivity. Otherwise
substitute \(hc\) and exclude the additional prime divisors by
inclusion-exclusion, using
\(\sum_{j=1}^{232}j\chi(j)/232=-2\) and the same normalized sum
over any whole number of periods.

For \(k=\nu_2(r)\ge3\), this gives
\(|\delta|\le 2^{3-k}/56\) since each additional odd prime
\(\ell\) contributes \(1-\chi(\ell)\le2\le\ell-1\).
For \(k<3\) the bias vanishes.
If the largest of the three \(k\)'s is positive it occurs twice,
by the 2-adic valuation of a sum. If the maximum is three, at most
two biases survive. At larger maxima two are bounded by \(1/112\)
and the third by \(1/56\). Adding the first two fractional parts
and subtracting the third proves (2).

A nonempty product of such Jacobi sums cannot belong to \(K\).
It is a unit at the identity and has a positive valuation at some
embedding fixing \(K\). For a ratio with \(r\) numerator and
\(s\) denominator terms to belong to \(K\), the two total carry
counts must agree at each such embedding. Thus \(13r\le15s\).
If its complex magnitude is \(p\), then \(r-s=2\), forcing
\(r\ge15,\ s\ge13\). This lower bound concerns an exact
quadratic-field lift. An accidental congruence modulo \(p\)
or an unrelated evaluation algorithm is outside the argument.

## What clearing denominators hides

In the original numerator replace the pairs \((1,115),(9,107)\)
by \((1,119),(9,121)\). In the denominator replace
\((3,113),(5,111)\) by \((3,117),(5,125)\).
Each replacement preserves the Jacobi ratio. For example the
first one changes it by \(G_{119}G_{113}/(G_{115}G_{117})=1\).
Write \(N',D'\) for the corresponding binomial products.
At each \(h\in H\) the two sides have equal carry counts.
Direct enumeration gives the following multiplicities.

| Carries on each side | 0 | 2 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|
| Original | 2 | 0 | 8 | 34 | 4 | 8 |
| Re-paired | 1 | 1 | 13 | 23 | 13 | 5 |

The original exceptions are \(1,115\). The re-paired exception
is just 1. For any \(q^e\parallel n\), the prime \(q\) splits since
\(58S^2=-1\bmod q\). For \(1\le j\le e\), put \(h=q^{-j}\bmod232\).
The exact low residue is
\[
        [at]_{q^j}=\frac{[ha]_{232}\,q^j-a}{232}.
\]
The right side is integral and in range since \([ha]_{232}q^j\)
is positive and congruent to \(a\) modulo 232. Thus the carry at
this place in the binomial valuation is exactly \(C_{a,b}(h)\).
For \(q\ne1\bmod232\) at least half of these \(j\)'s have \(h\ne1\).
Both products therefore vanish modulo \(q^e\). In particular
\(N'=4D'\bmod n\) holds automatically for every composite with
no prime factor one modulo 232. For \(S=64\),
\(237569=353\cdot673\) gives \(N'=D'=0\bmod n\).

One may instead require every tested binomial to be a unit.
Just three pairs \((1,39),(2,76),(3,36)\) cover all 55
nonidentity classes at the first digit. No two suffice. The
replay enumerates all 4,202 distinct carry sets of the permitted
pairs at denominator 232 and intersects the lists of possible
partners for each missing class. This is a screen. For example
\(S=2^3(3073+6\cdot111809)\) yields
\[
 n=37\,748\,257\cdot44\,661\,857.
\]
Both primes are one modulo 232 and exceed \(2^{24}\). All
binomials with \(a+b\le130\) are units. Indeed for either ordering
\(p,q\) of these factors,
\(t=(p-1)/232+p(q-1)/232\) and \(130q<232p\), so neither
base-\(p\) digit produces a carry.

## Checks and cost

The replay tested 128 direct Jacobi sums at four primes, reducing
both at the prime and in the auxiliary characteristic 1,161,857.
There it checked the norm of every sum and the quadratic equation
\(Z^2-(4-2p)Z+p^2=0\) for both ratios. It also checked 624 general
denominator cases, 803 prime-power comparisons, and direct factorial
and exact binomial evaluations on 12 primes and five composites.

Even the smallest allowed binomial has size at least
\(\binom{2t}{t}\ge2^t\). A blocked factorial evaluation for
indices of order \(t\) still takes about \(\sqrt t\) large-modulus
operations in the [ordinary scheme](proth_eta_strassen.md).
The small replay used 0.180406 internal CPU seconds, 0.25 elapsed
and 28,786,688 peak resident bytes. Development checks were
additional. GPU use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58bin.py
~~~
