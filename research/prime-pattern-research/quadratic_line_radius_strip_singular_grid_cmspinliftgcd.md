# One-coordinate corrections on the full real period

## Protocol · 2026-12-19

On the [full lifted period](quadratic_line_radius_strip_singular_grid_cmspinwordlift.md)
predict exact equality of three integer counts on each selected
signed label. Compare all coprime pairs, pairs with squarefree
first norm and pairs with squarefree second norm. Construct the
bijections explicitly. Try keeping only the inherited squarefree
norm in both child types. Identify and count every excess term
if this fails. Test the placement of the real boundary and
whether ordinary false marks with a small square cofactor vanish.

Replace a one-norm squarefree test by unrestricted repeated
square dilations. Predict an exact binary characterization of
the accepted exponents and a uniform tail guarantee on all
scheduled queries. Test against independent primitive spin
counts at \(K=3,\ldots,7\), then \(8,\ldots,11\). Include all
signed labels, both child types, repeated primes and both
residues of \(2^H\) at five. Check the two inherited sides,
the uncorrected period and dropping the selector as controls.
Compare direct counts of unrestricted tuples with the local
test through 4096. Reject exact claims at the first discrepancy.
Use only small integers and one low-priority process.

## One norm suffices, including for integer counts

Write \(D=2^{K+1},\ H=2K+3,\ X=\sqrt{2D^2}\),
\(w=1\bmod4\) and \(N=X^2-w^2>0\). The whole real
period gives one record per \(de=N\) with \(d=1,\ e=7\bmod8\).
Every prime of \(N\) is \(1\) or \(7\bmod8\) because two
is square modulo it. At least one prime seven modulo eight
has odd exponent. Let \(S=[N\bmod5\in\{2,3\}]\) and
\(\chi=\chi_{-40}\). For the positive primitive count,
\[
 \boxed{\displaystyle R(N)
   =S\sum_{\rm records}\mu^2(d)\chi(d)
   =S\sum_{\rm records}\mu^2(e)\chi(e).}                       \tag{1}
\]
Indeed the first sum before selection projects the
[squarefree divisor formula](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md)
by \((1+\chi_{-4})/2\). On these primes
\(\chi_{-4}(p)\chi(p)=(p/5)\). The result is
\[
 \frac12\left(\prod_{p\mid N}(1+\chi(p))+
                       \prod_{p\mid N}(1+(p/5))\right).
\]
For the second sum use a minus in place of the plus
between products. At selection one the second product
vanishes, since \(N\) is a nonsquare at five. At selection
zero there is no representation. This supplies the
original integer histogram without testing the other norm.

For the bit alone discard the character signs. The
squarefree first norms, squarefree second norms and
coprime records each number exactly \(2^{\omega(N)-1}\).
For example, start from a coprime split. Replace each
prime power on the first side by its base. If the result
is seven modulo eight, toggle membership of a fixed
prime seven modulo eight of odd exponent in \(N\).
All other memberships are unchanged and determine the
pivot in either orientation, giving a bijection.

## When both children retain only their inherited norm

For a doubled child with label \(w\), put
\[
               T=X-w,\qquad V=X+w,\qquad TV=N.
\]
The two inverse choices for the old triple are
\[
 \begin{array}{c|c|c}
 &\text{old triple}&\text{condition}\\ \hline
 A&(d,(e-d-2w)/4,(w+d)/2)& d<T\\
 B&((d-e+2w)/4,e,(w-e)/2)& e<V .
 \end{array}
\]
The old sign can be either orientation. The identity
\(d(e-d-2w)=X^2-(w+d)^2\) proves the first cut,
and similarly for the second. Exactly one holds for
each actual record. The issue is whether one may use
the first version of (1) on \(A\) and the second on \(B\).

For a squarefree first divisor \(d\), let \(b\) be the
product of primes of **odd exponent** in \(N/d\).
Then \(dbq^2=N\) for a unique \(q\ge1\) and
\(b=7\bmod8\). The map is a bijection to squarefree
second divisors. On prime memberships it adds the
exponent parity vector of \(N\) over the binary field.
Also \(\chi(d)=\chi(b)\) on selected labels. The
record with first norm \(d\) uses that inherited norm
exactly for \(d<T\), and the record with second norm
\(b\) uses that norm exactly for \(b<V\). At least one
holds since \(db\le TV\) and neither endpoint is integral.

Thus the signed inherited sum on a selected label is
exactly
\[
 R(N)+
 \sum_{\substack{dbq^2=N,\ q>1\\
                 d,b\ {\rm squarefree},\ d=1,\ b=7\bmod8\\
                 T/q^2<d<T}}\chi(d).                           \tag{2}
\]
For unsigned counts the same correction has weight one
and the main term is \(2^{\omega(N)-1}\). The open
interval is precisely the condition that both members
are counted. At \(K=4,w=5\), \(N=2023=7\cdot17^2\)
has three inherited squarefree norms \(1,17,7\), against
two coprime records. The extra pair has \(d=1,b=7,q=17\).

If \(N\) has a prime \(P>X+|w|\), no extra term is
possible. Then \(P^2>N\), hence \(P\mid db\), contradicting
both upper cuts. This includes every
[ordinary false mark](quadratic_line_radius_strip_singular_grid_cmdebris.md)
\(N=P t^2\) with \(t^2<X-|w|\). Other composites can
gain errors under the inherited rule. The next construction
retains a single orientation for the entire period.

## Unrestricted square dilations with a finite error bound

For \(r\ge0\) and \(L=2^{r+1}\), define
\[
 W_r(d)=\#\{a_1,\ldots,a_r\ge1:
             a_1^2a_2^4\cdots a_r^{2^r}\mid d\},\qquad
 F_r(N)=S\sum_{\rm records}\chi(d)W_r(d).
\]
The tuple is empty for \(r=0\). This integer sum has no
coprimality or squarefree requirement. Its local generating
series counting the unused exponent as well is
\[
  \sum_{j\ge0} W_r(p^j)x^j
    =\prod_{i=0}^r (1-x^{2^i})^{-1}
    \equiv \frac{1+x}{1+x^L}\pmod2 .
\]
Here \(\sum_{i=0}^r2^i=L-1\), and powers of two act by
Frobenius. Equivalently the parity is that of the number
of ordered \(L-1\) factor decompositions of \(d\).
An exponent is accepted exactly at zero or one modulo
\(L\). **When no \(p^L\mid N\), the bit from \(F_r\)
is exactly the primitive bit.** At the scheduled height
26 layers always suffice, since \(7^{2^{27}}>2^H\).

Write \(Q^2=a_1^2a_2^4\cdots a_r^{2^r}\). Pulling this
square out of \(d\) preserves the orientation and the
character. The remaining sum on \(N/Q^2\) is the ordinary
representation count, since complementary characters
agree and division by an odd square preserves selection.
Consequently
\[
 F_r(N)=\sum_{Q^2\mid N}^{\rm tuples} r_{\rm ord}(N/Q^2)
       =\sum_{\rm ordinary\ words}W_r(c^2)
\]
for the content \(c\) of each word. At the literal
[zero anchor](quadratic_line_radius_strip_singular_grid_cmspinlateanchor.md)
the factor 31 of \(N\) occurs exactly once and is inert,
so every term vanishes. The outside-real-range anchor
also remains zero. Use this integer histogram throughout
the difference decoder. A final parity statement only
requires the absence of exceptions at the requested
labels, even if unrelated intermediate differences change.

### Uniform debit on every addressed group

At a [scheduled start](quadratic_line_radius_strip_singular_grid_cmlength.md)
the signed coordinate at any fixed index is affine in
uniform \(0\le v<2^M\) with slope \(90\cdot2^{K-W-1}\).
It is a unit at every possible prime \(p\mid N\), since
such primes are at least seven. Each \(p^L\mid N\) has
two simple root classes, of probability together at most
\(2/p^L+2^{1-M}\). There are fewer than \(2^{25}\)
selected indices in each group and their selection at
five is independent of \(v\). Summing over all integers
from seven for the main term and using \(p\le2^{H/L}\)
for the endpoint term gives the group bound
\[
    2^{25}\left[2\cdot7^{-L}
          \left(1+\frac7{L-1}\right)+2^{1+\lfloor H/L\rfloor-M}\right].
\]

| Sieve | Start bits \(M\) | Layers \(r\) | \(L\) | Upper probability per group |
|---|---:|---:|---:|---:|
| TF40 | 2,753,461 | 6 | 128 | \(2^{-330}\) |
| TF42 | 1,180,597 | 8 | 512 | \(2^{-1400}\) |

This bounds any changed bit among all descendants of
the group, including adaptive choices. Across all five
groups charge at most five times the listed bound. It
uses neither a quotient primality hypothesis nor an
independence assumption on the labels. The much larger
square-prime interval left open for ordinary marks
concerns \(L=2\), for which this endpoint bound is vacuous.

## Work and checks

The direct tuple loop is still too large even on a
single occupied norm. On each complete scheduled root,
take \(i=-17,\ldots,17\). Then \(|w_i|<2^K\) by the
lag and start bounds. The stride is invertible modulo
35. Two root classes at seven and three selected classes
at five give six positions with \(7\mid N\) before
physical trial screening. Each has the record
\(e=7,\ d=N/7>2^{2K}\). Even with later \(a_j=1\),
scanning \(1\le a_1\le\sqrt d\) individually would
take at least \(2^K\) steps. This prices that procedure
on the unsieved sum. A different joint evaluation
could bypass it.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinliftgcd.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinliftgcd.py)
matched 4,088 spin words and 5,781 signed labels. There
were 3,468 selected labels with 5,716 type \(A\) and
3,258 type \(B\) records. Dropping the selector changed
574 bits. The inherited rule produced 104 double counts
and 76 wrong bits. Among 2,632 labels meeting the large
prime condition it corrected all 74 ordinary errors.
The two implementations of the unrestricted tuple count
agreed on 20,480 cases. The 13,872 integer dilation
counts agreed with direct spin contents. At depths
zero through three the numbers of wrong bits were
104, 2, 0 and 0 on these small trees. The two runs took
**.58 M4 CPU seconds**, .61 summed wall, peak RSS
31,883,264 bytes. No target powers, new search labels,
training, accelerator or cloud. The [annual schedule](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
still requires a fast evaluator, the assumed prime
moments, full proof and independent replay.
