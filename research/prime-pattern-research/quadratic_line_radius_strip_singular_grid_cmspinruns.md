# Odd minus runs at a fixed projection

## Protocol · 2026-12-19

On the [rooted spin shell](quadratic_line_radius_strip_singular_grid_cmspinmove.md)
mark the end of an odd-length minus run preceded by a plus and followed
by a plus, allowing the two pluses to coincide when appropriate. A word
of odd length with even plus count has odd minus count. Test whether
this marking can remove the entire zero-cross term at every production
trace. Treat the all-minus word separately, and preserve repeated words
and nonprimitive integer contents in the controls.

For \(h=(3r+5w)/2,\ A=(r-3w)/4,\ c=|C|\), predict that
\(M=(7N-h^2)/80=(A^2+7c^2)/4\) at every transition from a last
minus to a first plus, and that \(v_2(M)\) is the exact length of
the trailing minus run. At fixed \(h\) predict a signed count from
the ideals in discriminant minus seven. With \(7\nmid h\), test
that the ordinary count is odd precisely when the odd part of
\(M\) is square. Check the primitive correction by gcds, including
the exceptional projections with \(7\mid h\). Compare with the
[independent neighbor selector](quadratic_line_radius_strip_singular_grid_cmspinselector.md)
giving the conic \(h^2+160y^2=7N\).

Use all even-plus words at odd lengths 3 through 9, then 11 and 13.
Compare direct word products, actual cyclic run lengths, signed
projections and the predicted counts at every possible projection.
Check the integer norm count through 511, then 4095, for
\(N=7\bmod8,\ 5\nmid N\). Include negative controls for not
requiring an odd run, using the full square test, omitting the
boundary correction or ignoring divisibility by seven. Test the
mass left by a direct projection scan for one dyadic address. Reject
exact identities on one mismatch. Use tiny local tests only.

## Mark a transition

On the signed [shell](quadratic_line_radius_strip_singular_grid_cmspinmove.md)
write
\[
 r^2+5w^2+40C^2=2N,\quad r=3w+4C\bmod8,\quad w+2C=-1\bmod4.
\]
Here \(N=2^{n+2}-z^2\), \(z=1\bmod4\), \(n\) odd.
The words have an even number of pluses. Every cyclic word
with both signs has an odd number of odd-length minus runs,
by summing their lengths. The same holds on its least period,
since the repetition factor is odd. Thus counting roots with
**last letter minus, first letter plus, trailing minus run odd**
gives the full rooted count modulo two. Odd integer content is
unchanged by rotation, so this works with any prescribed content.
Reversal cancels the nonpalindromic rooted words in the full
count. The all-minus orbit requires one separate term. Its word
has \(N=7d^2\) and content \(d\) since its pure part is parallel
to \((3,1,0)\). A primitive all-minus term needs \(N=7\),
outside the production interval.

### Exact run length

Use the projection
\[
        h=(3r+5w)/2,\qquad A=(r-3w)/4,\qquad
        M=(7N-h^2)/80=(A^2+7C^2)/4 .
\]
At the transition \(A,C\) are odd with \(A+C=0\bmod4\), and
\(h=1\bmod4\). In the ring of integers of discriminant minus
seven take \(\delta=\sqrt{-7},\ \pi=(1+\delta)/2\) and
\(\alpha=(A+C\delta)/2\). The norm of \(\pi\) is two.
The last letter is minus just when \(\bar\pi\mid\alpha\),
since \(\alpha=(A+C)/2-C\bar\pi\). The first letter is plus
just when \(\pi\nmid\alpha\). A right minus rotation keeps
\(h\) fixed and sends
\[
  (A,C)\longmapsto((-3A-7C)/4,(A-3C)/4),\qquad
  \alpha\longmapsto(\pi/\bar\pi)\alpha .
\]
Thus the trailing minus run has length **exactly** \(s=v_2(M)\).
In particular the next transition occurs after \(s\) moves even
if the word has a shorter period than \(n\).

The arithmetic count below works for arbitrary \(N=7\bmod8\),
\(5\nmid N\), with the stated congruences on the shell. A
transition is specified by
\[
 h=1\bmod4,\quad M=(7N-h^2)/80\text{ a positive even integer},
 \quad M=2^s m,\quad m\text{ odd}.
\]
Take \(A,|C|\) odd, \(A^2+7C^2=4M\), imposing \(A=-h\bmod7\).
There is one choice of sign of \(C\) making \(A+C=0\bmod4\).
Then \(w=(h-6A)/7,\ r=3w+4A\) give the required residues and
the exact shell norm. The rational rotation above preserves
\(A\bmod7\), and after a minus move \(w'+2C'\equiv-h+2(A'+C')
\equiv-1\bmod4\), as \(\pi\mid\alpha'\). This also verifies
the run stopping rule directly on the enlarged shell.

## Integer multiplicity at one projection

For an odd prime \(\ell\ne7\), set
\(I_\ell(e)=\sum_{i=0}^e(-7/\ell)^i\) if \(e\ge0\), zero otherwise.
The ordinary multiplicity for this \(h\) is
\[
             (1+[7\mid h])\prod_{\ell^e\parallel m,\ \ell\ne7}I_\ell(e).
\]
Indeed the ring has class number one by the imaginary quadratic
Minkowski bound \(2\sqrt7/\pi_{\rm real}<2\), with two units.
The dyadic part of \((\alpha)\) must be \(\bar\pi^s\).
The odd ideals contribute the product above, with one choice
at seven. Every generator has odd \(A,C\), since the two dyadic
valuations differ and one is zero. At \(7\nmid h\) exactly one
of the simultaneous signs works by \(A^2=h^2\bmod7\).
At \(7\mid h\) both signs work.

For primitive words replace each displayed local factor by
\[
        I_\ell(e)-[\ell\mid h]I_\ell(e-2)
\]
and the leading factor by
\[
 \begin{cases}
 1&7\nmid h,\\
 2&v_7(m)=1,\\
 2-[49\mid N]&v_7(m)=2,\\
 2[49\nmid h]&v_7(m)\ge3 .
 \end{cases}
\]
Away from seven the transformation to \(h,A,C\) is invertible
at odd primes. Excluding a common prime therefore removes just
the ideals divisible by \((\ell)\) when \(\ell\mid h\).
At seven, valuation one forces \(7\nmid C\).
Valuation two gives \(7\mid A,C,\ 49\nmid A\).
A common seven then requires \(h/7=-A/7\bmod7\).
Precisely one sign meets this if \(49\mid N\), by
\(N/7=(h/7)^2-(A/7)^2\bmod7\), and neither otherwise.
At higher valuation \(49\mid A,\ 7\mid C\), so both signs
fail primitivity exactly when \(49\mid h\).

Consequently an ordinary odd count needs \(7\nmid h\) and
\(m\) square. For the primitive count one needs \(m\) square
and \((h,m)=1\), or \(m\) square with \((h,m)=7,\ v_7(m)=2\)
and \(49\mid N\). At odd \(s\) the square condition becomes
\(M=2y^2\), hence
\[
                         h^2+160y^2=7N .
\]
This recovers the conic of the [neighbor calculation](quadratic_line_radius_strip_singular_grid_cmspinselector.md)
by a separate method. The primitive condition at a fixed \(h\)
takes a square test, a gcd and the exceptional test at seven.
The [even palindrome correspondence](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
identifies the central runs being counted individually.

## Checks and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinruns.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinruns.py)
checked 1,375 signed triples at 409 integer shells through 4,095.
All 1,160 eligible projections agreed with the ideal count,
including 162 multiples of seven. Ignoring the ordinary correction
at seven changed 14 bits, and always excluding seven removed
four primitive bits. Testing the entire \(M\) for squareness
changed 156 primitive bits. At the word heights there were 5,460
rooted words, 1,365 transitions and 358 comparisons with the
reflection count, including both content conventions.
Omitting the all-minus term changed nine answers and using
every run length changed 88. Independent review checked the
ideal orientation and the valuations at seven. The local run
used **.05 M4 CPU seconds**, .07 wall, RSS 19,611,648 bytes.

There are still exponentially many projections to consider.
For selected \(N\) the congruence \(h^2=7N\bmod160\)
has solutions since \(7N=1\bmod8\) and is a square modulo five.
At least one signed class occurs per 160 integers in
\(|h|<\sqrt{7N}\), more than \(2^{166490630}\) trials per
trace at the scheduled lower endpoint. The [long-run bound](quadratic_line_radius_strip_singular_grid_cmspinlong.md)
can remove a tail in the randomized search. No production
powers, training, accelerator or cloud were used.
