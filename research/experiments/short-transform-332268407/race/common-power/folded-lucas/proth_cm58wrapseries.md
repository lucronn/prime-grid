# Central-binomial prefixes at dyadic indices

Write
\[
 c_j(x)=\binom{2j}j(x/4)^j,\qquad
 F_h(x)=\sum_{j=0}^{h-1}c_j(x),\qquad
 c_j=c_j(59),\quad S_h=F_h(59).
\]
The square root in the question is at \(A=1-59=-58\).
For the [quadratic labels](proth_cm58wrapshared.md),
\(n=1+58S^2,\ S=s2^{(M-1)/2}\), the residue \(58S\) squares to
\(-58\bmod n\).

* At the [known divisor](proth_cm58wrapcolumn.md)
  \(p=420778751\) of label 10,988,687, the 29 dyadic indices
  in the shared cover needed only 89 leading base-\(p\) digits
  in total. The longest prefix had ten digits. At the top index,
  \(S_{2^{166096435}}\equiv228794378\bmod p\).
* Over the rationals, **no fixed number of scalar registers with
  bounded rational updates can generate the successive dyadic
  values**, even with central binomial coefficients available.
  A norm bound also excludes uniform modular versions across
  growing \(M\) that must generate the early dyadic stages.

The fast digit evaluation needs a supplied prime. The obstruction
leaves open other operations, algorithms using more state, and
methods specific to large indices modulo a given \(n\).
[Arithmetic replay](proth_cm58wrapseries.py)

## A supplied prime and a short prefix

Every prime \(p\mid n\) is odd and coprime to 58. For \(m=(p-1)/2\),
\[
 c_d(x)\equiv\binom md(-x)^d\pmod p\quad(0\le d<p),
 \qquad S_p\equiv(1-59)^m=1\pmod p .
\]
For \(m<d<p\), the central binomial vanishes modulo \(p\) by
the carry in \(d+d\). Lucas's theorem and Fermat's theorem give
\[
 c_{ap+d}=c_a c_d,\qquad S_{ap+d}=S_a+c_a S_d\pmod p.
\]
The second identity sums complete blocks of \(p\) terms and the
last partial block. Scan the digits from the leading end starting
at \((c_0,S_0)=(1,0)\). The first digit above \(m\) sets
\(c=0\) and adds the previous \(c\) to the sum. All remaining
digits then have no effect. For example the first two digits of
\(2^{166096435}\) are 47,488 and 222,221,792, giving
\(S_{47489}\bmod p\).

For digit queries at \(x\), the transition on a column \((c_j,F_j)\)
is
\[
 \frac1{2(j+1)}
 \begin{pmatrix}x(2j+1)&0\\2(j+1)&2(j+1)\end{pmatrix}.
\]
Multiply a width-\(w\) block as a polynomial in the starting
position. Evaluate its three entries at multiples of \(w\)
by a remainder tree, then advance to the end of each requested
partial block directly. The second diagonal entry also supplies
the common denominator. All denominator factors are units since
the requested indices are below \(p\). For \(D\) different digit
queries the cost is \(\widetilde O(w+p/w+Dw)\) field operations.
For the independent complementary check use
\[
 F_d(59)+(-59)^m F_{m-d+1}(1/59)\equiv1\pmod p,
\]
obtained by reversing the binomial coefficients. The same reversal
verifies \(c_d(59)\) using the last included complementary term.
The complementary check assumes \(p\ne59\).

## Why a scalar square-root iteration fails

Formally \(F_\infty(x)=(1-x)^{-1/2}\), so Newton iteration gives
\[
 F_{2h}(x)=\frac{3-(1-x)F_h(x)^2}{2}F_h(x)\pmod{x^{2h}} .
\]
The first \(2h\) coefficients are correct because the iteration
squares the order of the error. Evaluating at \(x=59\) retains
the unwanted higher terms. At the supplied prime all eleven
truncated polynomial comparisons for \(h=1,2,\ldots,2^{10}\)
on the dyadic sequence passed. Direct scalar iteration failed
at all ten indices after the first.

## Algebraic independence of the asymptotic expansions

The following argument treats any finite set of distinct positive
integers \(k\), including \(1,2,4,\ldots\). Define
\[
 C_k=59^{-kh}c_{kh},\qquad Y_k=59^{-kh}S_{kh},\qquad X_k=Y_k/C_k .
\]
Their asymptotic series are in \(\mathbb C((h^{-1/2}))\).
Stirling's expansion gives the full series for \(C_1\) starting
at \(1/\sqrt{\pi h}\). The recurrence
\(Y_1(h+1)=(Y_1(h)+C_1(h))/59\) gives a series starting at
\(1/(58\sqrt{\pi h})\) by matching successive coefficients.
Each truncation has the stated error order: a residual
\(O(h^{-a})\) gives an error of the same order by summing the
geometrically weighted residuals, splitting the sum halfway.
Replace \(h\) by \(kh\) and divide series for the other cases.

**Claim.** The formal \(C_k,Y_k\) are algebraically independent
over \(\mathbb C(h)\). It suffices to prove this for \(C_k,X_k\).

Use a superscript \(+\) for the shift \(h\mapsto h+1\) on
formal expansions. Set
\[
 R(t)=59\frac{t+1/2}{t+1},\qquad
 R_k=\prod_{j=0}^{k-1}R(kh+j),\quad r_k=59^{-k}R_k,\qquad
 T_k=\sum_{\ell=0}^{k-1}\prod_{j=0}^{\ell-1}R(kh+j).
\]
The exact shift relations pass to the formal series:
\[
 C_k^+=r_k C_k,\qquad X_k^+=(X_k+T_k)/R_k .                     \tag{1}
\]
Two elementary facts control polynomial relations.

1. No product \(\prod_k R_k^{e_k}\) with integers \(e_k\) not
   all zero can equal \(a^+/a\) for a nonzero rational function
   \(a(h)\), even up to a nonzero constant. The orders of a
   rational shift quotient sum to zero on each orbit modulo
   integer translation. For the largest \(k\) with \(e_k\ne0\),
   the orbit of \(-1/(2k)\) contains one simple zero of \(R_k\)
   and no other zero or pole among these factors. Indeed all
   their roots and poles are in \([-1,0)\), and those of smaller
   indices have greater absolute value. The same fact holds for
   the \(r_k\).
2. There is no rational \(f(h)\) with \(R_k f^+-f=T_k\).
   Substitute \(t=kh\), write \(g(t)=f(t/k)\), and use the
   operator \(Lg(t)=R(t)g(t+1)\). The equation becomes
   \((L^k-1)g=\sum_{j=0}^{k-1}L^j1\). Consequently
   \((L^k-1)((L-1)g-1)=0\). For a nonzero rational function
   \(v\), the quotient \(L^kv/v\) tends to \(59^k\) at infinity.
   This forces
   \[
      59(t+1/2)g(t+1)-(t+1)g(t)=t+1.
   \]
   A leftmost pole in any integer-translation orbit would have
   to be \(1/2\) and a rightmost pole would have to be \(-1\),
   by comparing the end poles of the two terms. This is
   impossible. A polynomial solution would have degree zero
   by its leading term, and no constant works.

Suppose a nonzero polynomial relation over \(\mathbb C(h)\)
exists. Use a monomial order comparing total \(X\)-degree first,
then the \(X\) exponents lexicographically and finally the
\(C\) exponents lexicographically. Choose a relation with minimal
leading monomial \(C^\gamma X^\alpha\) and normalize that
coefficient to one. Shift all coefficients and substitute (1).
Multiplying by \(R^\alpha/r^\gamma\) restores the leading term.
The resulting polynomial must be identical to the original,
since subtraction otherwise gives a relation with smaller lead.

For the same \(C^\gamma\) no other term of \(X\)-degree
\(|\alpha|\) can occur. Its coefficient \(a\) at \(X^\beta\)
would obey \(a=a^+ R^{\alpha-\beta}\), contradicting fact 1.
If \(\alpha_k>0\), compare the coefficient \(b\) at
\(C^\gamma X^{\alpha-e_k}\). The only contributions give
\[
                 b=\alpha_k T_k+R_k b^+.
\]
Taking \(f=-b/\alpha_k\) contradicts fact 2. Thus the relation
could only involve \(C\). Comparing any two of its monomials
now contradicts fact 1 for \(r_k\), and a single monomial
cannot vanish. This proves the claim.

## From the formal result to actual registers

For the actual unnormalized sequences, any nonzero polynomial
in the \(S_{kh},c_{kh}\) over \(\mathbb C(h)\) is eventually
nonzero. Substitute \(59^{kh}Y_k,59^{kh}C_k\) and group by
the resulting positive exponential bases. For the largest base
the formal polynomial is nonzero by the claim, so its first
nonzero asymptotic term dominates the smaller bases. The argument
still works with additional geometric inputs \(a^h,\ a>0\),
after identifying equal bases, and with polynomial dependence
on \(b=\log_2 h\) by taking the highest log power at the leading
order. In particular it applies along \(h=2^b\).

Consider \(d\) scalar registers with outputs and updates given by
a finite list of rational maps. Allow any branch choices, any
initialization, the index inputs \(h,b\), and a fixed finite list
of geometric and central-binomial inputs at every step.
For any path of \(d+1\) outputs at \(h,2h,\ldots,2^d h\), these
outputs are rational functions of just \(d\) starting registers
over the field of the free inputs for this window. They are
therefore algebraically dependent over that field. Clearing
denominators gives a nonzero polynomial relation, impossible
eventually by the preceding paragraph. There are only finitely
many paths of this length. This proves the register bound.

For a modular consequence restrict constants to
\(\mathbb Q(\sqrt{-58})\), geometric bases to positive rationals
and division modulo \(n\) to units. Clearing denominators in the
rational-map identities gives polynomial identities valid on
every defined modular path, with \(\sqrt{-58}\mapsto58S\).
At the desired outputs a cleared nonzero relation would have
value \(a+b'\sqrt{-58}\) with integer coordinates of \(O(h)\)
bits: the indices are fixed multiples of \(h\) and the summands
have denominators dividing powers of four. Thus \(n\) would divide
the positive norm \(a^2+58b'^2\) of \(O(h)\) bits. For dyadic
\(h\to\infty\) with \(h=o(M)\) this is impossible. This excludes
a uniform bounded-register rule required to work through these
early levels as \(M\) grows. At the large final indices the norm
argument gives no such bound.

## Replay

The shifts are \(r=0,1,2,4,\ldots,2^{27}\) and the indices are
\(h=2^{166096435-r}\). Arb interval floors at 768 bits certified
the needed digits. The 59 distinct nonterminal digits took 0.291
CPU seconds with block width 8,192. Complementary evaluation at
width 12,288 took 0.270 seconds. The SHA-256 of the 29 residues
in shift order as four-byte little-endian integers is

~~~text
0e14dfcfec47fb6a10b551696baf50ada1af3fbc5be80b941acb5a53fd6ebd61
~~~

At 15 small split primes the digit fold agreed with 150 literal
prefixes. The whole single-thread replay used 0.683 internal CPU
seconds, 0.83 elapsed and 49,364,992 peak resident bytes.
Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wrapseries.py
~~~
