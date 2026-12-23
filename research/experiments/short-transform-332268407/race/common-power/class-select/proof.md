# Direct selection by a sparse ternary recurrence

Take \(N=5\cdot3^{2u}\), \(u\ge1\), and \(k\ge3\) with
\(0<P=N-2^k<8\cdot2^k\). There is a parity calculation that selects
this individual \(P\). All primes in the family pass, as do certain
square multiples. Its first step reduces to one term. The second step
already has exponentially many relevant terms, but a four-state rule
describes those terms. The [binary rank bound](rank.md) limits
iteration by linear bit matrices even after cancellations and pruning.

## Isolating one value

Over \(\mathbf F_2\), use \(\Delta=\sum_{j>0,\ j\ {\rm odd}}q^{j^2}\).
Then
\[
 [q^N]\Delta^{2^k+5}
 = [q^P]\Delta^5
 =\#\{x,y>0:x^2+4y^2=P\}\pmod2.
\]
Indeed the factor \(\Delta^{2^k}\) can only supply its first term by
the size condition. Since \(P\equiv5\bmod8\), both \(x,y\) are odd.
The ordinary two-square count with signs and order is eight times
this positive count. The two-square formula gives zero when an inert
prime has odd exponent. Otherwise the positive count is
\(\tfrac12\prod_{\ell\equiv1\bmod4}(e_\ell+1)\).
Consequently the bit equals one precisely when \(P=Qv^2\) with \(Q\)
prime, \(Q\equiv5\bmod8\), and the valuation of \(v\) at \(Q\) even.

## The recurrence

For \(F=\sum f_j q^j\), put \(T F=\sum f_{3j}q^j + F(q^3)\).
We use
\[
 T\Delta^n=\sum_{\substack{a,b\ge0,\ 3a+4b=n-3\\
                         a\,\mathbin{\&}\,b=0}}
                 \Delta^{1+a+4b}.
 \tag{1}
\]
Here the ampersand is binary AND. If \(H(n,t)=[q^{5\cdot3^t}]\Delta^n\),
then \(H(n,0)=[n=5]\) for odd \(n\), and for \(t>0\)
\[
 H(n,t)=\sum_{(a,b)\text{ in (1)}} H((n+8b)/3,t-1)
       +[t\ge2]H(n,t-2)
\]
in characteristic two. Any call with \(n>5\cdot3^t\) vanishes. The
[implementation](check.py) shares cached subproblems across inputs.

For a proof of (1), the cubic modular equation here is
\[
 \Delta(q)\Delta(q^3)=\Delta(q)^4+\Delta(q^3)^4 .
\]
On the left, exponents have form \(4m=x^2+3y^2\) with \(x,y\)
positive odd and \(m\) odd. In the Eisenstein integers each ideal of
norm \(m\) has six generators. Exactly four have the form
\((x+y\sqrt{-3})/2\) with both coordinates odd, allowing all signs.
Indeed reduction of the units modulo 2 covers the three nonzero
elements of \(\mathbf F_4\) twice each. The two residues outside
\(\mathbf F_2\) give the odd coordinates. Counting modulo two thus
counts ideals of norm \(m\), whose number is odd exactly when \(m\)
is a square or three times a square by split, inert and ramified
factorization. This gives the displayed equation.

The four roots of \(Y^4+\Delta(q)Y+\Delta(q)^4\) are
\(\Delta(q^3)\) and the three \(\Delta(\zeta q^{1/3})\) for
\(\zeta^3=1\). Their \(n\)-th power sum is \(T\Delta^n\).
The logarithmic derivative of their reciprocal polynomial gives
\[
 \sum_{n\ge1}T(\Delta^n)z^n=
 \frac{\Delta z^3}{1+\Delta z^3+\Delta^4 z^4}.
\]
The binomial coefficient \({a+b\choose b}\) is odd precisely when
the bits of \(a,b\) are disjoint. This proves (1).

## First and second steps

Read the bits of \(m=n-3\) from low to high. If the bit is \(j\)
and the carry is \(c\), choose \((a_i,b_i)\) from
\((0,0),(1,0),(0,1)\), allowing just the integral transitions
\[
 c'=(c+3a_i+4b_i-j)/2.
\]
Begin and end at zero. The only carries are \(0,1,2,3\).
Distinct paths give distinct \(b\), hence distinct output degrees.

For \(n=2^k+5\), the bits of \(m\) begin \(0,1\), leaving either
carry 1 with \(b=0\) so far or carry 2 with \(b=1\).
On the next \(k-2\) zero bits the surviving carries must alternate
between 1 and 2. Any move to 3 stays there on zeros and cannot
finish at zero after the final bit 1. The last bit requires carry 1.
This gives
\[
 T\Delta^{2^k+5}=\Delta^{n_1},\qquad
 n_1=(2^k+C)/3,\qquad
 C=\begin{cases}5& k\text{ even},\\13& k\text{ odd}.\end{cases}
\]

In the second step \(m_1=n_1-3=(2^k\mp4)/3\).
For \(k\ge4\), its bits start with \(0,0\) for even \(k\)
and \(0,0,1\) for odd \(k\), then repeat \(1,0\) to the high
end, possibly padded by a final zero. The integer transition matrix
for a pair \(1,0\), acting on row counts, is
\[
 M=\begin{pmatrix}0&0&1&0\\1&1&1&1\\0&1&0&1\\0&0&1&1\end{pmatrix}.
\]
Its characteristic polynomial is \(z^4-2z^3-z^2+1\), giving a
short recurrence for the exact term count in each parity of \(k\).
For example \(k=128\) gives 83,310,315,606,458,509,778,921 terms.

### Surviving a size cutoff

For \(P>10^{100000000}\), we have \(P>2^{332192806}\) and
\(k\ge332192804\). Set \(r=332192800+(k\bmod2)\).
After the initial bits and one pair \(1,0\), the row of counts
dominates \(w=(1,2,2,3)\) coordinatewise. Also \(wM\ge2w\).
Reading the first \(r\) bits therefore gives at least
\(2^{166096398}\) paths to **each** carry. Fix a carry \(c\) equal
to \(\lfloor m_1/2^r\rfloor\bmod3\) in \(\{0,1,2\}\).
Every one of its paths can finish with all higher bits of \(b\) zero
and the high part of \(a\) equal to
\((\lfloor m_1/2^r\rfloor-c)/3\).
All the distinct resulting degrees satisfy
\[
 n_2=(2^k+C+24b)/9<N/9
\]
because \(b<2^r\) and \(13+24\cdot2^r<2^{332192806}\).
Thus even size pruning leaves at least \(2^{166096398}\) terms.
This lower bound applies to explicit expansion at the second step.
The small carry table itself stores the support compactly.
A faster selector would need to combine later parity cancellations
with this compressed representation.

## Controls

The recurrence selected 11 of 16 small candidates tested before
factorization. Ten prime occurrences passed and so did
\(229709=29\cdot89^2\). The remaining five composites were rejected.
The outputs matched both direct representation counts and complete
integer factorization. The program checks the first two step counts
through \(k=128\), comparing the matrix counts with explicit terms
through \(k=20\). [Results](result.json)

~~~sh
nice -n 19 python3 -B check.py
~~~
