# Reflecting the Euclidean words for the unit parity

Write \(n=1+58(2^us)^2,\ u=166\,096\,403,\ s=3073+6i\).
For the [screened pool](proth_cm58period.md) one can compute the
[unit parity](proth_unit.md) by marking a digit of a continued
fraction and reflecting the word. Reflection cancels every term
except an odd-length palindrome marked at its center.

Two different block calculations have large exact rank.

* For **one screened input**, deciding which left and right halves
  can be joined by a marked digit has binary rank above
  \(2^{166\,096\,400}\), even with 64-bit middle digits.
  Reflection bypasses this matrix by using only its diagonal.
* **After reflection**, fix the entire block of half denominators
  through \(X=\lfloor\sqrt n\rfloor\). A universal algorithm for
  its parity along the continued multiplier progression needs
  more than \(2^{332\,192\,803}\) binary linear coordinates across
  a sufficiently wide digit split. A deterministic low-digit
  summary needs more than \(2^{166\,096\,415}\) bits of state.
  These bounds allow arbitrary outputs at nonsquarefree inputs.

The second result extends the multipliers beyond the prize list
and holds the block endpoint fixed. A calculation specialized to
one coefficient, or to the finite list of \(2^{26}\) multipliers,
can avoid that requirement. [Replay](proth_cm58unitchain.py)

## Marked words and their fixed points

For any odd \(n>1\), take all finite words of positive digits with
both end digits at least two and
\[
  T(a_1)\cdots T(a_l)=\begin{pmatrix} n&y\\ x&z\end{pmatrix},
              \qquad T(a)=\begin{pmatrix} a&1\\1&0\end{pmatrix}.
\]
They are the canonical regular continued fractions of \(n/x\)
for \(0<x<n/2,\ (x,n)=1\). A mark can be put at any one of the
\(l\) digits. Hence the parity of all marked words counts odd
lengths, equivalently \(x\) whose inverse also lies below \(n/2\).
Indeed \(0<y<n/2\) by reversal, and \(xy=(-1)^{l+1}\bmod n\)
by the determinant.

Reverse the word and its mark. A fixed mark has word
\(A,b,\mathrm{reverse}(A)\). If the matrix of the half \(A\)
has first row \(d,e\), then
\[
                          n=d(bd+2e).                          \tag{1}
\]
The empty half gives \(d=1,e=0,b=n\). For a nonempty half we
have \(d>e>0,\ (d,e)=1\). Conversely each such pair gives
one half by reversing the canonical continued fraction of \(d/e\).
Therefore \(d\) is a unitary divisor of \(n\) below \(\sqrt n\),
meaning \(d\mid n,\ (d,n/d)=1\). Given such a divisor \(d>1\),
let \(q=n/d\) and take the unique positive odd \(b\) with
\(bd<q<(b+2)d\). Then \(e=(q-bd)/2\) meets all requirements.

Thus the surviving marks number \(2^{\omega(n)-1}\), where
\(\omega(n)\) counts distinct prime factors. Their parity is the
prime-power indicator, agreeing with the [unit count](proth_unit.md)
for \(n=17\bmod24\). Proper powers are excluded at prize size.
Each nontrivial fixed mark already supplies a proper factor.
For example \(3713=47\cdot79\) gives \(b=1,e=16\).

## A fixed-input rank bound before reflection

For two nonempty halves \(A,C\) with first rows \(d,e\) and
\(D,E\), respectively, the binary matrix of admissible joins is
\[
           K(A,C)=[n=dDb+eD+dE\text{ for some }b\ge1].
\]
A separated representation \(\sum_{j=1}^r f_j(A)g_j(C)\)
over \(\mathbf F_2\) has rank at most \(r\).

Choose \(d\) the smallest power of three at least \(2^u\).
For \(d<D<2d,\ (D,6n)=1\), take least positive residues
\[
             e_D=nD^{-1}\bmod d,\qquad E_D=nd^{-1}\bmod D .
\]
All \(e_D\) are distinct. For each matched pair of rows the
middle digit \(b=(n-e_D D-dE_D)/(dD)\) is an integer by CRT.
It is positive since \(d<3\cdot2^u,\ s\ge3073\), and
\(b<n/d^2\le 58s^2+2^{-2u}<2^{64}\).
A mismatched pair fails modulo \(d\). The resulting submatrix
is the identity.

For the size bound, write \(B=2^{24}\). All prime factors of
a screened \(n\) exceed \(B\), and \(n<2^{332\,192\,870}\).
Consequently \(w=\omega(n)<5B/6\). The \(j\)-th distinct prime
factor is at least \(B+2j-1\). Integrate \(1/x\) over successive
intervals of length two and use convexity to get
\[
              \sum_{p\mid n}1/p\le\tfrac12\log(1+2w/B)<1/2.
\]
There are at least \(d/3-2\) integers prime to six in the chosen
interval. Each \(p\mid n\) removes at most \(d/(3p)+2\).
This leaves more than \(d/8\) identity rows.

This large submatrix consists entirely of cancellable pairs.
It obstructs computing **all joins** via a small shared linear
summary. The direct diagonal calculation in (1) has different
information requirements.

## A fixed block after reflection

Fix a screened \(s_0\) and its \(X=\lfloor\sqrt{1+58(2^u s_0)^2}\rfloor\).
Let \(W\) be a product of previously checked primes below \(2^{33}\)
coprime to the input, for instance all primes through \(2^{24}\).
Along \(k\ge0\) define
\[
 N(k)=1+58\cdot4^u(s_0+6Wk)^2,\qquad
 B_X(k)=\sum_{d\le X}[d\mid N(k),\ (d,N(k)/d)=1]\pmod2.
\]
All old exclusions from \(W\) are avoided. This is the full
reflected answer at \(k=0\), and the same initial block of half
denominators at larger \(k\). On a squarefree input the
coprimality condition is automatic.

Let \(\mathcal P\) contain every split prime \(X/2<p\le X\),
where split means \((-58/p)=1\). At such a prime the equation
\(N(k)=0\bmod p\) has precisely two simple roots. Write \(f_p(k)\)
for their indicator on \(\mathbf F_p\).
The [explicit progression estimate](proth_diffusion_fareybalance.md)
for \(\Theta(z)=2\sum_{p\le z,\ (-58/p)=1}\log p\) gives
\(|\Theta(z)-z|\le0.7z/\log z\) at both endpoints, hence
\[
           \sum_{p\in\mathcal P}\log p>X/5,\qquad
           |\mathcal P|>X/(5\log X).                           \tag{2}
\]
For squarefree values with no other prime factor through \(X\),
\[
                    B_X(k)=1+\sum_{p\in\mathcal P} f_p(k)
                            \quad\text{in }\mathbf F_2.        \tag{3}
\]
Any product involving such a prime and another integer above
one exceeds \(X\).

### A simultaneous squarefree lift

Take \(k=x+Cy\) with \(0\le x<C\), where \(C\) is a sufficiently
large power of two. Work with a finite list of \(R\) low parts
\(x\). Suppose congruences for one shared \(y\) avoid all
unwanted factors through \(X\), preserve the chosen occurrences
of \(p\in\mathcal P\), and avoid every square of a prime
through \(X\), for all \(R\) rows. If \(2R<X^2\), these
conditions admit arbitrarily large positive \(y\) making all
\(R\) inputs squarefree.

Indeed for each prime \(l>X\) the union of forbidden classes of
\(y\bmod l^2\) has size at most \(2R\), since the roots are
simple and \(l\nmid6WC\). Impose avoidance up to a fixed
\(L>8R+X\) by CRT. Write the resulting progression as
\(y=y_0+Qj,\ 1\le j\le V\), using only the required prime
powers in \(Q\). All remaining prime-square divisors have
\(L<l\le cV\) for a fixed \(c\), since each input is quadratic
in \(j\). The number of discarded \(j\)'s is bounded above by
\[
               2RV\sum_{l>L}l^{-2}+2R\pi(cV)<V
\]
for all sufficiently large \(V\), with positive proportion left.
This proves existence, without a practical size estimate for
the suffix.

### Deterministic summaries

Permit any output on nonsquarefree inputs. A deterministic
summary of the low bits of \(k\) must distinguish at least
\(\prod_{p\in\mathcal P}p\) states. Take that many consecutive
low parts, increasing \(C\) if needed. For any distinct pair
choose \(p\in\mathcal P\) where the two parts differ modulo \(p\).
The two-element root set is changed by any nonzero translation
of \(\mathbf F_p\). Choose a common \(y\bmod p\) so exactly one
input has a root, then lift to avoid \(p^2\).

At every other prime through \(X\) avoid the roots for both inputs.
Primes in \(6W\) are already harmless, and at most four classes
are forbidden at each remaining prime. CRT and the preceding
lift with \(R=2\) give a common high part for which both inputs
are squarefree and (3) gives opposite answers. Thus every pair
has different states. By (2), the bit count is more than
\(X/(5\log 2)>2^{166\,096\,415}\).

### Linear summaries

For a stronger linear bound, use a baseline low part 0 and one
row for each pair \((p,a)\) with \(p\in\mathcal P,\ a\in
\mathbf F_p^\times\). Require \(x=a\bmod p^2\), representing
\(a\) by \(1,\ldots,p-1\), and \(x=0\bmod l^2\) at every
other prime through \(X\). CRT provides the low parts for
large enough \(C\). Their number \(R=1+\sum_{p\in\mathcal P}(p-1)\)
satisfies \(2R<X^2\), since the interval contains at most
\(X/4+1\) odd integers.

Use the same list of labels for columns. Prescribe \(Cy\)
modulo each \(p\in\mathcal P\) by the column label, giving
zero except at its specified prime. Choose its lift modulo
\(p^2\) to avoid all squares in that column. There are at
most two forbidden lifts since the low parts use only one
lift of each residue and the two roots are simple. At every
other prime through \(X\) choose a nonroot, common to all
rows. Apply the simultaneous lift separately to each column.

Every matrix entry is now squarefree. Subtract the baseline
row and column by binary row and column operations. Off-diagonal
prime blocks vanish by (3). Within the block for \(p\) the
entries become
\[
          f_p(a+b)+f_p(a)+f_p(b)+f_p(0),\qquad a,b\ne0.
\]
The full \(p\times p\) matrix \(f_p(a+b)\) is the sum of two
permutations whose relative shift is a nonzero translation.
Its kernel is the constant line. Its restriction as a bilinear
form to the zero-sum subspace is nonsingular since \(p\) is odd
and the image is that subspace. The displayed block is exactly
this restriction in the basis \(e_a+e_0\).
Thus even after arbitrary choices for all nonsquarefree outputs,
the rank across the digit split is at least
\[
             \sum_{p\in\mathcal P}(p-1)
               >X^2/(15\log X)>2^{332\,192\,803}.
\]
Here \(X>2^{166\,096\,417}\) and \(\log X<2^{27}\).
The bound applies to outputs of the form
\(\sum_{j=1}^r g_j(x)h_j(y)\) and hence to a binary linear
digit representation of width \(r\).

## Controls

Growing words by appending digits gave 6,615 canonical words
and 27,906 marked words at the 127 odd denominators from 3
through 255. All 202 fixed marks matched the independently
constructed unitary divisors. The three reduced join matrices
were identities of sizes 26, 243 and 243. Their largest middle
digits used 29, 27 and 63 bits.

For \(N(k)=1+58(8(1+6k))^2\), take the initial block \(X=40\),
with \(p=31,37\). The low parts are zero and the positive
multiples of the other prime squared indexed by \(1,\ldots,p-1\).
At \(C=65536\) the replay found 67 high parts in 102 lift
attempts. Complete factorizations verified squarefreeness
in all 4,489 entries. The parity computed from all divisors
through 40 gave rank 67, above the guaranteed 66.

The single-thread nice-19 M4 replay used 3.071145 CPU seconds,
3.23 seconds elapsed and 27,672,576 peak resident bytes.
Exploratory runs were additional. GPU and Colab usage was zero.
No discovery speedup was measured.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58unitchain.py
~~~
