# Combining arbitrary weighted theta reads across starting positions

A single binary digit recurrence, shared by starting positions of
the [dense grid](grid_parallel_pelldiskmiddense.md), needs width
greater than **\(2^{27669599}\)** for any nonempty fixed binary
weight on the 134,217,728 slots. The first 83,048,203 low bits of
the start can already be fixed. The result still holds if the
algorithm removes every label divisible by a prime through
\(2^{40}\) before summing.

This concerns a complete output bit after all cancellations, including
a fixed mask from the [109-bit sampler](grid_parallel_pelldiskmiddensefive.md)
or the [104-bit read](grid_parallel_pelldiskmiddenseprobe.md).
The starting point varies in the bound. A calculation specialized to
the single start \(1+2^{332192812}\) could evade it. The witnesses
are marked composites, so the result does not address a reader of
exact prime indicators.

[Replay](grid_parallel_pelldiskmiddenseeulerread.py) ·
[Earlier unweighted windows](grid_parallel_pelldiskuniform.md) ·
[Digit construction for individual marks](proth_cm58wraplogtheta.md) ·
[Projected section matrix](grid_parallel_pelldiskmiddenseproject.md)

## A shared read

Put \(q=332192812,\ Q=2^q,\ D=30Q,\ H=2^{27}\). For
\(N=17\bmod120\), take the coefficient
\[
 f(N)=[z^{(N-1)/8}]
    \left(\sum_{i\in\mathbb Z}z^{i(5i+1)/2}\right)^5
     \quad\bmod2 .
\]
The [fifth-power identity](grid_parallel_pelldiskmiddenseimplicit.md#one-unary-input-and-no-shifted-iterations)
and [norm criterion](grid_parallel_pelldiskmidtheta.md#choosing-the-form-with-residues-at-3-and-5)
give one precisely at \(N=P u^2\) with P prime and \(v_P(u)\)
even. In particular **any** prime divisor to an odd exponent must be
one modulo eight. Optionally set f to zero at labels divisible by
any prime through \(2^{40}\).

Take a nonzero binary polynomial \(W(X)=\sum_{j<H}w_jX^j\).
Use the same weights at each start and compute
\[
 F(A)=\bigoplus_{j<H} w_j f(A+jD).
\]
Define \(s=83048203,\ d=55365400,\ M=15\cdot2^s\). The matrix has
rows \(0\le z<2^d\) and columns \(0\le y<2^{q+122-s-d}\), with entry
\[
                   F(1+Q+M(z+2^dy)).
\]
All starts are 17 modulo 120. The split is also a binary split of the
integer index \((A-1-Q)/M\). If splitting A itself instead, group the
rows by \(\lfloor15z/2^d\rfloor\) to fix the carry into the high block.
This costs a factor of at most 15 in the bound.

A position-dependent binary linear recurrence between the two blocks
factors this matrix through its state vector. A deterministic automaton
with a finite state set factors through the indicator vectors of its
states. Both widths must meet the rank bound in either reading direction.

## Isolating one endpoint for any weighting

Write \(W=X^b U\) with \(U(0)=1\) and \(e=\deg U\).
For any odd prime \(p>H\) there is a binary V of degree at most
\((p-1)e\) satisfying
\[
                     W(X)V(X)=X^b L(X^p),\qquad
                     L(0)=1,\quad\deg L\le e.
\]
In fact there are \((p-1)e+1\) unknown coefficients in V. Forcing
\(UV\) to vanish away from multiples of p imposes only \((p-1)e\)
homogeneous conditions through degree pe. Choose a nonzero solution,
then divide V by its lowest power of X, necessarily a multiple of p
in the exponent.

Consequently a sum of translated reads \(F(A+hD)\) for the support
of V gives a sum of individual marks at
\(A+bD+ipD\) with \(0\le i\le e\), always including \(i=0\).
All the translations change only the column because
\(D/(M2^d)=2^{q+1-s-d}\). This argument establishes existence and
does not require forming the huge multiplier.

## A family of independent columns

Take the three primes and exponent
\[
 p=2^{89}-1,\qquad \ell=2^{61}-1,\qquad P=1099511629817,\qquad
 a=453600 .
\]
The first two are seven modulo eight and P is 17 modulo 120.
All exceed \(2^{40}\). Use the \(\ell^a\) rows
\[
 z=p^2\sum_{i=0}^{a-1}c_i\ell^{2i+1},\qquad
                  0\le c_i<\ell .
\]
They fit because \(p^2\ell^{2a}<2^d\). Distinct rows differ by a
multiple of \(p^2\) whose valuation at \(\ell\) is odd and below
\(2a\), from the first differing digit.

For each row z, choose a positive u with
\[
 \begin{aligned}
 (5/4+30b)Q &< Pu^2 < (3/2+30b)Q,\\
 Pu^2 &\equiv 1+Q+Mz+bD\pmod{M2^d},\\
 u&\equiv0\pmod{p\ell^a},\quad u\equiv1\pmod P ,
 \end{aligned}
\]
and with no prime divisor through \(2^{40}\). Existence is proved below.
Then \(Pu^2=1+Q+M(z+2^dy_z)+bD\) for some nonnegative column
\(y_z\). All necessary translated columns are in range since
\(h\le(p-1)e<2^{116}\), hence \(M2^dy_z+hD<2^{q+122}\).

Evaluate the translated sum for this column at a row x.
The individual arguments are
\[
           Pu^2+M(x-z)+ipD,\qquad 0\le i\le e.
\]
For \(i>0\) they have valuation one at p since \(i<p\) and
\(p\nmid D\). Every such mark vanishes. At \(i=0\) and \(x\ne z\),
the valuation at \(\ell\) is odd, again giving zero. At \(i=0,\ x=z\),
the argument passes the trial screen and gives one. Thus the column
span restricted to these rows contains every unit vector. Its rank is
at least \(\ell^a>2^{27669599}\) over the binary field without any
loss for the number of translations.

## Fitting the trial screen

At two the required square residue after dividing by P is one modulo
eight, hence a square at every higher power. Modulo 15 take \(u=1\).
The Chinese remainder theorem gives a progression in u of period
\[
           L_0=15\cdot2^{s+d}Pp\ell^a<2^{166083337}.
\]
The allowed interval for u has length greater than \(2^{q/2-40}\).
Indeed the difference of its endpoints is
\[
 \frac{2^{q/2}}{4\sqrt P\left(\sqrt{3/2+30b}+\sqrt{5/4+30b}\right)} .
\]
Each square root in parentheses is below
\(2^{16}\) and \(P<2^{41}\). Hence we can take \(2^{11000}\)
consecutive progression terms.

Primes 2, 3 and 5 already miss the progression. Every prime r from
seven through \(T=2^{40}\) removes one residue of the term index.
By inclusion-exclusion through sets of 255 primes the surviving
fraction has lower bound
\[
 \prod_{7\le r\le T,\ r\ {\rm prime}}(1-1/r)
    -\frac{28^{256}}{256!}
    -\frac{256 T^{255}}{2^{11000}}>0 .
\]
The product is at least \(1/T\) by including all integers starting
at two. The next Bonferroni term is below \(2^{-41}\) since the
reciprocal sum is at most \(\log T<28\). Each truncated subset count
has at most one term of rounding error, giving the final loss below
\(2^{-41}\). A suitable u therefore exists.

## Reduced check

At \(q=16,\ s=3,\ d=14,\ H=6,\ p=7,\ \ell=11,\ P=17\) use
low rows 7,376 and 14,922, high coordinates 3,281 and 586, and
roots 19,481 and 8,239. For each weight subtract its leading
index b from the high coordinate before applying shifts. The row
difference is \(14p^2\ell\). Here the screen is through five.

Binary elimination produced the required multiplier for all 63
nonempty masks. The 2,252 scalar reads gave the two unit columns
in each case. Literal positive \(5x^2+12y^2=N\) counts and the signed
fifth-power counts agreed in parity at every one of the 144 distinct
inputs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseeulerread.py
~~~
