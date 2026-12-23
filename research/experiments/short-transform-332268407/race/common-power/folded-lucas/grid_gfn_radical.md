# Second roots from supplied radicals on the generalized Fermat grid

Even a free square root of the base cannot generate a discriminating aligned root by the bounded ratios below. A different construction with a square root of two can expose a composite, but all the information is already in the supplied root's signs. The [exact controls](grid_gfn_radical.py) used small labels and supplied radicals. They yield no prize-size screening gain.

Use the [alignment grid](grid_gfn_alignment.md) with \(D=2^{19}\), \(a>2^{634}\), \(N=a^D+1\). An aligned root equals \(a^k\bmod N\) for odd \(k\). Every \(y\) satisfying \(y^D=-1\) at a prime label is aligned.

## Free roots of a

Grant \(r^L=a\bmod N\) for a power of two \(L\). For integral polynomials P and Q of degree below \(m=DL\), suppose \(Q(r)\) is a unit and each coefficient has absolute value below \(2^b\).

| L | b | Maximum bits of the bound after taking the D-th root |
|---:|---:|---:|
| 2 | 306 | 634 |
| 4 | 147 | 634 |
| 8 | 67 | 632 |
| 16 | 27 | 632 |
| 32 | 6 | 608 |

At **any** label and for each of these bounds,
\[
  P(r)/Q(r)=a^k\bmod N
  \quad\Longleftrightarrow\quad
  P(X)=X^{Lk}Q(X)\pmod{X^m+1}.
\]
The right side makes alignment independent of the supplied radical. In particular, at \(L=2\) the allowed ratio is \((P_0(a)+rP_1(a))/(Q_0(a)+rQ_1(a))\), with up to D coefficients per component. Coefficients may be chosen after seeing the label and the radical.

For the proof let \(\eta\) be a primitive \(2m\)-th root over the rationals. Its minimal polynomial is \(X^m+1\). Reduce \(P-X^{Lk}Q\) by that polynomial to obtain R. Its coefficients have magnitude at most \(2H\) for \(H=2^b-1\), since the monomial acts by signed permutation. If alignment holds, reduction \(\eta\mapsto r\bmod N\) maps \(R(\eta)\) to zero. Thus N divides its integral norm, the product over odd powers of \(\eta\), including the identity embedding. This works for composite N as well.

By orthogonality, the mean square of the conjugate values is the sum of squared coefficients. Taking the geometric mean gives
\[
  \big|\operatorname{Norm} R(\eta)\big|
    \le(4mH^2)^{m/2}
    =\left((4mH^2)^{L/2}\right)^D < (2^{634})^D<N .
\]
The bracketed bound is checked by integer arithmetic in the replay. The norm must vanish and hence R is zero. The converse is substitution. For comparison the [earlier ladder](generation_root_ladder.md) studies producing a *higher* root from a lower one. Here we grant the higher root and test whether it helps at the original order. The limitation applies to reduced coefficients. A short program may exceed these bounds.

## A split radical and its exact limitation

In any field extension of \(\mathbf Q(\zeta_{2D})\), the polynomial \(Y^D+1\) already factors into D distinct linear factors. Every formal root identity therefore selects an existing odd power of \(\zeta_{2D}\). A split quadratic algebra can select one power in each of its two field components.

For example, \(h=a^{D/4}-a^{3D/4}\) has \(h^2=2\bmod N\). Given *another* \(r^2=2\bmod N\), set
\[
             y=\frac{a+a^3}{2}+\frac{(a-a^3)hr}{4}\pmod N .
\]
At each prime power dividing N, the only choices are \(r=h\) and \(r=-h\), giving \(a\) and \(a^3\) respectively. These differ at every prime divisor because a has order \(2D\). Thus \(y^D=-1\) always, and y aligns exactly when \(r=\pm h\bmod N\). Every failure is already visible by comparing the two roots of two.

At a label with s distinct prime factors, uniform choice among the \(2^s\) supplied roots gives pass fraction \(2^{1-s}\), versus \(D^{1-s}\) for a uniform independent root of \(Y^D+1\). Computing h itself passes every label. The formula gives no way to generate mixed signs independently.

## Experiments

* At \(a=2^u b\), \((D,u)=(4,7),(8,5)\), with \(5\le b<2^u\) coprime to six, 52 labels included seven primes and three with repeated factors. FLINT verified primality and all factorizations. Using those factors for the controls, all 438 roots of two gave valid y. Exactly 334 were misaligned and the direct sign comparison detected all 334.
* At 22 of the labels, a had square roots. For all 110 choices r, test \((a^k+a^j r)/(1+a^\ell r)\) with \(k\) odd below \(2D\), \(0\le j<2D\), \(0\le\ell<D\). Among 23,040 ratios, exactly 2,240 aligned, all satisfying the formal identity \(j=k+\ell\bmod 2D\). No other primitive roots occurred.
* At \(D=4\), \(a=73\cdot2^{160}\) gives a 665-bit prime by the base-three Proth test. The companion \(a=160^{32}\) gives a composite divisible by 257. For each L in the table and each label the replay takes one \(L\)-th root of a and its L global rotations including itself. Among 10,912 ratios \((a+r^j)/(1+r)\) for odd \(j<2DL\), only the 124 automatic cases \(j=L+1\) aligned. No other primitive roots occurred.

Replay with python-flint and a single low-priority CPU thread.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_gfn_radical.py
~~~
