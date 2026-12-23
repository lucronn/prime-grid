# A dense trace-three certificate with a whole-start distance test

## Protocol · 2026-12-19

For \(W=48,000,000\) replace the \(2^d\) scaling of the
[variable center](quadratic_line_radius_strip_singular_grid_cmspinfourprice.md)
by \(2^{d/2}\). Predict the same selected positions and digit
range, and a sufficient distance test depending only on the
center variable. Bound all discarded draws directly without
resampling. Require a debit below \(2^{-100}\) across five
groups. Replace the short opposite traces by the full index
\((N+1)/4\). Seek two squares per binary prefix step at initial
trace three, with an independent replay using a sum in place
of the difference and a different trace normalization.

Check the distance count by enumerating complete small
dyadic periods. Compare the two trace paths with proved
primality on small widths 12 and 16 and lags two and three.
Include negative signed coordinates, both selections at
five, discarded starts and both actually passing and failing
distance tests. Reject at any retained violation or disagreement.
Price the proof and replay separately from all other work.
Use a low-priority core and no production-size powers.

## A longer center and the same signed positions

Take \(K=166490646,\ H=2K+3,\ W=48000000\). Put
\[
 \begin{gathered}
 d=K-W=118490646,\quad D=2^d,\quad R=K-d/2=107245323,\\
 B=2^{20},\quad C=\prod_{3\le p\le B,\ p\ {\rm prime}}p,\qquad
 U=R-75-2B=105148096,\quad M=W-75=47999925 .
 \end{gathered}
\]
Draw \(0\le u<2^U,\ 0\le v<2^M\) independently and
uniformly in each group. At lag \(a=22,21,20\) use
\[
 \begin{split}
 Y&=2^{R+1}-Cu,\qquad y=2^{d/2}Y,\\
 b_i&=27+90v+i2^{W-a},\qquad x_i=1+b_iD/2,\\
 N_i&=2y^2-x_i^2=c_i D-1,\qquad
 c_i=2Y^2-b_i-2^{d-2}b_i^2 .                                  \tag{1}
 \end{split}
\]
Here \(C<2^{2B}\): on each dyadic interval \(m<p\le2m\)
the product divides \(\binom{2m}{m}<4^m\), and the
sum of the dyadic \(m\)'s is \(B-1\). Thus
\(2-2^{-75}<y/2^K\le2\) and \(0<x_0/2^K<2^{-60}\).
For \(j=2^{a+1},\ J=\lfloor j\sqrt8\rfloor\), integer
comparisons give
\[
 (J/j+2^{-60})^2+2^{-22}<2(2-2^{-75})^2,
 \qquad ((J+1)/j-2^{-60})^2>8.
\]
Consequently the positive labels are exactly \(|i|\le J\)
and every one lies in \(2^{H-25}<N_i<2^H\), with
100,237,351–100,237,358 digits. Both three and five
see \(y=2^{K+1}\) modulo the prime, so neither divides a
label. At five \(2y^2=3,\ x_0=0\), hence the selector
\(N_i=2,3\bmod5\) keeps \(x_i=0,\pm1\bmod5\).
The three admitted counts are 28,471,879, 14,235,939
and 7,117,969. At fixed \(u\) the start range is
shorter than the stride, and \(x_i=1\bmod4\) fixes
the sign. All those positions are distinct across
\(v,i\) at this lag. No counting argument below needs
injectivity across different centers.

Since \(b_i\) is odd, so is \(c_i\). A perfect power
would have odd exponent at least three by \(N_i=7\bmod8\).
Odd powering permutes the units modulo \(D\), so its
base would be at least \(D-1\). This is impossible since
\(3(d-1)>H\).

## One distance test for all the slots

Write \(\|z\|_D=\min_{j\in\mathbb Z}|z-jD|\).
Discard the whole start if
\[
     \boxed{\ \|2Y^2-D/4\|_D\le L,\qquad L=2^{2W+5}.\ }        \tag{2}
\]
For any retained start \(b_i^2=1\bmod4\) gives
\[
 \|c_i\|_D>L-|b_i|>2^{2W+4}>
                  \left\lfloor\frac{c_i-1}{D-1}\right\rfloor .
\]
Here \(|b_i|<2^{W+3}\), \(c_i\le2^{H-d}\) and
\(H-2d=2W+3\). This is the sufficient
[distance condition](quadratic_line_radius_strip_singular_grid_sparseproof.md).

For the debit, distinct \(u\)'s give distinct \(Y\bmod D\)
since \(C\) is odd and \(U\le d\). Count all residues with
\(2Y^2=D/4+t\bmod D,\ |t|\le L<D/4\).
At \(t=0\) the right-hand valuation \(d-2\) is even,
which is impossible. Otherwise \(v_2(t)=2s+1\) with
\(s=v_2(Y)\), since the valuation of the right side is
that of \(t\). There are at most \(2L/2^{2s+1}\) such
nonzero \(t\). For each, divide out \(2^{2s+1}\) to get
an odd square congruence modulo \(2^{d-2s-1}\).
There are at most four roots: the quotient of any two
is an odd square root of one, hence is \(1\) or \(-1\)
modulo the preceding power of two. Lifting \(Y/2^s\)
to modulus \(2^{d-s}\) costs a further \(2^{s+1}\).
Thus fewer than
\[
       \sum_{s\ge0}\frac{2L}{2^{2s+1}}\cdot4\cdot2^{s+1}
              =16L
\]
residues can fail. The sum extends the finite range of \(s\).
The probability is below **\(2^{-9148087}\)** per group
and **\(2^{-9148084}\)** over all five draws. Count the
whole bad event as failure, with no replacement draw or
conditioning of the underlying prime moments. Test (2)
once per group, using the low \(d\) bits of one square.

## The direct index and two trace paths

For brevity write \(N=cD-1\) for a retained selected
label. Put \(V_0=2,\ V_1=3,\ V_{m+1}=3V_m-V_{m-1}\).
Then
\[
                  N\text{ prime}
       \quad\Longleftrightarrow\quad V_{c2^{d-2}}=0\bmod N .
\]
Indeed the roots \(\alpha,\alpha^{-1}\) of \(X^2-3X+1\)
give \(V_m=\alpha^m+\alpha^{-m}\). At a prime \(N\),
the [witness at five](quadratic_line_radius_strip_singular_grid_allproof.md)
interchanges the roots under Frobenius by reciprocity.
Since \((\alpha+1)^2=5\alpha\), we have
\(5=(\alpha+1)^{N+1}=5^{(N+1)/2}\alpha^{(N+1)/2}\),
giving \(\alpha^{(N+1)/2}=-1\) and the trace zero.
Conversely the zero forces this same negative half-power
at every prime divisor in the corresponding quadratic
extension. The order has two-part \(D\), since \(c\)
is odd, and divides \(p-1\) or \(p+1\) at such a divisor
\(p\). Therefore any composite would have a split
\((Df-1)(Dg+1)\) with positive \(f,g\). This would give
\(c=Dfg+f-g\) and
\(\|c\|_D\le|f-g|<\max(f,g)\le(c-1)/(D-1)\),
contrary to (2).

Use the adjacent pair at indices \(m,m+1\), starting at
\((3,7)\). Each new bit of \(c\) chooses the middle trace
and one even neighbor by
\[
       V_{2m}=V_m^2-2,\qquad
       V_{2m+1}=(V_{m+1}-V_m)^2+2 .
\]
Independently initialize \(T_m=-V_m/5\bmod N\) at
\((-3/5,-7/5)\). The replay uses
\[
       T_{2m}=2/5-5T_m^2,\qquad
       T_{2m+1}=2/5-(T_{m+1}+T_m)^2 .
\]
Both odd steps follow from expanding
\((V_{m+1}\pm V_m)^2=(3\pm2)(V_{2m+1}\pm2)\).
The replay obtains the inverse of five independently
by a single small-integer division of \(1+jN\) with
\(1\le j\le4\). For the \(d-2\) final doublings use
\(V\leftarrow V^2-2\) from \(V_c\) and
\(Z\leftarrow2-Z^2\) from \(Z=5T_c\).

## Proof and replay price

The \(p=\operatorname{bits}(c)-1\) remaining prefix bits
number at most \(H-d-1=214490648\). Indeed \(N<2^H\)
and \(c\) is odd, so \(c<2^{H-d}\). Each path uses
\(2p+d-2\) squares. Count multiplication by five as two
doublings and one addition, and allow 16 extra linear
operations for replay initialization and conversion.

| Path | Square upper | Linear upper | Projected T4-days |
|---|---:|---:|---:|
| Difference | 547,471,940 | \(3p+d-2\le761,962,588\) | 42.49118–51.33113 |
| Scaled sum | 547,471,940 | \(6p+d-2+16\le1,405,434,548\) | 42.49118–58.79639 |
| Combined | 1,094,943,880 | 2,167,397,136 | **84.98236–110.12751** |

The [existing model](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md)
uses .0066899224 seconds per square and zero to .001
per linear operation, both multiplied by \(H/332192847\).
The table prices only deterministic certification and
independent replay, with rounded-up endpoints. The start
checks and preparation belong to setup. No target machine
measurement or price for a parity evaluator follows.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.py
~~~

The [checks](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.py)
covered 87,296 dyadic residues and 45 distance intervals.
For widths 12 and 16 take \(d=2W+10,\ C=105,\ 0\le u<8\),
\(v=0,1\) at both lags two and three. Of 2,624 selected
positions, 654 failed the actual distance test. The
whole-start rule discarded 656 positions including 38
primes. For all 1,968 retained positions including 104
primes and 960 negative coordinates, both paths agreed
with FLINT proved primality and gave opposite final residues.
The single run used **.22 M4 CPU seconds**, .27 wall,
peak RSS 28,770,304 bytes. No accelerator, target powers,
large sieve, fitting or cloud.
