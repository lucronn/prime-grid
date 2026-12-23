# What changing the degree reveals

The [Prime Grid](<../../../../../../Explore Prime Grid.html>)
supplies all 5,793 labels at \(E=27\). They determine every odd
divisor-pair count at \(E=419430402\). There are exactly **1,307**
such labels at the large exponent, with 126,261,127 to 126,261,133
digits. All are composite. Just **one** has signed trace
\(1\bmod2^{36}\). Its only prime appearing to an odd power is
**117,448,703**, visible at pixel **(4,609, 12,799)**. No such trace
is \(1\bmod2^{37}\). [Replay](grid_sphere_degreezoom.py)

This exact transfer uses 24 doublings. Doubling the degree also
doubles the index of every accessible binary moment. The original
binary target would require an **odd** multiplier larger than
\(2^{166096363}\) before the standard moment range could separate
its two offset classes, even given every contribution from outside
the original degree. On the ternary target, removing powers of three
moves the desired digit down at most one place, already available
by using \((N-1)/3\) directly.

## All marks after doubling

Write \(q=2^D,\ E=D+2,\ N_D(t)=4q-t^2\) for \(D\ge3\) and
\(t=1\bmod4,\ |t|<2\sqrt q\). Mark t if
\(\tau(N_D(t))/2\) is odd. A mark has \(N_D(t)=p c^2\) with
p prime and \(v_p(c)\) even, including primes at \(c=1\).

At degree \(2D\) the complement factors as
\[
 N_{2D}(u)=(2q-u)(2q+u).
\]
These two odd factors are coprime. The first is 3 modulo four and
cannot be square. Thus a mark requires the second to be \(t^2\).
The square has odd divisor count. Choosing the unique sign of t
that is 1 modulo four gives an exact bijection on marks
\[
      u=t^2-2q,\qquad N_{2D}(u)=t^2N_D(t).
\]
Every doubling preserves the prime appearing to odd order. This is
the square branch of the [cubic character calculation](grid_cube_trace.md)
for the ordinary unweighted count. In particular any prime at doubled
degree would require \(t^2=1\), giving \(4q-1\). Two or more doublings
exclude even this case since the last source degree is even.

Start at \(D=25\). The viewer tests and a square-divisor scan supplied
1,195 primes and 112 extra marks, independently checked with divisor
counts. The residues \(t=0,1,2\bmod3\) have 433, 446 and 428 marks.
With \(D'=25\cdot2^{24}\), let u denote the final trace.

| \(v_2(u-1)\) | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Marks | 644 | 330 | 168 | 78 | 39 | 26 | 11 | 4 | 4 | 2 | 1 |

The last trace starts at \(t=-4095\). Iterating \(x\mapsto 2x^2-1\)
on \(x=t/(2\sqrt q)\) computes the real normalized trace at every
doubling. Interval arithmetic certified the digit counts using
\(2^{D'+2}(1-x_{\rm final}^2)\). Independent modular doubling
verified the 2-adic and 3-adic depths for each of the 1,307 marks.
Direct counts on 32,488 smaller even-degree labels agreed on all
110 marked positions.

## The binary precision cost

Let \(V_k(t)=\alpha^k+(q/\alpha)^k\), where \(\alpha\) is the odd
2-adic root of \(X^2-tX+q\). This is the integer recurrence with
initial terms 2 and t, trace t and determinant q. For another signed
trace y with \(v_2(t-y)=s\), put \(a=v_2(k)\). Then
\[
 v_2(V_k(t)-V_k(y))=s+a,\qquad
 v_2(N_{kD}(V_k(t))-N_{kD}(V_k(y)))=s+a+1.
\]
Indeed \(z+q/z\) preserves the valuation of differences on odd units.
The odd roots belong to \(1+4\mathbf Z_2\), where taking a kth power
adds a to the valuation of differences by the 2-adic logarithm.
Both resulting traces are 1 modulo four. For the histogram above,
\(v_2(\alpha-1)=v_2(t-q-1)\), and the final degree is larger than
every observed depth.

Use the [unit-root coordinate](grid_igusa_witt.md)
\(\ell=-\log(\alpha)/4\). Each powered trace changes \(\ell\) to
\(k\ell\). Its contribution to the binary moment series therefore
changes by substitution
\[
                   X\longmapsto(1+X)^k-1
                       = X^{2^a}+\text{higher terms}.
\]
Through moment index H the entire transformed series gives exactly
the original series through \(\lfloor H/2^a\rfloor\) by triangular
elimination. For \(k=2^a\) the mark bijection proves this for the
complete series, with substitution \(X\mapsto X^{2^a}\) exactly.
The [complete low moments](grid_sphere_holdout.md) through index D
then transfer through index \(2^aD\), with zero increase in source
precision.

For general k consider even the favorable model in which powered
images carry the source weights and their contribution can be
separated. Odd factors can introduce extra marks or change arithmetic
weights. The substitution describes the information from the
transported source weights alone. On the
[binary strip](grid_translate_family.md) the two offset classes
\(j=1,3\bmod4\) have trace differences of valuation \(R+1\) with
\(R=166096393\). Their \(\ell\) differences have valuation \(R-1\).
The first possible distinguishing binary binomial moment after
powering is \(2^{R-1+a}\), by the binary expansion of \((1+X)^b\).
The range \(H=kD\) could reach it only for
\[
                 k/2^a\ \ge\ 2^{R-1}/D > 2^{166096363}.
\]
This bound concerns degree changes using the stated moment range.
It leaves open a method evaluating a large isolated index directly.

## The split at three

Suppose D is odd. At the first doubling the transformed trace
\(u=t^2-2q\) is divisible by three precisely for \(3\nmid t\).
The complement is then coprime to three. For \(3\mid t\) the
complement has valuation \(2v_3(t)\). The traces in these two
groups have the following residues modulo three.

| Source | First doubling | Second | Third and later |
|---|---:|---:|---:|
| \(3\mid t\) | −1 | −1 | −1 |
| \(3\nmid t\) | 0 | 1 | −1 |

After two doublings every mark has complement divisible by nine.
For the 1,307 large marks, the counts at valuations \(2,4,\ldots,18\)
are \(885,275,95,37,9,2,2,1,1\) respectively.

For arbitrary k define
\[
 (f,\delta)=
 \begin{cases}
 (2,v_3(t))&3\mid t,\\
 (4,v_3(t^2-2q))&3\nmid t .
 \end{cases}
\]
Put \(v=v_3(k)\), \(g=\delta+v\), \(B_k(t)=N_{kD}(V_k(t))\).
For \(s=v_3(t-y)>\delta\) one has
\[
\begin{aligned}
 v_3(V_k(t)) &= g[k=f/2\bmod f], &v_3(B_k(t)) &=2g[f\mid k],\\
 v_3(V_k(t)-V_k(y)) &=s+v+g[f\mid k],\\
 v_3(B_k(t)-B_k(y)) &=s+v+g[f\mid 2k].
\end{aligned}
\]
To prove these formulas take roots \(\alpha,\beta\) of
\(X^2-tX+q\) over the unramified quadratic 3-adic extension.
They are units and distinct modulo three because \(q=-1\bmod3\).
The ratio \(\rho=\alpha/\beta\) has order f modulo three, since
\(\alpha+\beta=t\) and \(\alpha^2+\beta^2=t^2-2q\).
Factoring \(\rho^f-1\) gives valuation \(\delta\).
Lifting powers gives valuation g for \(\rho^k-1\) when \(f\mid k\)
and for \(\rho^k+1\) when \(k=f/2\bmod f\), zero otherwise.
These prove the first two formulas.

Choose the matching root \(\alpha'\) for y. The difference
\(\alpha-\alpha'\) has valuation s by subtracting the two traces,
since \(1-q/(\alpha\alpha')\) is a unit. Now
\[
 V_k(t)-V_k(y)=(\alpha^k-\alpha'^k)
                         (1-(q/(\alpha\alpha'))^k).
\]
The first factor has valuation \(s+v\). The second uses the same
order f and lift depth \(\delta\) as \(\rho^{-1}\) because
\(s>\delta\). When the trace is divisible by three the sum
\(V_k(t)+V_k(y)\) has valuation g, as the difference then has
valuation \(s+v>g\). Otherwise the sum is a unit. Multiplying gives
the last formula.

After dividing either quantity by its entire power of three, the
smallest possible valuation of a difference is \(s-\delta\),
attained for traces at \(k=f/2\bmod f\) or for complements at
\(f\mid k\). For the [ternary strip](grid_record_ternary_center.md)
the congruence \(t^2=4q-1\bmod 3^{104795162}\) forces
\(\delta=v_3(2^{332192858}-1)=1\). The shifted coordinate
\((N_D(t)-1)/3\) already attains this reduction for all these labels.
The replay tested all six valuation formulas on 17,280 trace pairs
with multiplicities \(1\le k\le36\), including every residue case.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_degreezoom.py
~~~
