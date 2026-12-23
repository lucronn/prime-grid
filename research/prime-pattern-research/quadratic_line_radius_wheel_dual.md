# A shared scalar table for all cubic descents

## Protocol · 2026-12-18

Start from the [wheel sign](quadratic_line_radius_wheel_trace.md)
and the [finite norm formula](quadratic_line_radius_wheel_norm.md).
At order \(3h\) take a selected divisor \(d\), \(3\nmid d\),
and \(x+8j\) matching its sign modulo eight. Descend first by
\(m=3^r\mid h\) and then directly to order three. Predict
the same two terminal endpoints, count, phase and word for
every intermediate \(m\).

* For \(\rho=\omega,\omega^2\), solve the cyclic difference
  \(G_{\ell,\rho}(v)+\rho G_{\ell,\rho}(v+8h)=a_\ell(v)\)
  by one pass at each prime. Compare with literal periodic
  sums. Predict a further reduction to one binary table of
  \((\ell-1)/2\) bits independent of \(h\), built in one
  half-cycle using the reflection of the Legendre symbol.
  For every split prime through 127, all residues, both
  roots and \(h=1,3,9,27,81\), check both tables against
  the periodic definition. Include multiples of \(\ell\).
  Seek failures from omitting reflection, using the wrong
  square class of the step or forgetting conjugation.
* At the same five heights test finite rows with
  \(d=7,31,41,65\), lengths \(0,1,11,2h+1,3h+5\),
  and a long control of length \(6Ph+1\) at \(h=3\).
  Take \(P=7,17,119,161\), \(X=2^{17}\), slopes 1 and 3
  when \(N=(X-1)^2-X(Pt)^2>0\). Compare direct field
  traces at every level with the two table formulas, including
  the unweighted term. Test losing the terminal endpoint,
  the phase or the unweighted term. Include empty traces,
  multiple surviving offsets and complete period cancellations.
* Replay the [wheel miniature](quadratic_line_radius_wheel_trace.py)
  at \(a=9,11,\ldots,29\), drop one. Use its same first
  admissible conductor, \(u=1,3,5\) and at most seventeen
  positive odd slopes. Visit all eligible divisor rows at
  \(a=9\). Above that take the union of rows at the possible
  aliases from independent divisor enumeration, charging this
  support oracle explicitly. Compare the projected scalar,
  actual character pair, ordinary parity and the tagged
  decoder-field word. Reject any disagreement. One low-priority
  local thread, no target-sized powers, production tables,
  fresh prediction data, cloud or accelerator.

## The terminal row is independent of the intermediate level

Let \(Q=3h\) be a power of three, \(z\) a primitive root,
\(\omega=z^h\) and \(N\) one target. For a fixed \(d\)
prime to three take \(e=x+8i,\ 0\le i<T\). A clipped
progression uses its actual start and length. Work over
the binary field enlarged by the cube roots of unity.
The [two-channel wheel weight](quadratic_line_radius_wheel_trace.md)
on a selected row is \(1+a(d)+a(e)\), where
\[
   a(v)=\bigoplus_{\ell\mid P} a_\ell(v),\qquad
   a_\ell(v)=[(v/\ell)=-1].
\]
Here \(\ell\) runs through the selected primes. A local
zero gives bit zero. The label's tag is applied over the
decoder field, which contains these cube roots.

After tracing by \(m=3^r\mid h\), write \(H=h/m\),
\(\eta=z^m,\ Y=\eta^{8d},\ \rho=Y^H=\omega^{8d}\).
The first surviving digit, cofactor, phase and length are
\[
 \mu=(N-dx)(8d)^{-1}\bmod m,\quad e_m=x+8\mu,\quad
 f_m=(de_m-N)/m,\quad T_m=\left\lfloor\frac{T+m-1-\mu}{m}\right\rfloor .
\]
Thus the sampled cofactor step is \(8m\) and the phase
increment in the lower field is \(8d\). On the remaining
trace to order three, define
\[
 r_0=-f_m(8d)^{-1}\bmod H,\quad
 e_*=e_m+8m r_0,\quad
 J=\left\lfloor\frac{T_m+H-1-r_0}{H}\right\rfloor,\qquad
 \gamma=(de_*-N)/h .
\]
All residues are least nonnegative, including zero at
modulus one. Since \(0\le\mu+mr_0<h\), this is the
unique initial index modulo \(h\) satisfying \(de=N\bmod h\).
For every intermediate level the same final list has
\(e=e_*+8hj,\ 0\le j<J\). The first phase is
\(\omega^\gamma=\rho^{\gamma/(8d)}\), where division
in the latter exponent is modulo three. A factor at
index \(j\) contributes the additional phase \(\rho^j\).

## One cycle per prime

Set \(w=8h\), a unit at every prime in \(P\). For
\(\rho=\omega,\omega^2\) let
\[
 G_{\ell,\rho}(v)=
 \frac{\sum_{i=0}^{\ell-1}\rho^i a_\ell(v+wi)}
      {1+\rho^\ell},
 \qquad G_\rho(v)=\sum_{\ell\mid P}G_{\ell,\rho}(v).
\]
The denominator is nonzero because \(3\nmid\ell\).
This is the unique cyclic solution of
\[
 G_{\ell,\rho}(v)+\rho G_{\ell,\rho}(v+w)=a_\ell(v).
\]
Summing the recurrence over the finite list gives the
cofactor and plain channels
\[
 C=\omega^\gamma\bigl(G_\rho(e_*)+
            \rho^J G_\rho(e_*+wJ)\bigr),\qquad
 U=\omega^\gamma\rho(1+\rho^J).
\]
Here \((1+\rho)^{-1}=\rho\). The complete result is
\(D(d)\bigl(C+(1+a(d))U\bigr)\) for the binary selector
\(D\). It vanishes for the empty list. The opposite
choice of \(\rho\) uses the square of the stored \(G\).
The tag multiplying the two channels remains unchanged.

These tables also give the actual **individual rational
endpoint traces**. For one prime, at the intermediate level
expand the left infinite endpoint in the finite field as
\[
 \frac{\eta^{f_m}\sum_{i=0}^{\ell H-1}
                  a_\ell(e_m+8mi)Y^i}{1+Y^{\ell H}}.
\]
This follows by repeating its length-\(\ell\) period
\(H\) times in the numerator. The denominator equals
\(1+\rho^\ell\) in the base field. The trace removes
every index except \(r_0+Hj,\ 0\le j<\ell\), giving
\(\omega^\gamma G_{\ell,\rho}(e_*)\). Starting instead
at \(T_m\) moves the digit to
\((r_0-T_m)\bmod H\) and gives the second endpoint of
\(C\), including its factor \(\rho^J\). This proves the
scalar contraction without evaluating the intermediate
numerator or its reduced denominator. With a cofactor
split of step 24, use the [first nonunit update](quadratic_line_radius_wheel_norm.md)
before the formula on the surviving sublist.

For a single scan take \(\rho=\omega\) and index the
cycle by \(s=v/w\bmod\ell\). Begin with \(c_0=0\)
and advance
\[
 c_{s+1}=\omega^{-1}\bigl(c_s+a_\ell(ws)\bigr).
\]
The true value at \(s\) is
\(c_s+\omega^{-s}G_{\ell,\omega}(0)\), with
\(G_{\ell,\omega}(0)=\omega^{-\ell}c_\ell\) by cyclic
closure. Store the correction in the unused \(c_0\)
slot. Thus one two-bit entry per residue works for
every divisor, sign, label, seed and intermediate level.

## A universal binary half-cycle

The dependence on \(h\) can also be removed. In this
section \(s\) is a residue represented in \([0,\ell)\).
Let \(Lb(s)=b(s-1)+b(s)+b(s+1)\) on the binary cycle.
Its kernel is zero since a homogeneous solution has
period dividing three and \(\ell\) is prime to three.
Put
\[
 \delta(s)=[s=-\ell\bmod3],\qquad
 Lb(s)=a_\ell(s).
\]
The test in \(\delta\) takes place **after** reducing
the argument modulo \(\ell\). The function \(1+\delta\)
is the inverse image of the impulse at zero. Indeed
away from zero the recurrence is the repeating
three-bit pattern with two ones and a zero. At the
wrap the values at \(1,-1\) agree and the value at
zero is one. Consequently \(L\delta=[s\ne0]\).

Write \(\varepsilon=[\ell=7\bmod8]\) and
\(\sigma=a_\ell(w)\). Legendre multiplication, including
the local zero convention, gives
\[
 b(-s)=b(s)+\varepsilon\delta(s),\qquad
 b_w(s)=b(s)+\sigma\delta(s),\qquad
 Lb_w(s)=a_\ell(ws).
\]
Since \(1+\delta\) is symmetric, convolution with
\(a_\ell\) at zero gives
\[
 b(0)=\varepsilon\sum_{s=1}^{(\ell-1)/2}(1+\delta(s))
     =\varepsilon[\ell=2\bmod3].
\]
For \(\ell=6k+1\) this sum counts \(2k\) ones,
and for \(\ell=6k-1\) it counts \(2k-1\).
Now the original value is
\[
 \boxed{\quad G_{\ell,\omega}(v)=
        b_w(s-1)+b_w(s)+\omega b_w(s),\qquad
        s=v/w\bmod\ell .\quad}
\]
Substitution into the first-order recurrence cancels
the \(\omega\) component and leaves exactly \(Lb_w(s)\).
The formula therefore supplies both roots from bits
independent even of the chosen power of three.

To construct these bits put \(n=(\ell-1)/2\). Take
\(c_0=b(0),\ c_1=0\) and run the single half-cycle
\[
       c_{s+1}=a_\ell(s)+c_s+c_{s-1},
       \qquad s=1,\ldots,n .
\]
The unknown correction obeys the homogeneous recurrence,
so \(b(s)=c_s+[3\nmid s]b(1)\) on this interval.
Since \(n+1=-n\bmod\ell\) and \(n=0,2\bmod3\), exactly
one of \(n,n+1\) has a correction. Hence
\[
 b(1)=c_{n+1}+c_n+\varepsilon\delta(n).
\]
Use the unused \(c_1\) slot for \(b(1)\).
Reflection supplies every larger residue. This stores
exactly \(n\) bits per prime and needs no second scan.
For example at \(\ell=7\), \(b(0)=0,\ b(1)=1\).
The same bits can recover \(a_\ell(d)=Lb(d)\) for the
plain channel's divisor weight.

## Setup and row costs

The [wheel solutions](quadratic_line_radius_wheel_trace.md)
give the following sizes. The packed byte counts round
up only once after concatenating the prime tables.

| Wheel choice | \(\sum\ell\) | Two-bit cycle bytes | Half-cycle bits | Half-cycle bytes |
| --- | ---: | ---: | ---: | ---: |
| 15 primes, drop three | 3,775 | 944 | 1,880 | 235 |
| Two primes, drop three | 612,342 | 153,086 | 306,170 | 38,272 |
| 889 primes, drop seven | 20,214,401 | 5,053,601 | 10,106,756 | 1,263,345 |

These are payload sizes. Add prime offsets, modular inverses
of \(w\), its square classes and the cost of constructing
the wheel solution. With a temporary local square sieve,
setup uses \(O(\sum\ell)\) small operations and at most
\(\max\ell\) temporary bits besides the output and
metadata. The toy code uses Euler's criterion and Python
lists. It builds neither target table.

For a given divisor and slope one still needs a modular
inverse or the equivalent congruence calculation to obtain
the surviving index. Its modulus \(h\) is enormous.
Charge the phase and endpoint arithmetic and the reductions
of the starting argument modulo each selected prime. In
normalized coordinates the terminal endpoint advances by
\(J\), sharing the first reduction. Each local endpoint
uses two nearby binary values and the common correction
bit. A literal drop-seven evaluation of both endpoints
requires 1778 local evaluations per occupied row plus the
divisor weight, with early exit for an empty list.

### What cancels on the actual boxes

For the physical labels each surviving product has the
form \(N+8hk\). The character construction makes both
factors units at its primes and forces
\(a(e)+a(d)=[k\ne0]\). Within the fixed row the
offsets advance by \(d\). At most one of them is zero,
with phase one. Thus even the cofactor-only channel obeys
\[
 C=(1+a(d))U+[N/d\text{ is an integer in this progression}].
\]
Combining the two channels gives just the selected true
pair. This identity is for the finite physical row,
independent of any cancellation among different divisors.
Successive products differ by \(8hd\). The box upper
limits therefore give \(J\le1\) whenever \(d>18\)
at drop three or \(d>1049\) at drop seven.

The remaining difficulty is to combine the divisor rows.
Even the rows \(X/2\le d<X,\ d=7\bmod32,\ 3\nmid d\)
include at least \(X/96-1>2^{166096410}\) selected
inputs. One bit per row at 320 decimal GB/s would take
over \(2^{166096343}\) years. This prices an explicit
scan. It leaves open a computation directly on the
structured inputs. A small table for the last scalar
does not establish a discovery-time improvement.
The [complete radius](quadratic_line_radius.md) leaves
17,950–20,120 seconds per batch for acquisition including
shared setup, after the 75-day reserve, 1 ms per slot,
deterministic proof and independent replay. The projected
direct cost is still 455,418–683,154 T4-years at half odds.

## Replay

The [single-thread replay](quadratic_line_radius_wheel_dual.py)
used .53 user and .05 system CPU seconds, .60 wall
seconds and 62,242,816 bytes peak RSS on the M4.
Both tables agreed on all 9180 literal period checks.
Omitting reflection, scaling or conjugation broke 810,
808 and 2302 checks respectively. All 2212 finite
field traces passed, including 947 empty lists, 1048
with several offsets and 56 complete period cancellations.
Dropping the terminal endpoint broke 1505 traces.
Dropping the initial phase broke 522 and dropping the
plain channel broke 244.

For the actual toy labels there were 21,838 row visits
at \(a=9\) and 689 visits above it after enumerating
divisors of the possible products. The latter oracle
already obtains the factor information needed for the
answer. Among 690 occupied rows there were 22 nonzero
offset terms. All 20,284 intermediate projections,
177 labels and 25 words agreed. Removing the plain
channel changed 60 labels and 19 words. The checks use
different arithmetic paths in one implementation.
Independent replication of the scalar tables is pending.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_wheel_dual.py
~~~
