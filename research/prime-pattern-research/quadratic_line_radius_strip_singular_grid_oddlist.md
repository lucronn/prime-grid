# Testing odd prime-power localization at a powered center

## Protocol · 2026-12-19

For \(M=5^k,\ A=8M^2\), classify the same
\(f(A-w^2)=\tau(A-w^2)/2\bmod2\) for positive
\((w,30)=1,\ w^2<A\) by \(w^2\bmod M\).
Each unit square class has at most two positions.
Test whether the parity vector can be constant
along a nontrivial orbit of the wild part of the
unit group. One witness of distinct answers in
two children of a single class modulo \(M/5\)
rejects every such invariance at once.

* Use \(x+y\sqrt{-p}=(x_0+\sqrt{-p})(a+b\sqrt{-p})^{2r}\),
  \(x_0^2+p=8\cdot5^{2k_0}\), \(a^2+pb^2=5^h\)
  with matching ideals at 5, \(k=k_0+hr\).
  Start with \(p=31,x_0=13,k_0=1,h=3,a=1,b=2\).
  Look for a second prime \(p>2^{25}\) with
  \(k_0=5\), positive odd \(x_0\) prime to 15
  in increasing order, then increasing \(h\le120\)
  by Cornacchia reduction. Keep the first match.
* At small \(k\) compare direct counts, signed
  representatives and divisors on all positions.
  For the first orbit take \(k=1,4,7\), then
  fresh \(k=10\) on the two chosen classes only.
  Check the second orbit at its initial center.
* At both primes start at the first \(r\)
  with \(k\ge71540000\). Try at most 2,000 values
  in increasing order. Require a single eligible
  position \(x\) up to sign, \(31\nmid x\),
  \(p\nmid y,\ |x|<1.5M\), and a zero answer
  on the sibling \(x+2M/5\bmod M\) after either
  including or excluding \(31\mid w\). Certify
  each sibling label by an exact valuation one
  at some prime through 1,024 outside \(7\bmod24\).
  At the second prime require the positive mark
  to pass trial division through 16,384. Require
  a rigorous size bound on the surviving label.
  Record the attempts. These are deterministic
  counterexample searches. No production powers,
  model fitting, accelerator or cloud use.

The first search exhausted the second-prime range
through \(h=120\). Extend to \(h=2048\), still
choosing in the same order. Preselect the exponent
by following the oriented split ideal at five in
the order of discriminant \(-4p\) with ordinary
binary-form reduction. Check the selected pair
again by direct norm equality.

The first 16,384-screened singleton passed at
\(r=46645,\ p=78124999\). Extend the screen
through \(2^{25}\), in segments, rechecking the
small primes separately. Continue the same search
if it fails, stopping after at most three full
screen attempts. On all initial primes compare
the vectorized powers with scalar arithmetic.

After this extension, compute the cyclic binary
shift rank directly on the complete small orbits.
Test a separate construction with a freely chosen
position modulus \(H=5^K\) and a square multiplier
on the small \(p=78124999\) seed. Require that its
odd singleton also have the exact full proof
residue \(N=-1\bmod 2^{117510945}\). Check the
two size endpoints, the trial-prime conditions,
a prescribed simple divisor at 998244353 in the
other child, and at least \(2^{11000}\) available
CRT lifts. Only bound large powers by logarithms.

## An odd singleton can pass the entire wheel and be composite

For \(A=8M^2,\ M=5^k\) define the parity vector on
unit residues \(n\bmod M\) by
\[
 B_A(n)=\bigoplus_{\substack{0<w<\sqrt A,\ (w,30)=1\\
                           A-w^2=n\bmod M}} f(A-w^2).
\]
All labels are \(7\bmod24\). A nonempty cell has
one pair of roots \(\pm x\bmod M\) by odd-prime
lifting. Choose the unique sign of each \(w\) for
which \(w=x\bmod M\). The parameters of the form
\(x+tM\) inside the signed interval lie in an
interval of length \(2\sqrt8<6\) in \(t\).
At most three have the right parity, and if
there are three then one is divisible by three.
**Every such cell has at most two positions.**

At \(k=71600080\) one cell has just one position.
Its label has \(\log_2 N\in(332500477.49,332500477.50)\),
passes every prime through \(2^{25}\), and is
**provably composite with \(f(N)=1\)**. Another
child of the same class modulo \(M/5\) has two
positions and both marks zero. The conclusions
hold with or without excluding multiples of 31
in the parameter. The exact construction follows.

### A norm orbit with a known mark

Write \(p=78124999=8\cdot5^{10}-1\), a prime
by trial division. Here \(k_0=5,\ x_0=1\).
Choose \(a,b\) by the reduction below, with
\[
 a^2+pb^2=5^{1535},\qquad
 a-x_0 b=0\bmod5,\qquad 5\nmid a .
\]
Their residues modulo \(10^{12}\) are
576553890217 and 778633968342. Put \(h=1535\) and
\[
 x+y\sqrt{-p}=(x_0+\sqrt{-p})(a+b\sqrt{-p})^{2r},
 \qquad k=k_0+hr.
\]
Then \(x^2+py^2=8M^2\). Reducing at
\(\sqrt{-p}=x_0\bmod5\) gives a unit, and
reducing at \(-x_0\) gives zero, so \(5\nmid x\).
The coordinates start odd and the squared multiplier
has odd real and even imaginary coordinate. Both
coordinates are units modulo three by the norm
equation. Thus the label at \(|x|\) is \(py^2\).
It has mark one when \(p\nmid y\), since the
divisor count is then twice an odd number.

To reproduce \(a,b\), begin with the two vectors
\((1,0),(0,1)\), representing the norm
\(A'X^2+2B'XY+C'Y^2\) divided by \(5^h\) at
step \(h\), initially zero. At each step use the
new vectors \(tu+v,-5u\), for the direction
\[
 A't^2+2B't+C'=0,\qquad A't+B'=x_0\bmod5.
\]
Use \(u,5v\) when \(A'=0,\ B'=-x_0\bmod5\).
After dividing the form by five, translate the
second vector by the first to put
\(-A'\le2B'<A'\), and replace \(u,v\) by
\(v,-u\) if \(C'<A'\), repeating reduction.
Take the first vector when \(A'=1\). The replay
checks the resulting integer norm and orientation
directly. Only the small generator is needed.

### Exact inputs and rejected siblings

To enumerate either sibling, take signed positions
\(x+tM/5\) with \(t\) even and \(t=0\) or \(2\bmod5\)
respectively. Since \(|x|/M\le\sqrt8\), it suffices
to check \(-28\le t\le28\). Test the size by
128-bit real interval arithmetic on the normalized
complex power with step \((a+b\sqrt{-p})^2/5^h\).
Check divisibility by small primes by powering in
the integer basis modulo those primes.

| \(p\) | \(r\) | \(k\) | \(x/M\) rounded | \(x\bmod31\) | \(y\bmod p\) | Attempts |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 23,846,695 | 71,540,086 | −1.171368746 | 13 | 24 | 29 |
| 78,124,999 | 46,645 | 71,600,080 | 1.016055853 | 19 | 50,276,757 | 40 |

Both first cells contain exactly \(t=0\). At
31 the label has \(\log_2 N\in(332221873.91,332221873.92)\).
The second cells have the following certificates.
Each indicated prime divides its label exactly
once and differs from seven modulo 24. A marked
label with a prime of valuation one would have
to be that prime times a square, impossible here.

| \(p\) | \(t\) | Divisor \(q\) | Label modulo \(q^2\) |
| ---: | ---: | ---: | ---: |
| 31 | 2 | 23 | 322 |
| 31 | 12 | 617 | 124634 |
| 78,124,999 | −18 | 929 | 196019 |
| 78,124,999 | −8 | 97 | 194 |

The first seed is a control with a small divisor.
For the second seed the exact segmented check of
\(y\bmod q\) found **zero divisors among 2,063,689
primes** through \(2^{25}\) on the first extended
attempt. The first 1,900 vectorized residues were
also computed individually. The packed arithmetic
appends 39 bits to reduced prefixes below \(2^{25}\).
Products in the quadratic ring use reduced values
and sums below \(2^{51}\), within unsigned 64 bits.

## A separate construction inside the exact proof residue

Here the position modulus is free. The center has
valuation ten at five. Set
\[
 \begin{gathered}
 H=5^{71533830},\qquad D=2^{117510945},\qquad
 X=2^{332192807},\qquad Q=998244353,\qquad t=H/5,\\
 1.95< H/(3125C)<2.1,\qquad A=8\cdot3125^2 C^2.
 \end{gathered}
\]
Take \(C\) odd, \(C=1\bmod3\), and impose the
following CRT conditions. Keep \(p=78124999\).

* Require \(pC^2=-1\bmod D\), possible because
  \(-1/p=1\bmod8\). Take \(C=1\bmod p\).
* At every wheel prime from five through \(2^{25}\)
  require \(C\ne0\) and \(pC^2-4tC-4t^2\ne0\).
  At five both follow from \(C\ne0\).
  Elsewhere at most three residues are forbidden.
  At 31 also require \(C+2t\ne0\).
* At \(Q\) put \(C/t=571994512125925705\bmod Q^2\).
  The replay verifies \(pz^2-4z-4=Q\bmod Q^2\)
  at this \(z\) and primality of \(Q\) by trial
  division. The auxiliary root exists because
  \(p+1=8\cdot5^{10}\) is a square modulo \(Q\).

By the [wheel bound](quadratic_line_radius_strip_grh.md),
the combined modulus has logarithmic size below
\(117510945+2+48574161+27+60=166085195\) bits.
The interval for \(C\) has length greater than
\(H/2^{17}>2^{166096389}\). Hence even fixing one
allowed CRT class leaves more than \(2^{11193}\)
different choices. These are existence bounds
with explicit local data. No large CRT lift was built.

Classify labels modulo \(H\). The two cells through
\(w=C\) and \(w=C+2t\) each have just one eligible
position. Indeed the choice of sign reduces each
to one residue modulo \(H\), and oddness requires
further shifts by multiples of \(2H\).
The nearest competitor in the second cell has
magnitude at least \(8H/5-C>\sqrt A\), and the
first cell has an even larger gap. At three,
\(t=-1\bmod3\), so both positions are units.
The two labels are
\[
            N_0=pC^2,\qquad N_1=pC^2-4tC-4t^2 .
\]
Both pass the entire trial wheel and satisfy
\(X<H^2<N_i<A<4H^2<D^3/8\), using
\(166096409.61<\log_2H<166096409.62\) and the
ratio interval above. One has mark one and is a
known composite in the [full trace residue](quadratic_line_radius_strip_singular_riesel_window.md).
The other has valuation one at \(Q\), which is
one modulo eight, hence has mark zero. In
particular filtering the vector itself by the
trace residue still gives unequal siblings.

### Keeping the centered gap test

A second prime-researcher proposed counting all CRT
choices. The singleton at \(N_0\) can also pass the
[centered gap check](quadratic_line_radius_strip_singular_riesel_window.md).
Each wheel prime \(l\ge5\) admits at least \(l/4\)
choices for \(C\), since at most three residues
are forbidden, or four at 31. The [wheel product
bound](quadratic_line_radius_strip_ternary_line.md) gives
more than \(2^{48000000-2\cdot2063689}\) distinct
choices of \(C\) even using just one lift per class.

A gap failure implies \(pC^2=(Du-1)(Dv+1)\)
with positive \(u,v\). Divide the two factors by
their gcd \(g\). The coprime quotients are
\(pr^2,s^2\) in some order, with \(C=grs\).
For each \(g<2^{30000000}\) the two congruences
modulo \(D\) give at most four choices each for
\(r,s\) in either order. Both are below \(D\)
because each factor is at most \(4H^2/(D-1)<D^2\).
For larger \(g\) one has \(rs<2^{136096410}\)
and \(pr^2+s^2=0\bmod D\). In particular
\(\max(r,s)>2^{58000000}\) and \(g<D\). Given
\(r,s\) and the orientation the first congruence
fixes \(g\).

For each of the four possible slopes \(s/r\bmod D\)
and each box \([R,2R)\times[S,2S)\) with dyadic
endpoints, the distinct reduced fractions have
spacing greater than \(D/(4R^2)\) by the cross
product, within an interval of length \(2S/R\).
Thus each occupied box has at most \(1+8RS/D\)
such fractions per slope, with \(RS<2^{136096410}\).
There are fewer than \(2^{56}\) boxes. Even after
adding the small-\(g\) count and both orientations
there are fewer than \(2^{31000000}\) possible
failures. This leaves more than \(2^{43872621}\)
screened choices passing the gap. The planted
position still has \((w,A)>1\), so an additional
gcd check on the center exposes this example.

The first control through \(a=11\) had no example
with \(g<4\). Indeed \(g=\pm1\bmod8\) by the
square quotient. At \(g=1\), the square must be
\(Dv+1\), whose root is below \(D/2-1\) by the
size cap for \(D\ge32\). Only the root one is
possible, contradicting positive \(v\). Extending
through \(a=13\) with a split at 64 gave
\((a,p,C,g)=(10,7,3485,41),(12,127,8127,129)\).
These check the factor decomposition alone.
The failed test, two searches and full rerun
used .16, .06, .03 and .73 CPU seconds and
1.16 summed wall seconds, peak 50,528,256 bytes.
The rerun again passed all 2,063,689 trial primes.

## Period and binary linear rank

Let \(L=5^k\) denote the modulus of either
construction. In each case the two label residues
are units with difference of exact valuation
\(k-1\). Thus their ratio generates the unique
order-five subgroup of \(1+5\mathbb Z\bmod L\).
Since \(v_5(31^2-1)=1\), successive fifth powers
show that \(31^2\) generates the whole group
of order \(T=5^{k-1}\). On the orbit through
the first label \(n_0\), the binary word
\[
                      j\longmapsto B_A(31^{2j} n_0)
\]
has **exact period \(T\)**. Every proper
period dividing \(T\) would identify the two
siblings. This remains true after TF25 in both
large-prime constructions and after the proof
residue restriction in the free-modulus one.

Even a binary linear recurrence with arbitrary
constant coefficients must have order at least
\(4\cdot5^{k-2}\) for \(k\ge2\). Its minimal
polynomial divides \(Z^T-1\), which is squarefree
in characteristic two. Some root must have order
\(T\) or the period would divide \(T/5\). Such
a root has degree \(\operatorname{ord}_T(2)
=4\cdot5^{k-2}\) by \(v_5(2^4-1)=1\).
At the proof-ready modulus the lower bound
exceeds \(2^{166096406}\). Reading this many
explicit state bits once at 320 GB/s takes over
\(2^{166096339}\) years. This bounds literal
linear state methods. A succinct formula for a
single chosen cell could have a different cost.

## Finite controls and cost

The [replay](quadratic_line_radius_strip_singular_grid_oddlist.py)
compared direct divisor counts on positive positions
with the signed representatives. The orbit rank
is \(T-\deg\gcd(W,Z^T+1)\) for the binary word
polynomial \(W\), by the ideal it generates in
the cyclic quotient ring.

| \(p\) | \(k\) | Positions | Singletons | Pairs | Odd cells | Rank / orbit size |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 1 | 4 | 0 | 2 | 0 | 0 / 1 |
| 31 | 4 | 471 | 29 | 221 | 102 | 124 / 125 |
| 31 | 7 | 58,926 | 3,574 | 27,676 | 8,386 | 15,624 / 15,625 |
| 78,124,999 | 5 | 2,357 | 143 | 1,107 | 428 | 624 / 625 |

At the held-back \(k=10\) the two sampled
classes each had two positions and even parity.
No inference from the toy frequencies was used.
The first search through \(h=120\) exhausted
its seeds. The split-ideal extension found the
larger prime at the very first seed with \(h=1535\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_oddlist.py
~~~

The failed seed search used .55 CPU and .63 wall
seconds. The reduced-form, full-screen and final
replays used .20, .69 and .70 CPU seconds and
.22, .71 and .72 wall seconds respectively.
Total 2.14 M4 CPU and 2.28 wall seconds, peak
RSS 49,659,904 bytes. No model fitting, GPU,
cloud, target powers or primality test at scale.
The two modular implementations share the same
generator. A separate prime-researcher checked
the CRT extension, its two prime constants, the
root modulo \(Q^2\) and the period argument.
The full vector sieve has one implementation.

The known mark in every forced singleton above
has zero prime yield. These examples disprove
a guarantee from small odd cells, sieve depth and
proof residues alone. They give no statistical
bound on prime rates in independently sampled
cells. The [direct comparison](quadratic_line_deep.md)
stays at 252,934–253,125 T4-years for half odds.
The next distinguishing test would need an odd
small cell after removing all known square
cofactors, with a priced evaluator and independent
primality proof for a recovered label.
