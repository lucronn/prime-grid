# Removing neighboring norm shells from a modular return count

For the [quadratic pool](proth_diffusion_fareypool.md), set
\(u=166\,096\,403,\ s=3073+6i,\ 0\le i<2^{26}\), and
\[
 S=2^u s,\quad M=(S/2)^2,\quad n=1+232M,\quad
 K(a)=a(29a+1)/2,\quad j=b+S/2.
\]
A positive integer period \(q\) groups the target and nearby
heights \(M+tq\) into one modular count. The following construction
makes the count exact by ruling out every noncentral height in
the rectangle. [Replay](proth_diffusion_fareyshell.py)

* Two common integer coefficients \(A,C\) give periods
  \(q(s)=2^{245\,192\,756}(A+C s^2)\) satisfying
  \[
                 \frac{M}{2^{22}+1}<q(s)<\frac{M}{2^{22}}.
  \]
  All **8,388,608** possible nonzero offsets vanish on every label.
  The certification uses local obstructions and a finite prime sieve.
* For the original trial survivor \(i=15\,325\) a pure power of two
  \(q=2^{332\,192\,834}\) suffices. Sixteen short witnesses rule
  out every neighboring height.
* At **any \(q\le2^u\)** at least \(2^{31\,878\,692}\) lower heights
  pass all odd square tests through \(2^{26}\) and every dyadic
  square test at one common legal first-layer coordinate per label.

The construction saves 22 period bits relative to \(M\).
Even the smallest constructed period exceeds \(2^{332\,192\,805}\).
An explicit histogram therefore remains impractical.

## The rectangle and its clipped shells

In the [return walk](proth_diffusion_fareyheat.md) use the rectangle
\[
              a\in\mathbb Z,\quad K(a)\le M,\qquad
              1\le j\le S/2.
\]
It contains every exact positive point, since \(x=|1+58a|\),
\(y=2j\) and
\[
 F=K(a)+b(b+S)=K(a)+j^2-M,\qquad
 x^2+58y^2=n+232 F .
\]
Conversely every positive norm point at a height \(M+tq\) has
a unique \(a,j\) of this type before imposing the upper bounds.
Indeed the norm is one modulo 232, so \(x\) is odd and
\(x\equiv\pm1\bmod29\), while \(y\) is even. Reduction to the
rectangle is essential for the upper shells. The inequality
\(K(a)\ge14a^2\) gives \(|a|<S/4\), and \(b\) lies in
\((-S/2,0]\), so the rectangle is inside the walk support.

For separable weights \(w(a),v(j)\) write
\[
     A_r=\sum_{K(a)\equiv r\bmod q}w(a),\qquad
     B_r=\sum_{j^2\equiv r\bmod q}v(j)
\]
within the rectangle. Then
\[
 \sum_{r\bmod q} A_r B_{M-r}
      =\sum_{|t|\le\lfloor M/q\rfloor}
         \sum_{K(a)+j^2=M+tq}w(a)v(j) .
\]
This follows by partitioning the returns \(q\mid F\) since
\(1-M\le F\le M\). Every shell on the right keeps both rectangle
bounds. For unit weights the central shell counts all positive
points including \((1,S)\). Restricting the valuation of \(j\)
gives the [initial layer counts](proth_diffusion_fareydepth.md).
The same construction works with the original triangular walk
weights restricted to this rectangle.

## Each inert prime excludes a residue progression

For an odd prime \(p\ne29\) with \((-58/p)=-1\), any integral
\(x^2+58y^2\equiv0\bmod p\) forces both \(x,y\) divisible by \(p\).
In particular \(p\nmid n=1+58S^2\). Impose
\[
                   232q\equiv c_p n\bmod p^2 .
\]
Then every \(t\) with \(p\parallel1+c_p t\) has
\(p\parallel n+232qt\), which precludes the entire shell,
including any clipped part.

Put \(B=2^{22}\). First take \(c_p=1\) for all 40,913 inert
primes below \(2^{20}\). Among \(0<|t|\le B\), this excludes
6,747,411 offsets, leaving 1,641,197. The replay checks the
counts in two ways. It first marks multiples of \(p\) in
\(|1+t|\) while preserving multiples of \(p^2\). It then marks
the signed progressions modulo \(p^2\) directly and compares
all individual bits.

There are 1,831,696 inert primes in \((2^{22},2^{26})\).
The replay uses Eratosthenes and the 232-periodic criterion
\((-58/p)=(-8/p)(p/29)\), checked separately by Euler's criterion
on every odd prime below \(2^{20}\).
Assign a different fresh prime to each remaining offset, taking
both lists in increasing order. Here \(p>|t|\), so one may take
\(c_p=(p-1)t^{-1}\bmod p^2\). This gives \(1+c_p t\equiv p\bmod p^2\).
The combined period over the used primes is bounded by
\[
    P=\prod p^2 <
     2^{2(20\cdot40913+26\cdot1641197)}=2^{86\,978\,764}.
\]

## Two coefficients shared across the pool

Set \(V=2^{87\,000\,048}\), \(D=2^{2u-2}/V=2^{245\,192\,756}\).
Then \(M=DV s^2\) and \(V>3P B(B+1)\).
By CRT choose
\[
   A\equiv c_p(232 D)^{-1}\bmod p^2,\qquad
   C\equiv c_p V\bmod p^2
\]
for each assigned prime. Use the representative \(0<A\le P\).
For \(C\) take the first representative strictly above \(V/(B+1)\)
and add \(P\) if needed to make \(A+C\) odd. Since \(P\) is odd,
\[
          \frac{V}{B+1}<C,\qquad
          C+P\le\frac{V}{B+1}+3P<\frac{V}{B}.
\]
Consequently \(q(s)=D(A+Cs^2)\) has the required size and
\(232q(s)\equiv c_p(1+232M)\bmod p^2\). Because \(s\) is odd,
its exact dyadic factor is \(D\). Every possible noncentral
shell is excluded. The replay verifies sufficient counts and
inequalities for this symbolic CRT construction. Constructing
the full coefficients would additionally require the two large
CRT calculations.

The odd factor \(A+C s^2\) exceeds \(2V\) since
\(3073^2>2(B+1)\). Thus \(q(s)>2^{2u-1}\). Even a method that
gets the dyadic part for free would face an odd factor above
\(2^{87\,000\,049}\) if it visits every odd residue. These are
size bounds for explicit residue loops. Evaluating just the
needed sum implicitly remains open.

## A power of two at a prize-size label

At \(i=15\,325\) the multiplier is \(s=95\,023\). The replay
checks that \(n\) passes trial division through \(2^{17}\).
For \(q=2^{2u-2+30}\) we have \(\lfloor M/q\rfloor=8\).
The entries are primes of exact valuation one in the indicated
norm. All are inert and verified by modular powering.

| \(t\) | \(n+232qt\) | \(n-232qt\) |
|---:|---:|---:|
| 1 | 3 | 11 |
| 2 | 13 | 163 |
| 3 | 467 | 5 |
| 4 | 3 | 17 |
| 5 | 827 | 3 |
| 6 | 173 | 7 |
| 7 | 5 | 19 |
| 8 | 7 | 3 |

Thus one such modular sum would give the exact count at this
label. The central count itself is unresolved.

## Local tests at periods of coordinate size

Let \(L\) be the lcm of odd moduli through \(2^{26}\).
Then \(L\le2^{2^{27}}\). Indeed every prime power in \((m,2m]\)
supplies a factor of its prime in \(\binom{2m}{m}\), with at
most one such power per prime. Multiply the bounds
\(\binom{2m}{m}\le2^{2m}\) over \(m=1,2,\ldots,2^{25}\) running
through powers of two, as in the [local square calculation](proth_diffusion_fareybudget.md).

For any \(q\le2^u\) take
\[
       t=-8L r,\qquad 1\le r\le\left\lfloor\frac{M}{16Lq}\right\rfloor .
\]
Then \(M_t=M+tq\ge M/2\) and \(M_t\equiv M\bmod8L\).
Choose \(h\) divisible by \(L\), \(h\equiv5\bmod8\),
\(1\le h\le8L\), and \(a=2h\). This one choice works at all
the listed heights. Indeed
\[
  K(a)=h(58h+1)\equiv7\bmod8,\qquad
  K(a)\equiv0\bmod L,\qquad K(a)\le15(16L)^2<M/2 .
\]
Thus \(M_t-K(a)\) is positive, a square modulo \(L\) and
one modulo eight, so it admits odd square roots at every
dyadic precision. The number of such lower shells is at least
\[
           2^{u+17-2^{27}}=2^{31\,878\,692},
\]
using \(M>2^{2u+21}\). This obstructs a proof of vanishing from
the stated local square tests alone. Integer squarehood and
cancellation between different shells remain separate questions.

## Checks

Twenty small unconstrained return histograms matched direct
integer norm tests on every clipped shell, with 78 noncentral
points across the controls. Twelve more rectangles using actual
small CRT coefficients gave 29 central points and zero noncentral
points. A further 21 small lower shells passed the odd tests and
independent square lifting through 64 bits.

The low-priority one-thread M4 replay used 1.9052 internal CPU
seconds, 2.62 elapsed seconds, 1.90 user seconds, 0.07 system
seconds and 100,466,688 peak resident bytes. The preceding
replay took 1.4290 internal CPU seconds. Sieve pilots and
the search for the power-of-two example were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareyshell.py
~~~
