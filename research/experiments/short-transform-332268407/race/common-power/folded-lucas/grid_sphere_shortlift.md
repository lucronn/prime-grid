# Locating two prime pixels from an 80-bit root count

Across **5,715,127** prime-pixel addresses, one modular count gives the
number of prime candidates and, for up to two hits, both addresses.
The randomized construction below has probability below \(2^{-71}\)
of counting any extra prime divisor. Each returned candidate can be
verified independently by the [base-three test](grid_sphere_bandrotate.md).
[Executable checks](grid_sphere_shortlift.py)

The [earlier pair count](grid_sphere_shortcount.md) carries a power of
two from the small-order factors. A polynomial with a simple root at
zero makes each such factor contribute exactly one. The full-size
readout works on synthetic inputs. Computing the root count from the
compressed grid remains open. One dense residue modulo the product
would require at least **237,315,512,204,609 bytes**.

The [shared Euler calculation](grid_sphere_liftpower.md) computes
the prime-only result directly on reduced grids. A [selection check](grid_sphere_liftcheck.md)
found 2,811 composite positions on the full-sized fixed example and
compared the highest-overlap positions against random controls.

## A single root count

Put \(T=2^{127}\). For any odd product P define
\[
 F(P)=\#\{x\bmod P^2:\ x(x^T+1)^2=0\bmod P^2\}.
\]
Equivalently, count pairs x,y modulo P satisfying
\[
            x(x^T+1)=y(x^T+1)=0\bmod P.
\]
For each \(p^e\parallel P\), either x is divisible by p or x is a unit.
In the first case the lifted equation forces \(x=0\bmod p^{2e}\).
In the second it requires \(x^T=-1\bmod p^e\). The unit group modulo
an odd prime power is cyclic, so this has T roots if \(p=1\bmod 2T\)
and none otherwise. Each such root has \(p^e\) lifts. In the pair
version, the zero branch forces both entries to zero and each unit
root allows \(p^e\) choices of y. The Chinese remainder theorem gives
\[
      F(P)=\prod_{\substack{p^e\parallel P\\ p=1\bmod 2T}}(1+Tp^e).
\]
For an empty-set query, the simpler equation \(x(x^T+1)=0\bmod P\)
has \((1+T)^j\) solutions, where j counts these distinct primes.
Since \(1+T=0\bmod3\), the count modulo three equals one exactly at
\(j=0\).

## The random affine grid

Take the [visualizer](<../../../../../../Explore Prime Grid.html>)
addresses a that are prime in \((Y,U]=(110000000,218000000]\).
Their number is \(n=5715127\). The full-width replay checks the two
endpoints at each end of the list against the viewer. Set
\[
 R=166096403,\quad L=2^{R-11},\quad
 W=\prod_{5\le p\le Y}p,\quad
 q=47524000000000063,
\]
where q is the first prime above \(U^2\). Use the rotated candidate
at \(b=2,j=-3\),
\[
      N(C)=23\cdot2^{2R}+6\cdot2^R+1+2^{R+10}C.
\]
Choose the three random variables below independently and uniformly.

* Choose \(\beta\) among units modulo \(3^{15}\).
* Choose v among the least positive representatives of units modulo Wq.
* Set \(K=2\cdot3^{16}Wq\) and choose an integer
  \(0\le h<H=\lfloor L/K\rfloor-2U-1\).

Let \(C_0\) be the unique odd representative in \([0,K)\) satisfying
\[
 N(C_0)=0\bmod W,\qquad
 1+TN(C_0)=0\bmod q,\qquad
 1+TN(C_0)=-4^\beta\bmod3^{16}.
\]
All three odd moduli are coprime and the coefficient of C is a power
of two. The shift by Kh preserves these congruences. Put
\[
 C_1=2\cdot3^{16}v,\quad A=N(C_0+Kh),\quad D=2^{R+10}C_1,\qquad
 N_a=A+Da,\quad P=\prod_a N_a .
\]
The bound on h and \(C_1<K\) ensure \(0<C_0+Kh+C_1a<L\).
The candidates are distinct, odd, equal to two modulo three, and
coprime to W since \(N_a=Da\bmod W\). They satisfy
\[
        10^{100000000}<2^{2R+4}<N_a<2^{2R+5}.
\]
Every prime label is one modulo \(2^{R+1}\). On the event that
no composite label has a prime divisor equal to one modulo \(2T\),
each prime label contributes once to the count and all other local
factors contribute one. Thus
\[
             F(P)=\prod_{a:\ N_a\ {\rm prime}}(1+TN_a).
\]

## Decoding

If m labels are prime, the two CRT components are
\[
        F(P)=(-4^\beta)^m\bmod3^{16},\qquad
        F(P)=(TD)^m\prod_{a:\ N_a\ {\rm prime}}a\bmod q.
\]
The multiplier TD is invertible modulo q. A product of two prime
addresses is smaller than q and determines both by unique
factorization. For more hits the second residue gives their product
modulo q. Restricting P to any subset permits another count with
the same parameters.

The modulus \(3^{16}q\) takes 81 bits. In fact the low 15 trits
already suffice, reducing the modulus \(3^{15}q\) to **80 bits**.
For either \(t=15\) or 16, squaring and lifting the exponent of
four modulo \(3^t\) gives \(2\beta m\bmod3^{t-1}\), since four has
order \(3^{t-1}\). Divide by \(2\beta\) and use the sign of F modulo
three to recover parity. These determine m because
\(2\cdot3^{14}=9565938>n\).

## Probability of an extra divisor

For one fixed a, the coefficient \(C=C_0+Kh+C_1a\) determines all
three draws. Its candidate modulo \(3^{16}\) determines \(\beta\).
The candidate modulo Wq determines v, since the intercept there is
fixed, a is a unit and \(2^{R+11}3^{16}\) is a unit. Then C determines h.
The measured W has 158,689,623 bits, so \(K<2^{158689706}\) and
\(H\ge L/(2K)\). Relative to uniform C on \([0,L)\), any event
therefore costs a factor of at most
\[
 \frac{L}{2\cdot3^{14}\varphi(Wq)H}
 \le 18\frac{W}{\varphi(W)}\frac{q}{q-1}
 <197.986 .
\]
Here \(W/\varphi(W)\le e^\gamma(\log Y+0.2/\log Y)/3\) by the
[explicit Mertens bound](https://arxiv.org/pdf/1002.0442#page=11).

If a composite has a prime divisor one modulo \(2T\), its cofactor
is also one modulo \(2T\). The smaller of the two is an integer
\(1<d\le2^{R+3}\) equal to one modulo \(2T\). For each such odd d
the unrestricted coefficient hits one residue class modulo d, with
probability at most \(1/d+1/L\). Summing over \(d=1+2Ti\) using
the harmonic sum, then over addresses, bounds the probability by
\[
     n\cdot197.986\,
       \frac{1+(R+3)\log 2+2^{14}}{2^{128}}
       <2^{-71}.
\]
This bound concerns the random choices and applies simultaneously to
all subsets of the grid. The fixed replay parameters exercise the
arithmetic. The chance of the grid containing a prime is a separate
question.

## Testing a shortcut to the count

Keep the three addresses 13, 17 and 19, take \(r=50,\ k=17,\ Y=11,\)
\(U=22,\ \beta=v=1\), and use four ternary digits in the construction.
The smaller readout modulus is \(27\cdot487=13149\). On changing h
from zero to one, the three candidates give identical residues
2,339, 773 and 13,139, and their product gives 12,554 in both cases.
Yet the root-count residue changes from 1 to 5,612. The first grid
is empty and the second has a prime at address 17. Complete
decompositions of the small controls exclude any extra contribution.
The individual remainders alone cannot supply this readout.

At a prime label p, the equation over \(p^2\) holds on only
\((1+Tp)/p^2\) of all inputs. A uniform probe succeeds with probability
below \(2^{-332192682}\). The [two-level ratio](grid_sphere_shortratio.md)
uses a shorter exponent on a different random grid. Both formulations
still need a way to compute a count over the candidate product.

## Replay

Direct enumeration agreed on all 236 small rings and depths. On 192
reduced grids the exceptional event occurred 50 times at depth three,
six times at depth seven and zero times at depth 17. Among the 136
remaining grids there were 108 with zero hits, 27 with one and one
with two. Both readout lengths agreed with independent primality
checks throughout those 136 grids.

With the full-size parameters \(\beta=v=1,h=0\), the replay constructs
A and D and checks both lengths on 24 synthetic readouts, including
counts around \(3^{14}\). The viewer confirms 110000017, 110000039,
217999979 and 217999987 as prime addresses.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_shortlift.py
~~~
