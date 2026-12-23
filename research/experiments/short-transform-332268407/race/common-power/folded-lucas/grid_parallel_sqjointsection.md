# Reading selected circle coefficients on a certifiable strip

The shared congruence removes roughly a factor of \(2^{216697}\) from
the x coordinates in a direct circle search. Even with this saving,
the scan would visit **more than \(2^{165881540}\) coordinates** on
the [certifiable strip](grid_parallel_sqjointpick.md). I implemented
the sparse read and checked 288 smaller target visits by independent
factorization. No full theta series is needed. [Replay](grid_parallel_sqjointsection.py)

I also tested two possible ways to compress the read. Matching residue
groups before adding exponents takes more than \(2^{110298773}\)
separated terms. A decoder using only cyclic folds, valid for arbitrary
binary weights on the physical square coordinates, needs more than
\(2^{54149379}\) total table length even after taking the common
progression. The first bound concerns termwise matching. The second
allows a single coefficient or a specified XOR. An algorithm exploiting
the fixed weights of the actual theta series or computing diagonal sums
directly remains open.

## The largest progression shared by all targets

Write
\[
 T=2\cdot3^{209592651},\quad D=2^b3^hF,\quad
 n_j=T-(A+Dj)^2,\quad 0\le j\le J=2^{27}-1.
\]
Here \(b,h\ge1,\ 2^b3^h\le 2^{1000000}\), and F is a product of
\(K=216697\) distinct 512-bit primes \(\ell=3\bmod4\). The construction
gives \(A\) coprime to \(6F,\ n_j=1\bmod F\), and \(3T/4<n_j<T\).

The gcd of all \(n_j-n_0\) is
\[
 Q=D\gcd(2A+D,2D)=2^\beta 3^h F,\qquad \beta=\max(3,b+1).
\]
The first two differences give this gcd, and it divides all differences
by the quadratic formula in j. There is no odd common multiplier
because A is a unit. For \(b=1\), \(4\mid 2A+D\), and for \(b>1\)
the valuation is one. In particular \(Q\le4D\). Use \(\alpha=n_0\bmod Q\)
between zero and \(Q-1\).

For \(x,y>0,\ x\) coprime to six and \(y=2v\) with v coprime to six,
group the coordinates by \(x^2\bmod Q\) and \(y^2\bmod Q\). Retain
the pair of groups \(r,s\) precisely when \(s=\alpha-r\bmod Q\).
Within such a pair the target \(x^2+y^2=n_j\) is equivalent to
\[
 P(x)+B(y)=\lfloor n_j/Q\rfloor,\quad
 P(x)=\left\lceil(x^2-\alpha)/Q\right\rceil,\quad
 B(y)=\lfloor y^2/Q\rfloor.
\]
The replay stores only one matching group of y quotients at a time,
then looks up the requested complements for every admissible x.
The quotient identifies y within its group. This gives all the
coordinates and supports count, parity and weighted reads.

## Number of groups and surviving coordinates

The number of matched group pairs and the fraction of eligible
x coordinates retained per complete Q-period are respectively
\[
 R=2^{\max(0,\beta-5)}3^{h-1}\prod_{\ell\mid F}\frac{\ell+5}{4},
 \qquad
 f=2^{3-\min(\beta,5)}
       \prod_{\ell\mid F}\frac{\ell+3}{2\ell}.
\]
* Modulo \(2^\beta\), odd squares run through all classes one modulo
  eight with equal multiplicity. The allowed \(y^2\) run through the
  classes four modulo \(2^{\min(\beta,5)}\), so the x restriction is
  \(x^2=\alpha-4\) modulo that same power.
* Modulo \(3^h\), both squares run through the classes one modulo
  three and \(\alpha=2\bmod3\). Every x is admissible.
* Modulo each \(\ell\mid F\), the equation \(x^2+y^2=1\) has
  \(\ell+1\) solutions by the norm map of the quadratic finite field.
  Four solutions lie on the axes. The other solutions come in groups
  of four independent signs, giving \(2+(\ell-3)/4\) square pairs.
  There are two x values with \(y=0\), and each remaining admissible
  x has two y values. Thus \((\ell+3)/2\) x values survive.

CRT combines the counts and provides direct generation of the
admissible residue classes. The small replay enumerates one period
instead. The product of \(1+3/\ell\) over F is at most
\(\exp(3K/2^{511})\). Each complete Q-period contains \(Qf/3\)
surviving x values. Scanning through \(\sqrt{\max n_j}\) includes
complete periods covering more than \(\sqrt T/2\), since
\(Q<2^{111948866}\) and \(T>2^{332196493}\). Thus the number visited
exceeds \(\sqrt T\,2^{-K}/24>2^{165881540}\). Also
\(R>2^{509K}=2^{110298773}\).

## Can residue groups be combined before the diagonal sum?

Retain the two quotient exponents separately in
\[
 H(U,V)=\sum_{r+s=\alpha\bmod Q}
   \left(\sum_{x^2=r\bmod Q} U^{P(x)}\right)
   \left(\sum_{y^2=s\bmod Q} V^{B(y)}\right).
\]
Use the physical coordinates through \(\sqrt{\max n_j}\).
The displayed representation takes R products of one-variable
polynomials. Its coefficient matrix contains an R-by-R permutation
minor, even over the binary field. Indeed take any interval of Q
consecutive coordinates above Q and within the inputs. Pick one x
and one matching y from each residue pair there. These quotient
indices identify their coordinates even among all other inputs,
since the adjacent square gaps exceed Q. Exactly the matched pairs
produce a one. Thus R is optimal for representing this bivariate
coefficient array. Substituting \(U=V\) sums along diagonals and
could enable other identities.

The minor can even be placed inside the interval of requested sums
for most starts. Let \(a=\min n_j,\ c=\max n_j,\ \Delta=c-a\).
For \(|A|\ge7\sqrt T/J\), the endpoints give
\(\Delta\ge DJ|2A+DJ|>13D\sqrt T\) since \(2DJ^2<\sqrt T\).
Conditional on F and the cell, the excluded fraction of starts is at
most \((14\sqrt T/(JD)+1)/(\sqrt T/(2D)-1)<29/J<2^{-22}\)
by the length of the uniform start interval. Take the Q consecutive
coordinates starting at \(\lceil\sqrt{a/2}\rceil+1\).
Every sum there, even allowing a shift of Q for rounding the two
quotients, lies between a and \(a+3Q\sqrt T<c\). Here
\(Q\ge100\) and \(Q/\sqrt T<1/1000\) suffice. The same minor
therefore forces R terms for entrywise correctness in this interval.

## A collision for cyclic folds at individually requested coefficients

Over the binary field allow arbitrary unary weights on the physical
x and y coordinates. Form their circle product at compressed exponents
\((x^2+y^2-5)/24\). A cyclic fold of length L sums the coefficients
in each residue modulo L. Consider any decoder of a specified XOR
of target coefficients using only such folds. Assume at least one
selected label has a representation. Otherwise the answer is
identically zero on this support.

Take the smallest represented label in the selection, and one of its
representations with larger coordinate z and smaller coordinate w.
In particular \(z>\sqrt{3T/8}\). Hold the w input at a singleton.
For the distinct fold lengths L form
\[
                 P_0(X)=\prod_L(1+X^L),\qquad d=\sum_L L.
\]
If \(12d<z\), put a one at \(z-12i\) whenever \([X^i]P_0=1\), with
the other coefficients zero. These are physical coordinates. The
change in the compressed exponent is \(-zi+6i^2\), periodic modulo
L as a function of i modulo L. Since \(P_0=0\bmod(1+X^L)\), every
fold cancels exactly. The selected XOR equals one by the constant
term and minimality of the label. The all-zero input on this axis
has identical folds and opposite answer. This works even if the
decoder is nonlinear.

After taking the progression section, replace 12 by Q and the
exponent by \((x^2+y^2-\alpha)/Q\). Both input residue groups
stay fixed, and the exponent change is \(-2zi+Qi^2\). The same
argument works even with separate tables for the matched groups.
Consequently the total length of relevant folds must reach
\[
  \frac{\sqrt{3T/8}}{12}>2^{166098242}
    \quad\text{before sectioning},\qquad
  \frac{\sqrt{3T/8}}{Q}>2^{54149379}
    \quad\text{after sectioning}.
\]
These are bounds on the periods of full fold tables. Algorithms
computing special statistics without materializing such tables
would need a separate cost analysis.

## Even if the input already covers only the requested interval

For this variant give the decoder cyclic folds of the raw compressed
polynomial clipped to \([a,c]\) in the original norm. Fix w as above
and let the other coordinate run through \(z\bmod12\) with
\(a\le u^2+w^2\le c\). There are at least
\(\Delta/(24\sqrt T)-1\) consecutive positions in this progression
by subtraction of square roots, since \(w^2<T/2<a\).

On this restricted family the measurements and the target XOR are
linear in the variable input. Even a nonlinear decoder implies a
linear combination giving the same answer, because the kernel of
the measurements must lie in the kernel of the XOR. Its weight at
each position is a sum of L-periodic sequences. The shift polynomial
\(\prod_L(1+X^L)\) annihilates this sequence. Both end coefficients
are one, so d consecutive zeros force the whole sequence to vanish.
At least one position is selected. At most \(J+1\) positions are
selected, leaving a zero run of length at least
\[
                     \frac{\Delta}{24\sqrt T(J+2)}-1 .
\]
This proves a lower bound on d even with the clipping granted free.

For every start, \(\Delta\ge D^2(J^2-1)/4\). Indeed the average
of the two endpoint squares minus the average of the two middle
squares of \(A+Dj\) is exactly that quantity. Using \(D>6\cdot2^{511K}\)
gives \(d>2^{55366112}\). On the preceding event of probability
above \(1-2^{-22}\), \(\Delta>13D\sqrt T\) gives
\(d>2^{110732141}\).

## Independent checks

The five small strips used the indicated progression congruences
with small factors. They test coefficient recovery, independently of
the size requirements of the order certificate. Each returned pair
was checked by squaring. Factoring each label independently gave the
same count by the Gaussian divisor formula. There were 299 circle
points and 47 odd counts over 288 visits, including repeated labels
between strips. The last column is the longest run of unselected
positions measured along the clipped coordinate test.

| e | b | h | F | Q | Targets | Rank | x visited | Points | Odd | Gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 21 | 1 | 1 | 7 | 168 | 64 | 3 | 33,956 | 62 | 10 | 44 |
| 21 | 2 | 2 | 7 | 504 | 64 | 9 | 33,956 | 66 | 14 | 310 |
| 21 | 5 | 1 | 7 | 1,344 | 64 | 6 | 8,489 | 75 | 9 | 1,185 |
| 21 | 1 | 1 | 77 | 1,848 | 64 | 12 | 21,607 | 55 | 11 | 724 |
| 23 | 6 | 2 | 7 | 8,064 | 32 | 36 | 25,467 | 41 | 3 | 3,344 |

All five permutation minors were checked directly. In all ten fold
tests, before and after taking the common section, the explicit
perturbation canceled at periods 2, 3, 5 and 7 simultaneously and
changed the requested XOR. The run took about 0.24 CPU seconds on
one low-priority thread. The large bounds used interval arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointsection.py
~~~

