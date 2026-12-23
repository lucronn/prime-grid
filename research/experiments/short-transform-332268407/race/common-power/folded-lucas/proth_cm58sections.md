# How much state does the weighted coefficient need?

For the [weighted sum](proth_cm58theta.md) consider its exact
residue \(R_k\), the bit \([R_k\ne0]\), or \([R_k=0]\).
All three have the following linear width lower bounds.
They apply to fixed transitions that process the digits from
either end, including position-dependent transitions, with
linear readout. For the residue use \(\mathbf Z/5^k\), and
for either bit one can use any field.

| Input to the recurrence | Lower bound on width |
|---|---:|
| Index \(i\) or multiplier \(s=3073+6i\), radix 2 or 5, \(1\le k\le6\) | \(2^{16\,384}\) |
| General coefficient index of the product, radix 2 or 5, \(1\le k\le6\) | \(2^{51\,184}\) |
| Iterating the same transition at each increment of \(u\), \(k=3\) | 7,000 |

The first row uses only Proth numbers with **100,000,008 decimal
digits** surviving trial division through \(2^{24}\). It allows
the multiplier to range far beyond the project's 26-bit index
pool and uses a different exponent. The second uses those square
inputs on the diagonal, with unrestricted indices off it. The
last uses 7,000 consecutive exponents. [Certificate and controls](proth_cm58sections.py)

The examples deliberately include prime fourth powers. They
concern exact computation of the stated coefficient and its
zero test. Every label in the first grid actually fails the
CM condition because of imposed factors. A method allowed to
discard multiplicity exceptions, compute the CM decision
directly or work only on the existing pool has a different
specification.

## Arithmetic used in the construction

Fix
\[
 U=83\,048\,210,\quad
 2^{U-5}\le s<(33/32)2^{U-5},\quad
 C_u=58\cdot4^u,\qquad n=1+C_u s^2.
\]
Require \(s=1\bmod6\). Every \(u\ge U\) has \(29s^2<2^{2u+1}\),
so these are Proth numbers. At \(u=U\) the decimal logarithm
lies between 100,000,007.93793 and 100,000,007.96467.
The base-two and base-five digit lengths of \(i\) and \(s\)
are constant on the interval.

Use the [oriented divisor classes](proth_cm58depth.md)
\(C_2\times C_{2^k}\). Force \(k+1\) primes to exact exponent
one. Choose principal primes \(p=x^2+58y^2\) with
\(v_2(y)=0,\ldots,k-1\), and one nonprincipal prime
\(p=29x^2+2y^2\). Either orientation gives the required
phase valuations. The binary subset sums of the principal
phases run through the cyclic group once, since the least
differing valuation distinguishes any two choices. The last
prime supplies the other genus. Every choice of exponents of
all remaining primes translates this uniform distribution.

At level \(k\) each class thus occurs \(\tau(n)/2^{k+1}\)
times among divisors. Summing the weight over classes gives
\[
 W_k=3\cdot2^{k-1}+
      \sum_{j=1}^{k-1}2^{k-1-j}5^j,\qquad
 R_k=\frac{W_k\tau(n)}{2^{k+2}}\pmod{5^k}.
\]
The extra two divides out complementary pairs. This uses the
coordinate identity valid for all multiplicities. The six
values of \(W_k\) are 3, 11, 47, 219, 1063 and 5251, all
units modulo five. A fourth-power-free label has unit residue.
At least \(k\) distinct further primes to **exact** exponent
four force zero. The same seven original primes work for all
six tests. The six principal ones used in order, followed by
the nonprincipal one, are

~~~text
16818259 16785641 16786337 16805513 16783873 16844801 16882903
~~~

## Leaving enough choices for the diagonal

Every construction below imposes a progression on \(s\), with
modulus below \(2^{16\,500\,000}\), including any radix power
and the factor six. Sometimes a row adds many different low
digits to one common high part. Reserve an end block so every
column stays in the interval. In all cases there are more than
\(L_0=2^{66\,548\,194}\) choices. Write \(L\) for the actual
number of consecutive progression steps.

Let \(B=2^{24}\). Only split primes, those with \((-58/p)=1\),
can divide these labels. Forcing \(s=0\bmod p\) avoids such
a prime. The base-two logarithm of the product of all split
primes through \(B\) is below 12,340,575 by counting each
prime in \((2^{b-1},2^b]\) with cost \(b\). There are 539,008
of them. Through \(2^{16}\) there are 3,300. In the first
construction the intermediate primes are dealt with by a
union bound, with
\[
       \sum_{2^{16}<p\le B,\ p\ {\rm split}}2/p
         <0.584 .
\]
Use the lower endpoints of the same octaves. For the other
two constructions impose all small split primes directly.

Avoid all unwanted \(p^4\mid n\) for \(p>B\) on the diagonal.
At an unassigned prime through \(K=2^{66\,450\,000}\) there
are at most two such residues modulo \(p^4\), by simple
lifting. Across at most 7,000 labels they remove at most
\[
        7000\left(\frac{2L}{3B^3}+2K\right).
\]
For \(p>K\), write \(n=d p^4\). We have
\(d<2^{4(U+7000)}/K^4<K\). At fixed \(d,u\),
\(d(p^2)^2=1\bmod 2^{2u+1}\). Any two odd solutions for \(p^2\)
agree up to sign modulo \(2^{2u}\), since one of their sum
and difference has valuation exactly one when distinct.
As \(p^2\le\sqrt n<2^{2u-1}\), at most one is possible, hence
at most one \(s\). This costs at most \(7000K\). Even after
the intermediate-prime loss \(0.584L+2B\), choices remain.
The imposed congruences below separately control valuations at
the assigned primes.

## Linear transitions on the index or multiplier

Use 16,416 distinct elements \(a\) of \(\mathbf F_{2^{15}}\)
as coordinate names. On binary words \(z\) impose
\[
              \sum z_a=\sum z_a a=\sum z_a a^3=0 .
\]
At most 31 binary constraints leave dimension at least 16,385.
Distances are at least six. The first two equations eliminate
odd weights and weight two. At weight four, writing
\(d=a+b+c\) would make the sum of cubes
\((a+b)(a+c)(b+c)\ne0\). Take \(2^{16\,384}+1\) different
words, using the same list to index rows and columns.

Give each coordinate a distinct split prime \(q\) between
\(B\) and \(2B\), excluding the seven fixed primes. There
are 492,755 split primes in the interval. Lift one root
\(r_q\) of \(1+C_U r_q^2=q^4\bmod q^5\). Let \(P\) be the
product of these \(q^5\), the squares of the seven fixed
primes and all split primes through \(B\). For column \(j\)
choose \(0\le\ell_j<P\) by CRT, zero at all factors except
the \(q^5\), where \(6\ell_j=z_{j,q}r_q\bmod q^5\).
Take \(M\) to be the least power of the chosen radix at least
\(6P+3073\). At row \(i\) use
\[
 I_{ij}=M y_i+\ell_j,\qquad
 s_{ij}=3073+6My_i+6\ell_j.
\]
Neither split has a carry, so both the index \(I_{ij}\) and
\(s_{ij}\) separate into row and column digits.

At the \(q^5\) impose \(3073+6My_i=-z_{i,q}r_q\bmod q^5\).
An equal bit makes the candidate one modulo \(q\), and a
different bit gives exact fourth valuation. For each fixed
prime \(p\) impose \(1+C_U(3073+6My_i)^2=p\bmod p^2\)
by lifting. For split primes through \(2^{16}\) set
\(3073+6My_i=0\bmod p\). All the CRT steps are invertible,
as 2, 3 and 5 are outside the split list. For larger trial
primes all columns coincide modulo \(p\). Excluding the two
forbidden positions costs the intermediate loss above.
Including both radix digits and high CRT conditions, an upper
bound for the bit cost is
\[
 12\,340\,575 + 2\cdot14\cdot25
 +2\cdot125\cdot16\,416+16\cdot3300+24
 =16\,498\,099 .
\]
The spare 24 covers rounding to the radix and scaling by six.

Select each high part to avoid fourth powers on the diagonal
as proved above. Every off-diagonal has at least six prescribed
fourth powers. Hence the matrix of residues has units on the
diagonal and zeros elsewhere. A width-\(d\) linear digit
calculation factors through the \(d\) intermediate coordinates
at this cut, even when digits are read in reverse. Reducing
modulo five gives the rank bound. The two indicator matrices
are the identity and the all-ones matrix minus the identity.
The latter loses at most one in rank. The same argument also
applies to a homogeneous linear recurrence in \(I\), since
powers of one transition separate under addition of the two parts.

## Direct sections of the product series

Here the algorithm must return coefficients at general indices
\(t\) of the [two series](proth_cm58theta.md). For
\(R_k\) on our family \(t=4^{U-1}s^2\). Take 51,200 distinct
odd inert primes below \(B\), excluding 3 and 5. There are
538,861 before these two exclusions. Index rows and columns by
\(2^{51\,184}+1\) different subsets of size 25,600.
The central binomial coefficient exceeds this by the certificate.

Write \(G=4^{U-1}\). In base two split \(t\) at \(G M\)
with \(M\) a power of two, and prescribe low part \(G\ell_j\).
In base five split at the power \(M\) of five and prescribe low
part \(\ell_j\). Denote the scale multiplying \(\ell_j\) by
\(E\), respectively \(G,1\). For each inert \(p\) choose
\[
 \ell_j=0\bmod p^2\quad(p\notin j),\qquad
 232E\ell_j=p-1\bmod p^2\quad(p\in j).
\]
Also set \(\ell_j=1\bmod8\) or \(1\bmod5\) respectively.
Take the least radix power \(M\) above the product of these
small CRT moduli. Each prescribed low part is attainable by
a square index, since \(s^2=\ell_j\bmod M\) in base two
or \(s^2=\ell_j/G\bmod M\) in base five has a unit solution.

For diagonal \(i\), fix one such \(s\bmod M\), require
\(s=1\bmod6\), \(s=0\) modulo all the selected inert primes
and all trial split primes, and force the seven prime factors
to exponent one as before. The bit cost is at most
\(12\,340\,575+14\cdot25+3\cdot24\cdot51\,200+24=16\,027\,349\).
Choose \(s_i\) with no fourth powers in the candidate.
The diagonal residue is a unit. Combine its high part with
column \(j\ne i\), and take any \(p\in j\setminus i\).
The new \(1+232t\) is \(p\bmod p^2\). It cannot be a norm
\(x^2+58y^2\), since an inert prime would divide both coordinates.
The product coefficient is zero. The same rank proof applies.
The off-diagonal indices here need not be squares.

## Iterating the exponent

For a fixed \(s\) consider the sequence at \(u=U,\ldots,U+6999\).
Every binary string of length 7,000 occurs as the nonzero pattern
of \(R_3\) for some such \(s\), still sieved through \(B\).
For each exponent choose four separate primes as in the first
construction, only through phase valuation two, and three
further primes to encode a zero. Choose them all distinct
in \((B,2B)\) with multiplicative order of four above 7,000.
The certificate finds these primes by form enumeration and
a prime divisor \(r>7000\) of \(p-1\) with \(4^{(p-1)/r}\ne1\bmod p\).

Set the four valuations to one, and for a requested zero set
the other three to four. For a requested nonzero simply
require \(s=0\) at those three primes. A prime forced to divide
one label cannot divide another by the order condition. The
total bit budget is at most
\(12\,340\,575+7000(8+15)25+24=16\,365\,599\).
Apply the fourth-power exclusions to all nonzero labels at once.

The unit patterns with a single nonzero give a diagonal matrix
across multipliers and exponents. A linear recurrence with
fixed readout and initialization depending on \(s\) must have
width at least 7,000. Even a nonlinear state passed forward
without additional access to \(s\) needs at least \(2^{7000}\)
possible starting states to output the patterns.

## Reduced checks

For \(i=0,\ldots,d^2-1\) arrange values of \(R_3\) in
\(d\) rows of length \(d\). Compute ranks modulo five for the
residue and its zero flag, and the Hankel matrix \(R_3(i+j)\)
of side \(d\).

| \(u\) | \(d\) | Residue | Zero flag | Hankel |
|---:|---:|---:|---:|---:|
| 9 | 32 | 32 | 32 | 32 |
| 12 | 64 | 64 | 64 | 63 |
| 16 | 64 | 64 | 64 | 64 |

The two \(u=12\) collision inputs reproduced residues one and
zero. On the first \(d\) exponents starting at six and the
first \(d\) multipliers of the form \(1+6i\), ranks for
\(d=6,12,18,24\) were \(5,11,18,23\). The original
auxiliary valuation check assumed \(u\ge7\). At \(u=6\)
it compared the known point to one level
beyond the second-coordinate test. It now checks that identity
only through \(u-1\). Direct enumeration and modular radicals
verified all 64 boundary cases.

The nice-19 single-thread M4 replay took 0.2186 internal CPU
seconds for the certificate, 1.1898 for controls, 1.53 elapsed
and 82,853,888 peak resident bytes. An independent sieve and
budget check took 0.31 user CPU seconds. Pilots were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58sections.py
~~~
