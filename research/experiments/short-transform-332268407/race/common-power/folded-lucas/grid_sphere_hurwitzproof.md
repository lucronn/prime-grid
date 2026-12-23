# One fixed residue and 49,706,071 prime candidates

The grid \(N=4\cdot3^D-t^2\) has a simple address for the [quaternion
trace](grid_sphere_hurwitz.md). Use \(t=\pm1\bmod3^S\). All candidates
then admit a common Lucas proof criterion. Fourteen small prime norms
supply a deterministic starting value at **every** position. The
construction and cover took 0.010815 CPU seconds at the actual exponent.

A five-group decoder needs at most **33 exact parity answers**.
Given those answers, a local-density and Poisson model estimates at
least **50.94%** chance of selecting a prime. The first query is at
depth **104,795,170**. The explicit calculation has reached depth eight.
The modeled chance depends on the missing answers and on unverified
distribution assumptions. [Replay](grid_sphere_hurwitzproof.py)

## Sparse addresses

Use the following constants.
\[
 k=104795184,\quad D=2k+1=209590369,\quad b=15,\quad
 S=k-b=104795169,\quad Q=3^S,\quad T=3^{2b+1}.
\]
FLINT confirmed that D is prime. With \(J=\lfloor\sqrt T\rfloor=24853035\)
and \(-J\le j\le J\), put
\[
 t_j=1+2Qj,\quad A_j=T-j^2,\qquad
 N_j=4\cdot3^D-t_j^2=4Q(A_j Q-j)-1 .
\]
These are precisely the positive complements for odd t in the indicated
class, taking one of each sign. Indeed \(T-J^2=47572722\), and
\(|2j+1/Q|<2\sqrt T\) holds exactly on this range by squaring and using
\(Q>4(J+1)+1\). Distinct j give distinct squares since \(t_j=1\bmod3\).
All N are 11 modulo 24. Bounding N between \((4(T-J^2)-1)Q^2\)
and \(4TQ^2\) and using directed rounding gives
\[
 100000013.32309613 <\log_{10}N<100000020.43649704 .
\]
There are **100,000,014 to 100,000,021 decimal digits** per entry.

## Excluding composites from a short certificate

Take \(f=2k/3+1=69863457,\ G=3^f,\ H=Q/G\).
For any label, even a single prime divisor congruent to either sign
of one modulo G forces primality. If it were proper, its cofactor
would have the opposite residue since \(N=-1\bmod G\). Write
\[
              N=(aG+1)(cG-1),\qquad a,c>0.
\]
Since \(N<4\cdot3^D=(4/9)G^3\), each multiplier is less than \(G/2\)
using that its opposite factor is at least \(G-1\) and \(G>27\).
Then \(c-a=-4jH\bmod G\), and \(4JH<G/2\). Thus equality holds over
the integers. Comparing quadratic terms forces \(ac=4A_j H^2\).
Consequently \((a+c)^2=16TH^2\), impossible since T is an odd
power of three.

Let \(V_m(z+z^{-1})=z^m+z^{-m}\). An independently supplied trace w
passes if
\[
                V_{3^{f-1}}(w)=1\text{ or }-1\bmod N.             \tag{1}
\]
For any prime divisor p, the roots of \(Z^2-wZ+1\) in the quadratic
extension are reciprocals. Raising a root to \(3^{f-1}\) gives a
trace with square one, so its square has trace \(-1\) and exact order
three since \(p>3\). The order of the original root is divisible
by G. Frobenius fixes or inverts the root and gives \(p=\pm1\bmod G\).
Thus (1) proves primality. The verifier iterates \(v\mapsto v(v^2-3)\)
for **139,726,912 modular products**. Preparing w requires additional work.

## A prescribed Lucas decision

Use the first prime \(\ell\) in this table where N is a nonzero noncube
modulo \(\ell\). The rule was adapted from the [split-prime
criterion](grid_record_ternary_witness.md) to the inert case \(N=-1\bmod3\).
The last two primes were chosen after inspecting the remaining indices.

| Norm | Still without a witness |
|---:|---:|
| 37 | 13,434,075 |
| 73 | 3,680,569 |
| 7 | 1,051,590 |
| 163 | 296,751 |
| 199 | 85,088 |
| 97 | 25,481 |
| 313 | 7,660 |
| 373 | 2,287 |
| 367 | 732 |
| 211 | 201 |
| 103 | 65 |
| 241 | 19 |
| 307 | 2 |
| 13 | 0 |

The program forms the residues directly from k, S and \(j\bmod\ell\).
It checks every cube table by exponentiation, covers the first three
norms by their common period including the partial block, then evaluates
the other tests at all remaining indices.

Let \(\omega^2+\omega+1=0\) and choose a primary Eisenstein prime
\(\pi=a+c\omega\) of norm \(\ell\) with \(a=2,c=0\bmod3\).
Use
\[
 \lambda=\pi/\bar\pi,\quad v=\lambda+\lambda^{-1}
         =((2a-c)^2-2\ell)/\ell,\qquad s=(\ell/N).
\]
The sign is the Jacobi symbol computed by quadratic reciprocity.
At a prime N, the ideal \((N)\) is inert and N is primary. Cubic
reciprocity and conjugation give
\[
 \lambda^{(N^2-1)/3}=(\lambda/N)_3=(N/\pi)_3^2\ne1\bmod N .
\]
Also \(\lambda^{N+1}=1\). Hence \(\lambda^{(N+1)/3}\) has order
three. Since \(\lambda=\pi^2/\ell\), its half-group power is
\(\lambda^{(N+1)/2}=s\). With \(z=V_{(N+1)/6}(v)\), doubling gives
\(z^2=1\), and tripling gives \(-2z=2s\). Therefore \(z=-s\).
Taking \(w=V_{(N+1)/(2G)}(v)\) produces the trace for (1) at a prime.

A single tripling chain starting at \(v^2-2\) gives checkpoints
\(U=V_{2Q/3}(v)\) and \(W=V_{2Q^2/3}(v)\). Put
\[
             X=V_{A_j}(W),\quad Y=V_{|j|}(U).
\]
The complete decision is
\[
             N\text{ prime}\quad\Longleftrightarrow\quad
             X^2+sXY+Y^2-3=0\bmod N.                              \tag{2}
\]
Indeed the expression factors into
\((V_{Q A_j-j}(U)+s)(V_{Q A_j+j}(U)+s)\). At a prime the first
factor vanishes. In the other direction, either vanishing factor at
p entails an order divisible by \(3^S\) as in (1), since both indices
on v are multiples of \(2\cdot3^{S-1}\). The exclusion applies again.
Setup of v aside, the two checkpoints, short binary ladders and final
quadratic test cost at most **419,180,827 modular products**.
The verifier count and full decision count refer to different tasks.
An independent repeat must be included in any discovery schedule.

On 7,564 reduced candidates both forms matched FLINT at every position,
including 643 primes. They cover all j at \(1\le b\le6\) with
\(k=3b+3,3b+6\), choosing auxiliary primes by the same noncube rule.

## Reading a mark

Mark the parity of positive solutions of \(x^2+2y^2=N_j\). Every
prime is marked, and a composite mark requires \(N_j=p u^2\) for prime
p and \(u>1\), by the [representation argument](grid_sphere_three.md#what-a-mark-means).
A progression \(j=j_0\bmod3^a\) within the index interval is exactly
the folded class \(t=\pm(1+2Qj_0)\bmod3^{S+a}\). This follows from
the unique sign and the invertibility of two modulo powers of three.

Start at \(-J\). Read the first two classes of offsets modulo three
and the three classes \(2,5,8\bmod9\) of the remaining offsets. These
five lengths are 16,568,691, 16,568,690, 5,522,897, 5,522,897 and
5,522,896. On the first odd reply, split the ordered list into three
regular subsequences. Ask the largest first and infer the last if
the preceding answers are even. The worst remaining query count is
\[
 C(1)=0,\quad C(2)=1,\qquad
 C(n)=\max\{1+C(\lceil n/3\rceil),\,2+C(\lfloor(n+1)/3\rfloor)\}.
\]
These costs are 30, 30, 28, 28 and 28, giving at most 33 answers
including the opening. If all five are even the decoder stops empty.
The replay checked all 2,048 bit assignments on an eleven-position
grid and 2,048 sparse assignments on the actual range.

## Conditional selection model

For primes greater than three the number of roots is \(1+\chi(p)\),
where \(\chi(p)=(3/p)\) is the primitive character of conductor twelve.
The factors at two and three are 2 and \(3/2\). Applying the
[local-density calculation](grid_sphere_three.md#conditional-supply-model)
to this character gives
\[
 \mathfrak S=\frac3{L(1,\chi)}
    \prod_{p>3}\left(1-\frac{\chi(p)}{(p-1)(p-\chi(p))}\right),
 \qquad L(1,\chi)=\log(2+\sqrt3)/\sqrt3.
\]
The last value follows from the finite log-sine sum at conductor twelve.
The product through 65,536 yields 4.1502728362. Using the extreme
logarithms and bounding the omitted absolute log tail by \(4/65534\)
gives the model mean \(0.8958675<\mu<0.8959770\). Use the same
frozen logarithm assumption for square multiples and allow an
expected charge of at most
\[
 \mu_{\rm high}\left(
 \prod_{p>3,\ \chi(p)=1}\left(1+\frac{2}{(p-2)(p+1)}\right)-1
 \right)<0.0381661.
\]
The product uses the same tail bound. Under independent Poisson
counts for the five groups of lengths \(m_i\), the modeled chance of
at least one odd prime count, less this charge, is
\[
      1-\prod_i\frac{1+\exp(-2\mu_{\rm low}m_i/49706071)}2
          -0.0381661 > 0.50941.
\]
The assumptions concern this fixed large family. The interval arithmetic
bounds rounding and product truncation only. At three or four times
the [reference proof cost](proth_diffusion_filter.md) per attempt,
including a second independent attempt and 1,000 seconds of setup
leaves 545,424 or 408,696 seconds per parity query for a one-year
schedule. Prize-size modular arithmetic on this family remains untimed.

The final one-thread M4 replay used 0.290237 CPU seconds including
controls, with a peak Python resident size of 73,646,080 bytes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_hurwitzproof.py
~~~
