# How small can a rotated Mersenne residue become?

At both stored base-3 checkpoints for \(M=2^{332268407}-1\), a numerator
needs at least **332,002,120 bits** even after choosing any rotation,
either sign and any denominator up to \(2^{4096}\). That is 99.9198%
of the original width. The proof checks 1,268 short windows of each
actual state. It needs no assumption about primality.

A second result permits arbitrarily large denominators. For the same
exponent, any 28 consecutive base-3 squaring states before a pure shift
require at least 166,134,204 bits in total in this representation.
The corresponding bound for a block of 29 Lucas traces is 83,067,101
bits. Neither argument requires the algorithm to use the same
representation twice.

[Checkpoint verifier](principal_rotation_checkpoint.py) ·
[Orbits and controls](principal_rotated_trace.py) ·
[Direct jump experiment](principal_trace_jump.md) ·
[Early sign probes](principal_trace_signs.md)

## Evidence at 100 million digits

Write \(p=332268407\) and let X be either saved residue. Both SHA-256
checks agreed with the local checkpoint records and every trial in
the [separate CUDA replay](../../cuda-tune/report.json).

| Squarings | SHA-256 of the big-endian residue | Uncertified windows |
|---:|---|---:|
| 17,527 | 0fd652de03253e1fa07204202fa25d5944707c24e7ce6bbc28699798c1907926 | 0 |
| 19,575 | 38fa47b8415de2530fb428877f33c90014cccb3c0dd787a0734024ab28d71dd0 | 0 |

Set \(w=4096,\ S=262144,\ g=48,\ K=S+w+g,\ B=2^w\).
Suppose \(vX\equiv2^a u\bmod M\) for \(1\le v\le B\) and
\(|u|<2^{p-K}\). Rotation by \(-a\bmod p\) puts the signed remainder
at u. Advance at most \(S-1\) more bits to the next sampled rotation
\(s\in\{0,S,2S,\ldots\}\) below p, wrapping around the p-bit circle
if necessary. Then for \(x=\{2^s X/M\}\) and some integer n,
\[
 |vx-n|\le 2^{S-1}|u|/M<2^{-w-g}.
\]
The fractional binary digits of \(X/M\) repeat the p-bit word of X.
Read the next \(L=2w+64\) bits as \(A=\lfloor 2^L x\rfloor\).
Consequently
\[
 |v A-2^L n| < B+2^{L-w-g}=E.
\]
For each window the program finds a fraction a/b by the Euclidean
algorithm, then checks independently that
\[
 \gcd(a,b)=1,\qquad |b|>B,\qquad
 B\,|bA-2^L a|+|b| E < 2^L.
\]
These inequalities force \(|av-bn|<1\), impossible since \(b\mid v\)
would be required. Thus \(|u|\ge2^{p-K}\) at every rotation. The proof
covers signed fractions even if v shares a factor with M.

For an independent small control, the program checked every circular
substring against exact division at p = 127 and enumerated all rotations
and 16 denominators per input. All 40 random controls certified. The
test left a window open for every one of 60 planted short forms. The
full-size replay including controls took 1.71 CPU seconds on one
low-priority thread and peaked at about 67 MB.

## Unlimited fractions along an orbit

For any \(M=2^p-1\) represent each nonzero state as
\(2^{a_i}u_i/v_i\bmod M\), with \(u_i\) signed odd and \(v_i\) positive
odd, coprime to both \(u_i\) and M. Absorb powers of two into \(a_i\).
Charge \(h_i=n_i+m_i\) bits where \(n_i,m_i\) are the bit lengths of
\(|u_i|,v_i\). Signs, rotations, and selection of the representation
cost nothing in this model.

The following lifting rule will be used twice. Suppose a sum of two
or three signed terms \(2^j b\) vanishes modulo M. Mark the cyclic
interval starting at each j with length the bit length of \(|b|\).
If the lengths sum to less than p, rotate an uncovered bit to position
\(p-1\). No term now wraps, and each magnitude is below \(2^{p-1}\).
With both signs present, the sum has magnitude less than M.
It therefore vanishes as an integer. If all signs agree, the three-term
Lucas application below always has a positive first term and a negative
last term. In the two-term case even two terms of one sign cannot reach M.

### Base-3 repeated squaring

For a jump of L steps, set \(D=2^L\). If \(D h_i+h_{i+L}<p\), lift
the congruence
\[
 2^{D a_i}u_i^D v_{i+L} - 2^{a_{i+L}}u_{i+L}v_i^D=0\bmod M .
\]
The coefficients are odd, so the rotated exponents coincide. Reduction
of fractions then forces \(u_{i+L}=u_i^D,\ v_{i+L}=v_i^D\) and
\(a_{i+L}=D a_i\bmod p\).

Consider 28 successive states with total charge below \(p/2\).
Every adjacent step lifts. If either first magnitude exceeds 1, the last
one is at least \(3^{2^{27}}\), already above \(2^{p/2}\) at both target
exponents since \(3^2>2^3\) and \(3\cdot2^{27}>p\). The only alternative
is a signed pure power of two, which stays a power of two under squaring.
The actual checkpoint excludes this possibility on its entire preceding
squaring path. On a prime M with odd \(p\ge5\), Euler's criterion gives
\(3^{2^{p-1}}\equiv-3\), excluding collapse up to that index as well.

### Lucas–Lehmer traces

Let \(t_0=4,\ t_{i+1}=t_i^2-2\bmod M\). Restrict to states before the
final zero test. Any appearance of \(0,\pm1,\pm2\) here implies failure
of that test by direct iteration. Consider a block of 29 other traces,
numbered locally from 0 to 28, with \(H=\sum h_i\) and \(4H+3<p\).
Abbreviate the adjacent triples by \((a,u,v),(b,w,z)\). Lift
\[
  2^{2a}u^2z - 2^b v^2 w - 2v^2z=0\bmod M.
\]
The lengths sum to at most
\(2n_i+4m_i+n_{i+1}+2m_{i+1}\le4H\).
Divide by the rotated power in the last term and by \(v^2z\). This gives
\[
  2^{d_i}(u/v)^2-2^{e_i}w/z=1,\quad
  d_i\equiv2a-1,\quad e_i\equiv b-1\bmod p.
\]
At any odd prime, if either term has negative valuation then the other
has exactly the same valuation. Thus \(z=v^2\). A first denominator
larger than one now contradicts the total width by the last position.
All denominators in the triples are therefore 1.

In \(2^d u^2-2^e w=1\), the minimum among \(d,e,0\) occurs at least
twice by oddness. If \(d=e<0\) use \(2^{-d}=u^2-w\). If one exponent
is positive the other is zero. It follows in every case that
\(|d|,|e|\le 2n_i+n_{i+1}\). Also \(e\le n_i+1\), since for \(e>0\)
the valuation of \(u^2-1\) is at most \(n_i+1\) by factoring the two
consecutive even neighbors of u. Consequently
\(|d_{i+1}-2e_i-1|\le 4H+1<p\). This expression vanishes modulo p,
so it is zero in the integers.

The rational numbers \(T_i=2^{e_{i-1}+1}u_i\), \(1\le i\le28\),
now satisfy \(T_{i+1}=T_i^2-2\) exactly. An integral first value must
have magnitude at least 3. Induction gives
\(|T_{28}|\ge2^{2^{27}}+1\), whereas the upper bound on e gives
\(|T_{28}|<2^{H+2}\). For a nonintegral first value the denominator
at index i is at least \(2^{2^{i-1}}\), since the dyadic denominator
squares exactly. At least one member of any adjacent pair has absolute
value at least 1. The disjoint pairs (27,28), (25,26), (23,24) thus
require more than \(2^{26}+2^{24}+2^{22}=88,080,384\) numerator bits.
Either case contradicts \(4H+3<p\) for both target exponents.

## Two independently rotated quadratic coordinates

For prime M, write
\[
 (2+\sqrt3)^{2^j}=A+B\sqrt3\bmod M,\quad
 A=2^a x,\quad B=2^b y\bmod M.
\]
For \(27\le j\le p-3\), let \(h_x,h_y\) be the signed magnitude widths.
Then \(2h_x+2h_y+3\ge p\). Indeed, otherwise lift the three terms of
\(A^2-3B^2-1=0\) by the same rotation. After division by the rotated
unit coefficient this gives \(2^s x^2-3\cdot2^t y^2=1\) with integer
s,t. Reduction modulo 3 forces s even. Put \(X=2^{s/2}x\),
\(Y=2^{\lfloor t/2\rfloor}y\). Then \(X^2-DY^2=1\) with \(D=3\) or 6.
Any dyadic denominator would give a contradiction modulo four after
clearing it, so X,Y are integers.

The positive Pell generators are \(2+\sqrt3\) and \(5+2\sqrt6\)
respectively, obtained by the least positive solution with \(X>1\).
Embed \(\sqrt2=2^{(p+1)/2}\bmod M\) in the second case. The original
element is the reduction of a signed power of the corresponding generator,
since \(s\equiv2a,t\equiv2b\bmod p\). Both generators have order \(2^p\).
For the first use \(2(2+\sqrt3)=(1+\sqrt3)^2\) and the nonsquareness of
3. For the second use \(5+2\sqrt6=(\sqrt2+\sqrt3)^2\), where the
square root has norm −1. Thus the absolute exponent r is a nonzero
multiple of \(2^j\), even allowing a sign. The lifted bound
\(X^2<2^{p-1}\) gives
\((2+\sqrt3)^r<2|X|<2^{(p+1)/2}\).
This fails for \(r\ge2^{27}\) because \((2+\sqrt3)^4>2^7\).

## Checks and scale

For each rotation, the replay enumerates continued-fraction convergents
of the rotated residue divided by M. Any strictly better representation
than \(p-1\) total bits satisfies \(|u|v<M/2\), so its reduced fraction
approximating that quotient must be a convergent. A signed rotation
with denominator 1 already reaches \(p-1\) total bits for odd p by
discarding a cyclic pair of equal bits. Exhaustive denominator searches
agreed on all 2,712 nonzero residues at p = 5, 7, 9, 11.

The checks covered 1,540 lifted edges of 518 rational orbits, 1,117
optimized Lucas traces, 4,973 quadratic pairs, 155 short power jumps
and 1,491 power blocks. At p = 127 the mean charged width fell from
114.74 bits for signed shifted integers including a denominator bit
to 109.87 for shifted fractions. At p = 2,203 the minimum combined
quadratic width tested was 2,195 bits.

| p | Bits per 28 power states | Bits per 29 Lucas states | Power traffic / budget | Lucas traffic / budget |
|---:|---:|---:|---:|---:|
| 332,268,407 | 166,134,204 | 83,067,101 | 75.55 | 36.47 |
| 337,223,773 | 168,611,887 | 84,305,943 | 77.82 | 37.57 |

Traffic assumes one external read and write of each explicit numerator
and denominator, 320 GB/s and the current budget of 20.386 seconds
per input. Only complete blocks among \(p-2\) states are charged.
The calculation allows free arithmetic and free rotation metadata.
It applies to materializing the trajectory in these formats. Skipping
states or operating on another statistic requires separate analysis.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with gmpy2==2.3.2 --python 3.12 python -B principal_rotation_checkpoint.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_rotated_trace.py
~~~
