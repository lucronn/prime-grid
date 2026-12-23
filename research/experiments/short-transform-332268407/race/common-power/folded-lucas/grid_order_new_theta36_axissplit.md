# Can we evaluate the locator by separating high and low digits?

For the [50-bit calculation](grid_order_new_theta36_axisfive.md), split
both inputs Z and V−1 after their low **110,621,920 bits**. At least
one answer bit requires more than \(2^{999987}\) terms in an exact
binary sum of products of a high-part function and a low-part function,
for over half of the setup and matrix draws under the linked success
estimate. The result accounts for the complete address selection,
repetitions and XOR cancellations. It covers exact linear representations
across this split. It leaves nonlinear methods, other splits and
approximate answers open.

The [replay](grid_order_new_theta36_axissplit.py) checks the size
inequalities and constructs an explicit 16 by 16 identity matrix.
An [earlier result](grid_order_new_theta36_fast.md#exact-rank-after-pooling)
used adjacent shifts of contiguous masks. Here the two input variables
can vary together, and the proof uses no regularity of the mask.

## A zero shared by every position

Fix q from either certified schedule and an address matrix M.
Write \(T=37\#,\ R=\lfloor D/2^{106}\rfloor\) and
\[
 0\le Z<D,\quad 1\le V\le R,\qquad
 A=1+q(D+Z),\quad B=qV,\quad n_i=A+iB.
\]
Call the inputs valid if \(\gcd(A,V,T)=1\). Take any binary coordinate
f of the weighted answer on the valid inputs. For counting its density
\(\delta\) in the whole rectangle, count only valid ones with \(f=1\).
The rank bound allows arbitrary values on invalid inputs.

Use \(t=1,000,000\) disjoint pairs of primes strictly between 37 and
80,000,000. Each pair includes a prime congruent to 3 and one congruent
to 5 modulo 8. Sieving the two classes gives 1,167,551 and 1,167,570
available primes. For a pair require, for **each** of its two primes p,
\[
                    A\equiv p,\qquad V\equiv0\pmod{p^2}.
\]
Every label then has exactly one factor p. At the first prime, −1 is a
quadratic nonresidue. If \(x^2+4y^2\) vanishes modulo p, both variables
vanish modulo p and the norm vanishes modulo its square. At the second
prime, both 2 and −2 are nonresidues, giving the same obstruction for
\(x^2\pm2y^2\). Therefore none of the three norm equations has a
solution at any label. Every version of the mark using the common or
moving cutoff vanishes. Every label is also composite.

## Counting rows and columns

Let \(P=\prod_p p^2<2^{108000000}\) over all the pair primes,
\(K=TP\), and \(L=2^{110621920}\). Decompose
\[
     (Z,V-1)=L(h_z,h_v)+(c_z,c_v),\qquad 0\le c_z,c_v<L .
\]
Rows are the high pairs h and columns the low pairs c. For each range
of length D or R keep the largest multiple of P complete high rows
and the largest multiple of K low values starting at zero. The retained
valid-one density \(\delta'\) satisfies
\[
 \delta'\ge\delta-2PL/R-2K/L>\delta-2^{-2621875}.
\]
Indeed \(R\ge2^{221243840}\). The discarded strips cost at most the
indicated fractions of the whole rectangle.

Choose one uniform base vector z modulo K in two coordinates. For
each pair j choose a vector increment \(d_j\) modulo K independently,
uniform at its two prime squares and zero modulo T and all other prime
squares. For every binary word a of length t construct a column
\[
              c_a\equiv z+\sum_j a_j d_j\pmod K.
\]
Lift it uniformly to the retained low ranges. For each fixed a, its
column is uniform there independently of all increments because z is
uniform. The columns agree modulo T, so validity is constant across
them within any row.

Fix a and a row h with a valid one at \(c_a\). To force the zero
conditions for pair j when bit j flips, require at both its prime
squares
\[
 A+q(1-2a_j)d_{j,z}\equiv p,\qquad
 V+(1-2a_j)d_{j,v}\equiv0\pmod{p^2}.
\]
Here A and V use the original column. The prime divisors of q exceed
the pair primes. These equations prescribe exactly one pair of
increment residues per prime, so the probability of meeting all of
them is \(1/P^2\). Any other column differs at some j and the other
increments do not affect its two prime squares. Thus the entire
off-diagonal part of that row is zero.

If there are H retained high pairs, the expected number of qualifying
rows for a is \(H\delta'/P^2\). For any realization the equations
prescribe one residue of each high coordinate modulo P because q and
L are invertible there. At most \(H/P^2\) rows qualify. The probability
of at least one is therefore at least \(\delta'\). Some realization
has at least \(2^t\delta'\) successful words. Choose one qualifying
row per successful word. These rows and columns must be distinct
since each row has a single one. They give an identity minor of that
size. Its argument never requires evaluating the full matrix.

## Applying the success estimate

Draw q and M before sampling V and Z. For each such draw let s be
the probability of a nonzero answer over V and the first accepted Z,
setting s to zero on a setup or redraw failure. The decoder requires
a nonzero answer to make a proposal. If mean success is at least
0.529, the fraction of draws with \(s\ge0.05\) is at least
\((0.529-0.05)/(1-0.05)>1/2\). This implication uses the
[conditional estimate](grid_order_new_theta36_axisfive.md#extra-marks-and-final-bound)
and does not assume a runtime for obtaining the answer.

At each V, a single uniform Z passes the validity check with probability
at least \(1/7\) by the complete periods modulo T and
\(T/\varphi(T)<6.725\). Given acceptance, this is the distribution of
the first successful redraw. For the selected q and M, the unconditional
valid nonzero density is therefore at least \(0.05/7\). Some coordinate
has density at least \(1/7000\), leaving more than \(2^{-13}\) after
trimming. This gives the stated bound because each binary product
\(u(h)v(c)\) has rank at most one. A different output coordinate can
attain the bound for different draws.

## Reduced check

For four pairs, q = 67 and T = 30, the script builds 16 columns using
the prescribed increment supports. It solves the row congruences and
keeps rows with exactly one prime at the first of seven tagged slots
and known zero marks elsewhere. All labels are 1 modulo 8, where the
common and moving cutoffs agree. The test certifies each one by FLINT
and each zero by a prime occurring once with nonsquare cofactor, using
the [nonsquare identity](grid_order_new_theta36_axisparity.md#one-selector-for-each-odd-integer).
All 1,792 slot bits were decided. The first output coordinate gave
the row masks \(1,2,4,\ldots,32768\). This fixture tests the construction
with reduced ranges and independent label checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axissplit.py
~~~
