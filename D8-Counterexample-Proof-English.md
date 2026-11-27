# A Saturated, Strictly Jammed, and Nonhyperuniform Packing of Equal Spheres in Eight Dimensions

## Abstract

For each $0<p<1$, we construct a family of packings of equal spheres in $\mathbb R^8$. Every realization is saturated and has no rattlers. It is strictly jammed under finite-support tests, under arbitrary periodic skeleton tests with unrestricted decorations, and under periodizable compatible finite-cell tests. The permanently retained $D_8$ skeleton possesses affine infinitesimal rigidity in the one-sided non-overlap sense in every periodic supercell of finite index. After independent uniform randomization of the phase, with the phase independent of all Bernoulli labels, the resulting point process is stationary and ergodic under the full translation group, and its number density is
\[
\rho=1-\frac{15p}{8^8}.
\]
At the same time, the number variance in large spherical windows grows at least linearly with the window volume, so the point process is not hyperuniform. We also give an exact formula for the continuous spectrum after removal of the Bragg peaks.

We consider only the hard-sphere tangency convention and the periodic and finite-cell boundary conditions specified here. Infinite-support tearing motions without boundary conditions are not included in the strict-jamming tests. We do not address two- or three-dimensional statements or statements concerning maximally random jammed (MRJ) packings.

## 1. Conventions and the Main Theorem

### 1.1 Packings, Saturation, and Motions

The sphere diameter is fixed as
\[
D=\sqrt2.
\]
A countable point set $P\subset\mathbb R^8$ defines a packing of equal spheres if and only if every distinct $x,y\in P$ satisfy $|x-y|\ge D$. Tangency is allowed.

A packing $P$ is called **saturated** if there is no $y\in\mathbb R^8$ such that
\[
|y-x|\ge D\qquad(x\in P).
\]
In other words, no additional sphere of the same diameter can be inserted while keeping all existing spheres fixed.

A motion always means a motion of the sphere centers that is continuous in the time parameter $t\in[0,1]$, with non-overlap required at every time. Global translations and global rotations are called trivial motions. A finite-support motion is one in which only finitely many sphere centers may move, while all other centers remain fixed. A **rattler** is a single sphere that can still undergo a nontrivial continuous motion while all other spheres are fixed.

### 1.2 Periodic Supercells, Decoration-Unconstrained Tests, and the Finite-Box Interface

Write
\[
L=D_8=\{z\in\mathbb Z^8:\ z_1+\cdots+z_8\ \text{is even}\}.
\]
For any sublattice $\Gamma\subset L$ of finite index, a $\Gamma$-periodic motion of the skeleton is written in pullback form as
\[
X(x,t)=B(t)x+W(x,t),\qquad x\in L, \tag{1.1}
\]
where $B(0)=I$, $W(x,0)=0$, and
\[
W(x+\gamma,t)=W(x,t)\qquad(x\in L,\ \gamma\in\Gamma). \tag{1.2}
\]
Condition (1.2) is equivalent to requiring the actual sphere centers to satisfy
\[
X(x+\gamma,t)=X(x,t)+B(t)\gamma.
\]
Thus the actual period lattice is $B(t)\Gamma$. The non-overlap condition holds for all $x,y\in L$ and all $t$, including all periodic images. We require $\det B(t)>0$; if we additionally require
\[
\det B(t)\le1,
\]
the motion is called a volume-nonincreasing $\Gamma$-periodic motion.

For the fully decorated packing, we also use the following **decoration-unconstrained $\Gamma$-periodic skeleton test**: consider a continuous non-overlapping motion of the complete infinite packing, requiring only that its restriction to the skeleton $L$ have the form (1.1)–(1.2) and satisfy $\det B(t)\le1$. The decorating spheres are required only to move continuously; no periodicity is imposed on them. The non-overlap condition holds for the complete infinite packing at all times.

An affine-boundary finite-box test is called a **periodizable compatible test** only if its motion, together with the buffer layer, can be extended to a complete motion as defined in the preceding paragraph. In particular, the extension must specify $B(t),W(x,t)$ explicitly so that (1.1)–(1.2) hold throughout the time interval, and all periodic images of the skeleton and all decorating spheres must remain non-overlapping at every time. Matching only the initial contact graph, or requiring only the box walls to move affinely, is insufficient. All subsequent finite-box conclusions are strictly restricted to this periodizable class.

### 1.3 Hyperuniformity and the Structure Factor

Let $\mathcal P$ be a stationary point process of intensity $\rho$, and let $N(B_T)$ denote the number of points in a spherical window $B_T$ of radius $T$. The process is called hyperuniform if
\[
\frac{\operatorname{Var}N(B_T)}{|B_T|}\longrightarrow0
\qquad(T\to\infty),
\]
and nonhyperuniform otherwise.

The structure factor uses the per-particle normalization under which a Poisson process satisfies $S(k)\equiv1$. Bragg peaks produced by the periodic mean pattern are written separately from the continuous spectrum, and the forward peak at $k=0$ is not included in $S(0^+)$.

### 1.4 Main Theorem

**Theorem 1.1.** For each $0<p<1$, the random packing $\mathcal P_p$, constructed in Section 3 and subjected to the independent random phase shift in Section 5 and denoted below simply by $\mathcal P$, satisfies the following:

1. Every realization is a valid, saturated packing of equal spheres and has no rattlers;
2. For every $\Gamma\subset L$ of finite index, the permanently retained skeleton $L$ has no nontrivial volume-nonincreasing $\Gamma$-periodic motion;
3. The fully decorated packing has no nontrivial finite-support motion. For any $\Gamma\subset L$ of finite index, it also has no nontrivial motion under the decoration-unconstrained $\Gamma$-periodic skeleton test. Consequently, every periodizable compatible finite-box test is likewise trivial;
4. Randomization by a uniform phase independent of all Bernoulli labels makes the point process stationary and ergodic under the full translation group, with intensity $\rho=1-15p/8^8$;
5. The number variance in large spherical windows satisfies
   \[
   \liminf_{T\to\infty}\frac{\operatorname{Var}N(B_T)}{|B_T|}
   \ge \frac{225p(1-p)}{8^8}>0,
   \]
   and hence the process is nonhyperuniform.

## 2. Deep Holes of $D_8$ and the Discrete Insertion Problem

Let
\[
h=(1/2,\ldots,1/2),\qquad H=h+\mathbb Z^8.
\]
The nearest-neighbor vectors of the skeleton $L$ are
\[
\mathcal R=\{\pm e_i\pm e_j:\ 1\le i<j\le8\},
\qquad |r|=\sqrt2\quad(r\in\mathcal R).
\]

### 2.1 The Deep-Hole Lemma

**Lemma 2.1.** For every $x\in\mathbb R^8$,
\[
\operatorname{dist}(x,L)\le\sqrt2,
\]
with equality if and only if $x\in H$.

**Proof.** Round each coordinate of $x$ to a nearest integer, denote the resulting integer vector by $y$, and set
\[
a_i=|x_i-y_i|\in[0,1/2],\qquad m=\max_i a_i.
\]
If the coordinate sum of $y$ is even, then $y\in L$, and hence
\[
\operatorname{dist}(x,L)^2\le\sum_i a_i^2\le2.
\]
If the coordinate sum of $y$ is odd, choose a coordinate for which $a_i=m$ and round it instead to the nearest integer on the other side. This corrects the parity, while the squared distance changes by at most
\[
(1-m)^2-m^2=1-2m.
\]
Thus
\[
\operatorname{dist}(x,L)^2
\le \sum_i a_i^2+1-2m
\le 8m^2+1-2m
\le2. \tag{2.1}
\]
The last inequality holds for $0\le m\le1/2$, because
\[
2-(8m^2+1-2m)=(1-2m)(1+4m).
\]

If $m<1/2$, the final expression in (2.1) is strictly less than $2$. If $m=1/2$ but at least one $a_i<1/2$, then $\sum_i a_i^2<2$; regardless of the parity of $y$, the estimates above give an upper bound strictly less than $2$ on the squared distance. Therefore, if the distance equals $\sqrt2$, all $a_i$ must equal $1/2$, that is, $x\in H$.

Conversely, if $x\in H$, every coordinate is at distance $1/2$ from every integer. Hence the squared distance from any integer lattice point to $x$ is at least $8/4=2$. Every vertex of the unit cube surrounding $x$ attains this distance, and at least one of these vertices has even coordinate sum. Therefore $\operatorname{dist}(x,L)=\sqrt2$. $\square$

### 2.2 Discrete Constraints Imposed by the Fixed Skeleton on Decorating Spheres

If all skeleton spheres are retained, the center $x$ of a new sphere must be at distance at least $\sqrt2$ from every skeleton center. Lemma 2.1 therefore already forces $x\in H$.

More generally, suppose that a sphere center initially in $H$ moves continuously while the skeleton remains fixed. Throughout the motion, non-overlap and Lemma 2.1 together give
\[
\operatorname{dist}(x(t),L)\ge\sqrt2,
\qquad
\operatorname{dist}(x(t),L)\le\sqrt2.
\]
Consequently $x(t)\in H$. Since $H$ is discrete and $x(t)$ is continuous, $x(t)$ must be constant.

Two distinct hole sites $h+z,h+z'$, where $z,z'\in\mathbb Z^8$, are at distance less than $\sqrt2$ if and only if
\[
z-z'=\pm e_j\quad\text{for some }j.
\]
Indeed, $|z-z'|^2$ is an integer and is less than $2$ if and only if it equals $1$. Thus the overlap graph on the hole sites is precisely the nearest-neighbor graph of $\mathbb Z^8$. With the skeleton retained, the occupiable hole sites must form an independent set in this graph; saturation is equivalent to maximality of this independent set, without requiring it to have maximum cardinality.

## 3. The Sixteen-for-One Construction and Its Saturation

### 3.1 Initial Configuration and Random Replacements

Initially, occupy
\[
P_0=L\cup(h+L).
\]
Here $h+L$ indexes precisely all even-sum hole sites. By Lemma 2.1, skeleton spheres and hole-site spheres do not overlap. The minimum distances within $L$ and within $h+L$ are both $\sqrt2$, so $P_0$ is a valid packing.

The candidate replacement centers are
\[
C=e_1+8\mathbb Z^8.
\]
Every $c\in C$ has odd coordinate sum, so $h+c$ is unoccupied in the initial configuration. Let $\{\xi_c:c\in C\}$ be independent identically distributed Bernoulli$(p)$ random variables, where $0<p<1$. If $\xi_c=1$, perform the following replacement:

- Delete the sixteen hole-site spheres centered at $h+c\pm e_j$, for $j=1,\ldots,8$;
- Add one sphere centered at $h+c$.

Spheres in the skeleton $L$ are never deleted or moved. Distinct $c,c'\in C$ satisfy
\[
\|c-c'\|_1\ge8. \tag{3.1}
\]
The seventeen hole sites involved in one replacement are $\{c\}\cup\{c\pm e_j\}$. By (3.1), the supports of distinct replacements are disjoint: if two even-hole supports intersected, we would have $\|c-c'\|_1\le2$; an odd-hole center and an even-hole neighbor cannot coincide because their parities differ.

### 3.2 Validity and Saturation of Every Realization

**Proposition 3.1.** For every choice of replacements, the resulting occupied hole sites form a maximal independent set in the nearest-neighbor graph; consequently, the complete packing is saturated.

**Proof.** All sixteen even neighbors of every newly added odd hole $c$ are deleted by the same replacement. Two odd holes cannot be adjacent in the nearest-neighbor graph, because their coordinate difference has even parity, whereas $\pm e_j$ has odd parity. The even holes that were not deleted originally belonged to the independent set $L$. Hence all occupied hole sites form an independent set.

We now prove maximality. Every unoccupied even hole was deleted by some replacement and therefore lies at distance $1$ from the corresponding newly occupied odd hole, which blocks it.

Let $z$ be an unoccupied odd hole, and denote its sixteen even neighbors by
\[
N(z)=\{z\pm e_j:j=1,\ldots,8\}.
\]
If a replacement center $c$ deleted a point of $N(z)$, then there are indices $i,j$ and signs $\sigma,\tau$ such that
\[
z+\tau e_j=c+\sigma e_i,
\]
and therefore $\|z-c\|_1\le2$. If two distinct replacement centers had this property, the triangle inequality would imply that their $\ell^1$ distance is at most $4$, contradicting (3.1). Thus at most one activated replacement center can delete an even neighbor of $z$.

If such a center $c$ exists, then $c\ne z$, since $z$ is unoccupied. Two distinct odd points have at most two common axial nearest neighbors: there is exactly one when $z-c=\pm2e_i$; there are exactly two when $z-c=\pm e_i\pm e_j$ with $i\ne j$; and there are none in all other cases. Therefore this replacement deletes at most two points of $N(z)$, and at least fourteen even neighbors remain occupied. Each of them lies at distance $1$ from $z$.

Thus every unoccupied hole site lies at distance $1<\sqrt2$ from some occupied hole site. For a non-hole site $x\notin H$, Lemma 2.1 gives $\operatorname{dist}(x,L)<\sqrt2$, so $x$ is blocked by the skeleton. An additional sphere obviously cannot be placed at an occupied hole site either. $\square$

**Corollary 3.2.** Every realization of the complete random packing is valid and saturated, independently of the particular values of the activation labels.

## 4. Strict Rigidity of the Skeleton in Every Finite Supercell

### 4.1 A First-Order Certificate for One-Sided Non-Overlap

**Theorem 4.1.** Fix any sublattice $\Gamma\subset L$ of finite index. Suppose that a first-order displacement is written in pullback form as
\[
u(x)=Ax+w(x),\qquad w(x+\gamma)=w(x)\quad(\gamma\in\Gamma),
\]
and satisfies $\operatorname{tr}A\le0$. If every skeleton contact satisfies the first-order condition for one-sided non-overlap, then $A$ can only represent a global infinitesimal rotation and $w$ can only be a constant translation.

**Proof.** For $x\in L$ and $r\in\mathcal R$, define
\[
g_r(x)=r\cdot\bigl(Ar+w(x+r)-w(x)\bigr)\ge0. \tag{4.1}
\]
Let $G=L/\Gamma$. Fix $r$ and sum over $x\in G$. The periodic differences vanish, so
\[
0\le\sum_{x\in G}g_r(x)=|G|\,r^TAr.
\]
Now sum over all roots. Their second moment is
\[
\sum_{r\in\mathcal R}rr^T=28I_8, \tag{4.2}
\]
because each fixed coordinate $i$ corresponds to four roots for each of the other seven coordinates. Hence
\[
0\le\sum_{r\in\mathcal R,x\in G}g_r(x)
=28|G|\operatorname{tr}A\le0.
\]
Every nonnegative term $g_r(x)$ therefore vanishes, and
\[
r^TAr=0\qquad(r\in\mathcal R). \tag{4.3}
\]

Let $S=(A+A^T)/2$. Taking $r=e_i+e_j$ and $r=e_i-e_j$ in turn, we obtain from (4.3)
\[
S_{ij}=0,\qquad S_{ii}+S_{jj}=0\qquad(i\ne j).
\]
In eight dimensions, this immediately implies that all $S_{ii}=0$. Thus $\operatorname{sym}(A)=0$, so $A$ is antisymmetric and represents only a global infinitesimal rotation.

The remaining equations are
\[
r\cdot\bigl(w(x+r)-w(x)\bigr)=0
\qquad(x\in G,\ r\in\mathcal R). \tag{4.4}
\]
Take the Fourier transform on the finite group $G$. If $b$ is the vector coefficient at a character $\chi$, then (4.4) is equivalent to
\[
(\chi(r)-1)(b\cdot r)=0\qquad(r\in\mathcal R). \tag{4.5}
\]
Fix $b\ne0$ and write
\[
\mathcal R_b=\{r\in\mathcal R:b\cdot r\ne0\}.
\]
By (4.5), $\chi(r)=1$ for every $r\in\mathcal R_b$.

We claim that every root belongs to the integer span of $\mathcal R_b$. It suffices to consider a root satisfying $b\cdot r=0$. Write
\[
r=\epsilon e_i+\delta e_j,
\]
and choose any $k\notin\{i,j\}$ and $\tau\in\{\pm1\}$. We then have the root decomposition
\[
r=(\epsilon e_i+\tau e_k)+(\delta e_j-\tau e_k). \tag{4.6}
\]
We assert that $k,\tau$ can be chosen so that
\[
b\cdot(\epsilon e_i+\tau e_k)=\epsilon b_i+\tau b_k\ne0.
\]
Otherwise, for every admissible $k$ and both signs $\tau$, we would have $\epsilon b_i+\tau b_k=0$, forcing $b_i=b_k=0$. The condition $b\cdot r=0$ would then give $b_j=0$, and hence $b=0$, a contradiction. For such a choice, the dot product of $b$ with the second term on the right-hand side of (4.6) is the negative of its dot product with the first term, and is therefore also nonzero. Thus $r$ is a sum of two roots in $\mathcal R_b$.

All roots generate the full even-sum lattice $L$: they generate $2e_i$ and $e_i+e_j$, and these vectors clearly generate $L$. Hence $\chi$ equals $1$ on every root and therefore on all of $L$, so $\chi$ is the trivial character. The coefficient $b$ at every nontrivial character must therefore vanish. Thus only the constant term of $w$ remains, corresponding to a global translation. $\square$

**Remark 4.2.** The argument above uses the one-sided inequalities $g_r(x)\ge0$ and does not first replace the contact edges by fixed-length bars. Consequently, it excludes not only infinitesimal motions preserving all contact lengths, but also every first-order unjamming direction that attempts to open some of the contacts.

### 4.2 From the First-Order Certificate to Actual Continuous Motions

**Corollary 4.3.** For every $\Gamma\subset L$ of finite index, the skeleton $L$ has no nontrivial volume-nonincreasing $\Gamma$-periodic continuous motion.

**Proof.** Suppose that a nontrivial continuous motion exists. Define
\[
t_0=\inf\{t\in[0,1]:X(t)\text{ is not globally isometric to the original configuration}\}.
\]
After fixing one sphere center, we can use compactness of the rotations and translations implementing the relevant global isometries. Continuity therefore implies that $X(t_0)$ itself is still globally isometric to the original configuration; if $t_0=0$, it is the original configuration. Applying one fixed global isometry to the entire portion of the motion with $t\ge t_0$, we may assume that $X(t_0)$ is exactly the original configuration. By the definition of $t_0$, we can choose $t_n\downarrow t_0$ such that the corresponding configurations remain nontrivial modulo global isometries and converge to the original configuration. This handles the possibility that the motion initially remains stationary or undergoes a global isometry before becoming nontrivial.

For the $n$th configuration, denote the box deformation matrix by $B_n^{\rm old}$. Take its polar decomposition
\[
B_n^{\rm old}=Q_nB_n,
\qquad Q_n\in SO(8),\qquad B_n=B_n^T\succ0.
\]
Apply $Q_n^{-1}$ to the complete configuration, and then apply a global translation that makes the displacement of the origin zero. The new box matrix is the symmetric positive-definite matrix $B_n$, and the new periodic correction $W_n$ satisfies $W_n(0)=0$. Set
\[
\varepsilon_n^2=|B_n-I|^2+\|W_n\|_{L^2(G)}^2.
\]
Since the $n$th configuration is nontrivial modulo global isometries, $\varepsilon_n>0$; continuity also gives $\varepsilon_n\to0$.

The second-nearest-neighbor distance in the skeleton is $2>\sqrt2$. Hence, when the configurations are sufficiently close, all noncontact pairs automatically remain strictly non-overlapping, and only the contacts corresponding to $r\in\mathcal R$ produce constraints in the first-order expansion. Normalize by setting
\[
A_n=\frac{B_n-I}{\varepsilon_n},
\qquad
w_n=\frac{W_n}{\varepsilon_n}.
\]
The unit sphere in this finite-dimensional space is compact, so we may pass to a subsequence for which $(A_n,w_n)\to(A,w)\ne0$. For every contact, the non-overlap condition gives the uniform expansion
\[
\begin{aligned}
0&\le |B_nr+W_n(x+r)-W_n(x)|^2-|r|^2\\
&=2\varepsilon_n\,r\cdot\bigl(A_nr+w_n(x+r)-w_n(x)\bigr)
+O(\varepsilon_n^2).
\end{aligned}
\]
On the other hand,
\[
0\ge\det B_n-1
=\det(I+\varepsilon_nA_n)-1
=\varepsilon_n\operatorname{tr}A_n+O(\varepsilon_n^2).
\]
Dividing these two inequalities by $\varepsilon_n$ and taking limits gives, respectively,
\[
g_r(x)\ge0,\qquad \operatorname{tr}A\le0.
\]
Theorem 4.1 therefore shows that $A$ is antisymmetric and $w$ is constant. But every $B_n$ is symmetric, so $A$ is also symmetric, and hence $A=0$. The condition $W_n(0)=0$ gives $w(0)=0$, so the constant $w$ is also zero. This contradicts $(A,w)\ne0$. $\square$

### 4.3 Finite-Support and Periodizable Finite-Box Tests

**Proposition 4.4.** The skeleton has no nontrivial finite-support continuous motion.

**Proof (Periodic extension).** Write the skeleton displacement as $v(x,t)=X(x,t)-x$, and suppose that only spheres indexed by a finite set $F$ can move. Since the time interval is compact and every trajectory is continuous,
\[
K=\bigcup_{x\in F}\bigcup_{t\in[0,1]}\{X(x,t)\}
\]
is bounded. Choose $N$ sufficiently large and set
\[
\Gamma=2N\mathbb Z^8\subset L,\qquad Q_N=[-N,N)^8,
\]
so that $K\subset Q_N$, the distance from $K$ to the boundary of $Q_N$ is greater than $\sqrt2$, and all $x\in F$ lie among the chosen representatives of the fundamental cell.

Extend $v$ $\Gamma$-periodically from the fundamental-cell representatives, and take $B(t)=I$. Feasibility inside each periodic cell follows directly from the original motion. If a pair of spheres crosses a periodic seam and has distance at most $\sqrt2$, both spheres must lie in the $\sqrt2$-neighborhood of that seam. By the separation condition between $K$ and the boundary, neither sphere can be a moving sphere. Thus every cross-seam pair is always a pair of fixed skeleton spheres that was non-overlapping in the original configuration. All periodic images in the extension are therefore feasible at every time. The resulting motion has constant volume, and Corollary 4.3 shows that it is trivial. $\square$

**First-order supplement.** The following monotonicity argument concerns only first-order displacements and is not offered as a second independent proof of the continuous-motion conclusion. For a finite-support first-order displacement $u$, fix $r\in\mathcal R$ and $x\in L$. From
\[
r\cdot\bigl(u(x+(n+1)r)-u(x+nr)\bigr)\ge0,
\]
the sequence $n\mapsto r\cdot u(x+nr)$ is nondecreasing. Since it eventually vanishes at both the positive and negative ends, it must vanish identically. Ranging over roots that span $\mathbb R^8$ gives $u(x)=0$.

**Proposition 4.5.** For any $\Gamma\subset L$ of finite index, a decoration-unconstrained $\Gamma$-periodic skeleton test can produce only a global isometry on the skeleton. In particular, the skeleton motion in every periodizable compatible finite-box test is trivial.

**Proof.** The first assertion follows directly from Corollary 4.3. For the second, the definition in Section 1.2 requires the finite-box motion, together with its buffer layer, to extend to a decoration-unconstrained $\Gamma$-periodic skeleton test. Apply the same conclusion to the extended complete motion and then restrict back to the original finite box. $\square$

### 4.4 Decorating Spheres and Rattlers

**Theorem 4.6.** For every realization from Section 3, the fully decorated packing has no nontrivial finite-support motion. For any $\Gamma\subset L$ of finite index, it also has no nontrivial motion under the decoration-unconstrained $\Gamma$-periodic skeleton test. In particular, every periodizable compatible finite-box test is trivial, and the complete packing has no rattlers.

**Proof.** Restrict the motion under consideration to the permanently retained skeleton $L$. Use Proposition 4.4 in the finite-support case, Corollary 4.3 in the decoration-unconstrained periodic-skeleton case, and Proposition 4.5 in the periodizable finite-box case. The skeleton can undergo only a global isometry. After normalization by the time-dependent global isometry, we may assume that the skeleton is completely fixed.

Every decorating-sphere center initially belongs to $H$. Every full-space motion under consideration always requires the decorating spheres to be non-overlapping with **all** skeleton spheres; a periodizable finite-box test also satisfies this condition through its complete extension. Section 2.2 therefore applies directly: with the skeleton fixed, a sphere center initially in $H$ that moves continuously must remain in the discrete set $H$ throughout the motion and must therefore be constant. Hence every decorating sphere is also fixed. Any local motion of a single sphere is a special case of a finite-support motion, so there are no rattlers. $\square$

### 4.5 A Nonperiodic Supplement: Sublinear Corrections Exclude Macroscopic Strain

The following proposition should not be conflated with an unbounded tearing test in infinite space.

**Proposition 4.7.** Suppose that a first-order displacement on the infinite skeleton is written as
\[
u(x)=Ax+w(x),\qquad w(x)=o(|x|),
\]
and satisfies all $g_r(x)\ge0$ together with $\operatorname{tr}A\le0$. Then $\operatorname{sym}(A)=0$.

**Proof.** Fix $x,r$. Summing $g_r(x+nr)\ge0$ from $n=0$ to $N-1$ gives
\[
Nr^TAr+r\cdot\bigl(w(x+Nr)-w(x)\bigr)\ge0.
\]
Divide by $N$ and let $N\to\infty$. The sublinearity condition yields $r^TAr\ge0$. By (4.2),
\[
0\le\sum_{r\in\mathcal R}r^TAr=28\operatorname{tr}A\le0.
\]
Thus every $r^TAr=0$, and the matrix part of the argument in Theorem 4.1 gives $\operatorname{sym}(A)=0$. $\square$

This excludes only non-rotational macroscopic strain; an antisymmetric $A$ corresponds to a global infinitesimal rotation. The proposition does not assert that arbitrary infinite-support motions are impossible without boundary conditions.

## 5. Independent Random Phase Shifts, Stationarity, and Ergodicity

Let $\xi=(\xi_c)_{c\in C}$ be the iid Bernoulli labels introduced above, and let $\mathcal P_\xi$ be the random packing before translation. Independently, take
\[
U\sim\operatorname{Unif}([0,8)^8),
\]
with the explicit requirement that **$U$ be independent of all labels $\xi$**. Define
\[
\mathcal P=U+\mathcal P_\xi. \tag{5.1}
\]
Both the label distribution and the deterministic base pattern are invariant under translations by $8\mathbb Z^8$.

**Proposition 5.1.** The point process defined by (5.1) is stationary and ergodic under the full translation group.

**Proof.** For any fixed translation $t$, reduce $U+t$ modulo $8\mathbb Z^8$. The resulting phase is still uniform; the quotient-lattice component only translates the Bernoulli labels, and the iid Bernoulli measure is invariant under that translation. Since $U$ is independent of the labels, the complete distribution after phase randomization is unchanged. Thus the process is stationary.

To prove ergodicity, represent the process as a skew product over the phase torus
\[
\mathbb T=\mathbb R^8/(8\mathbb Z^8)
\]
and the Bernoulli label space. If a measurable function $F(U,\xi)$ is invariant under the full translation group, then in particular it is invariant under the subgroup $8\mathbb Z^8$. For a fixed phase, the action of this subgroup on label space is precisely the ergodic Bernoulli shift. Therefore
\[
F(U,\xi)=f(U)
\]
is almost surely independent of the labels. Invariance under all remaining translations then implies that $f$ is invariant under every translation of the phase torus, so it is constant almost everywhere. Thus the action of the full translation group is ergodic. $\square$

**Proposition 5.2.** The number density after randomization of the phase is
\[
\rho=1-\frac{15p}{8^8}. \tag{5.2}
\]

**Proof.** The lattice $D_8$ has index $2$ in $\mathbb Z^8$. Hence the skeleton and the initial hole-site spheres each have number density $1/2$, giving total density $1$. The candidate replacement centers $C$ have number density $1/8^8$. Each activated replacement deletes sixteen spheres and adds one, for a net decrease of fifteen spheres; the activation probability is $p$. Taking expected densities in large cubes and using stationarity gives (5.2). $\square$

## 6. A Volume-Order Lower Bound for the Number Variance

Let $B_T$ be the ball of radius $T$ centered at the origin, and write $q=p(1-p)$.

**Theorem 6.1.** The stationary ergodic process $\mathcal P$ satisfies
\[
\liminf_{T\to\infty}
\frac{\operatorname{Var}N(B_T)}{|B_T|}
\ge \frac{225q}{8^8}>0. \tag{6.1}
\]
In particular, $\mathcal P$ is nonhyperuniform.

**Proof.** First fix the phase $U$. The contribution of the unreplaced base pattern to the window count is then deterministic. For each candidate center $c$, define the window-indicator coefficient
\[
a_c(U,T)=
\mathbf 1_{\{h+c+U\in B_T\}}
-\sum_{j=1}^8\sum_{s\in\{\pm1\}}
\mathbf 1_{\{h+c+se_j+U\in B_T\}}.
\]
The total contribution of the activation labels to $N(B_T)$ is $\sum_c\xi_c a_c(U,T)$. Since the labels are independent,
\[
\operatorname{Var}\bigl(N(B_T)\mid U\bigr)
=q\sum_{c\in C}a_c(U,T)^2. \tag{6.2}
\]
This includes replacements that lie wholly or partly in the window; partially included replacements make nonnegative contributions to the variance.

If the center and all sixteen neighbors of a replacement lie in the window, then $a_c(U,T)=1-16=-15$, and its contribution to (6.2) is $225q$. Let $M_T(U)$ be the number of such complete replacements. Then
\[
\operatorname{Var}\bigl(N(B_T)\mid U\bigr)
\ge225q\,M_T(U). \tag{6.3}
\]

The set of centers involved in a complete replacement is contained in the Euclidean ball of radius $1$ about the candidate center. Consequently, containment of the candidate center in the eroded ball $B_{T-1}$ is sufficient for completeness of the replacement, while containment of the candidate center in $B_T$ is necessary. Set $C_h=h+C=h+e_1+8\mathbb Z^8$. Then
\[
\#((C_h+U)\cap B_{T-1})
\le M_T(U)\le
\#((C_h+U)\cap B_T).
\]
The number of lattice points in a ball satisfies the elementary phase-uniform estimate
\[
\#((C_h+U)\cap B_R)=\frac{|B_R|}{8^8}+O(R^7)
\qquad(R\to\infty). \tag{6.4}
\]
This follows by counting the fixed-size lattice cells intersecting the boundary of the ball. The number of such boundary cells is $O(R^7)$, with a constant independent of the phase; the fixed translation $h+e_1$ can simply be absorbed into the phase. Since
\[
|B_{T-1}|=|B_T|+O(T^7),
\]
the sufficient and necessary bounds together give
\[
M_T(U)=\frac{|B_T|}{8^8}+O(T^7), \tag{6.5}
\]
with an error uniform in $U$.

Finally, the law of total variance, (6.3), and (6.5) give
\[
\begin{aligned}
\operatorname{Var}N(B_T)
&=\mathbb E\,\operatorname{Var}(N(B_T)\mid U)
+\operatorname{Var}\bigl(\mathbb E[N(B_T)\mid U]\bigr)\\
&\ge225q\,\mathbb E M_T(U)
=225q\left(\frac{|B_T|}{8^8}+O(T^7)\right).
\end{aligned}
\]
Dividing by $|B_T|$ and taking the limit inferior yields (6.1). $\square$

**Remark 6.2.** This lower bound is not an artifact of a nonergodic mixture of two crystals with different global densities: at almost every fixed phase, the complete independent replacements already produce volume-order conditional variance.

**Remark 6.3 (Single-realization formulation).** For fixed $T$, the minimum separation between sphere centers gives a deterministic upper bound on the window count. Hence $N(B_T)$ and $N(B_T)^2$ are bounded and integrable. Applying the ergodic theorem for the full translation group to these two functions shows that, in almost every realization, the spatial translation averages of the fixed-window count and its square equal the corresponding ensemble moments. Taking countably many integer radii gives a common full-measure set on which the same volume-order lower bound for sample variance holds along integer radii.

## 7. Exact Continuous Spectrum After Removal of the Bragg Peaks

We now verify the low-frequency constant and determine the structure factor under the normalization of Section 1.3.

Let
\[
\Lambda=8\mathbb Z^8,
\qquad
\Lambda^*=\frac{2\pi}{8}\mathbb Z^8=\frac\pi4\mathbb Z^8
\]
be its reciprocal lattice. Define the signed point measure associated with one replacement by
\[
\mu_c=\delta_{h+c}
-\sum_{j=1}^8\sum_{s\in\{\pm1\}}\delta_{h+c+se_j}.
\]
Up to a common phase, its Fourier amplitude is
\[
F(k)=1-\sum_{j=1}^8(e^{ik_j}+e^{-ik_j})
=1-2\sum_{j=1}^8\cos k_j. \tag{7.1}
\]
The candidate-center lattice has number density $1/8^8$, the centered labels have variance $q=p(1-p)$, and labels at distinct candidate centers have zero covariance.

Decompose the packing into a deterministic periodic mean part and a centered label part
\[
\eta=\sum_{c\in C}(\xi_c-p)\,\mu_c(\,\cdot\,-U).
\]
The former can produce Bragg peaks only on $\Lambda^*$. The following proposition determines the continuous spectrum contributed by $\eta$.

**Proposition 7.1.** For every $k\notin\Lambda^*$, the continuous structure factor is
\[
S(k)=\frac{q}{\rho\,8^8}
\left(1-2\sum_{j=1}^8\cos k_j\right)^2. \tag{7.2}
\]
In particular, there are no nonzero Bragg peaks in $0<|k|<2\pi/8=\pi/4$, and
\[
S(0^+)=\lim_{k\to0}S(k)
=\frac{225q}{\rho\,8^8}>0. \tag{7.3}
\]

**Proof.** For a test function $\varphi$, use the Fourier convention
\[
\widehat\varphi(k)=\int_{\mathbb R^8}\varphi(x)e^{-ik\cdot x}\,dx.
\]
First fix the phase, using independence and zero mean of the distinct $\xi_c-p$, and then average over the uniform phase. Spreading the resulting integral over the fundamental cells and applying Parseval's identity gives
\[
\operatorname{Cov}\bigl(
\langle\eta,\varphi\rangle,\langle\eta,\psi\rangle\bigr)
=\frac{q}{(2\pi)^88^8}
\int_{\mathbb R^8}
\widehat\varphi(k)\overline{\widehat\psi(k)}|F(k)|^2\,dk.
\]
Here the fundamental-cell volume $8^8$ of the lattice $C$ supplies the factor $1/8^8$. Therefore the continuous power density of the centered label part is
\[
\frac{q}{8^8}|F(k)|^2
\]
per unit volume. Dividing by $\rho$ according to the per-particle normalization of Section 1.3 gives (7.2).

Finally, (7.1) gives $F(0)=1-16=-15$, so $|F(0)|^2=225$. Since $F$ is continuous, taking the limit in (7.2) gives (7.3). The shortest nonzero reciprocal-lattice vector has length $\pi/4$, so the stated open low-frequency interval is indeed free of Bragg peaks. $\square$

It also follows from (7.3) that
\[
\rho S(0^+)=\frac{225q}{8^8},
\]
in exact agreement with the volume-order variance coefficient in Theorem 6.1. The forward Bragg peak at $k=0$ itself is not included in this continuous-spectrum limit.

## 8. Conclusions and Scope

The construction has two essential ingredients. First, a $D_8$ skeleton with one-sided affine infinitesimal rigidity in every supercell is permanently retained. Second, the discreteness of the deep holes is used to add a nonperiodic decoration. The skeleton forces every finite-support motion, every periodic skeleton motion with unrestricted decorations, and every periodizable compatible finite-cell motion to be trivial. Once the skeleton is fixed, the deep-hole lemma pins every decorating-sphere center individually. Meanwhile, each activated independent sixteen-for-one defect produces a net decrease of fifteen spheres. The fixed independent labels therefore produce volume-order number variance that cannot be canceled by boundary effects.

Thus, for every $0<p<1$, the construction simultaneously achieves:

- Saturation and the absence of rattlers;
- Strict jamming in the explicitly defined periodic, finite-support, and periodizable compatible finite-box senses;
- Stationarity and ergodicity after independent randomization of the phase;
- Nonhyperuniform number variance, with a strictly positive low-frequency limit of the continuous spectrum.

The proof does not address infinite-support tearing motions without boundary conditions, and it implies nothing about two- or three-dimensional statements or MRJ statements.

## References for the Definitions

- S. Torquato and F. H. Stillinger, [Toward the Jamming Threshold of Sphere Packings: Tunneled Crystals](https://arxiv.org/html/0707.4263v1#S1), for the background definitions of local, collective, and strict jamming.
- R. Connelly, J. D. Shen and A. D. Smith, [Ball Packings with Periodic Constraints](https://arxiv.org/abs/1301.0664), for the background definitions of periodic supercells, periodic strict jamming, and affine infinitesimal rigidity.
