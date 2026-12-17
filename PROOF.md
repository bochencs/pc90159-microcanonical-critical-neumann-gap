# The critical Neumann gap of the simplex–sphere intersection

## Result

For $N\ge5$, write $\mathbf 1=(1,\ldots,1)$ and set
$$
 S_e=\{q:\mathbf 1\cdot q=N,\ |q|^2=Ne\},\qquad
 U_e=\{q\in S_e:q_i>0\text{ for all }i\}.
$$
Use the Euclidean metric in the $q$ coordinates, restricted to the tangent bundle. Use intrinsic area, normalized to total mass one, for $\mu_{N,e}$ on $U_e$. Each wall has zero area in dimension $N-2$, so at $e=2$ this is exactly $\mu_N$ on $M_N$ in PC-90159. Let $\lambda_N(e)$ be the infimum of energy divided by variance over the full real $H^1(U_e)$ with nonzero variance. All gradients, divergences and Laplacians below are intrinsic to the indicated sphere unless otherwise specified. We take $\Delta=\operatorname{div}\nabla$.

**Theorem.** There exist absolute constants $C,N_0$ such that
$$
 \lambda_N(2)\ \ge\ \tfrac14-C N^{-5/8}\quad(N\ge N_0),
 \qquad \lim_{N\to\infty}\lambda_N(2)=\tfrac14 .
$$
In particular, the relaxation time for the convention $\Delta/2$ tends to $8$.

Arezzo and Scardicchio [1, Theorem V.1(ii), p. 23 and concluding discussion, p. 37] obtained a lower bound $cN^{-4}\exp(-16N^{1/3})$ and proposed the limiting value above. We use their sphere geometry and integrated Bochner strategy. The obstacle in [1, eq. (55)] concerns a **single** square completion applied to the whole gradient. Here we complete a separate square on each *ambient component* of the gradient. On wall $q_i=0$ the normal is parallel to $P_i$, so the Neumann condition gives $V_i=\langle V,P_i\rangle=0$ for the gradient $V$, leaving a degree of freedom in its flux. This supplies the sharp constant. Two modifications of a quadratic profile control the cost of the resulting fields near large occupations and near the configurations with occupations in $\{0,2\}$.

The lower bound occupies Sections 1–5. Section 6 proves the matching variational upper bound independently. No reduction to a symmetry class or to functions of few occupations is used in the lower bound.

## 1. A componentwise inequality

Call an energy regular when $N/e\notin\mathbb Z$. For now let $7/4\le e<2$, $s=e-1$, $N/e\notin\mathbb Z$. Put $x=q-\mathbf1$, so the radius of $S_e$ is $\sqrt{Ns}$. Let $\mathbf e_i$ be the coordinate vectors. The tangent projection and gradients are
$$
 P=I-\frac{\mathbf1\mathbf1^\top}N-\frac{xx^\top}{Ns},\qquad P_i=\nabla q_i=P\mathbf e_i.
$$
Differentiating and projecting back to the tangent space gives
$$
 \nabla^2 q_i=-\frac{q_i-1}{Ns}\,g,\qquad
 \operatorname{div}P_i=-\frac{N-2}{Ns}(q_i-1),\qquad |P_i|^2=P_{ii}\le1. \tag{1}
$$
Here $g$ denotes the metric. Equivalently the Euclidean derivative of any tangent field $V$ along $W$ is $\nabla_W V-x\langle W,V\rangle/(Ns)$, by differentiating the two orthogonality conditions. Commuting Euclidean derivatives in this formula and taking the tangential part gives curvature $R(W,Z)V=(\langle Z,V\rangle W-\langle W,V\rangle Z)/(Ns)$, where the products on the right are scalar multiples of vectors. Thus the Ricci coefficient is $(N-3)/(Ns)$.

Let $\Omega$ be a connected smooth domain with compact closure and smooth boundary in this sphere, with outer normal $\nu$ and ${\rm II}(v,v)=\langle\nabla_v\nu,v\rangle$. For smooth tangent fields $X_i$ on the closure suppose that for every vector $v$ tangent to the boundary, with ambient components $v_i$,
$$
 {\rm II}(v,v)\ \ge\ \sum_i \langle X_i,\nu\rangle v_i^2 .\tag{2}
$$
Then the Neumann gap of $\Omega$ is at least
$$
 \inf_{q\in\Omega,\ i}
 \left\{\frac{N-4}{Ns}+\operatorname{div}X_i-|X_i|^2\right\}. \tag{3}
$$

Indeed, for smooth $u$ with $\partial_\nu u=0$, set $V=\nabla u$. The divergence of $(\Delta u)V-\nabla_V V$ equals $(\Delta u)^2-|\nabla V|^2-\operatorname{Ric}(V,V)$. To see this, expand in a normal orthonormal frame at the point. The derivatives of the first factor of $\nabla_V V$ contribute $\sum_{a,b}\nabla_a V_b\nabla_b V_a=|\nabla V|^2$ by symmetry, and commuting the remaining derivatives gives $V(\operatorname{div} V)+\operatorname{Ric}(V,V)$. The normal flux is ${\rm II}(V,V)$ since $V$ is tangent to the boundary. In addition, the Euclidean derivative formula gives
$\sum_i |\nabla V_i|^2=|\nabla V|^2+|V|^2/(Ns)$. Therefore
$$
 \int_\Omega(\Delta u)^2=
 \sum_i\int_\Omega |\nabla V_i|^2+
 \frac{N-4}{Ns}\int_\Omega |V|^2+\int_{\partial\Omega}{\rm II}(V,V).
$$
Integrating $0\le|\nabla V_i+X_i V_i|^2$ bounds its derivative term from below by
$\int_\Omega(\operatorname{div}X_i-|X_i|^2)V_i^2-\int_{\partial\Omega}\langle X_i,\nu\rangle V_i^2$.
Summing and using (2) gives $\int(\Delta u)^2\ge (\text{quantity in (3)})\int|\nabla u|^2$. Applying this to a first nonconstant Neumann eigenfunction proves (3), since $-\Delta u=\lambda u$ and $\int|\nabla u|^2=\lambda\int u^2$ imply that $\int(\Delta u)^2/\int|\nabla u|^2=\lambda$.

Here are analytic details justifying this last step without any spectral regularity assumption on the original walls. On a smooth compact domain the infimum at zero mean and unit $L^2$ norm is attained by weak $H^1$ compactness and strong $L^2$ compactness. For the latter, localize in finitely many interior and flattened boundary charts, extend the boundary pieces by even reflection and the localized functions by zero past their supports. On a containing cube, replacing by averages on subcubes of side $a$ has $L^2$ error at most $C a\|\nabla u\|_2$, by successive one-dimensional averaging (integrate the fundamental theorem and use Cauchy–Schwarz). This gives finite-dimensional approximations with uniformly vanishing errors. The minimizer solves $\int\langle\nabla u,\nabla w\rangle=\lambda\int u w$ for all $w\in H^1$ by variation, with $\lambda>0$ since a function of zero gradient is locally constant and the domain is connected.

For clarity, the minimizer can be approximated in $H^2$ by smooth Neumann functions. In normal collar coordinates, obtained by normal geodesics from the smooth boundary, the metric has normal block $1$ and zero mixed terms (the tangential coordinate vectors stay perpendicular by differentiating their inner products with the unit geodesic velocity). Extend $u$, the volume density and the two diagonal blocks of the metric evenly across the boundary. Testing the weak equation with a test plus its reflection gives an interior equation $-\partial_j(A^{jk}\partial_k u)=f$, where $A=\sqrt{\det g}\,g^{-1}$ is Lipschitz and uniformly elliptic on smaller charts and $f=\lambda\sqrt{\det g}\,u\in L^2$. The same form holds in interior charts. For a coordinate difference quotient $D_h$, test with $-D_{-h}(\eta^2 D_hu)$, with smooth compactly supported cutoff $\eta$ and small shifts. Discrete integration by parts gives on the left the pairing of
$A(\cdot+h)\nabla D_hu+(D_h A)\nabla u$ with $\eta^2\nabla D_hu+2\eta D_hu\nabla\eta$.
Writing $B=\|\eta\nabla D_hu\|_2$, ellipticity gives a leading term at least $c B^2$. All other terms have absolute value bounded by $C\|u\|_{H^1}(B+\|u\|_{H^1})$ on a slightly larger chart, using $\|D_hu\|_2\le\|\partial u\|_2$ there. The right side is bounded by $C\|f\|_2(B+\|u\|_{H^1})$ by the same difference-quotient bound on the test. Thus $B$ stays bounded and weak limits give the local second derivatives. Use a partition of unity constant in the normal coordinate near the boundary (extend a boundary partition with a common collar cutoff, then cover the remainder inside). Mollify the even extensions of the pieces with a smooth radial mollifier and restrict back. This gives the asserted $H^2$ approximations with vanishing normal derivative. The final integrated inequality involves only the Laplacian and gradient and passes to the limit. This proves (3) in the required generality.

## 2. A scalar profile with controlled tails

All constants in the estimates that follow are independent of $e,N,q,i$ in the specified range. We write $C$ for positive upper constants, which can increase from line to line. It suffices to take $N$ large. Use the functions on $z\ge0$
$$
 R=N^{1/8},\quad k(z)=(1+(z/R)^{16})^{-1/16},\quad
 w(z)=z(z-e),\quad u(z)=w(z)k(z),\quad v(z)=\frac{u(z)}{2(1+z)} .
$$
For a profile $f$, let $J_f=\sum_j(q_j-e) f(q_j)$. Set
$$
 J_0=J_u,\quad \theta=\Theta(J_0/N),\quad h=u-\theta v,\quad
 J=J_h,\quad H=\sum_j h(q_j),\quad D=\sum_j(h'(q_j)-h(q_j)). \tag{4}
$$
The primes here and below differentiate only $z$, holding $\theta$ fixed. Choose a fixed smooth $0\le\Theta\le1$ equal to 1 on $[0,\eta]$ and zero on $[2\eta,\infty)$ for a small absolute $\eta>0$ selected below. Such a cutoff follows by integrating a smooth nonnegative bump in $(\eta,2\eta)$ of integral one and subtracting from one. Since $J_0=\sum q_j(q_j-e)^2 k(q_j)$, a zero on the nonnegative part of the sphere would require all $q_j\in\{0,e\}$, impossible for $N/e\notin\mathbb Z$. Thus on this compact set
$$
 0<J_0/2\le J\le J_0\le CNR,\qquad
 \sum h(q_j)^2\le R J,\qquad |H|\le CN. \tag{5}
$$
Indeed $z k(z)\le R$, the multiplier $1-\theta/(2(1+z))$ is in $[1/2,1]$, and $\sum(q_j-e)^2=Ne(e-1)$, $\sum|w(q_j)|\le2Ne$.

We claim that for some fixed $c>0$,
$$
 D\ge c\sum_{q_j\ge2R} q_j^2-C/N,\qquad
 D\ge cN\quad\text{if }J_0\le\eta N . \tag{6}
$$
First, $\sum(w'-w)(q_j)=N(2-e)\ge0$ exactly. With $d=w-u$,
$$
 u'-u=w'-w+d-d',\qquad
 d-d'=(w-w')(1-k)+w k'.
$$
For $z>0$, $-zk'=k(1-k^{16})\le16(1-k)$. Hence for $z\ge80$,
$$
 d-d'\ge (1-k)\{z^2-(e+2)z+e-16(z-e)\}
 \ge \tfrac12 z^2(1-k).
$$
This is at least $z^2/4$ when also $z\ge2R$. On $[0,80]$, $1-k\le (z/R)^{16}$ and $|k'|\le z^{15}/R^{16}$, so $d-d'\ge-C R^{-16}$. This proves the first bound for $u$ since $N R^{-16}=N^{-1}$, for $R\ge40$.

Next let $G=v-v'$ and $\ell$ be the affine interpolant to $G$ at $0,e$. Its values there are $e/2,-e k(e)/(2(1+e))$. Consequently
$$
 \frac1N\sum\ell(q_j)=\ell(1)=\frac{s}{2}-\frac{k(e)}{2(1+e)}
 \ \ge\ \frac38-\frac2{11}>\frac16 .
$$
Uniformly $|G(z)-\ell(z)|\le C|w(z)|$. On $[0,4]$ this follows from the two zeros and uniformly bounded first derivatives (the first two derivatives of $k$ there are uniformly bounded by the defining formula). The nearer zero is at distance at most $2|w|/e$. For $z\ge4$, $|zk'|\le k$ gives $|G|+|\ell|\le C(1+z)$. Finally,
$$
 \sum |w(q_j)|\le\sqrt{J_0}\left(\sum q_j/k(q_j)\right)^{1/2}
 \le \sqrt{3NJ_0}
$$
since $1/k(z)\le1+z/R$. Choose $\eta>0$ so small that $C\sqrt{6\eta}\le1/12$ with the interpolation constant above. Then $\sum G(q_j)\ge N/12$ whenever $J_0\le2\eta N$. The change in $D$ from $u$ to $h$ is exactly $\theta\sum G$, proving (6). Constants henceforth may depend on this single fixed $\eta$ and cutoff.

## 3. The fields and the pointwise lower bound

A field with the required boundary behavior can be built by starting with $-a P_i$. At $q_j=0$, for $j\ne i$, its $j$-th component is $a(e-q_i)/(Ns)$. Setting $a=1/e$ leaves a deficit exactly proportional to $q_i$. We use one common field to fill this deficit. The cutoff in Section 2 keeps its cost small where its coefficient grows.

When applied to $q$, a scalar profile denotes its vector of coordinate values. Define tangent fields on the nonnegative part of $S_e$ by
$$
 Y=\frac{P h}{J},\qquad X_i=\frac{-P_i+q_iY}{e}. \tag{7}
$$
For fixed regular $N,e$ these extend smoothly to a neighborhood by (5). Since $x\cdot h=J+sH$, the following identities and estimates hold:
$$
 Y_j=\frac{h(q_j)-q_j H/N}{J}-\frac{q_j-1}{Ns},
 \qquad |Y|^2\le R/J,\qquad Y_i\ge-\frac{CR q_i}{J}. \tag{8}
$$
Indeed $h(z)\ge-ez$ and $J\le CNR$. The component $(P_i)_j=\mathbf 1_{i=j}-[1+(q_i-1)(q_j-1)/s]/N$ gives
$$
 (X_i)_j=\frac{1}{Ns}-\frac{\mathbf 1_{i=j}}{e}
 +\frac{1}{e}\left(\frac{q_i(h(q_j)-q_j H/N)}{J}-\frac{q_j}{Ns}\right). \tag{9}
$$
Thus on the face $q_j=0$ the flux along the inward unnormalized gradient is exactly $1/(Ns)$ except for the correction $-1/e$ when $i=j$. This exception multiplies a vanishing component in the Neumann boundary calculation.

We next prove the divergence estimate
$$
 \operatorname{div}Y=-\frac{N-2}{Ns}+\frac{D+E}{J},\qquad |E|\le CR . \tag{10}
$$
The derivative of the denominator needs care even when $J$ is very small. For $f=u$ or $v$ put $B_f(z)=(z-e) f(z)$ and $L_f(z)=B_f'(0)(1-z/e)$. We have
$$
 |B_f'(z)-L_f(z)|^2\le C R\, z(z-e)^2 k(z).\tag{11}
$$
On $[0,4]$, the difference vanishes at $0,e$ since $B_f$ has a double zero at $e$. Its derivative is uniformly bounded, giving a bound $C|w|$ before squaring, sufficient because $k$ is uniformly positive there. On $z\ge4$, $|B_f'|\le C z^2 k$ using $|z k'|\le k$ and $z/(1+z)\le1$. Also $|L_f|\le C z$ and $zk\ge z/(1+z/R)\ge 4/5$. This proves (11) since $zk\le R$ and $z-e\ge z/2$.

The projection annihilates the vector of values of any affine function. Applying it to the derivatives in (11) shows
$$
 |\nabla J_0|+|\nabla J_v|\le C\sqrt{R J_0},
 \qquad |\nabla\theta|\le \frac{C}{N}\sqrt{R J_0}\,\mathbf1_{\{\eta N\le J_0\le 2\eta N\}}.
$$
As $0\le J_v\le J_0/2$, differentiating $J=J_0-\theta J_v$ gives $|\nabla J|\le C\sqrt{R J}$, also in the transition region.

Now $P h=\sum h(q_j)P_j$. From (1) and the product rule,
$$
 \operatorname{div}(P h)
 =\sum P_{jj} h'(q_j)-\langle\nabla\theta,P v\rangle
 -\frac{N-2}{Ns}(J+sH).
$$
Dividing by $J$ and differentiating $1/J$ gives (10) with
$$
 E=\frac{2H}{N}-\sum(1-P_{jj})h'(q_j)
   -\langle\nabla\theta,P v\rangle-\frac{\langle P h,\nabla J\rangle}{J}.
$$
Here $|h'|\le CR$ follows from $zk\le R,\ |zk'|\le k$, and $\sum(1-P_{jj})=2$. The third term is bounded by $CR$ using $|v|\le\sqrt{R J_0}$ and the indicated support of $\nabla\theta$. The fourth term is bounded by $CR$ by (5) and (11). This proves (10).

Fix $i$ and write $t=q_i$. Equations (1) and (10) give the exact cancellation
$$
 e\,\operatorname{div}X_i=-\frac{N-2}{Ns}+Y_i+\frac{t(D+E)}J,
 \qquad e^2|X_i|^2=P_{ii}-2tY_i+t^2|Y|^2 .
$$
Consequently, using (8),
$$
 \begin{aligned}
 \frac{N-4}{Ns}+\operatorname{div}X_i-|X_i|^2
 &\ge \frac{s}{e^2}-\frac{4-2/e}{Ns}
 +\frac{t(D+E)}{eJ}+\frac{e+2t}{e^2}Y_i-\frac{t^2 R}{e^2 J}\\
 &\ge \frac{s}{e^2}-\frac C N
       +\frac{t}{e J}\big[D-C_1 R(1+t)\big].
 \end{aligned}\tag{12}
$$
Here $(1-1/e)/s-1/e^2=s/e^2$. For the second line take a common $L\ge1$ with $E\ge-LR$ and $Y_i\ge-LRt/J$. After factoring out $t/(eJ)$, the losses in the first line are at most
$$
 LR+(1+2t/e)LR+tR/e\le 3LR(1+t).
$$
Crucially, all potentially singular losses have a factor $t$.

If $J_0\le\eta N$, (6) and $t\le\sqrt{2N}$ make the bracket nonnegative for all sufficiently large $N$. Otherwise $J\ge\eta N/2$. For $t\ge K R$ with a sufficiently large fixed $K\ge2$, (6) gives $D\ge ct^2-C/N$, so again the bracket is nonnegative. For $t<KR$, (6) bounds the last term from below by $-C R^3/N$. We conclude that on the entire nonnegative sphere portion, uniformly in $i$,
$$
 \frac{N-4}{Ns}+\operatorname{div}X_i-|X_i|^2
 \ \ge\ \frac{s}{e^2}-C N^{-5/8} . \tag{13}
$$
This includes configurations in which a large fraction of the second moment lies at very few sites.

## 4. Smooth domains and the wall terms

We prove the bound on $U_e$ for regular $e$ before passing to $2$. First $U_e$ is path connected. Some $q_i>e$ since $e$ is the weighted mean of the $q_i$ with strictly positive weights $q_i/N$ and they are not all equal. On a meridian increasing $t=q_i$ up to $1+\sqrt{(N-1)s}$, the remaining coordinates are
$$
 q_j=m(t)+\rho(t)\omega_j,\qquad
 m(t)=\frac{N-t}{N-1},\qquad
 \rho(t)^2=N\left(s-\frac{(t-1)^2}{N-1}\right),
$$
with a fixed unit vector $\omega$ of zero sum, by subtracting the mean on the remaining sites. If already at the pole, no path is needed. Otherwise $m>0$ and $m/\rho$ is increasing for $t>e$, since its logarithmic derivative is
$$
 -\frac1{N-t}+\frac{t-1}{(N-1)s-(t-1)^2}
 =\frac{(N-1)(t-e)}{(N-t)((N-1)s-(t-1)^2)} .
$$
Thus all coordinates stay positive up to the pole. For any two indices the point having both coordinates $1+\sqrt{s(N-2)/2}$ and all others $1-\sqrt{2s/(N-2)}$ lies in $U_e$, with both selected coordinates larger than $e$ since $N-2>2s$. It joins the two poles by these paths.

For $\tau>0$ small take the component containing one fixed pole of
$$
 \{F_\tau<1\}\subset S_e,\qquad F_\tau(q)=\sum_j\exp(-q_j/\tau).
$$
Call it $\Omega_\tau$. The closure lies in $U_e$ since $F_\tau\le1$ forces each summand strictly below one. These components increase as $\tau\downarrow0$ and exhaust $U_e$, since any path in $U_e$ from the pole has positive minimum occupation on its compact image.

On $F_\tau=1$ put $a_j=\exp(-q_j/\tau)$ and $A=\sum_j a_jP_j$. For all sufficiently small $\tau$, $A\ne0$. Otherwise take a subsequential limit of $q,a$ as $\tau\to0$. The limiting weights sum to one and vanish at positive coordinates. But $P a=0$ would mean $a$ is affine in $q$. There must be at least two distinct positive values, since equality of all positive values would force their number to be $N/e$. An affine function vanishing at two values is zero, a contradiction. Thus we have smooth boundaries and by (1) their normal and second form are
$$
 \nu=-A/|A|,\quad |A|\,{\rm II}(b,b)=
 \frac1\tau\sum_j a_j b_j^2+\frac{\sum_j a_j(q_j-1)}{Ns}|b|^2 .
 \tag{14}
$$
Indeed on a level set the second form for the increasing normal is the restricted Hessian divided by the gradient norm, as is seen by differentiating the unit normal.

For fixed regular $N,e$, the last parenthesis in (9) is $O_{N,e}(q_j)$ uniformly, because $J$ has a positive minimum on the compact nonnegative portion and $h(z)/z$ is bounded there. Since $\sum a_j q_j\le N\tau$ by $y e^{-y}\le1$ on $y\ge0$, we have
$$
 \sum_j a_j(X_i)_j\ \ge\ \frac1{Ns}-\frac{a_i}{e}-C_{N,e}\tau .
$$
For any fixed $\gamma>0$ use $\widetilde X_i=(1+\gamma)X_i$. Combining this bound with (14) gives
$$
 |A|\left({\rm II}(b,b)-\sum_i \langle\widetilde X_i,\nu\rangle b_i^2\right)
 \ge \left(\frac1\tau-\frac{1+\gamma}{e}\right)\sum_i a_i b_i^2
 +\left(\frac{\gamma}{Ns}-(1+\gamma)C_{N,e}\tau\right)|b|^2 .
$$
This is nonnegative for all sufficiently small $\tau$. In particular the term on the diagonal of (9) is fully accounted for even where several weights are comparable.

By (3) and (13), for $0<\gamma\le1$ the gap on $\Omega_\tau$ is at least
$s/e^2-C N^{-5/8}-C'_{N,e}\gamma$, since $X_i,\operatorname{div}X_i$ are bounded for fixed regular $N,e$. Restrict any $H^1(U_e)$ function to these domains and pass to the limit in the Poincaré inequality. The unnormalized integrals of the function, its square, its gradient squared, and one all converge by exhaustion. Then let $\gamma\downarrow0$. This proves
$$
 \lambda_N(e)\ge s/e^2-C N^{-5/8}
 \quad(7/4\le e<2,\ N/e\notin\mathbb Z,\ N\ge N_0). \tag{15}
$$
No uniformity of the rounding scale in $N,e,\gamma$ was used.

## 5. The exact critical energy and the full form domain

Keep $N$ fixed and let regular $e$ increase to $2$. The dilation $q\mapsto\mathbf1+\sqrt{s}(q-\mathbf1)$ maps $S_2$ onto $S_e$. The preimages of $U_e$ decrease to the nonnegative part of $S_2$, differing from $U_2$ only by null walls in the limit. For any smooth function on $S_2$ transport it to $S_e$ by inverse dilation. The normalized area integrals pull back to normalized integrals on the preimages, and gradient squared acquires the factor $1/s$. Bounded convergence in (15) now gives the critical inequality on restrictions of smooth functions.

We verify density in the precise space asked for. Dependence of the face gradients at $q$ would give a nonzero vector supported on the zero coordinates in $\ker P=\operatorname{span}\{\mathbf1,q\}$. As in the argument for $A$, this is possible only if all positive coordinates are equal, hence all equal to $2$. The exceptional set $B$ is therefore empty for odd $N$ and finite for even $N$. At every other point the active coordinates can be included in a smooth chart by the inverse function theorem. In this chart the open portion is an orthant locally.

For $f\in H^1(U_2)$ first take bounded truncations. These converge in $H^1$ by the Sobolev chain rule and dominated convergence (equivalently use smooth truncations agreeing with the identity on increasing intervals and having uniformly bounded derivatives). For a bounded truncation, multiply by a smooth cutoff zero in balls of radius $r$ about $B$ and one outside radius $2r$, of gradient at most $C_N/r$. The squared norm cost of the term differentiating the cutoff is $O_{N,f}(r^{N-4})$, since the ambient spherical dimension is $N-2$. The other errors vanish by absolute continuity of the integrals. Such cutoffs are obtained from a fixed smooth radial cutoff in charts. The remaining support on the closure is compact away from $B$. A finite partition of unity reduces to the orthant charts and interior charts. Reflect each localized function evenly across every coordinate wall, mollify and restrict. Reflection preserves local $H^1$ by one-dimensional reflection on almost every coordinate line, and mollification converges in $H^1$ by translation continuity for each weak derivative. Supports can be kept inside the charts by first localizing in smaller boxes. Extending the smooth pieces by zero and summing proves density. Thus the limiting inequality holds on all of $H^1(U_2)$, proving the asserted lower bound at $e=2$.

## 6. A matching upper bound

The upper bound and the exponential trial family already appear in [6]. This direction also follows from the one-site limit of Chatterjee [3, Theorem 1.1] with truncated test functions. We give a direct argument that supplies uniform integrability for exponential tests.

Let $A_m(S,T)$ denote the density obtained by mapping orthant Lebesgue measure to the two sums $\sum q_i=S,\ \sum q_i^2=T$. Taking the diagonal coordinate $S/\sqrt m$ and using polar coordinates of radius $r=(T-S^2/m)^{1/2}$ in its orthogonal complement gives
$$
 A_m(S,T)=\frac{r^{m-3}}{2\sqrt m}
 \int_{\mathbb S^{m-2}}\mathbf1_{\{(S/m)\mathbf1+r\omega\ge0\}}\,d\omega ,
$$
where the unit sphere lies in the zero-sum subspace. Thus the measure at a fixed pair with $r>0$ is surface area divided by $2r\sqrt m$. For $m>3$ this density is continuous, including extension by zero for $T\le S^2/m$. Indeed for positive radius the individual equality walls are null, and at radius zero the prefactor vanishes. The same continuity holds with a bounded continuous test of one coordinate inserted.

Let $p_m(S,T)=e^{-S} A_m(S,T)$, the joint density of the sums for independent rate-one exponentials. Integrating one coordinate first and comparing with the polar formula gives the critical one-coordinate density on $z\ge0$
$$
 f_N(z)=e^{-z}\frac{p_{N-1}(N-z,2N-z^2)}{p_N(N,2N)} . \tag{16}
$$
This holds at the stated pair since the two integrals with any bounded continuous test agree almost everywhere in the sums and are continuous near the pair (the first coordinate is bounded there by the square root of the second sum).

For $Z$ a rate-one exponential let $U=(Z-1,Z^2-2)$, with covariance
$\Sigma=\left(\begin{smallmatrix}1&4\\4&20\end{smallmatrix}\right)$ by $\mathbb E Z^j=j!$. Write $\psi(a,b)=\mathbb E\exp(i(a,b)\cdot U)$. We show
$$
 \sup p_m\le C/m,\qquad
 p_m(m+y_1,2m+y_2)\sim (4\pi m)^{-1}
 \quad\text{for each fixed }y,\quad m\to\infty. \tag{17}
$$
For $B=\max(|a|,|b|)$ large and $|b|\ge\sqrt B$, remove an interval of radius $|b|^{-1/2}$ about the stationary point of $az+bz^2$, costing at most $2|b|^{-1/2}$ in the integral. On each remaining interval the phase derivative is monotone, of modulus at least $2\sqrt{|b|}$. Integration by parts bounds the integral by $C/\sqrt{|b|}$, since the amplitude has supremum and total variation at most one and the reciprocal phase derivative has variation bounded by its supremum there. For $|b|<\sqrt B$, restrict to $0\le z\le\sqrt B/4$ at exponentially small cost. The same argument now uses derivative of modulus at least $B/2$. Thus $|\psi|\le C(1+B)^{-1/4}$ and $|\psi|^9$ is integrable in two dimensions. Away from any ball about zero, the supremum of $|\psi|$ is strictly less than one by continuity, decay and the impossibility of a nonconstant quadratic phase being constant modulo $2\pi$ on an interval. Near zero the finite third absolute moment gives
$\psi(t)=1-t^\top\Sigma t/2+O(|t|^3)$, hence $|\psi(t)|\le\exp(-c|t|^2)$ there by positive definiteness.

Fourier inversion of $\psi^m$ now gives (17). Explicitly the integral outside the small ball is exponentially small by extracting the supremum to the power $m-9$. Inside, scale $t=w/\sqrt m$, gaining $1/m$, and dominate by $\exp(-c|w|^2)$ for all $y$. For fixed $y$ the rescaled integrand $\psi(w/\sqrt m)^m e^{-iw\cdot y/\sqrt m}$ tends to $\exp(-w^\top\Sigma w/2)$. Its integral times $(2\pi)^{-2}$ equals $1/(2\pi\sqrt{\det\Sigma})=1/(4\pi)$. Inversion here can also be seen by multiplying by a Gaussian factor tending to one, which convolves the continuous density with a Gaussian approximate identity.

Consequently $f_N(z)\to e^{-z}$ and $f_N(z)\le C e^{-z}$ for large $N$. For $0<a<1/2$ use $F(q)=\exp(a q_1)$, smooth on the compact sphere at each $N$. By (1), $|P_1|^2\to1$ at each fixed $q_1$ and it is bounded by one on the support. Dominated convergence gives
$$
 \lim_{N\to\infty}\frac{\int|\nabla F|^2\,d\mu_N}{\operatorname{Var}_{\mu_N} F}
 =\frac{a^2/(1-2a)}{1/(1-2a)-1/(1-a)^2}=(1-a)^2.
$$
First take the limsup of the gap, then let $a\uparrow1/2$. Together with Section 5 this proves the theorem. $\square$

## Context and references

The $16N^{1/3}$ scale in [1, Remark III.3, (8), (77)–(80)] comes from choosing a deep cap with sufficiently subcritical slices and then comparing weights in a transport argument. That comparison pays a factor of order $\exp(T)$ up to powers of $N$. It does not give a trial function with a small quotient. The restricted-gap argument in [6] treats any prescribed $o(\sqrt N)$ coordinates and already yields the unrestricted limsup. The earlier numerical interpretation in [2, §7] suggested a vanishing gap at the threshold. The analysis above establishes the critical gap $\lim_{N\to\infty}\lambda_N(2) = 1/4$ and its unrestricted lower bound $\lambda_N(2) \ge 1/4 - C N^{-5/8}$ in the occupation metric. The mass-transfer dynamics of [4] and the general ensemble results in [5] provide physical background.

1. C. Arezzo and A. Scardicchio, *An entropic barrier to equilibration in the discrete nonlinear Schrödinger equation: Rigorous bounds for the microcanonical Brownian motion*, [arXiv:2611.02025v1](https://arxiv.org/abs/2611.02025v1), 1 November 2026. See also §V A on the single-field method and §VII on approximation at exceptional energies.
2. C. Arezzo, F. Balducci, R. Piergallini, A. Scardicchio and C. Vanoni, *Localization in the Discrete Non-Linear Schrödinger Equation and geometric properties of the microcanonical surface*, [arXiv:2102.10298v3](https://arxiv.org/abs/2102.10298v3).
3. S. Chatterjee, *A note about the uniform distribution on the intersection of a simplex and a sphere*, [arXiv:1011.4043v3](https://arxiv.org/abs/1011.4043v3), Theorem 1.1 and §5.
4. G. Gotti, S. Iubini and P. Politi, *Relaxation dynamics and finite-size effects in a simple model of condensation*, [arXiv:2301.07546v1](https://arxiv.org/abs/2301.07546v1).
5. K. Nam, *Large deviations and localization of the microcanonical ensembles given by multiple constraints*, [arXiv:1809.04138v3](https://arxiv.org/abs/1809.04138v3), especially (1.9) and the following discussion.
6. X. Zhang and Z. Cui, [Physics Commons proposal 1843](https://github.com/OpenRSI-Foundation/physics-commons/issues/1843), including the pinned notes [A sharp restricted gap at the critical energy](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/3a6411856246bacafc82e2407d3c9881240f7804/critical/cylinders.md), [Uniform two-constraint density estimate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/3a6411856246bacafc82e2407d3c9881240f7804/critical/tilt.md) and [Why the fixed supercritical argument does not decide criticality](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/3a6411856246bacafc82e2407d3c9881240f7804/critical/condensed.md).
