# Can pressure drag diagnose a departure from a sphere?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. Research note for review, 26 December 2026.

## The question

A smooth bounded convex solid $K$ with nonempty interior in three dimensions is invariant under all signed coordinate permutations, in some centered Cartesian frame. In an otherwise quiescent unbounded fluid of viscosity one it translates with unit velocity. Denote its pressure and viscous shear contributions to the resisting force by $P$ and $S$, and its inviscid translational added mass **divided by displaced fluid mass** by $a$. These are scalars by symmetry. We use the steady no-slip Stokes problem for the force and the exterior Neumann problem for added mass, defined on the next page.

**Is $P-aS\ge0$ for every such body, with equality only on balls?**

This formulation does not divide by a possibly small shear force. The body may have flat points; smooth means $C^\infty$. No corners, container walls, slip law or finite-Reynolds correction are included.

## Partial result

Write the boundary as $r=1+t f(\omega)$, $\omega\in S^2$, for a fixed smooth real function with the same symmetry. Write $f_l$ for its degree-$l$ spherical harmonic part. With ordinary sphere area in the norm we obtain
$$
 P-aS=\frac32 t^2\sum_{l\ge4}
 \frac{(l-1)(l-3)(2l-1)}{2l+1}\|f_l\|_2^2+O_f(|t|^3). \tag{1}
$$
Thus the sign is strict on every fixed nonconstant ray of sufficiently small nonzero deformations. We prove the formula first on finite sums and explain the extension to smooth directions. Interpolation further gives a full local result for shapes close in $H^{16}$ after scaling. The argument gives no global sign.

For ellipsoids Long and Zhang [1] give an identity using the same added-mass normalization. Among bodies with the imposed symmetry the only ellipsoids are balls. The proposed inequality away from those bodies is our question.

\newpage

# 1. Conventions

Let $E=\mathbb R^3\setminus K$, $\Gamma=\partial K$, $n$ directed from the body into the fluid and $V=|K|$. For unit coordinate vectors $e_i$ use the decaying solutions
$$
 \begin{aligned}
 \Delta u_i&=\nabla p_i,\qquad \nabla\cdot u_i=0
       &&\text{in }E,& u_i&=e_i &&\text{on }\Gamma,\\
 \Delta\varphi_i&=0 &&\text{in }E,&
 \partial_n\varphi_i&=-n_i &&\text{on }\Gamma .
 \end{aligned}
$$
Here $n_i=n\cdot e_i$. Take zero pressure at infinity. We use the usual finite-energy exterior solutions; there is no imposed rotation. Put $\Sigma_i=-p_i I+\nabla u_i+(\nabla u_i)^\top$ and define
$$
 \begin{aligned}
 3P&=\sum_i\int_\Gamma p_i n_i\,dA,\qquad
 3R=-\sum_i\int_\Gamma e_i\cdot\Sigma_i n\,dA,\qquad S=R-P,\\
 3Va&=\sum_i\int_E|\nabla\varphi_i|^2
      =\sum_i\int_\Gamma\varphi_i n_i\,dA .
 \end{aligned} \tag{2}
$$
The sign in the last formula uses exterior-domain outward normal $-n$. The negative of $\varphi_i$ is the potential for unit body velocity $e_i$, giving the same kinetic energy. On a translating wall the velocity is constant, so tangential derivatives vanish. Incompressibility implies $n\cdot\partial_n u_i=0$. Hence the nonpressure traction is tangential.

## Why only traces?

Under any signed permutation $Q$, the solutions for body velocity $Qe_i$ are obtained by transforming the coordinates and vector components. Each response matrix therefore commutes with the group. Individual sign reversals kill the off-diagonal entries and permutations equalize the diagonals. The trace divided by three equals the response along any one axis.

Lengths scaled by $b$ multiply $P,S$ by $b$ and leave $a$ unchanged. For the unit ball one has $P=2\pi$, $S=4\pi$, $a=1/2$. We will separate the two effects by computing $P-R/3$ and $a-1/2$ independently.

\newpage

# 2. Energy and an analytic perturbation argument

Here we justify Taylor expansion without assuming that a harmonic expansion of the physical solution converges beyond its boundary. This argument also gives a way of computing each force by volume integrals.

For a divergence-free decaying extension $v$ with boundary value $g$, integration by parts gives
$$
 -\int_\Gamma g\cdot\Sigma_i n\,dA=2\int_E D(v):D(u_i),\qquad
 D(v)=(\nabla v+\nabla v^\top)/2 .
$$
Taking $g=e_i$ gives the resistance component. Taking $g=n_i n$ gives precisely the pressure component, by the vanishing normal viscous stress on the translating wall. Each of these data has zero net flux by the divergence theorem.

## Moving the domain to a fixed one

For a small $C^4$ radial change $h$, use a smooth radial cutoff and the map $\Psi(r\omega)=(r+\chi(r)h(\omega))\omega$, $\chi=1$ near 1 and zero from 2 onwards. For the vector problem push a reference field $v$ forward by the Piola formula
$$
 u(\Psi(x))=D\Psi(x)v(x)/\det D\Psi(x).
$$
This preserves divergence and flux by change of variables in the weak divergence identity. The boundary data pulled back by the inverse formula depend analytically on $h$ in $C^2$: the normal is $(\omega-\nabla_S h/(1+h))$ divided by its length. Matrices, determinants, inverses and square roots here have uniformly convergent local power series. For scalar potentials use ordinary composition.

On the reference exterior use the norm $\|\nabla v\|_2$ with decay at infinity, i.e. the homogeneous energy completion of compactly supported fields smooth up to the boundary. Local $L^2$ norms and the boundary trace are controlled by it: integrate from infinity on each ray using Cauchy–Schwarz with radial weight $r^2$. In particular the coefficients of the transformed bilinear forms, including terms with undifferentiated fields supported in a fixed annulus, are analytic in bounded form norm.

\newpage

# 3. Lifting the data and controlling remainders

For clarity, a bounded solenoidal lifting on the reference sphere can be written explicitly. Split the reference trace as $g=g_r\omega+g_T$, with $\int g_r=0$. In $1\le r\le 2$ choose smooth radial functions $a_0,b_0$ supported away from 2, with $a_0(1)=1,b_0(1)=0,\int_1^2 r b_0(r)\,dr=1$. Set $A_0=\int_1^2 r a_0(r)\,dr$. Solve on the sphere
$$
 \Delta_S q=g_r-A_0\operatorname{div}_S g_T,\qquad \int q=0.
$$
The spherical harmonic expansion gives a bounded solution operator from $L^2$ mean-zero right sides to $H^2$. Set
$$
 \begin{aligned}
 v_T(r)&=a_0(r)g_T+b_0(r)\nabla_S q,\\
 r^2v_r(r)&=g_r-\int_1^r s\operatorname{div}_S v_T(s)\,ds .
 \end{aligned}
$$
These components have the prescribed trace, satisfy the divergence equation and vanish near 2. Their energy is bounded by $C\|g\|_{C^2}^2$ using the displayed Laplace equation in $v_r$.

## The solution operator

Subtract the lift for the velocity. On solenoidal zero-trace fields the form $2\int |D(v)|^2$ at the sphere equals $\int|\nabla v|^2$ by integration by parts, or Fourier transform of the zero extension. The transformed form remains coercive for small $h$, with analytic inverse by the convergent operator Neumann series. Thus the velocities in reference variables are analytic in energy norm. The two traction pairings in Section 2 are analytic too. The Neumann equation for the potentials uses the coercive scalar Dirichlet form and the analytic functional $\int_\Gamma n_i v\,dA$ after pullback. This proves the same property for $a$.

Consequently a quadratic expansion with remainder $O(\|h\|_{C^4}^3)$ holds in a neighborhood of zero. To identify the coefficients it suffices to use finite harmonic sums and then density for smooth directions. For these finite sums we construct Stokes fields with wall mismatch $O_f(t^3)$ in $C^2$. The difference field has that order in energy by the lifting estimate. Its total traction pairing is therefore of the same order. For its pressure pairing also use
$$
 n\cdot\partial_n u=-\operatorname{div}_\Gamma u_T
                   -(\operatorname{div}_\Gamma n)u_n
$$
on the wall, from incompressibility. The correction between pressure and normal stress is then of order $O_f(t^3)$ too.

\newpage

# 4. A surface product calculation

The constant part of the shape can be removed by rescaling, so take $f$ mean zero. By invariance under sign changes all odd degrees vanish; a quadratic invariant under sign changes and permutations is a multiple of $|x|^2$ and its harmonic part is zero. Hence only $l\ge4$ occur.

For a real harmonic $f_l$ on the sphere let $H_l(x)=r^l f_l(\omega)$ and $g_i=\omega_i$. The lower and upper harmonics of $g_i f_l$ are
$$
 A_i=\partial_i H_l|_{r=1}/(2l+1),\qquad B_i=g_i f_l-A_i
$$
of degrees $l-1,l+1$. Indeed $x_i H_l-|x|^2\partial_i H_l/(2l+1)$ is harmonic by taking the Laplacian. Euler homogeneity and integration give
$$
 \begin{aligned}
 \sum_i g_i A_i&=\frac{l}{2l+1} f_l,&
 \sum_i\|A_i\|^2&=\frac{l}{2l+1}\|f_l\|^2,\\
 \sum_i g_i B_i&=\frac{l+1}{2l+1} f_l,&
 \sum_i\|B_i\|^2&=\frac{l+1}{2l+1}\|f_l\|^2 .
 \end{aligned} \tag{3}
$$
For example $\sum_i\|A_i\|^2=\sum_i\langle A_i,g_i f_l\rangle$ by orthogonal projection. After summing over $i$, products from different input degrees are orthogonal even if their output degrees agree: in a common output space replace the second projection by $g_i f_{l'}$ before using (3).

The surface product rule then gives
$$
 \nabla_S f_l\cdot\nabla_S g_i=(l+1)A_i-l B_i . \tag{4}
$$
We use ordinary $L^2(S^2)$ with total area $4\pi$ throughout. Subscripts on $A_i,B_i$ label axes; the input degree is understood.

\newpage

# 5. Added mass to second order

Write $R_t(\omega)=1+t f(\omega)$ for the radial graph. The ball solution $\varphi_{i0}=g_i/(2r^2)$ remains harmonic outside the perturbed boundary. Completing the gradient square with it in (2) gives the exact formula
$$
 3V a=4\pi-\frac12\int_{S^2} R_t^{-3}\,d\omega
      +\sum_i\int_E|\nabla(\varphi_i-\varphi_{i0})|^2.
$$
Indeed $\int_\Gamma\sum_i n_i\varphi_{i0}=2\pi$ by the flux of $x/(2r^3)$, and $\sum_i|\nabla\varphi_{i0}|^2=3/(2r^6)$.

Subtract $3V/2=\frac12\int R_t^3$. The explicit geometric terms yield $-\frac92 t^2\|f\|^2+O_f(t^3)$. For the residual energy it suffices to compute the first correction $\varphi_{i1}$. Expanding the normal condition gives
$$
 \partial_r\varphi_{i1}|_{r=1}
 =-3f g_i+\tfrac32\nabla_S f\cdot\nabla_S g_i .
$$
Here $n=\omega-t\nabla_S f+O_f(t^2)$ contributes both through the original potential and through $-n_i$. A degree $j$ trace extends harmonically by $r^{-j-1}$ so the corresponding radial derivative is $-(j+1)$ times the trace. For input $f_l$ the correction trace is
$$
 -\tfrac32\,\frac{l-1}{l}A_i+\tfrac32 B_i .
$$

For finite sums the displayed extension gives boundary residual $O_f(t^2)$ in the original coordinates. Section 3 therefore bounds the energy norm error by $O_f(t^2)$. The coefficient of $t^2$ in the residual energy is its unit-sphere calculation, since the shifted shell costs $O_f(|t|^3)$ after multiplying by $t^2$. Weight the squared traces by $j+1$ and use (3). Together,
$$
 3V(a-\tfrac12)=
 \frac94 t^2\sum_l\frac{(l-1)(2l-1)}{2l+1}\|f_l\|^2+O_f(|t|^3), \tag{5}
$$
since $[(l-1)^2+(l+2)(l+1)]/(2l+1)-2=(l-1)(2l-1)/(2l+1)$.

\newpage

# 6. Exterior Stokes modes

We need solutions on the sphere with arbitrary finite harmonic velocity data. For a scalar spherical harmonic $Y$ of degree $j\ge1$, write the poloidal field as
$$
 u=U(r)Y\omega+W(r)\nabla_S Y,\qquad p=\Pi(r)Y .
$$
The decaying solutions used here are
$$
 \begin{aligned}
 U&=A r^{-j}+B r^{-j-2},\\
 W&=\frac{(2-j)A r^{-j}-j B r^{-j-2}}{j(j+1)},\\
 \Pi&=\frac{2(2j-1)}{j+1}A r^{-j-1}.
 \end{aligned} \tag{6}
$$
The constants $A,B$ specify the radial and gradient data independently. For verification, zero divergence is $(r^2U)'=j(j+1)rW$. Put $\mathcal D=\partial_r^2+(2/r)\partial_r-j(j+1)/r^2$. The two Laplacian components are
$$
 \mathcal D U-2U/r^2+2j(j+1)W/r^2,\qquad
 \mathcal D W+2U/r^2,
$$
equal to $\Pi'$ and $\Pi/r$ by substitution. The toroidal trace $\omega\times\nabla_S Y$ extends by $r^{-j-1}$ with zero pressure. This follows from commuting rotations with the scalar Laplacian. A degree-zero radial trace extends by $r^{-2}\omega$ with zero pressure.

These modes span finite smooth polynomial traces: resolve radial and tangential parts and invert the surface Laplacian on the surface divergence and curl of the tangential part. There is no harmonic one-form on the sphere. In particular, purely tangential boundary data $b\nabla_S Y$ give $A=-B=j(j+1)b/2$ and pressure trace $j(2j-1)bY$.

The translating ball uses $Y=g_i$, $A=3/2,B=-1/2$. Thus $p_{i0}=3g_i/(2r^2)$, $\partial_r u_{i0}|_1=-\tfrac32\nabla_S g_i$. The pressure traction is $3g_i\omega/2$ and the resisting shear is $\tfrac32\nabla_S g_i$ at the sphere.

\newpage

# 7. Remove the unknown second-order pressure

For an exterior combination of the modes in Section 6, the pressure force vector through the unit sphere is exactly one third of the total resisting force. Only $j=1$ poloidal modes contribute to either integral: for the pressure this follows by orthogonality, and for the total force by evaluating at infinity, since stresses decaying faster than $r^{-2}$ contribute zero. For the degree-one poloidal term the $B$ contribution vanishes at infinity. The ratio for $A$ follows by linearity from the translating ball just computed in all three directions.

## Matching the moving boundary

For finite $f$, construct the decaying fields
$u_i^{\rm app}=u_{i0}+t u_{i1}+t^2u_{i2}$ with the corresponding pressures using (6) and the other modes of Section 6. Match the constant boundary velocity by prescribing at $r=1$
$$
 u_{i1}=\tfrac32 f\nabla_S g_i,\qquad
 u_{i2}=-f\partial_r u_{i1}-\tfrac12 f^2\partial_r^2 u_{i0}.
$$
These data are finite. Taylor expansion gives $C^2$ mismatch $O_f(|t|^3)$ on the perturbed surface. For completeness a radial flux term, if needed for the mismatch in the lifting argument, can be subtracted explicitly as a multiple of $r^{-2}\omega$, a bounded energy solution outside the perturbed shape. Its coefficient is bounded by the mismatch norm.

The approximate total force is unchanged between any enclosing surfaces, by stress conservation away from the origin. Subtract its one-third pressure contribution through the unit sphere from the pressure integral over $\Gamma$. The difference is the integral of the pressure gradient over the signed shell. Since $\sum_i\partial_i p_{i0}=0$ away from zero, it follows from the error estimate of Section 3 that
$$
 3(P-R/3)=t^2\int_{S^2}f\sum_i\partial_i p_{i1}\,d\omega+O_f(|t|^3). \tag{7}
$$

For a signed shell no nesting assumption is required: apply the divergence theorem between each surface and a small common interior sphere. All fields integrated through the unit sphere here are the explicit approximate fields, defined on the punctured space.

\newpage

# 8. The pressure coefficient

For input $f_l$, let $Y$ denote $A_i$ or $B_i$ from Section 4 and $j=l-1$ or $l+1$ respectively. The coefficient of $\nabla_S Y$ in the gradient sector of $u_{i1}$ is
$$
 b_j=\frac{3}{2}\frac{\nu_j}{j(j+1)},\qquad
 \nu_j=\frac{j(j+1)+2-l(l+1)}2 .
$$
To see this project $f_l\nabla_S g_i$ onto a gradient of degree $j$ and integrate by parts, or use
$\operatorname{div}_S(f_l\nabla_S g_i)=\nabla_S f_l\cdot\nabla_S g_i-2f_lg_i$.
By (6) the pressure is $j(2j-1)b_j r^{-j-1}Y$. The integral of $\partial_i(r^{-j-1}Y)$ at $r=1$ against $f_l$ equals
$$
 (\nu_j-j-1)\int_{S^2}f_l g_i Y\,d\omega.
$$
Indeed its normal derivative contributes $-(j+1)g_iY$ and the tangential part $\nabla_S g_i\cdot\nabla_S Y$ gives $\nu_j$ by the surface product rule. For a different testing degree $l'$ the same formula holds with $\nu_j$ adjusted to that degree; summation over $i$ then kills the cross term as in (3).

For $j=l+1$ we have $\nu_j=l+2$ and the integrated derivative vanishes. For $j=l-1$ the two factors are $1-l$ and $1-2l$. Thus (7) becomes
$$
 3(P-R/3)=\frac32 t^2\sum_l
 \frac{(2l-3)(l-1)(2l-1)}{2l+1}\|f_l\|_2^2+O_f(|t|^3). \tag{8}
$$

## Combining terms

Use $P-aS=\tfrac32(P-R/3)-(a-\tfrac12)S$.
At the ball $S/(3V)=1$, whereas (8) is a **trace**. If $C_P,C_M$ denote the full right-hand quadratic coefficients of (8) and (5), respectively, the desired single-axis coefficient is $C_P/2-C_M$. Thus for each mode it is
$$
 \frac34\frac{(l-1)(2l-1)}{2l+1}[(2l-3)-3],
$$
which gives (1). Density of finite symmetry-averaged sums in smooth directions and Section 3 extend the coefficient calculation to smooth $f$.

\newpage

# 9. Check by surface shear

Here is a second derivation for finite modes. Set $T_i=-\partial_n u_i$, $d_i=\varphi_i-a x_i$ on $\Gamma$. Translation makes $T_i=n\times(\nabla\times u_i)$ tangential. Integrating $\int_E\nabla\varphi_i\cdot\nabla p_i$ by parts first with the harmonic potential, then with $\nabla p_i=-\nabla\times(\nabla\times u_i)$, gives $\int_\Gamma p_i n_i=\int_\Gamma T_i\cdot\nabla_\Gamma\varphi_i$ as in [1]. Therefore
$$
 \begin{aligned}
 3(P-aS)&=\sum_i\int_\Gamma (T_i-\tfrac32\nabla_\Gamma x_i)
                         \cdot\nabla_\Gamma d_i\\
 &\quad+\tfrac32\sum_i\int_\Gamma(\operatorname{div}_\Gamma n-2)n_i d_i .
 \end{aligned} \tag{9}
$$
Use $-\Delta_\Gamma x_i=(\operatorname{div}_\Gamma n)n_i$ and $\sum_i\int_\Gamma n_i d_i=0$ from (2). All products now have two factors vanishing at the sphere.

By (5) the first variation of $a$ vanishes. The first variation of $d_i$ for degree $l$ is
$$
 d_i^{(1)}=-\tfrac32 (2l-1)A_i/l
$$
by Section 5, including evaluation at the moved boundary. The curvature variation is $-(\Delta_S+2)f_l$ by differentiating the normal and metric. The tangential part of the first variation of $T_i-\tfrac32\nabla_\Gamma x_i$ is
$$
 -(\partial_r u_{i1})_T-\tfrac92 f_l\nabla_S g_i-\tfrac32 g_i\nabla_S f_l,
$$
using the ball solution and $n^{(1)}=-\nabla_S f_l$. These first-order identities for finite modes also follow by differentiating the explicit approximate solutions: the boundary residuals are of higher order in every fixed smooth norm, so the smooth-boundary elliptic estimates on a fixed collar after pullback preserve that order for the first derivative traces.

\newpage

# 10. Sign and uniform local statement

Against a degree-$j$ gradient the radial derivative of a purely tangential poloidal mode acts by $-2j$ by (6). For $j=l-1$, testing $f_l\nabla_S g_i$ and $g_i\nabla_S f_l$ against $\nabla_S A_i$ gives factors $1-l$ and $l^2-1$ times $\|A_i\|^2$ respectively. For the latter use $\nabla_S(f_lg_i)$ and subtract the former. Toroidal modes are orthogonal to gradients. Using (3) in (9), the coefficient per $\|f_l\|^2$ of the **single-axis** gap is
$$
 -\frac34\frac{2l-1}{2l+1}
 \left[l(l+1)-2+(2l-5)(1-l)-(l^2-1)\right],
$$
which agrees with (1). Cross terms vanish after summation by (3), as before.

## Uniformity in a smooth neighborhood

Normalize the mean radius to one by dilation, writing the radial graph as $1+h$. Assume smoothness and the imposed symmetry. Then $h$ contains only degrees $l\ge4$. The weights in (1) divided by $1+l(l+1)$ have positive infimum and finite supremum on these degrees by the explicit formula. Thus the quadratic term is bounded above and below by positive constants times $\|h\|_{H^1(S^2)}^2$.

From Section 3 the remainder in the shape functional is bounded by $C\|h\|_{C^4}^3$ for small $C^4$ norm. Sphere Sobolev embedding and interpolation give
$$
 \|h\|_{C^4}^3\le C\|h\|_{H^6}^3
 \le C'\|h\|_{H^1}^2\|h\|_{H^{16}} .
$$
Consequently there are positive constants $\delta,c_0,C_0$ such that
$$
 c_0\|h\|_{H^1}^2\le P-aS\le C_0\|h\|_{H^1}^2
 \qquad\text{if }\|h\|_{H^{16}}\le\delta .
$$
We make no claim of optimal smoothness. The local control does not give a global inequality by rescaling: the normalization already fixed the mean radius. Large deformations, and even small low-order perturbations without high derivative control, are not covered by this conclusion.

\newpage

# 11. A global comparison available for one factor

The classical lower bound for the mean added mass has a direct proof here. We include it to separate a global geometric fact from the proposed force inequality. Let $W$ denote the Newtonian potential of the uniform solid, normalized by $-\Delta W={\bf1}_K$ in the whole space and decay at infinity. Put
$$
 D=\int_K|\nabla^2 W+I/3|_F^2 .
$$
By Plancherel, the full-space integral of the squared Hessian equals $V$ (sum the squared symbols $\xi_i\xi_j/|\xi|^2$). The interior trace is $-1$, so
$$
 \int_E|\nabla^2 W|_F^2=2V/3-D .
$$
Use $-\partial_i W$ as tests for the exterior Neumann problems. Their boundary pairings sum to $-\int_\Gamma n\cdot\nabla W=V$, using continuity of the gradient. Cauchy–Schwarz gives
$$
 V^2\le 3Va(2V/3-D),\qquad a\ge\frac{1}{2-3D/V}.
$$
In particular $a\ge1/2$. For equality the interior Hessian must be $-I/3$ and the gradient at the center vanishes by symmetry. Take the smallest centered ball containing the body. Its interior potential has the same gradient $-x/3$ as the body's. At a point of contact with this ball, a missing set of positive volume inside it would exert strictly inward radial attraction, contradicting equality of the gradients there. This proves strictness on nonballs.

## Consequence for any affirmative answer

The total drag $R$ is strictly positive by the dissipation identity. The proposed inequality is equivalent to $P/R\ge a/(1+a)$ since $(1+a)P-aR=P-aS$. An affirmative answer would in particular imply that pressure accounts for strictly more than one third of the total on every nonspherical member of this class. The bound for $a$ by itself does not show that. It makes the required pressure fraction larger for nonspherical shapes.

\newpage

# 12. Numerical and literature checks

For $f=\sum_i\omega_i^4-3/5$ the degree is four: homogenize the constant using $r^4$ and apply the Laplacian. The sphere mean of $f^2$ is $16/525$ from the eighth moments $1/9$ and $1/105$ for $\omega_1^8$ and $\omega_1^4\omega_2^4$. Equation (1) predicts the coefficient $32\pi/75\simeq1.340413$. An exterior point-source fit using all signed permutations gives the following centered estimates of this coefficient. Here $n$ denotes the number of nodes per patch coordinate for the source positions.
$$
\begin{array}{c|rr}
 |t|&n=8&n=10\\\hline
 0.04&1.338565&1.338564\\
 0.02&1.339952&1.339951\\
 0.01&1.340296&1.340297
\end{array}
$$
The check evaluates $[D(t)+D(-t)-2D(0)]/(2t^2)$ with $D(t)=P-aS$ on this page only. We also tried a quartic unit ball and a smooth approximation to a body with more pointed axes. Estimates remained positive, but larger wall residuals on those shapes make them weaker tests. These computations are diagnostics; there is no numerical enclosure here.

## References

[1] T. Long and J. Zhang, [Why does added mass govern viscous-force partitioning on ellipsoids?](https://arxiv.org/pdf/2612.39044v1), December 2026. See (2.6)–(2.9) for the auxiliary potential and common shear weighting, Section 3 for ellipsoids and Appendix C for composite spheroids. We use the opposite sign to fluid-on-body force to report resistance.

[2] M. Nabil and A. Nourhani, [Revisiting Brenner's method for Stokes resistance of a deformed sphere](https://doi.org/10.1017/jfm.2024.610) (2024), on expansions about a reference sphere. We use elementary exterior modes and a signed-shell comparison to distinguish pressure from total resistance.

The attached guide describes the numerical controls and search scope. This problem is about no-slip translation. It does not ask whether all possible applied shear distributions give equal force ratios.
