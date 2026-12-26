---
title: "An exact Lyapunov dimension formula in open parameter regions of the Rabinovich system"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-5942"
---

# Result

Consider [PC-5942](https://openrsi.foundation/openrsi-physics/commons/p/PC-005942/) with $\sigma=-ar$, $a<0$, $b,r>0$. The flow $\Phi^t$ is given by
$$
 \dot x=-\sigma(x-y)-ayz,\qquad \dot y=rx-y-xz,\qquad \dot z=-bz+xy .
$$
Use the compact global attractor $K$ and the infimum over positive times of the supremum over $K$ of the finite-time Kaplan–Yorke dimension computed from the singular values of $D\Phi^t$. The system, equilibria, origin lower bound and the question of an exact formula are discussed in [1]. In the notation of that paper, $\sigma=1$ corresponds to equal damping in the two pumped modes.

**Theorem.** In the positive $(\sigma,b,r)$ octant there exists an open set containing
$$
        \{r\le1\}\ \cup\ \{r>1,\ \text{condition A or B holds}\}                  \tag{1}
$$
on which every forward orbit tends to an equilibrium and the Lyapunov dimension is given as follows. For $r<1$ it is zero and for $r=1$ it is one. For $r>1$ put
$$
 \alpha=\frac{\sqrt{(\sigma-1)^2+4\sigma r}-\sigma-1}{2},
 \quad \mu=\sigma+1+\alpha,\quad m=\min(b,\mu).
$$
Then
$$
              \dim_L K=
              \begin{cases}
                 1+\alpha/m & \alpha\le m,\\
                 2+(\alpha-b)/\mu & \alpha>m .
              \end{cases}                                         \tag{2}
$$

Here are two explicit sufficient conditions. Write $\lambda=1+\sigma$, $h=\sqrt{\sigma r}$, $L=\alpha+\mu$.

**Condition A (all pump strengths).** Put
$$
 B=h\begin{cases}2 & b\le2,\\1+b/(2\sqrt{b-1}) & b>2,\end{cases}
 \quad \delta=\frac{|\sigma-1| B}{h\lambda},\qquad
 \gamma=\frac b\lambda-\frac12.
$$
Require
$$
   \delta<1/2,\quad \gamma\ge0,\quad
               \gamma(1-7\delta+4\delta^2)\ge\delta .
$$
This includes the entire slice $\sigma=1,b\ge1$, with $\alpha=\sqrt r-1$, $\mu=\sqrt r+1$, and allows unequal damping, e.g. $\sigma=11/10,\ b=2$. The criterion is independent of $r$.

**Condition B (near threshold).** Put
$$
 \rho=\alpha/L,\quad k=h/L,\quad l=(1-\sigma)/L,\quad p=\min(b/2,L),
 \qquad J=\frac b{b-p},
$$
$$
 C=k\,\frac{pb}{(p+2\alpha)(b+2\alpha)}
                 -(2kJ+1)\rho-|l|\sqrt{J\rho}.
$$
Require $C>0$ and, with $T=bL(\sqrt{\rho}+\rho)/C$,
$$
 2\sqrt{2T+T^2/(2b^2)}<m,\qquad
 (b+\lambda)\big(b\lambda+X_*^2-Y_*^2\big)>4b Z_*^2 ,
$$
where the starred quantities are specified below. For every fixed positive $\sigma,b$ this includes all $r>1$ sufficiently close to one.

The proof of A uses a corrected angle and the variance of a single coordinate over past time. For B we bound the attractor at a maximum of the pumped mode energy. The formula for general parameters, including regimes with hidden chaotic attractors, remains open.

# Coordinates and equilibria

Write $c=\sqrt{-a}=\sqrt{\sigma/r}$, $h=\sqrt{\sigma r}$ and use $X=x,Y=cy,Z=cz$. Then
$$
 \dot X=-\sigma X+(h+Z)Y,\qquad
 \dot Y=-Y+(h-Z)X,\qquad \dot Z=-bZ+XY.                             \tag{3}
$$
We use this change only to study trajectories and spectra at equilibria. The dimension comparison below works directly in the original coordinates.

Trajectories are bounded forward and all bounded complete trajectories are in a common compact set for parameters in a compact subset of the octant. Indeed
$$
 \frac12\frac d{dt}\{X^2+2Y^2+(Z-3h)^2\}
       =-\sigma X^2-2Y^2-bZ(Z-3h).
$$
The cubic and mixed terms cancel. The right side is bounded above by a uniform constant minus a positive uniform multiple of the expression in braces. Integrate this inequality, starting arbitrarily far back for bounded complete trajectories. Consequently, given converging parameters and bounded complete trajectories for them, a subsequence converges on every compact time interval to a bounded complete trajectory at the limit parameters, by compactness and (3). Every point in an omega limit set lies on a complete trajectory in that set by the same time-translation argument.

Besides the origin the only equilibria occur for $r>1$. They have
$$
 Z_*=\sqrt{h^2-\sigma},\quad Y_*=(h-Z_*)X_*,\quad
 X_*^2=bZ_* /(h-Z_*).
$$
Indeed nonzero $X$ requires $h^2-Z^2=\sigma$, and $XY=bZ$ forces the positive root. At either of these equilibria the characteristic polynomial is
$$
 s^3+(b+\sigma+1)s^2+\big(b(\sigma+1)+X_*^2-Y_*^2\big)s
                                  +4bZ_*^2.                         \tag{4}
$$
Here the constant term from the determinant is $\sigma X_*^2-Y_*^2+2Z_*X_*Y_*$, which reduces to $4bZ_*^2$ by the equilibrium equations. We have
$$
 X_*^2-Y_*^2=b\left(\frac{2Z_*^2}{\sigma}
              -(\sigma-1)\frac{Z_*}{h+Z_*}\right).
$$
Under A, $b\ge\lambda/2$ and $|\sigma-1|<\lambda/4$ since $B\ge2h$, so $b+\lambda>2\sigma$. Consequently the product of the quadratic and linear coefficients in (4) exceeds the positive constant term. The same inequality is required directly in B. In both cases the equilibria are hyperbolic sinks by the cubic Hurwitz criterion.

# Condition A

On a bounded complete trajectory $|Z|\le B$. Indeed $H=Y^2+(Z-h)^2$ satisfies
$$
       \dot H=-2Y^2-2b(Z-h)^2-2bh(Z-h).
$$
For $b\le2$ completing the square gives $\dot H+bH\le bh^2$, and for $b>2$ it gives $\dot H+2H\le b^2h^2/(2(b-1))$. Integrate from the infinite past.

Set $R=X^2+Y^2,\ D=X^2-Y^2,\ d=(\sigma-1)/h$, and
$$
 \ell=L^2/h,\quad A=R/\ell,\qquad E=(hD+(\sigma-1)XY)/\ell.
$$
Since $L^2=(\sigma-1)^2+4h^2$, (3) gives
$$
 \dot A+\lambda A=\dot Z+bZ-dE,\qquad
 \dot E+\lambda E=Z(\dot A+\lambda A).
$$
In particular
$$
 \left(\frac d{dt}+\lambda+dZ\right)(E-Z^2/2)
              =Z^2(b-\lambda/2-dZ/2)\ge0 .
$$
Indeed $\gamma\ge\delta$, and $\lambda+dZ\ge\lambda(1-\delta)>0$.
Solving from the infinite past gives $E\ge Z^2/2$.

Denote the past average with weight $\lambda e^{-\lambda s}$ on lags $s\ge0$ by a bar. Write $M=\bar Z$, so $\dot M=\lambda(Z-M)$. The two equations above give
$$
 A=Z+(b/\lambda-1)M-(d/\lambda)\bar E,\qquad
 E=Z^2/2+\gamma\overline{Z^2}-(d/\lambda)\overline{ZE}.
$$
Therefore
$$
 E-MA=\tfrac12(Z-M)^2+\gamma(\overline{Z^2}-M^2)
             -(d/\lambda)(\overline{ZE}-M\bar E).                    \tag{5}
$$

To control the covariance fix the present time and take norms in $L^2$ of the indicated probability weight over the past. The averaging operator has norm at most two. Indeed shifting a function further into the past by $s$ has norm at most $e^{\lambda s/2}$ times the original norm, and we integrate this bound. Freeze $M$ at its present value and put $E_0=bM^2/(\lambda+dM)$, the solution of the second integral equation for constant input $M$. Subtracting it as a constant function gives
$$
 \|E-E_0\|\le (1+4\gamma)B\|Z-M\|
       +\frac{2|d|}{\lambda}\left(B\|E-E_0\|+E_0\|Z-M\|\right).
$$
As $E_0\le(\gamma+1/2)B^2/(1-\delta)$, Cauchy–Schwarz yields
$$
 \frac{|d|}{\lambda}|\overline{ZE}-M\bar E|
  \le\frac{\delta}{1-2\delta}
     \left(1+4\gamma+\frac{(2\gamma+1)\delta}{1-\delta}\right)
                (\overline{Z^2}-M^2).
$$
The coefficient is at most $\gamma$ by A, upon clearing denominators.

The origin is the only bounded complete trajectory meeting $R=0$, by uniqueness and the exponential evolution on the $Z$ axis. On any other one, $E\ge0$ implies $X\ne0$. The angle $\theta=\arctan(Y/X)$ lies between the two roots in $(-\pi/2,\pi/2)$ of
$$
 f(\theta)=h\cos(2\theta)+(\sigma-1)\sin\theta\cos\theta=0,
$$
since $f=E/A$. As $\dot\theta=f-Z$, (5) gives
$$
           \frac d{dt}(\theta+M/\lambda)=E/A-M
                               \ge \frac{(Z-M)^2}{2A}.               \tag{6}
$$

The bounded monotone expression in (6) has limits in both time directions. At any alpha or omega limit point with $R>0$ pass to the limiting complete trajectory, passing $M$ by bounded convergence of the integral. It has $R>0$ at all times and the expression in (6) is constant. Thus $Z=M$ and $Z$ is constant. The integral equations force $E=E_0$ constant by uniqueness for the bounded linear equation with coefficient $\lambda+dZ>0$, and $A$ is constant too. Hence $XY=bZ$, $D$ and the two squares are constant. The trajectory is an equilibrium.

For a nonconstant bounded complete trajectory a sink cannot belong to its alpha limit set. Visits arbitrarily far in the past to arbitrarily small forward invariant sink neighborhoods would force the trajectory to equal the sink. Thus this trajectory tends to the origin in the past. If it did so also in the future then $M,Z\to0$ at both ends and $\theta$ would tend to a root of $f$ at each end, since $\dot\theta=f-Z$. The positive root is the expanding eigenline at the origin and the negative one the contracting eigenline. Indeed the symmetric linear two-mode block has positive off-diagonal entry $h$ and eigenvalues $\alpha,-\mu$. At those angles $\dot R/R$ tends to $2\alpha,-2\mu$, respectively, since the nonlinear rotation cancels. The past limit would have to be the positive angle and the future limit the negative one, contradicting monotonicity in (6). The omega limit set therefore includes a nonzero equilibrium, so convergence to that sink follows.

# Condition B

Work in an oriented orthonormal eigenbasis $(U,V)$ of the two-mode linear block with first axis in the positive quadrant. Then
$$
 \dot U=\alpha U+ZV,\quad \dot V=-\mu V-ZU,\qquad
 XY=k(U^2-V^2)+lUV .
$$
Choose a bounded complete trajectory maximizing $R=U^2+V^2$ at time zero among all bounded complete trajectories. Such a maximum $P>0$ exists by compactness and the nonzero equilibria. On this trajectory $R>0$ throughout. Put $q=V^2/R,\ W=UV/R$ and denote past averaging at time zero with density $a e^{-as}$ by $\langle\cdot\rangle_a$. Then
$$
 (\log R)'=2\alpha-2Lq,\qquad
 \dot W=(1-2q)(-LW-Z).
$$
In particular $q(0)=\rho$, $R(-s)\ge P e^{-2\alpha s}$ and $\int_{-s}^0 q\,dt\le\rho s$ for all $s\ge0$ by maximality. Averaging gives $\langle q\rangle_a\le\rho$ at every rate, by integration by parts, and $|W|\le\min(1/2,\sqrt q)$. On all bounded complete trajectories $|Z|\le P/(2b)$ by (3). Thus
$$
 \langle Z\rangle_p=-pW(0)+(p-L)\langle W\rangle_p
                             +2\langle (Z+LW)q\rangle_p
           \le L(\sqrt\rho+\rho)+P\rho/b .                                  \tag{7}
$$

Also $b\langle Z\rangle_p$ is the average of $XY$ over the sum of independent lags with rates $p,b$, by solving (3) from the past. Denote this average by brackets without a subscript. Its density $Jp(e^{-ps}-e^{-bs})$ gives $\langle q\rangle\le J\rho$. Hence
$$
 b\langle Z\rangle_p
    =\langle R(k-2kq+lW)\rangle
    \ge P\left(k\frac{pb}{(p+2\alpha)(b+2\alpha)}
                      -2kJ\rho-|l|\sqrt{J\rho}\right).
$$
Together with (7) this gives $P\le T$.

For the difference of two bounded complete trajectories let $u$ be its $U$ component and $v$ the other two components. Beyond the diagonal linear part the error in the difference equation has norm at most $\varepsilon\sqrt{u^2+|v|^2}$, with $\varepsilon=\sqrt{2T+T^2/(2b^2)}$. Indeed the nonlinear Jacobian in (3) has Frobenius norm $\sqrt{2R+2Z^2}$ and the bounding cylinder is convex. Thus whenever $D_0=|v|^2-u^2\ge0$,
$$
          \dot D_0\le-2m|v|^2+2\varepsilon(u^2+|v|^2)
                        \le-(2m-4\varepsilon)|v|^2 .
$$
If $D_0>0$ anywhere it stays positive and grows at least exponentially backward, a contradiction by B. Hence $|v|\le|u|$, giving a Lipschitz graph over $U$ for the set of all bounded complete trajectories. The scalar dynamics on that graph has a Lipschitz right side on the projected set. Every nonconstant bounded complete trajectory is strictly monotone in $U$ by uniqueness. It has distinct limits in the two time directions, both equilibria by the graph estimate and continuity of the flow. The past limit cannot be a hyperbolic sink, so the forward limit must be one.

For fixed positive $\sigma,b$ as $r\downarrow1$, $C\to\sqrt\sigma/\lambda>0$, $T\to0$, and the starred coordinates all tend to zero. Thus the strict conditions B indeed hold just above threshold and also hold with $\sigma,b$ varying near their fixed values.

# Extension to open sets

When $r\le1$,
$$
        \dot R/2=-\sigma X^2-Y^2+2hXY\le0.
$$
Every bounded complete orbit then has a limiting value of $R$ as time tends to $-\infty$. In the alpha limit set $R$ is constant. For $r<1$ this requires $X=Y=0$. At $r=1$ it requires $Y=\sqrt\sigma X$, and (3) on this line gives $\dot X=\sqrt\sigma X Z$, $\dot Y=-XZ$. Preservation of the line requires $XZ=0$, forcing $X=0$ since otherwise $Z=0$ and $\dot Z=\sqrt\sigma X^2$ on an interval. Hence in both cases the past limit of $R$ is zero. By nonnegativity and monotonicity $R$ vanishes identically, and boundedness in both time directions forces $Z=0$. This proves convergence as well as $K=\{0\}$.

We give a persistence argument for points of (1) with $r>1$. At any fixed triple with $r>1$ where every nonzero bounded complete trajectory tends to one of the two hyperbolic sinks, this property holds in a neighborhood. First, there is a uniform ball about the origin containing no other complete trajectory that stays there at all times. Diagonalize the linearization at the fixed origin in (3), with one strictly positive eigenvalue and two strictly negative ones. The same difference estimate as above, now against zero, gives
$$
                \frac d{dt}(|v|^2-u^2)\le-c(|v|^2+u^2)
$$
in a sufficiently small ball for all nearby triples. Either nonzero sign of $|v|^2-u^2$ would give exponential growth of its modulus in one time direction, while staying identically zero forces the trajectory to be zero.

Second, each sink has a fixed neighborhood contained in the basin of the corresponding perturbed sink for all nearby parameters. This follows for example by using the quadratic form with matrix $\int_0^\infty e^{tJ^T}e^{tJ}dt$ at the limiting sink Jacobian $J$, centering it at the moving equilibrium. Its linear derivative is negative definite at the fixed parameters and remains so locally including the quadratic remainder.

If persistence failed, take bounded complete nonzero trajectories at approaching parameters that never enter either basin. Translate time to put a point outside the uniform origin ball at time zero and take a limit. The resulting nonzero bounded complete trajectory avoids the fixed open sink neighborhoods, contradicting the hypothesis. Thus persistence holds. For any forward orbit, if the omega limit set has a nonzero point, the bounded complete trajectory through it converges to a sink. The set then contains the sink and this gives convergence. Otherwise the orbit converges to the origin. Together these arguments give the open set in (1).

# Dimension

At the origin the exponents from the linearization are $\alpha,-\mu,-b$ for $r>1$. At $r=1$ the first is zero and the others are negative. Their Kaplan–Yorke value is (2) for $r>1$ and one at threshold. At the remaining equilibria in our set all real parts are negative.

For clarity, no assumption about transient growth in the original metric is needed. For real $0<d<3$, $j=\lfloor d\rfloor$, let
$$
 A_t(w)=\log(s_1\cdots s_j s_{j+1}^{d-j})
$$
for the ordered singular values of $D\Phi^t(w)$, with an empty product of one. This is the linear interpolation between logs of consecutive exterior-power norms, so it is continuous and subadditive under composition. Since the divergence is negative, $A_t(w)<0$ precisely when the finite-time dimension is below $d$. At an equilibrium the singular products dominate the corresponding products of eigenvalue moduli, by the spectral-radius bound on each exterior power. This gives the claimed lower bound at the origin at every time.

For the upper bound choose $d$ strictly above the proposed value and below three. At each equilibrium $e$, $A_t(e)/t$ converges to the interpolated sum of ordered real parts of the eigenvalues of the Jacobian, by the growth rate of a matrix exponential on each exterior power. This sum is negative. Choose a common integer $m$ with $A_m(e)<0$ at all equilibria. If no positive integer time gives uniform strict negativity over $K$, select $w_n\in K$ with $A_n(w_n)\ge0$. A subsequential weak limit of the empirical measures of $\Phi^i(w_n)$ for $0\le i<n$ is invariant under the time-one map by telescoping. It must be supported on equilibria by forward convergence and bounded convergence applied to the distance to their finite set. But subadditivity gives
$$
        \frac{A_n(w_n)}n\le
          \frac1{mn}\sum_{i=0}^{n-1} A_m(\Phi^i(w_n))+O_m(1/n).
$$
Indeed split into blocks of length $m$ at each of the $m$ possible offsets, bounding the two short ends by compactness, then average. The limit on the right is strictly negative, a contradiction. Uniform negativity at a fixed time bounds the supremum of the finite-time dimensions by $d$. Letting $d$ decrease to the claimed value proves the formula.

# A limitation of a displayed estimate

For $b=1$, the expression displayed in the left column of [1, p. 10] just before the open problem, read literally as a universal upper bound for this global attractor, would give
$$
 3-\frac{2(\sigma+2)}
 {\sigma+1+\sqrt{(\sigma-1)^2+16r/(3\sigma)}} .
$$
At $(\sigma,b,r)=(2,1,3)$, hence $a=-2/3$, it gives $5/3$. The eigenvalues at zero are $1,-1,-4$, so the origin alone gives the lower bound $2$ by the exterior-power argument. This observation applies only to the unrestricted reading of the displayed expression in the indicated preprint version. It makes no assertion about the hypotheses of earlier results cited there. The counterexample uses no convergence condition A or B.

# Reference

1. N. V. Kuznetsov, G. A. Leonov, T. N. Mokaev, A. Prasad and M. D. Shrimali, [Finite-time Lyapunov dimension and hidden attractor of the Rabinovich system](https://arxiv.org/abs/1504.04723v4), especially Sections II and V.
