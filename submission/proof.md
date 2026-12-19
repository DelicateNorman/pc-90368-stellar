# Optimal stellar radius growth at fixed compactness

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90368 / 19 December 2026 / Equal contributions as solvers

**Answer: yes.** For every expanding configuration in the question there exists an expanding luminal configuration at the same compactness, with at least as large a logarithmic radius slope. The proof includes a stationary outer radius. It does not assume a unique central pressure at a given compactness or a continuation between distinct branches of the same sequence.

The earlier [proposal note](https://github.com/DelicateNorman/causal-stellar-slope/blob/f30ac77c7b50bbac16081ef2c94f8a6f06777c93/proof.md) proved the comparison near zero and gave an upper envelope. Here we lift a given stellar profile to a succession of *actual* luminal comparison models. Two facts allow the lift: a projected Jacobian has a signed source and a sharp enough upper bound, and a directional derivative of a pressure response stays negative. The proof is analytic. No polynomial certificate, numerical integration or spectral stability condition is needed.

## 1. The experiment and variables

In $G=c=1$ let $\rho(p)$ be $C^2$ for $p\ge0$, $\rho(0)=1$ and $k=\rho'(p)\ge1$. A regular solution starts at $m(0)=0$, $p(0)=P>0$ and satisfies
$$
 m'=4\pi r^2\rho,\qquad
 p'=-(\rho+p)\frac{m+4\pi r^3p}{r(r-2m)} .
$$
There is a finite first pressure zero $R$ and $2m<r$ for $0<r\le R$. Set $M=m(R)$, $C=M/R$. Subscripts $P$ on profiles mean differentiation at **fixed radius and fixed equation of state**. The expanding condition is
$$
 Y=p_P>0\quad(0\le r<R),\qquad Y(R)\ge0
$$
with interior limits at the surface. Since $p'<0$ for $r>0$ and $m_P'=4\pi r^2 kY$, we have
$$
 m_P>0\ (r>0),\quad R_P=-Y(R)/p'(R)\ge0,\quad
 M_P=m_P(R)+4\pi R^2 R_P>0 .
$$
We compare $S=M R_P/(R M_P)$ with that of a solution having $\rho(p)=1+p$. We call this last equation of state **luminal**.

\newpage

**Center regularity.** Put $x=4\pi r^2$ and $y=m/(4\pi r^3)$. Then
$$
 y(x)=\tfrac12\int_0^1 b^{1/2}\rho(p(bx))\,db,\qquad
 2p_x=-(\rho+p)(y+p)/(1-2xy).
$$
Substitute the average into the integrated second equation. On a small interval this is a contraction on a closed sup norm ball around the constant $P$: averaging is bounded, the right hand side locally Lipschitz, and integration gains the interval length. This gives smooth dependence up to the regularity used here by differentiation of the fixed point equation. For affine equations of state iteration on small complex discs gives analytic dependence on $x$, the central value and the affine intercept. These constructions are uniform on compact parameter ranges with bounded central values. Away from the center use ordinary ODE dependence; extend just across zero pressure when differentiating at a surface.

**Projected dynamics.** Write a dot for $d/d\log r$. Define
$$
 \begin{array}{lll}
 u=m/r,& t=x p,& z=x(\rho-p),\\
 W=1-2u,& H=z+2t,& g=(u+t)/W,\\
 h=t/u,& s=(z+t)/u,& j=3-s .
 \end{array}
$$
Then $z\ge x$ and $0\le h<s\le3$ by $\rho\ge1+p$ and the outward decrease of density. The equations become
$$
 \dot u=t+z-u,\qquad
 \dot t=2t-Hg,\qquad
 \dot z=2z-(k-1)Hg .
 \tag{1}
$$

In the $(u,t)$ plane the coefficient of $z$ is the vector field
$$
 X=\partial_u-g\,\partial_t .
$$
The idea is to compare the actual $z$ to the value $Z(u,t)$ on a local luminal branch. We will also compare a response on that same branch. Throughout, the branch consists of points reached from regular centers **before** a first zero of either pressure or $Y$, with $W>0$ back to the center. It is enough to work locally on this open set and prove continuation along the particular path; we do not presume that the entire projection is one-to-one.

## 2. Two descriptions of the response

At fixed radius set $a=u_P=m_P/r>0$ and
$$
 \ell=t_P/u_P=xY/a .
$$
Then $\ell>0$ on the open expanding segment. At fixed pressure instead let $U,V$ be the $P$ derivatives of $\log r,\log m$ on that isobar. Since $\dot p=-(\rho+p)g$,
$$
 U=\frac{xY}{Hg},\qquad V=\frac{a}{u}+sU,\qquad
 D=\frac{V}{U}-3=-j+\frac{Hg}{u\ell}.
 \tag{2}
$$

\newpage

At a surface with $Y>0$, $S=1/(3+D)$. If $Y=0$ there, $S=0$ and $D\to+\infty$. For every barotrope under consideration,
$$
 \dot D=(j+D)(A+BD)-(3-j)D=:\Phi(j,D),
 \quad A=\frac{2}{W},\quad B=\frac{1}{1+h}+\frac{2u}{W}.
 \tag{3}
$$
Indeed write $\delta$ for the isobar derivative. From $d\log r/dp=-1/[(\rho+p)g]$ we obtain $\dot U=-\delta\log g$. Using $\delta\log u=V-U$ and $\delta h=h(3U-V)$ gives $\dot U=-AU-B(V-3U)$. Since $d\log m/dp=s\,d\log r/dp$ and $\delta s=s(3U-V)$, we get $\dot V=s(\dot U+3U-V)$. Taking the quotient proves (3), also derived in the proposal.

Near the center $j=O(u)$, $a/u$ is bounded and $U$ grows as a positive constant times $1/u$. Thus $D\to0$ there. We have $D\ge0$ throughout: in (3) the source at zero is $jA\ge0$ and the divided difference with respect to $D$ tends to $-1$. Here and below we use the elementary comparison for $\dot e=b e+f$, $f\ge0$, $e\to0$ at the center and $b$ bounded above by a negative constant there. Integrate from $\log r_0$ with the integrating factor and send $r_0\downarrow0$. On subsequent compact intervals ordinary scalar comparison suffices.

## 3. The projected luminal family

Now restrict to the luminal fluid, so $z=x$ is independent of $P$ at fixed $r$. Differentiate (1) at fixed radius, using $g_u=(1+2g)/W$, $g_t=1/W$. Put $b=H/W$. We obtain
$$
 \dot a=(\ell-1)a,\qquad
 \dot\ell=3\ell-\ell^2-2g\ell-b(1+\ell+2g)=:\Psi .
 \tag{4}
$$
In fact $\dot t_P=(2-2g-b)t_P-b(1+2g)a$. At the center $\ell\to3$; more precisely
$$
 \ell=3-\tfrac{18}{5}u-2t+O(u^2).
 \tag{5}
$$
This follows by matching the linear terms in (4) using $z=3u-t+O(u^2)$, $\dot u=2u+O(u^2)$ and $\dot t=2t+O(u^2)$.

**Local start of the lift.** In the coordinates $(x,P)$ the luminal map to $(u,h)$ has $u_x=(1+P)/3$ at $x=0$ and $h(0,P)=3P/(1+P)$. Its determinant there is positive. Thus near any actual central ratio $0<h_0=3P/\rho(P)<3$ we have an analytic luminal inverse in $(u,h)$, starting at luminal pressure $h_0/(3-h_0)$. For small positive radii it lies on the open branch. Its functions $Z=z$ and $\ell$ admit the expansions just used, with analytic remainders divisible by $u^2$ in $(u,h)$ after subtracting the indicated terms. Applying $X$ to such remainders gives $O(u)$ because $Xh=-(h+g)/u$.

\newpage

**Jacobian bound.** Along the open luminal branch put
$$
 \Delta=\dot u\,\ell-\dot t .
$$
The projected Jacobian of $(\log r,P)\mapsto(u,t)$ is $a\Delta$. It satisfies
$$
 \dot\Delta=(2-\ell-2g-b)\Delta+2z(\ell+g).
 \tag{6}
$$
To check, the two projected variation columns obey the same linearized system in the plane except that the radial column has the extra source $2z(1,-g)$ from differentiating $z$. The planar trace at fixed $z$ is $1-2g-b$. Divide the determinant equation by $a$ and use (4).

Since $\Delta/z\to2$ at the center, (6) gives
$$
 0<\Delta<2z .
 \tag{7}
$$
Indeed $d(\Delta/z)/d\log r=-(\ell+2g+b)(\Delta/z)+2(\ell+g)$ has positive source at zero and strictly negative right side at two. Apply center comparison to $2-\Delta/z$ with limiting coefficient $-3$.

This proves local invertibility throughout the branch. Moreover
$$
 \ddot u=(\ell-1)\dot u+2z-\Delta,\qquad
 \dot u>0,\quad b=g+\dot u/W>g.
 \tag{8}
$$
The first equation follows by differentiating $\dot u=t+z-u$; positivity follows from the center sign and (7). This concerns only the luminal comparison model.

View $Z,\ell$ now as local functions of $(u,t)$. Write $f=(t+Z-u,2t-(Z+2t)g)$ for the projected flow on the graph, acting also as a differential operator, and $T=\partial_u+\ell\partial_t$ for the normalized variation at fixed radius. Since $fZ=2Z$, $TZ=0$, decomposition of $X$ in these directions gives
$$
 \lambda:=XZ=\frac{2Z(\ell+g)}{\Delta}>\ell+g.
 \tag{9}
$$
In particular $\lambda\to3$ at the center by the local expansions.

## 4. Directional signs

We claim $T\ell<0$ and $X\ell<0$ on the open branch. For the first inequality, at fixed radius $g_P=(1+2g+\ell)a/W>0$ and $b_P=(2\ell+2b)a/W>0$. Differentiating (4) in $P$, the derivative $\ell_P$ obeys a linear equation with strictly negative source from $g_P,b_P$. Its center sign is negative by (5) with $u_P=x/3+O(x^2)$ and $t_P=x+O(x^2)$. Thus $T\ell=\ell_P/a<0$.

\newpage

For the second inequality use the bracket $[X,f]=Xf-fX$ of differential operators. With $E=g(u+t)-2t$ one has
$$
 [X,f]=(\lambda-1-g)X-K\partial_t,\qquad
 K=4g+E/W>0 .
 \tag{10}
$$
In fact $Xg=(1+g)/W$, $\dot t=-g\dot u-E$ and $\dot g=((1+g)\dot u-E)/W$. The first component is $\lambda-1-g$; the second plus $g$ times the first is $-3g+g^2-H(1+g)/W+\dot g=-K$. Positivity follows from $t/W<g$.

Let $N=X\ell$. By (5), $N\to-18/5$ at the center. By (8)–(9),
$$
 Xb=(\lambda-2g+2b)/W>0 .
$$
At any first zero of $N$, (4) and (10) imply
$$
 \dot N=X\Psi-(\lambda-1-g)N+K\partial_t\ell<0 .
$$
Indeed at such a zero $X\Psi=-2(\ell+b)Xg-(1+\ell+2g)Xb<0$ and $\partial_t\ell=(T\ell-N)/(\ell+g)<0$. This excludes a first zero.

**The comparison source.** Denote $D$ on the luminal graph by $F(u,t)$ and put $Q=u(F+3)$. By (2), $Q=Z+t+Hg/\ell$, so
$$
 \begin{aligned}
 XQ
 &=\lambda-g+
  \frac{(\lambda-2g)g+b(1+g)}{\ell}
       -\frac{Hg\,N}{\ell^2}\\
 &>\ell+g+g/\ell ,
 \end{aligned}
$$
using (8), (9) and the sign of $N$. It follows that
$$
 \begin{aligned}
 \mathcal C&:=A+(B+1)F+u XF
             =A-3+BF+XQ\\
 &>-1+4\alpha+\ell+g+g/\ell,\qquad \alpha=u/W .
 \end{aligned}
 \tag{11}
$$
Here $F\ge0$ by (3). We need $\mathcal C>0$. If $\alpha\ge1/10$, then $g\ge\alpha$ and $\ell+g/\ell\ge2\sqrt{g}$ suffice. If $\alpha\le1/10$, we prove $\ell\ge1$.

In this second case $\alpha$ stayed at most $1/10$ from the center by (8). Along the luminal model
$$
 \dot s=s(3-s)-(s+h)g,\qquad
 \dot\alpha=(s-1)\alpha/W .
$$
At $s=2$ we would have $h<2$, $g\le3/10$ and $\dot s>0$. Thus $s>2$ from its center value three, giving $\dot\alpha\ge\alpha$. Since $g\le4\alpha$, $b\le6\alpha$, at a contact with $\ell=3-20\alpha\ge1$ we have
$$
 \dot\ell\ge\alpha(6\ell-6-48\alpha)>-20\alpha\ge -20\dot\alpha.
$$
The initial sign $\ell>3-20\alpha$ follows from (5) and $h\le3$. No downward crossing occurs. This finishes the strict sign in (11).

\newpage

## 5. Lifting the given star

Return to the given, possibly nonluminal solution, following it in increasing $\log r$. Lift its projected path $(u,t)$ by the local inverse from §3, then continue that inverse as long as possible in the open luminal branch. The comparison radius and central pressure may **both** vary along the lift. The identities on each inverse chart concern the luminal flow $f$, not the speed along the lifted path.

Let $e=Z-z$. By (1), the projected velocity of the given solution equals $f-eX$. Hence
$$
 \dot e=(2-\lambda)e+(k-1)Hg .
 \tag{12}
$$
Here $H=z+2t$ in the last term is the actual one. The source is nonnegative, $e\to0$ at the center and $2-\lambda\to-1$. Therefore $e\ge0$. In particular, at matched $(u,t)$,
$$
 j-j_*=\frac{e}{u}\ge0,\qquad j_*=3-(Z+t)/u .
$$
The response comparison now follows from (3). On the actual path $\dot F=fF-eXF=\Phi(j_*,F)-eXF$. Thus
$$
 \frac{d}{d\log r}(D-F)=
 \Phi(j,D)-\Phi(j,F)+\frac{e}{u}\mathcal C .
 \tag{13}
$$
Indeed $A,B$ are functions of the matched coordinates alone, and $\Phi(j,F)$ is affine in $j$ with coefficient $A+(B+1)F$. The source in (13) is nonnegative by (11), the divided difference in $D$ tends to $-1$, and $D-F\to0$. Hence throughout the lift
$$
 Z\ge z,\qquad D\ge F .
 \tag{14}
$$
These comparisons are along one continuously lifted path. They require neither $\dot u>0$ on the actual star nor global uniqueness of projected branches.

**Possible endpoints.** At a positive limiting radius of the actual path, $u>0$, $W>0$. On the lift $Z=4\pi r_*^2$ where $r_*$ is the comparison radius. By (14) and $s_*\le3$,
$$
 4\pi r^2\le z\le Z\le3u-t .
$$
So comparison radii cannot escape to zero or infinity. We next exclude escape of their central pressures $P_*$ to infinity. This step is essential: a local Jacobian calculation alone does not guarantee existence of a comparison model at the surface.

\newpage

## 6. Large central pressure and compactness of the lift

**Large-pressure lemma.** As $P_*\to\infty$, the radius of any point of the open luminal branch tends to zero.

Scale with $\xi=(1+P_*)x_*$, where $x_*=4\pi r_*^2$, and $\theta=P_* /(1+P_*)$. The scaled pressure $\bar p=p_* /(1+P_*)$ starts at $\theta$ and the scaled density is $1-\theta+\bar p$. The center equations of §1 apply in $\xi$ with this new affine law. At fixed physical radius the actual pressure derivative is
$$
 Y_*=\bar p+\xi\bar p_\xi+(1-\theta)\bar p_\theta .
 \tag{15}
$$
At $\theta=1$ the limiting law has equal density and pressure. In this limit $t=\xi\bar p$, $z=0$, and using a dot for $2\xi\,d/d\xi$,
$$
 \dot u=t-u,\qquad \dot t=2t(1-g),\qquad
 Y_{\rm lim}=\bar p(1-g).
$$
The last identity uses (15) on every regular compact interval. We show the limiting solution crosses $g=1$ at a finite positive $\xi$ while pressure remains positive.

While $g<1$, $t$ increases, $t>u$ (true near zero and a first contact is impossible), and $3u+t<1$. In particular $u<1/4$ and $W>1/2$. If this holds forever, both variables increase to positive finite limits; there is no finite obstruction to continuation. The limiting vector field must vanish, implying $u,t\to1/4$. But then $d=(1/4-t)/(1/4-u)$ satisfies
$$
 0<d<1,\qquad
 \dot d=-\frac{2t}{W}(3+d)+d(1-d)
$$
which is bounded above by a negative constant eventually. This is impossible. At the first hit of $g=1$ we still have $t>u$, since $t=u$ there is an equilibrium and uniqueness precludes a finite arrival. Hence $\dot u>0$, $\dot t=0$ and $\dot g>0$.

Choose a fixed $\xi_1$ just after the crossing with $Y_{\rm lim}<0$, pressure still positive and $W>0$ throughout. Analytic center dependence and regular continuation on this compact interval give $Y_*(\xi_1)<0$ for all $\theta$ sufficiently close to one, by (15). Consequently a point reached with positive $Y_*$ back to the center must have $4\pi r_*^2<\xi_1/(1+P_*)$, proving the lemma.

**Compactness at any positive endpoint.** Take a sequence on the lift approaching such an endpoint. The lemma and the radius bounds in §5 give an upper bound for $P_*$. It is bounded away from zero as well: at small $x_*$, $p_*(x_*)=P_*-x_*/6+O(P_* x_*+x_*^2)$ near $P_*=0$ by §1, so the surface would tend to zero radius. Pass to a subsequence with $r_*,P_*$ converging to positive finite values.

\newpage

The associated regular solutions and their first central-pressure derivatives converge up to the limiting radius. In detail, along each luminal segment $u$ is increasing by (8), so $W$ is bounded below by its value at the matched endpoint, uniformly positive along this sequence. Pressure is bounded between zero and the bounded central pressure. Start with uniform center dependence and continue on the resulting compact region away from zero radius. Standard continuation and continuous dependence apply also at the moving right endpoints (use the affine law extended for a short distance). The fixed-radius variational equations are linear there with bounded coefficients.

In the limit pressure and $Y_*$ are nonnegative all the way. Pressure is positive before the endpoint since it has strictly negative derivative at a zero. Likewise $a>0$ at any positive radius of this limiting segment by the integral for $m_P$ and $Y_*(0)=1$. At any zero of $Y_*$ we have $\dot t_P=-b(1+2g)a<0$ by §3, so such a zero cannot be interior. These facts also show that if $Y_*$ vanishes at the endpoint then $F$ along the subsequence diverges to $+\infty$ by (2): $u,H,g,a$ have positive limits there.

## 7. Reaching the surface

If the lift stopped strictly before the given surface, $t>0$ there and the actual $D$ would have a finite limit since $Y>0$. By (14) the preceding subsequential limit has $Y_*>0$ and $p_*>0$. Thus it belongs to the open branch. The nonzero Jacobian gives an inverse chart there. The tail of the projected path lies in the chart image, and some lifted point on that tail lies in its source by subsequential convergence. From that point the chart continues the lift past the proposed stopping point, by uniqueness of local lifting. This contradiction proves continuation for all $0<r<R$.

Apply §6 once more with $r\uparrow R$. The limiting luminal model has first zero $p_*=0$ there in the comparison coordinates, since $t\to0$ and $Z$ stays positive. It is regular and expanding, with $Y_*\ge0$ at that boundary, $W>0$ throughout and compactness $u=C$.

If the given $Y(R)=0$, its $S=0$ is already no greater than the comparison slope. Otherwise $D(R)$ is finite and (14) excludes vanishing $Y_*$ at the comparison surface. Passing to the limit there gives
$$
 \boxed{\displaystyle S=\frac{1}{3+D(R)}
       \le\frac{1}{3+D_*(R_*)}=S_* .}
$$
This proves existence and the required optimality at the specified compactness.

\newpage

## 8. Independent checks and scope

**Algebra.** A second way to check (3) is to use the variation at fixed radius in all three variables. Normalizing by $a$ gives the vector $(1,\ell,(k-1)\ell)$, since $z_P=x(k-1)Y$. The first two rows of the Jacobian of (1) applied to this vector give $\dot a/a$ and $\dot t_P/a$. They imply
$$
 \dot\ell=3\ell-k\ell^2-(1+k)g\ell
          -\frac{H}{W}(1+\ell+2g).
$$
Insert this in the derivative of $Hg/(u\ell)-j$ along (1); all terms in $k$ cancel, giving (3). The script **identities.py** performs this check by rational function arithmetic, as well as testing (6), the acceleration in (8), the inverse expression in (9), the commutator including its transverse sign, and the inequalities' algebraic reductions.

**Shooting diagnostic.** In **shoot.py** we integrate just the two undifferentiated center equations, in units of the central density. For each test point we solve for a luminal model and location with the same $u,t$, and independently difference the logs of radius and mass on nearby models of each law, keeping the respective pressure level fixed when differencing. At the surface both pressure levels are zero. Here are rounded **numerical** surface values; the last law deliberately violates $k\ge1$.
$$
 \begin{array}{lc|ccc}
 \rho(p)& P & C & S & S_* \\ \hline
 1+p&0.80&0.317544&0.080423&0.080423\\
 1+2p&0.30&0.221117&0.233875&0.294079\\
 1+p+0.65p^2&0.40&0.262367&0.227196&0.259170\\
 1+0.8p&0.20&0.204850&0.309131&0.302067
 \end{array}
$$
The same sign patterns occur at two interior pressure levels per example. A separate luminal radius derivative changes sign between the samples $P=0.91$ and $0.94$. The diagnostics illustrate why both the sound-speed restriction and the expanding-segment condition matter. The numerical searches do not certify those hypotheses or establish an optimum.

**Scope.** The [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3300) restricts to static pressure responses, self-bound isotropic fluids and a derivative along a fixed barotrope. This differs from the maximum-mass question of [Rezzolla and Ecker, (7)–(8)](https://arxiv.org/pdf/2510.12870v2) and from using mass–radius slopes to constrain stellar matter as in [Ferreira and Providência](https://arxiv.org/pdf/2406.12582v2). We make no assertion about contracting configurations, radial stability, density jumps, or realistic low-density matching.
