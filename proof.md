# Varying a three-plane lens through a limiting image ring

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## 1. Uniform bounds at the two splits

Use [PC-90311](https://github.com/OpenRSI-Foundation/physics-commons/issues/2879), with two positive masses on each of three planes, distinct collinear poles on each plane, and real source zero. Write $P_i(s)=\sum_j m_{ij}/(s-a_{ij})$ and
$$
 z_{i+1}=(1+\epsilon_i)z_i-\epsilon_i z_{i-1}-P_i(\bar z_i),
 \quad \epsilon_1=0,\quad \epsilon_2,\epsilon_3>0,\quad z_4=0.
$$
Count distinct regular physical images $z_1$ avoiding the poles, including both members of a nonreal pair. As one coupling tends to zero, the remaining parameters, called the retained data, can vary together.

**Theorem.** On any compact set of admissible retained data, for sufficiently small positive values of the indicated coupling we have the following bounds. The last column is for a sequence with retained data converging to admissible limiting data with an image ring in the two-plane block.
$$
\begin{array}{c|cc}
 & \text{uniform upper bound} & \text{upper bound near a limiting ring}\\ \hline
 \epsilon_2\to0&155&135\\
 \epsilon_3\to0&159&155
\end{array}
$$
The first uniform bound is sharp. We make no sharpness claim for the other entries. Neither split has a ring exclusion.

Write $\lambda=\epsilon_2$ through Section 8.

At $\lambda=0$ the last two planes form an independent binary pair. If they have a ring of images, let $A_0$ be their matched common pole and $A_1$ the other pole on plane two. Translate by $A_0$ and divide by $A_1-A_0$, so these become $0,1$. Write $n$ for the squared ring radius in these units. We distinguish the following exact tuning of the first-plane poles $p,q$ and their normalized residues $\mu_p,\mu_q$, in either order, **only at the limit**.
$$
 p\in\{1,n\},\qquad
 \mu_q=(n/p-p)(q-p),\qquad
 \mu_p=n(q-p)^2/p^2.                                      \tag{E}
$$

If (E) fails, the first ring bound improves further to **131**. For the second split the ring condition is tested for the first two planes with a real image of the final binary as their target.

[Titov #3358](https://github.com/OpenRSI-Foundation/physics-commons/issues/3358) proved the compact result away from rings and exhibited 155 at fixed retained data. [Our #3422](https://github.com/OpenRSI-Foundation/physics-commons/issues/3422) allowed rings at fixed data with bounds 107 and 151 in the last column. We allow approach to a ring at arbitrary relative rates. Sections 2–8 treat the first split. Sections 9–11 treat the second. The global sharp counts remain open here.

\newpage

## 2. Local equations and input bounds

Double the variables, introducing independent conjugate coordinates. Use $u,V$ for the first pair, $z,w$ for the second and $y,v$ for the third. Physical points have $V=\bar u$, etc. Use the normalization of Section 1 throughout, with the two plane-two poles normalized to $0,1$ also for nearby data. The first row is
$$
 (z,w)=\pi(u,V)=(u-P(V),\, V-P(u)),
$$
where $P$ is still a binary deflection. Write $\eta=\epsilon_3$, $d=1+1/\eta$, and let $L$ be the common pole's original position divided by $A_1-A_0$, using the corresponding plane-two pole for nearby data. The remaining equations are
$$
\begin{aligned}
 y&=z-f(w)+\lambda(z-u), & v&=w-f(z)+\lambda(w-V),\\
 F&=dy-z-g(v)+(d-1)L=0,&G&=dv-w-g(y)+(d-1)L=0.
\end{aligned}
$$
The deflections $f,g$ are those of planes two and three with scaled residues, dividing the last row also by $\eta$.

In the limit the ring classification of [Titov, Section 4](https://github.com/DTitovAI/physics-commons-research/blob/553449711e2917b72badb955137924c086a28e48/pc-90311-weak-coupling/proof.md) gives
$$
 f(s)=\frac n s+\frac m{s-1},\qquad
 g(s)=\frac m s+\frac{dnt^2}{s-t},\qquad
 m=t(1-n)>0,\qquad (d-1)L=1-dt .
$$
In particular $n>0$, $n\ne1$, $t\ne0$. With $H=zw-n$ the only pole-free common curve of the last pair is
$$
 H=0,\qquad w=n/z,\qquad y=mz/(z-n),\quad v=-m/(z-1).
$$
The physical circle $|z|^2=n$ avoids $0,1,n$.

\newpage

Here are the inputs from [our fixed-data analysis](https://github.com/DelicateNorman/lens-ring-splitting/tree/5167833b20971ea522250dd2faec41db9e7f1b03). At the central data after setting $\lambda=0$, write $F=HA$, $G=HB$, cancelling the factors. On the ring,
$$
 A=\frac{R(z)}{z(z-n)^2},\quad B=\frac{R(z)}{nz(z-1)^2},\quad
 R(z)=\frac{(d-1)z^2(z-n)^2+
 (n(z-1)^2+m z^2)((z-n)^2/m+dn)}n . \tag{1}
$$
These [quotients](https://github.com/DelicateNorman/lens-ring-splitting/blob/5167833b20971ea522250dd2faec41db9e7f1b03/quotients.md) follow by differentiating in $z$ at fixed $w$. The quartic $R$ has no real root by positivity.

Write $I$ for local complex intersection length. [The residual calculation](https://github.com/DelicateNorman/lens-ring-splitting/blob/5167833b20971ea522250dd2faec41db9e7f1b03/residual.md) and [pole losses](https://github.com/DelicateNorman/lens-ring-splitting/blob/5167833b20971ea522250dd2faec41db9e7f1b03/base.md) give $\sum I(A,B)\le15$ in the open lens domain, including intersections on the ring. In outline the cleared residuals have bidegrees $(4,3),(3,4)$ with no common component, giving 25 by intersection on the product of projective lines. The cited estimates subtract at least ten at forbidden or infinite points.

Under pullback by $\pi$ these lengths cost at most five times as much by [the fiber bound](https://github.com/DelicateNorman/lens-ring-splitting/blob/5167833b20971ea522250dd2faec41db9e7f1b03/pullback.md). Indeed each fiber has length at most five by substitution $V=w+P(u)$, giving the fixed equation of a degree-four rational map. Filter a downstairs local quotient by residue fields and tensor with the upstairs ring. By right exactness each resulting successive quotient costs at most the fiber length locally. With $A,B,H$ now also denoting pullbacks at the limiting data, we have
$$
 \sum I(A,B)\le75,\qquad \sum I(A,H)\le20,                 \tag{2}
$$
the second by (1).

\newpage

## 3. A rational function from any approach to the ring

Suppose there is a violating sequence, with 136 regular images or, if (E) fails, 132 regular images selected on each lens. All physical rays stay bounded. Otherwise divide by the largest modulus, pass to limits and note that at a coordinate of limiting modulus one the normalized deflection vanishes. The next modulus must then be one by the recursion, contradicting the zero target after iteration. No coordinate can approach a pole since the other pole stays separated and the residue stays positive. Thus a subsequence of the selected images and all rays converges.

We may also require that the doubled rational system have only finitely many zeros in its open lens domain. Indeed for fixed parameters, the complex rational map of two coordinates to the two source coordinates has a nonzero Jacobian at a regular physical image, by complexification of the real derivative. A positive-dimensional fiber must then contain an irreducible curve of the critical locus. There are finitely many such curves, so only finitely many exceptional targets. An arbitrarily small real source shift keeps the selected regular images by the implicit function theorem and avoids these targets. Translating all coordinates and poles by the source shift restores source zero and preserves the limit.

The data with the selected ordered distinct regular images and the finiteness condition form a semialgebraic set in parameters and real ray coordinates. For instance finiteness of the complex zero set can be expressed by requiring each point to be isolated, using real quantifiers after denominator clearance. A discrete semialgebraic set is finite by cell decomposition. By [analytic curve selection, Coste, Theorem 1.15](https://indico.ictp.it/event/a02455/session/9/contribution/6/material/0/0.pdf), we may approach the same limit along a real analytic arc, with parameter $s\to0^+$. Use its complexification locally. Write
$$
 \lambda(s)=c s^\ell+O(s^{\ell+1}),\qquad c>0.
$$

**First omit the coupling.** Write $F_s^0,G_s^0$ for the equations in $z,w$ with the retained data varying along this arc but with $\lambda$ set to zero. For generic $z$ on the complex ring solve $G_s^0=0$ near $w=n/z$ by the implicit function theorem, since $(G_0^0)_w=zB\ne0$. The graph $w_s(z)$ has Taylor coefficients rational in $z$ by recursion. Take the first nonzero coefficient of $F_s^0(z,w_s(z))$ through order $\ell$. Denote that order by $k$ and set
$$
 D(z)=(z-n)^2[s^k]F_s^0(z,w_s(z)).
$$
If they all vanish, set $k=\ell$, $D=0$. This convention includes paths entirely inside the ring locus.

\newpage

**Change of pivot.** At a generic ring point take *any* analytic path in $z,w$ from that point with $H=O(s)$ and $G_s^0=O(s^k)$. Then $w-w_s(z)=O(s^k)$ and the first coefficient of
$$
             (z-n)^2F_s^0-n(z-1)^2G_s^0                 \tag{3}
$$
through order $k$ is $D(z)$ at order $k$ (possibly zero). Here and below the factors can use the initial $z$. Indeed the variation in $w$ at order $k$ cancels since $A/B=n(z-1)^2/(z-n)^2$. The conclusion also applies if $F_s^0=O(s^k)$ instead, by its nonzero normal derivative. In particular swapping $z,w$ in the definition gives
$$
                       D(n/z)=-nD(z)/z^2 .               \tag{4}
$$

**Possible poles.** Away from $0,1,n,\infty$ and the zeros of $R$, the defining graph is regular. At $z=n$, the pivot $G_s^0$ remains regular because $1/y$ extends holomorphically through $w=1$ and $g$ is regular at infinity. The derivative $zB$ is nonzero there by (1). Thus $w_s$ is analytic near $n$. In $F_s^0$ the possible poles come from $w_s=1$ and from $v$ hitting the moving pole near $t$. At $s=0$ these are each simple in $z$ since $w=n/z$ and $v=-m/(z-1)$. Multiply by both moving factors before extracting the coefficient. All earlier coefficients vanish, so after dividing back the coefficient has pole order at most two. Thus $D$ is regular at $n$ and by (4) at 1.

\newpage

Near $z=\infty$ use $1/z$ and $y$ as parameters. Solve $f_s(w)=z-y$ for $w$ near zero using the analytic inverse of $1/f_s$ there. Now $v=w-f_s(z)$ is regular with limit zero as $z\to\infty$. The pivot
$$
           G_s^0=d_s v-w-g_s(y)+(d_s-1)L_s
$$
is regular near $y=m$, with nonzero derivative $-g'_0(m)>0$ at the central point, since $m\notin\{0,t\}$ and the $y$ derivatives of $w,v$ vanish there. This gives the same graph for large finite $z$. In $F_s^0$ one possible pole is $z=\infty$ itself, the other comes from $v$ hitting the pole near zero. Again both are simple at $s=0$ in $1/z$. The same multiplication argument gives pole order at most two before multiplying by $(z-n)^2$.

Thus $D$ has pole orders at most four at infinity and two at zero. Its poles at roots of $R$ will be included with their **signed orders**, without a separate estimate of their sizes.

## 4. Restoring the first plane

Take the closure of the pole-free pullback of $H=0$ in the product of projective lines with coordinates $u,V$. Call this curve $\mathcal C$, retaining component multiplicities. Its bidegree is at most $(3,3)$ since $z,w$ have bidegrees at most $(1,2),(2,1)$. On each component use the compact normalization, so rational functions have ordinary orders in a local curve parameter. Each component maps nonconstantly by $z$ because fibers of $\pi$ are finite. Both $u,V$ are nonconstant. For instance if $V$ is constant, the identity $w=n/z$ requires $V-P(u)=n/(u-P(V))$ identically in $u$, impossible with two distinct poles. The same applies after exchange.

\newpage

On $\mathcal C$ define the meromorphic function
$$
 \mathcal D=D(z)+c_*\mathcal E,\qquad c_*=
 \begin{cases} c& k=\ell,\\0&k<\ell,\end{cases}
$$
where
$$
 \mathcal E=-\frac{(z-1)^2(z-n)^2}{m z^2}(z^2 V-nu)
 =-\frac{(z-1)^2(z-n)^2}{m z}\big(uP(u)-VP(V)\big).          \tag{5}
$$
Indeed the first variation of $(F,G)$ with respect to $\lambda$ at fixed retained data and coordinates is
$$
 (D_0,E_0)=(d(z-u)-g'(v)(w-V),\ d(w-V)-g'(y)(z-u)).
$$
Substitute the central ring formulas in $(z-n)^2 D_0-n(z-1)^2 E_0$ to obtain (5). Thus near a generic point of $\mathcal C$ on $F_s=0$, where $F_s,G_s$ include the coupling and use the moving first map $\pi_s$,
$$
                 G_s/s^k\ \longrightarrow\
                -\mathcal D/[n(z-1)^2] .                 \tag{6}
$$
Here $F_s^0=O(s^\ell)$ and the change-of-pivot argument is uniform for points tending to this point, since the implicit graph and its Taylor expansions are analytic on a neighborhood. The expansion works also for branches with fractional powers in $s$.

**When cancellation is possible.** We claim $\mathcal D$ can vanish identically on a component only under the tuning (E). For $k<\ell$ use $D\ne0$ and nonconstancy of $z$. Otherwise suppose $\mathcal E=-D(z)/c$ identically there. Then
$$
             V-nu/z^2=\frac{uP(u)-VP(V)}{z}
$$
is rational in $z$ on that component. The same assertion holds after exchanging $u,V$ and $z,w$, since the exchanged expression is $-z^2/n$ times the original.

\newpage

**Pole fibers.** Above $z=\infty$, $V$ stays finite because $V\to\infty$ would require $u\to\infty$ by $z=u-P(V)$, making $w\to\infty$. If $u$ is finite, the displayed function has limit $V$. If $u\to\infty$, then $V\to0$ by $w\to0$ and the same limit follows from the right side since $xP(x)$ is bounded at infinity and zero. Therefore $V$ has the same value $q$ at every point over infinity.

Choose a pole $p$ of $P$ different from $q$. At every point with $V=p$ we have $u$ infinite, since otherwise $z$ would be infinite. Then $w=p$ so $p\ne0$, $z=n/p$ is finite and the pole order of $u$ equals the order of $V-p$ by cancellation. Consequently $\deg u\ge\deg V$. The exchanged argument gives equality, so this fiber exhausts the poles of $u$. In particular $u$ is finite over $z=\infty$ and $q$ is the other pole of $P$. At poles of $u$, formula (5) forces
$$
                      p\in\{1,n\},
$$
since $D$ has no pole at a finite nonzero real point and $n/p$ must be $1$ or $n$ to suppress the pole in $z^2V-nu$. By exchange, at all poles of $V$ the value of $u$ is a pole $p'$ in $\{1,n\}$. Write $q'$ for the other pole.

**Degree one.** Above infinity, $u$ has a finite value $u_0$ with $P(u_0)=q$. These inverse values are simple and real since $P$ has positive residues and decreases strictly between and outside its poles. Put $h=1/z$. The equations
$$
             1/P(V)=h/(hu-1),\qquad V=nh+P(u)
$$
have a nonsingular implicit system at $h=0$, $V=q$, $u=u_0$, by simplicity of the pole and of the inverse value. Thus there is at most one local sheet for each such $u_0$, unramified over $h$.

\newpage

Writing $\mu_p,\mu_q$ for the residues, the expansion is
$$
 V-nu h^2=q-\mu_q h+
 \left(\frac{\mu_q\mu_p}{q-p}-(\mu_q+n)u_0\right)h^2+O(h^3).
$$
Rationality in $z$ forces the same $u_0$ on all sheets. Thus the map by $z$ has degree one. Since $P(V)=u-z$,
$$
 2\deg V\le\deg u+1,
$$
and the equal positive degrees of $u,V$ are one. Both are Möbius functions of $z$.

**Residues.** The pole of $u$ is at $r=n/p$, that of $V$ at $p'$. Expansion at infinity and its exchange at zero give
$$
        V=q-\frac{\mu_q}{z-p'},\qquad
        u=q'-\frac{\mu_{q'}}{n/z-p}.
$$
The poles are distinct since $V(r)=p$ and $u(p')=p'$ are finite. These values give
$$
 r-p'=\frac{\mu_q}{q-p}
      =\frac{\mu_{q'}p'}{p(q'-p')}.
$$
If $p\ne p'$ the two right sides have opposite signs since $p,p'>0$ and $q=p'$, $q'=p$. Hence $p=p'$, $q=q'$. At $r$, the residues of $u$ and $P(V)$ must coincide, so
$$
              \mu_q r/p=\mu_p(r-p)^2/\mu_q .
$$
Together these are exactly the relations (E).

\newpage

**Orders outside the open domain.** Consider the components on which $\mathcal D$ is not identically zero. Along each such component let the open set mean all finite allowed lens coordinates away from poles. On its complement the total pole order of $\mathcal D$, summed with component multiplicities, is at most **36**. Indeed the $z$ maps have total degree at most five by the fiber calculation, counting multiplicities at a generic $z$. Each of $u,V$ has total degree at most three by bidegree. The roots of $R$ lie over nonreal $z$ and are all in the open domain. To see this, $w=n/z$ is also nonreal, so neither $u$ nor $V$ can be infinite (the other would have to approach a real pole), nor can either hit a pole of $P$. The last two planes are allowed by the central formulas.

In the first formula (5) the coefficients of $V,u$ have poles only at infinity and zero, of orders at most four and two respectively as functions of $z$. The same bounds hold for $D$ off the open set. Taking the maximum rather than adding orders of summands, the total cost is at most
$$
                     (4+2)\cdot5 + 3+3=36 .
$$

If there is one simple cancelled component of degree one for each of $z,u,V$, the same calculation for the others gives at most
$$
                       (4+2)\cdot4+2+2=28.
$$

\newpage

## 5. The exceptional component

If $\mathcal D$ vanishes identically on a component, then (E) holds by Section 4. Call this component $\mathcal C_0$. There is at most one. Indeed (E) determines the two Möbius functions, and even when the poles are $1,n$ both orders cannot qualify. The two assignments would give respectively $(n-1)^2$ and $(n-1)^2/n$ for the residue at $n$. Write $r=n/p$, so $\{r,p\}=\{1,n\}$.

This component is simple. Near $z=\infty$ the triangular inversion of Section 4 works with $w$ in place of $nh$, as an independent input near zero. Thus $\pi$ is locally invertible at generic points of $\mathcal C_0$, and $H$ has multiplicity one there. The only parameters of this component outside the open domain are $0,\infty,1,n$. Indeed the poles of $u,V$ are $r,p$, and the fibers over $p,q$ of these Möbius functions are already accounted for by $0,\infty,r,p$.

**A new coefficient.** At a generic point of this component take the local inverse of $\pi_s$ varying analytically with $s$. Regard the full equations $F_s,G_s$ as functions of $z,w,s$. At $s=0$ they reduce to $HA,HB$ in the two-plane variables, so Section 3 works verbatim with the full equations. In particular at fixed $z$ solve $G_s=0$ for $w$ and put
$$
 D_*(z)=(z-n)^2[s^J]F_s
$$
at the first generically nonzero order $J$. The coefficients are rational by implicit recursion from the Möbius functions. Here $J>k$ by (3), (5) and the cancellation.

\newpage

Such an order exists. Otherwise the local analytic graph would solve both equations on an open set of $z$ for every sufficiently small $s$, contradicting the finiteness arranged in Section 3. The component is fixed by exchange, since $V(z)=u(n/z)$. Thus
$$
 D_*(n/z)=-nD_*(z)/z^2 .
$$
More generally, near a generic point, any analytic continuation with $F_s,G_s=O(s^i)$ for $i\le J$ gives (3) for the full equations to order $i$. Its order-$i$ coefficient is zero if $i<J$ and $D_*$ if $i=J$. This follows by the same normal derivative cancellation as before. One may vary $z$ along the continuation, since all lower coefficients on the graph vanish identically.

**Infinity and zero.** With $h=1/z$, use unknowns $w,V,u,y$ in the following equations, with the subscript $s$ indicating the moving data and $C_s=(d_s-1)L_s$:
$$
\begin{aligned}
 1/f_s(w)&=h/(1+\lambda-h(\lambda u+y)),\\
 1/P_s(V)&=h/(hu-1),\qquad P_s(u)=V-w,\\
 v&=(1+\lambda)w-\lambda V-f_s(z),\\
 G_s&=d_s v-w-g_s(y)+C_s=0.
\end{aligned}
$$
At $s=h=0$, $w=0$, $V=q$, $u=u_0=q+\mu_q/p$, $y=m$. The triangular pivots are $1/n,1/\mu_q,P'(u_0),-g'(m)$, all nonzero. Therefore the graph is analytic including this boundary. At $s=0$, $v=-mh/(1-h)$, so $F_s$ becomes regular on multiplying by $h$ and by $v$ minus the moving pole of $g_s$ near zero. The product multiplier has order two at the central data. As in Section 3 the pole orders of $D_*$ at infinity and zero are at most four and two.

\newpage

## 6. The two other boundary points

Use $T=1/u$ near the pole of $u$ at $z=r$. The exchanged point $z=p$ will have the same pole order of $D_*$ by the exchange identity. Solve
$$
 1/P_s(V)=T/(1-zT),\qquad w=V-P_s(1/T)
$$
analytically near $V=p$, with $z,T$ independent. At $s=T=0$ one has $w=p$ and $w_T=\mu_p-(\mu_p+\mu_q)=-\mu_q\ne0$. Set
$$
 v=(1+\lambda)w-\lambda V-f_s(z),\qquad
 y_{\rm act}=(1+\lambda)z-\lambda/T-f_s(w).
$$
The subscript refers to the value required by the middle-plane equation.

### Case $p=n$, $r=1$

Here $v$ diverges but $1/v$ is analytic. Solve $G_s=0$ with an independent $Y$ in place of $y_{\rm act}$ by
$$
 1/g_s(Y)=1/(d_s v-w+C_s)
$$
near $Y=t$. This is analytic since the pole is simple. Define
$$
 U_s=T(Y-y_{\rm act}),\qquad B_s=d_sY-z-g_s(v)+C_s .
$$
Both are analytic since $w$ is close to $n\notin\{0,1\}$. At $s=0$ we have $U_0=T(Y-z+f(w))$. At $T=0,z=1$ the second factor vanishes by the limiting ring and its $T$ derivative is $f'(n)w_T\ne0$, since $Y=t$ there for all nearby $T$ at $z=1$. Hence $U_s$ prepares to degree two in $T$. Its central roots are $T=0$ and the special graph $T=1/u(z)$.

\newpage

The product of $B_s$ over its two arguments supplied by these prepared roots is analytic in $z,s$, by the determinant construction detailed in Section 7. At fixed generic $z$ near 1, the root approaching the special graph solves the actual equations for $y$ and $G_s$, with $T\ne0$. Thus the order-$J$ coefficient of this product is
$$
                    B_0(z,0) D_*(z)/(z-n)^2 .
$$
We check that $B_0(z,0)$ has order exactly three at 1.

At $s=0$ regard $w$ as independent near $n$. Then $v=w-f(z)$ and $Y$ solves $g(Y)=dv-w+C_0$. Write $\mathcal B(z,w)=dY-z-g(v)+C_0$. It vanishes at $w=n/z$ and
$$
 \mathcal B_w=\frac{d(d-1)}{g'(Y)}-g'(v)
       =\frac{m+nt^2}{v^2}+O(v^{-3}).
$$
Indeed $Y-t=nt^2/v+O(v^{-2})$ and the two terms have leading numerators $-(d-1)nt^2$ and $m+dnt^2$. Uniformly for nearby $w$, $v=-m/(z-1)+O(1)$. Integrate from $n/z$ to $n$ to get the asserted cubic order of $\mathcal B(z,n)=B_0(z,0)$. It follows that $D_*$ has pole order at most three here.

### Case $p=1$, $r=n$

Now $w\to1$ and $v\to t$, while $y$ diverges. Introduce $Y=1/y$ independently, and let $t_s$ be the pole of $g_s$ near $t$. Determine $z,Y$ as functions of $T,s$ using
$$
 d_s v-w-g_s(1/Y)+C_s=0,\qquad
 Y(v-t_s)(d_s/Y-z-g_s(v)+C_s)=0 .
$$

\newpage

These equations extend analytically. At the central point $z=n,T=s=Y=0$ their derivative rows in $z,Y$ are
$$
 (d v_z,-(m+dnt^2)),\qquad (d v_z,-dnt^2),\qquad
 v_z=-f'(n)>0.
$$
Thus the implicit solution is analytic. Along it the remaining equation is measured by the analytic function
$$
                 S_s=T(w-1)(1-Y y_{\rm act}).
$$
On the central graph $T$ is a local parameter, since $u$ has a simple pole. Both $Y=(z-n)/(mz)$ and $w-1=n/z-1$ have simple zeros in it. Here $S_0=0$ identically.

For generic fixed $T$ near zero the two independent equations mean exactly $F_s=G_s=0$ at $y=1/Y$. To evaluate the actual pair replace that value by
$$
                y_{\rm act}=1/Y-S_s/[YT(w-1)] .
$$
Thus if the first nonzero order of $S_s$ in $s$ is $i$, both actual equations are $O(s^i)$. At that order their combination (3) has coefficient
$$
 \left[-d(z-n)^2-n(z-1)^2 g'(y)\right]
                  \frac{[s^i]S_s}{YT(w-1)},
$$
where all other quantities are central. On the ring the bracket is exactly $n(z-1)^2(z-n)^2/(m z^2)$. It is generically nonzero. The change-of-pivot rule of Section 5 forces $i=J$, since $i<J$ would give zero at order $i$, and vanishing through order $J$ would contradict $D_*\ne0$. The displayed expression therefore equals $D_*(z)$, with $z$ the central function of $T$. Its numerator vanishes to order at least two and the denominator to order three, giving pole order at most one.

In either case the total pole order of $D_*$ outside the open domain is at most $4+2+3+3=12$.

\newpage

## 7. Counting near the ring, including the exceptional derivatives

Use $\widetilde D=\mathcal D$ on the ordinary components and $\widetilde D=D_*$ on the cancelled component if present. Their respective orders of expansion in $s$ are $k$ and $J$. The analogue of (6) on the cancelled component follows by the same change of pivot using $J$.

For a point $p$ on the open part of $\mathcal C$ the local upper bound for distinct regular zeros converging to $p$ is
$$
 I_p(A,B)+I_p(A,H)+
 \sum_{\gamma\mid p} m_\gamma\operatorname{ord}_\gamma\widetilde D .       \tag{7}
$$
Here $\gamma$ runs over the branches at $p$ on the normalizations and $m_\gamma$ is the multiplicity of the corresponding component of $H=0$. A pole has negative order. Lengths with a unit factor are zero. The key point is that (7) is nonnegative even where $D$ has a pole.

**Local projection.** Take generic linear coordinates $X,Y$ about $p$ with $F_0=HA$ regular in $Y$, meaning its restriction to $X=0$ is not identically zero. By Weierstrass preparation use a monic polynomial in $Y$ times a unit for $F_s$. Let $J_s(X)$ denote the determinant of multiplication by $G_s$ modulo this polynomial. It is analytic in $X,s$ by Weierstrass division. For fixed nearby $X,s$ it is the product of $G_s$ at the prepared roots, including multiplicities, by triangularization on the local factors.

We recall two details. For a fixed $s$, when $J_s$ is not identically zero, its zero order at a given $X$ is the sum of local lengths of the pairs over that $X$ within the preparation. Indeed the cokernel of multiplication is the quotient by the two equations. Its length over the one-variable local ring equals the order of the determinant by diagonal reduction over this discrete valuation ring. Splitting the polynomial into the factors at the different $Y$ values gives the sum. This argument also gives the order of a product taken just over a central factor such as $A$.

\newpage

For a meromorphic function on a central branch, the product over all its sheets above $X$ has order equal to the order on the normalization. In a local parameter with $X=r^j$, a function $r^h$ times a nonvanishing analytic unit gives a product equal to $X^h$ times a unit up to sign. Repeated factors multiply the order by their multiplicity. These facts allow the calculation on a punctured disk, without solving for the perturbed roots at a singular point.

**First coefficient of the determinant.** For small generic nonzero $X$, the central roots of $H$ are separated from those of $A$, and the latter are away from the zeros of $B$ by (2). On the roots approaching $A=0$, the product of $G_s$ tends to the product of $HB$ there. This has order
$$
                        I_p(A,H)+I_p(A,B)
$$
in $X$ by the preceding calculation. On the roots approaching $H=0$, let $h$ be the sum of the orders of expansion over the local sheets of $H$, with multiplicities. Divide each term by $s$ to its own order. For the ordinary sheets use (6) and for the cancelled sheet use its analogue from Section 5. At generic nonzero $X$, roots tending to each central value are counted with the corresponding sheet multiplicities by continuity, including repeated factors. After division by $s^h$ the product over this group tends to the product of $-\widetilde D/[n(z-1)^2]$. It is generically nonzero, and the denominator is a local unit.

Thus all coefficients of $J_s$ below order $h$ in $s$ vanish identically, since they vanish at generic $X$. Its coefficient there is the product of the two limiting expressions. It extends analytically at $X=0$ by construction, and its order is precisely (7). This proves nonnegativity. The one-variable argument principle on a sufficiently small circle about zero applied to $J_s/s^h$ now gives (7) as the upper bound. Several different roots over the same value of $X$ are counted by the local lengths. In particular the argument has no regularity requirement on the map from the first plane to the ring.

\newpage

## 8. Summation and scope

Outside the ring use just $I(A,B)$ at limiting zeros, by the same local determinant calculation with a nonzero central determinant. On the ring include all open complex points in the sum of (7). Only finitely many terms can be nonzero, by (2) and nonvanishing of the meromorphic functions at generic points. Including points that are not physical cannot lower the sum, by nonnegativity of each local bound.

The sum of orders on each compact normalization is zero. The sum over the open domain, with component multiplicities, is therefore at most the pole budget on the complement. By (2) and Sections 4–6 we get
$$
 \begin{array}{lc}
 \text{no cancelled component}&75+20+36=131,\\
 \text{one cancelled component}&75+20+28+12=135 .
 \end{array}
$$
Only the first line applies when (E) fails. In either case the supposed selection of images is impossible. This proves the first split at a limiting ring.

For the compact-set statement, take a convergent subsequence of retained data in the compact set. If the limit has a ring the theorem applies. Otherwise a compact neighborhood within the admissible parameters avoids rings by the explicit classification. Use [Titov's compact estimate](https://github.com/DTitovAI/physics-commons-research/blob/553449711e2917b72badb955137924c086a28e48/pc-90311-weak-coupling/proof.md) for the latter case. This proves the uniform bound 155. Sharpness over such compact sets follows by using his fixed example with isolated limiting images.

The argument applies at either sign of the scaling $A_1-A_0$.

\newpage

## 9. A following binary with varying data

We now prove the uniform bound **159** as $\lambda=\epsilon_3\to0$ on every compact family of admissible retained data, including $\eta=\epsilon_2>0$. If the retained data converge and at least one real image of the limiting last binary is a target at which the limiting first pair has a ring, the bound improves to **155**. We do not claim sharpness for this split.

Take a convergent subsequence and use the same boundedness and real analytic arc selection as before if the bound fails. We use [Titov's isolated lengths](https://github.com/DTitovAI/physics-commons-research/blob/553449711e2917b72badb955137924c086a28e48/pc-90311-weak-coupling/length.md) and [his split argument](https://github.com/DTitovAI/physics-commons-research/blob/553449711e2917b72badb955137924c086a28e48/pc-90311-weak-coupling/proof.md), as in [our previous inputs](https://github.com/DelicateNorman/lens-ring-splitting/blob/5167833b20971ea522250dd2faec41db9e7f1b03/inputs.md). The last binary at the limit has three real axial images. Either all are simple with at most one additional simple nonreal pair, or one is triple with the other two simple and no nonreal pair. The isolated physical length of the preceding pair at a real target without a ring is at most 31, and at a nonreal target at most 33 with no ring possible. Isolated lengths multiply across the split.

Fix a limiting real axial image $\xi$ whose preceding pair has a ring. Continue it analytically on the real axis for the last plane alone, since $1-P_3'(\xi)>0$, including at a triple doubled image. The source is zero in the original coordinates. Use the normalization of Section 2 on the **first two** planes, with $T$ the difference of their first plane's two poles and $L=(A_0-\xi)/T$, allowing these quantities and $\xi$ to vary along the arc. Denote the arc parameter by $\sigma$ and $\lambda=c\sigma^\ell+O(\sigma^{\ell+1})$, $c>0$.

\newpage

Write $F^0,G^0$ for the uncoupled pair from Section 3 with target $\xi$. Let $q=\eta F^0$, $s=\eta G^0$ be the normalized output offsets. Put
$$
 \beta(s)=\frac{P_3(\xi)-P_3(\xi+Ts)}{T},
 \quad K_\sigma=\beta'(0),\quad K=K_0>0 .
$$
All quantities without an explicit parameter in formulas for the full equations may vary. The two final equations in $z,w$ are
$$
 U=q+\beta(s)+\lambda(q-L-y)=0,\qquad
 V=s+\beta(q)+\lambda(s-L-v)=0 .
$$
This follows by substituting the ray at $\xi+Tq$ and the preceding one at $A_0+Ty$. Here $V$ denotes the second equation only in this split. Subtract from $V$ the first equation times the analytic divided difference
$$
 J=\frac{\beta(q)-\beta(-\beta(s))}{q+\beta(s)}
$$
to obtain
$$
 V'=s+\beta(-\beta(s))+\lambda[s-L-v-J(q-L-y)] .
$$
For the first two terms write
$$
 s+\beta(-\beta(s))=(1-K_\sigma^2)s+O((1-K_\sigma^2)s^2)
                         +\chi_\sigma s^3+O(s^4).
$$
Indeed the quadratic coefficient is proportional to $K_\sigma(K_\sigma-1)$. At $K=1$ the limiting cubic coefficient is
$$
 \chi_0=-2(b_3-b_2^2),\quad
 b_j=T^{j-1}\sum_i\frac{m_{3i}}{(\xi-a_{3i})^{j+1}},\quad j=2,3 .
$$
It is nonzero by strict variance with weights $m_{3i}/(\xi-a_{3i})^2$ on the two distinct values $T/(\xi-a_{3i})$. These central operations also occur in [the fixed-data proof](https://github.com/DelicateNorman/lens-ring-splitting/blob/5167833b20971ea522250dd2faec41db9e7f1b03/neutral.md).

\newpage

## 10. The coefficient on the first pivot

Use $r=1$ for $K\ne1$, $r=3$ for $K=1$. At the limit the pair $U,V'$ has the form $Ha,H^r b$ with $a=\eta(A+\beta(s) B/s)$ by analytic continuation and $b$ a unit times $B^r$ locally at $q=s=0$. Therefore
$$
 \sum I(a,b)\le 15r,\qquad
 \sum I(a,H)\le6 .
$$
The first uses reduction modulo $B$ and additivity, together with the residual count from Section 2. The second follows since on the ring $a=\eta(A+KB)$ and its numerator has the factors $R(z)$ and
$$
                 C(z)=n(z-1)^2+K(z-n)^2.
$$

At a generic ring point first solve $q+\beta(s)=0$ without the last coupling by varying $w$ at fixed $z$. Its derivative is nonzero by the formula for $a$. Let $j$ be the first nonvanishing order of the resulting $s$ in $\sigma$, using infinity for identical vanishing. For finite $j$ the coefficient is
$$
                        S(z)=-\eta D(z)/C(z).
$$
Indeed the unperturbed change of pivot (3) applies to every finite order up to the first nonzero coefficient, since $q=-K_\sigma s+O(s^2)$. Equivalently, the graph with $G^0=0$ and this graph agree through the previous order by the implicit function theorem. Here $D$ uses that first order, without truncating at $\ell$. The same argument at each finite order covers identical vanishing. Section 3 shows $S$ is regular at $1,n$, has poles of order at most two at $0,\infty$, and has no other possible poles outside the open complex ring. Also $S(\sqrt n)=0$ by (4), since $R$ and $C$ have no real zero. The functions $D,S$ may have poles in the open domain. We retain signed orders there.

\newpage

Restoring the coupling changes $s$ on the implicit graph $U=0$ at order $\ell$ by
$$
                     c\,\frac{B}{A+KB}(L+y).
$$
This is obtained from the two normal derivatives $s_w$ and $(q+\beta(s))_w$ at the central point. Thus the explicit coupling contribution to $V'$ including this graph displacement at order $\ell$ is $c\,W(z)$, where all entries below are central and
$$
 W(z)=\left[K+(1-K^2)\frac{(z-n)^2}{C(z)}\right](L+y)-(L+v).
$$
This has simple poles at $1,n$ with nonzero coefficients, since $K>0$ and $m>0$, and is regular at $0,\infty$.

If $K\ne1$, the leading coefficient on the graph is obtained at order $\min(j,\ell)$ by adding the terms at that order from
$$
           (1-K^2)S\,\sigma^j,\qquad cW\,\sigma^\ell .
$$
If $K=1$, write $i$ for the order of $1-K_\sigma^2$ and $\alpha$ for its leading coefficient when finite. Take the lowest-order terms from
$$
 \alpha S\,\sigma^{i+j},\qquad
 \chi_0 S^3\,\sigma^{3j},\qquad c W\,\sigma^\ell .
$$
Omit all terms with infinite exponent. The preceding expansion proves these rules, since changes in the linear or cubic terms from restoring the coupling are of higher order in the triple case. Cancellation of the leading sum is impossible. A term with $W$ is distinguished by its pole at 1. If just the first two triple-case orders tie, $S$ is nonzero and nonconstant because of its zero at $\sqrt n$. In both cases the resulting nonzero rational function $Z$ has total pole order outside the open ring at most $4r+2$.

\newpage

## 11. Counting in the second split

Apply the determinant argument of Section 7 to $U,V'$ near each limiting point on this ring. The roots approaching $a=0$ contribute the order of $H^r b$ there. The roots approaching $H=0$ contribute the order of the nonzero leading coefficient $Z$. Thus the local bound is
$$
             I(a,b)+r I(a,H)+\operatorname{ord} Z .
$$
The last order uses the ring parameter $z$. The graph computation was at generic points. As in Section 7 the product on the sheets extends analytically in a generic local projection, so this bound stays nonnegative even at poles of $Z$. All finite points of the complex ring away from $z=0,1,n$ are allowed, since the last ray is the fixed point $\xi$ away from both poles of the final deflection. The same local calculation therefore applies at nonphysical points used in summing signed orders. Off the ring but over the same target use only $I(a,b)$.

We obtain at most
$$
                  15r+6r+4r+2=25r+2
$$
near the entire fiber, hence 27 for a simple last image or 77 for a triple one. With a nonreal pair and at least one ring the bound is $27+2\cdot31+2\cdot33=155$. Without a nonreal pair all lengths together cost at most $5\cdot31=155$, whether or not a ring occurs. With no ring and a nonreal pair the bound is $3\cdot31+2\cdot33=159$. This gives the claimed compact uniformity by passing to convergent subsequences.

In particular both uniform results concern a vanishing coupling with the other data in a compact subset of the admissible parameter space. They impose no universal threshold as masses vanish or poles merge. They do not determine the two unrestricted sharp image counts of PC-90311.
