# A larger convexity radius from the same four tables

31 December 2026 · AI calculation for review · fixed lattice spacing, one blocking step

The two new settings can use radii **1/432 at background angle 1/93** and **1/392 at 1/180**, conditional on the geometric and matrix estimates in the cited work. The change is confined to the estimate for solving the block constraints. I have checked the arithmetic in two adapted programs. The new argument has had no separate review. No repository status has changed.

## 1. Choose one improvement in each row

The background angle bounds the fine plaquettes of a constrained stationary field. The radius bounds the largest Euclidean link norm of the free coordinate $z$. A larger radius permits more movement around that background. The two curvature floors multiply the sums of squared internal and crossing velocities, respectively.

| Setting | Original background, radius | A. Keep background, increase radius | B. Widen background, keep radius | Floors |
|---|---|---|---|---|
| Review 137, using R134 | 1/43, 1/1100 | 1/43, **1/1034** | **1/42**, 1/1100 | 1/100, 1/1000 |
| T48 | 1/93, 1/480 | 1/93, **1/432** | **1/84**, 1/480 | 1/20, 1/40 |
| T60 | 1/180, 1/435 | 1/180, **1/392** | **1/149**, 1/435 | 1/10, 1/20 |
| T72 | 1/480, 1/410 | 1/480, **1/372** | **1/301**, 1/410 | 1/8, 1/15 |

**Use A or B separately.** Pairing the two bold entries in any row fails the sufficient angle test below. That failure says nothing about the true limit of convexity. The first original row is on the Yang–Mills main branch. The three others are in the GitRAM-3 draft.

## 2. Why the lift is smaller

Use the block coordinates of [Review 137, sections 3–4](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/blob/f76f965d488f4290285e1337779be2dc56f3a8c5/docs/certificate-atlas/NOTE-YM4-SMALL-FIELDS-R137-20261230.md). The coarse sides are even and at least four. Fix the background $U$, the block frames and the target direction $C_f$ on each face. Write

$$
h_f(a)=\operatorname{Im}\big(C_f^{-1} V_f(U\exp a)\big),
\qquad a=z+\tau_U y,\qquad r=\|z\|_\infty.
$$

By construction $h_f(0)=0$ and $Dh_f(0)z=0$ for $z$ in the tangent space $Z$. The second cancellation is the key. First evaluate the residual at $z$ with the correction still zero.

For a reduced path with $m$ links, each exponential factor in its product at $tz$ has norm one, derivative norm at most $r$ and second derivative norm at most $r^2$. These bounds also hold for reversed links. The product rule gives $m$ diagonal terms and $m(m-1)$ ordered mixed terms. Multiplication by a unit quaternion and projection onto the imaginary part have operator norm at most one. Therefore

$$
\|h_f(z)\|\le \int_0^1(1-t)\left\|\frac{d^2}{dt^2}h_f(tz)\right\|dt
\le \frac{\nu_2}{2}r^2,
\qquad \nu_2=\mathbb E|P|^2=\frac{5321}{81}.
$$

The 10,473 reduced words give mean length $\nu=635/81$. Each word crosses its own face once and uses no crossing link of any other face. The correction can consequently be solved face by face. Let $A$ be the existing cap on $\|a\|_\infty$ and $\delta$ the table angle. In the notation of the [multiplier estimate](https://github.com/JesseBrown1980/Gitram-3/blob/73f2fc9efc6ba07177d4808388ebc0ff2dac6e95/search/angle_search/SHARPER-MULTIPLIER.md), set

$$
e=\frac{1057}{54}\left(\frac{101\delta}{100}\right)^2,
\quad q=\frac{2e}{2-3e},
\quad \Lambda=2e(1+q)+q^2/2,
\quad \alpha=1-\Lambda-\nu A.
$$

For a fixed face let $R_f$ be the orthogonal conjugation by $\kappa_f$ at $U$ from Review 137. Define $G(v)=h_f(z+\tau_{U,f} R_f v)$. For $|v|\le A-r$ the argument has maximum link norm at most $A$. The input estimate from Review 137 is $\langle u,DG(v)u\rangle\ge\alpha|u|^2$ there. Indeed, the corresponding lower bound at the background is $1-\Lambda$, and differentiating the path product with one crossing variation costs at most $\nu A$ in the change of the derivative. All four settings have $\alpha>24/25$.

Put $B(r)=r+\nu_2 r^2/(2\alpha)$. If $B(r)<A$, integrating the derivative on the segment from $0$ to $v$ gives, on $|v|=A-r$,

$$
\langle v,G(v)\rangle\ge \alpha |v|^2-|v|\,\|h_f(z)\|>0.
$$

This proves existence without assuming a solution in advance. If $G$ had no zero in the closed ball, the continuous map $v\mapsto -(A-r)G(v)/|G(v)|$ would have a fixed point by Brouwer's theorem, contradicting the displayed sign. Strong monotonicity gives uniqueness there and the derivative is invertible. At the zero, $|v|\le \|h_f(z)\|/\alpha$. The implicit function theorem gives the smooth local branch, and uniqueness joins these branches. The target direction stays positive. The source estimate at the background gives $|V_f(U)|\ge 1-2e$, and on the ball the change of the mean is bounded by $\nu A$. Hence the mean on the fibre still has positive component along $C_f$ because $1-2e-\nu A\ge\alpha>0$.

Each crossing link receives only its face's correction, with unchanged norm. Thus the full lifted displacement satisfies

$$
\boxed{\|a(z)\|_\infty\le B(r)=r+\frac{5321}{162\alpha}r^2.}
$$

For either choice in the table it suffices to check $B(r)<A$ and $b+4B(r)\le\delta$, where $b$ is the chosen background angle. The latter follows from the triangle inequality around a plaquette. The lift argument uses the derivative bound at $U$ and the length estimate on trial displacements before it uses the window estimate at the solved field. This order matters for option B. The remaining estimates use the original caps $A$ and $\delta$, so all their numerical inputs remain available.

## 3. Numerical checks and scope

| Setting | Table angle | Cap $A$ | Option A upper bound on $B(r)$, rounded up | Window surplus used |
|---|---|---|---|---|
| R134 | 1/36 | 1/1000 | 0.000999094647 | 1/400, plus the return charge |
| T48 | 1/48 | 1/400 | 0.002497599446 | 588/10000 |
| T60 | 1/60 | 1/360 | 0.002772052790 | 813/10000 |
| T72 | 1/72 | 1/340 | 0.002933066057 | 925/10000 |

The four original radius runs matched their recorded outputs byte for byte. I checked the window results in the hosted logs for [T48 and T60](https://github.com/JesseBrown1980/Gitram-3/actions/runs/52844060546) and the [successful T72 job](https://github.com/JesseBrown1980/Gitram-3/actions/runs/52842280109/job/163578701881). I did not regenerate the large window matrices locally. The new radii passed the adapted rational calculation and a separate adaptation of the existing fixed-point program. Both depend on the same analytic estimates. The alternate backgrounds were checked with exact scalar arithmetic.

The [draft, sections 9–10](https://github.com/JesseBrown1980/Gitram-3/blob/73f2fc9efc6ba07177d4808388ebc0ff2dac6e95/search/nonlinear/DRAFT-2.md) needs one wording correction. Its table gives an absolute-value heading for the logarithmic Jacobian. The proof supplies an **upper** bound $D^2\log \mathcal J[w,w]\le K\|w\|^2$. That is sufficient for the stated log-concavity argument. The underlying estimates at lifted caps above 1/1000 still deserve a separate reading, particularly the change of gauge slice and injectivity.

Even the T72 candidate at 1/372 requires $64\cdot20\cdot372^2=177{,}131{,}520$ under the draft's eight-standard-deviation comparison for a crossing coordinate, about 37 times $9^7$. This comparison is a planning estimate. It does not bound the probability of escaping the coordinate neighborhood across a whole lattice. Control of fields outside it, iteration and the continuum mass gap remain open.

## 4. An error in a secondary check

In [own137.py, line 264](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/blob/f76f965d488f4290285e1337779be2dc56f3a8c5/tests/review137/own137.py#L264), the left side has an extra factor of 36. For $b=1/B$, $A=1/H$ and $\delta=1/D$, the exact check for $b+4A\le\delta$ is

$$
HB\ge D(H+4B).
$$

At $(D,H,B)=(36,1000,43)$ this reads $43000\ge42192$. At $B=41$ it reads $41000\ge41904$, which is false. The old secondary check accepts both inputs. With the correction, 1/41 is rejected and the 1/43 output matches the original frozen receipt. The primary checker already uses the correct inequality. The published 1/43 arithmetic survives.

## 5. Replay

The accompanying archive includes an integer-only check of the lift, a second set of controls, and optional patches for tests in temporary copies. It leaves the pinned repository files alone. See the replay instructions in the archive. These checks cover the stated arithmetic and the new argument's inputs. They do not replace independent review of the geometry, window proof or paper.
