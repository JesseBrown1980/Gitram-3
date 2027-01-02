# Yang–Mills · Independent reading of Drafts 9 and 10

**2 January 2027 · AI mathematical review for Jesse Brown.** I checked the two uploaded texts against Gitram-3 commit [a2d931c](https://github.com/JesseBrown1980/Gitram-3/tree/a2d931c9de837b5c42312a7c1c7cecd8bf7878d7/search/nonlinear), reproduced both test suites and examined the arguments. This is a targeted reading. It does not certify the full chain of earlier reviews or supply external human review.

## Decision

| Item | Recommendation | Reason |
|---|---|---|
| [Review 145, PR 371](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/pull/371) | Merge at the recorded draft status | All 56 checks passed on f93f0b5. Both programs now enumerate the 16 orientations. The test includes deliberately omitting reflections. The note uses 3.66. |
| [Draft 9, Theorems I and J](https://github.com/JesseBrown1980/Gitram-3/blob/a2d931c9de837b5c42312a7c1c7cecd8bf7878d7/search/nonlinear/DRAFT-9.md) | Prepare Review 146 with the two-layer condition below | The existing probability and boundary counts cover it. I found no counterexample to I or J. Keep J's residual term. |
| [Draft 10, Theorem K](https://github.com/JesseBrown1980/Gitram-3/blob/a2d931c9de837b5c42312a7c1c7cecd8bf7878d7/search/nonlinear/DRAFT-10.md) | Give the proof its own second reading | The cluster argument is promising. The defect coordinates, fixed-boundary comparison and density estimates deserve explicit checks. Section 6 is downstream of K. |
| Draft 10, Corollary L | Hold the proof as written | The change of variables in the opening sentence of §6 fails even on a flat field. A proposed replacement follows in Part III. |

The mathematical advance sought in K is uniform exponential decay in the **fine field conditional on a fixed coarse field**. It would remove the additive residual of J for the narrower regime $\beta\ge9^{23}$, coarse angles at most $4\cdot10^{-11}$ and the stated smeared kernel. With one block in the smaller support, the bound improves on the trivial bound at distance 291. The coarse field can still carry long correlations. A second blocking step and the continuum mass gap remain open.

## I. A counterexample to Draft 10 §6

The [VOL14-C definition](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/blob/78ee3638fd6da52f8c8688ec61c4dd19a9d06d43/docs/certificate-atlas/NOTE-YM4-VOL14C-SYMMETRIC-PATH-BLOCKING-20261124.md) averages complete paths from centre to centre. For a path crossing link $\ell$ its product has the form $A_P W_\ell B_P$. Left multiplication on the link inserts the rotation **after** $A_P$. Moving it to the front conjugates the rotation by $A_P$.

Take $C=1$ throughout. Start with identity links, then use a gauge $h$ equal to the unit quaternion $i$ at all 27 source sites of one forward face and 1 elsewhere. This leaves every block centre fixed. Put $W_{xy}=h_xh_y^{-1}$. All plaquettes and all centre-to-centre products are 1.

Let $w=j$. Under the change proposed in §6 every path through the chosen face acquires precisely one factor

$$
h_x^{-1} e^{sj} h_x = (-i)e^{sj}i=e^{-sj}.
$$

Consequently the new normalized average is $e^{-sj}$, whereas the proposed new coarse link is $e^{sj}$. For $0<2|s|<100\tau$ the face kernel is multiplied by $\exp(-2s^2/\tau^2)$. Its value changes strictly, and the failure persists in a neighbourhood by continuity. The field lies at zero Wilson action, with all other averages on target. This issue cannot be removed by excluding large plaquette angles.

**Scope of the counterexample.** It refutes the pointwise equivariance used to derive the covariance formula. It does not disprove the locality inequality itself. It also does not affect the proof of K, which precedes that change of variables.

The accompanying integer test checks all 81 offsets with the independent shortest connector orders, 10,473 choices per orientation. It gets the opposite sign in every path and the expected positive sign on an ungauged control. It also verifies the axial identity used below.

## II. What to change before packaging

### Draft 9, §§4–5 · State both exterior layers

Write $\Lambda=\{B:\operatorname{dist}(B,D_f)\le d-1\}$. Interpreting “next to” as nearest neighbours leaves a gap. For $D_f=\{0\}$ and a sufficiently large torus, a coarse square with vertices $(d-1,0),(d,0),(d-1,1),(d,1)$ has distances $d-1,d,d,d+1$. It contains an inner face and outer faces that reach the second exterior layer. Their coordinates require the outer block at distance $d+1$.

**Suggested text for the event $A'$**

> Require every block at distance $d$ or $d+1$ from $D_f$, and every face with both endpoints in those two layers, to have coordinates in $K$. The event is measurable in the exterior field. It includes all frozen variables that can occur in an interaction containing an inner group.

Every relevant term is on a block, an adjacent pair, or one coarse plaquette. Two layers suffice. If all blocks within $d+2$ are good, the event holds by the small-field coverage bound. The count $n(2d+5)^4$ already dominates the enlarged set, and at most four positively oriented faces per block need charging. The same $\epsilon$ and the same estimate in J work. Avoid saying that Draft 10 has already established its conclusion when packaging Draft 9.

### Draft 10, §§3–5 · Details for the reader of K

1. **Membership in the chart.** A face between two $K$ blocks passes if its entire crossing tuple is in the image of the small $(x_f,v_f)$ chart with those endpoint values. Count failure of the chart as failure of the face. This also defines the rule for large tuples where a small logarithmic coordinate has no meaning. For a failing face of two $K$ blocks, mark both endpoints. A square inside a block can then serve that block and at most eight neighbours. For a square between blocks there are only its two endpoints. This supports the factor nine in Lemma 1.
2. **Product conditional law.** On nondefect blocks fix the based gauge and absorb that change on raw incident defect links using two-sided Haar invariance. Keep incident faces of defects as raw tuples. Freeze the two-layer collar in group coordinates. A face on the outer edge of the collar can have a reconstructed link depending on a free endpoint. Assign each term by *all* its group arguments, including both endpoint blocks in the shift. Any term touching a free group stays at least one block from the defects. Test the exact defect set also on neighbours of the defects. This test is entirely frozen. The remaining group domains are independent copies of the prescribed convex sets.
3. **Repair at fixed clusters.** Separate the raw variables being integrated out from the invertible contraction on the exterior groups. Injectivity belongs to the latter. The defect variables have been discarded and their integral estimated. At the cut keep the face variables fixed if one endpoint has zero weight, and charge the changed shift. The cutoff radius 1500 falls short of the other frozen collars. On small tori the shells have at most the infinite-lattice population by choosing shortest representatives.
4. **Rims.** Restrict logarithms of insertion intensities to admissible positive marks. A mark of zero local weight has zero intensity on both sides. In the comparison of four integrals, keep the factors depending on only one of the two fillings as independent positive weights. Only the common integral contributes a mixed derivative. The groups of each collar can be charged to the radius-three ball, with 129 lattice sites per defect. For Lemma 3 use the trivial bound 2 at distances at most 7. Beyond 7 the conditional smoothing of the observable is independent of the varying rim, and the two gradient supports are separated by at least the distance minus 7.
5. **Gas inequality.** Work on the hereditary positive support. The extra death contributes $-G_t$. The common deaths and births at the rate with the extra cluster present give the auxiliary generator. The remaining births multiply the difference at the original state. The bound on single additions controls oscillation by a finite sum through the empty configuration in each finite volume. Invariance identifies the limiting constant. For two positive intensities $u,v$ with log ratio bounded by $\varepsilon$, use $|u-v|\le(u+v)\tanh(\varepsilon/2)\le\varepsilon(u+v)/2$. Integration gives the factor $q^{|\gamma'|}\varepsilon$ without any smallness requirement on $\varepsilon$.
6. **Constants.** The squared rim difference per $\beta|\gamma|$ is bounded by $R_0=4\cdot129\cdot4.85\cdot10^{-8}$. This gives $300^2R_0e^{10/24}<3.42$ and $300^2\sqrt{R_0}e^{7/24}<603$. The stated 4 and 604 allow both. In the final sum charge a cluster to a nearest point of the support, retain $e^{-\operatorname{dist}(\gamma,D_g)/600}$ for summability, and cover its diameter by $3000(|\gamma|-1)$. The same estimates apply if a set meets an existing frozen region, since those arguments are constants under the conditional law.

I found no contradiction in this part of the gas argument. Its use of the earlier curvature and repair estimates remains conditional on their analytic justifications. A check on one of the imported estimates is in Part IV.

## III. Proposed replacement for the locality argument

**Status.** This is a new argument for review. It uses K's proof with two local changes of weight. Applying K only to the original law would leave a gap. The steps needing particular scrutiny are the uniform cap estimate and the use of Lemma 1 for the two modified weights. None of the existing integer replays certifies these steps.

### 1. Separate a single axial link

Fix all links except the central crossing link of face $f$. Write $a$ for the straight three-link product from centre to centre. Conditional on the fixed links this is a left and right translate of the crossing link, hence a Haar variable on $S^3$. The three offsets with all transverse coordinates zero give the same straight product after cancellations. No other offset traverses this crossing link. Thus

$$
V=z+ra,\qquad r=1/27,\qquad |z|\le 1-r,\qquad H=V/|V|.
$$

The zero of $V$, if present, is a single Haar-null point. The other kernels are independent of this axial link. Its six plaquettes all lie in the two endpoint blocks. Their transverse coordinates differ from the central one by a single step. All quantities used below are local to this pair. Use a prime for the analogous objects on the other face. For the stated separation $d\ge3$ these constructions involve disjoint variables.

### 2. Differentiate on the regular part

Let $w$ be an imaginary unit quaternion. Set $h=a\cdot V$ with the Euclidean dot product in four dimensions. On $h>0.99$ put

$$
X(a)=r^{-1}\left(wV-\frac{a\cdot(wV)}{h}V\right).
$$

This is tangent to $S^3$ at $a$. Differentiating the normalized direction gives $D_aH[X]=wH$. The norm is at most $27/0.99<28$ since $wV$ is perpendicular to $V$ and $|V|\le1$. This velocity transports the direction of the **whole mean**.

Take a continuously differentiable cutoff $0\le\chi\le1$. Multiply a factor rising from zero at $h=0.99$ to one at $h=0.995$ by six factors, one per incident square, each falling from one at $s_p=10^{-6}$ to zero at $s_p=10^{-5}$, where $s_p=1-\operatorname{Re} W_p$. Extend by constants off each interval. The cubic $3t^2-2t^3$ on a rescaled unit interval suffices. Define $Y=\chi X$ with zero extension.

On $K$ each path and the straight path are within $2.3\cdot10^{-4}$ of $C_f$, and all six angles are below $2.6\cdot10^{-4}$. Thus $\chi=1$ whenever both blocks and the face pass the $K$ condition. In particular **a nonzero residual $1-\chi$ forces a defect at an endpoint** under the support condition on the averages.

Let $k$ be the normalized hard-edge kernel and $k_\epsilon$ its product with a smooth decreasing radial cutoff equal to one through $100\tau-\epsilon$ and zero from $100\tau$ on. Use $0<\epsilon<50\tau$. Keep its original normalization so $0\le k_\epsilon\le k$. Write a dot for the derivative as $C_f$ moves to $e^{sw}C_f$. Simultaneous left translation preserves angular distance, so $\chi\dot k_\epsilon=-Y k_\epsilon$. Integration by parts on the axial sphere replaces the regular insertion $\chi\dot k_\epsilon$ in the integral by $F k_\epsilon$, where

$$
F=\operatorname{div}_{S^3}Y-\beta YS.
$$

On the support of $Y$, $|YS|\le6\cdot28\sqrt{2\cdot10^{-5}}<1$. Direct differentiation gives $\|DX\|<1000$ there, using $D V=rI$, $\|D h\|\le1+r$ and $h>0.99$. The cubic cutoff has $\|D\chi\|<2\cdot10^6$. Consequently $|\operatorname{div}Y|<10^9$ and $|F|\le2\beta$. These bounds are uniform in $\epsilon$ and $\tau$.

### 3. Bound the edge without differentiating through the jump

Here is the axial estimate needed for the residual. For every fixed $z$ as above and centre $C$, with $da$ normalized Haar measure, the angular variable $\theta=\operatorname{dist}(\widehat{z+ra},C)$ has density at most $10^6$ for $0<t\le10^{-12}$. For a continuous test factor in $a$, the corresponding weighted density is continuous in $t$ at positive radii in this interval. The same holds with the additional factor $\dot\theta$ on such a shell.

To see this, split $V=bC+V_\perp$, let $p=|z_\perp|$, $u=\tan t$, and use the equation $L=|V_\perp|^2-u^2 b^2=0$ with $b>0$. In converting level density for $L$ at zero into angular density multiply the integrand by $2u(1+u^2)b^2\le4$.

* If $p\ge r/4$, write $a=xC+\sqrt{1-x^2}\,\omega$. Here $x$ has density $(2/\pi)\sqrt{1-x^2}$ and $\omega$ is uniform on $S^2$. Its projection along $z_\perp$ is uniform on $[-1,1]$. The slope of $L$ in that projection is $2rp\sqrt{1-x^2}$. Integrating in the projection gives a level density at most $1/(\pi rp)$. For a test factor average also over the remaining azimuth. Endpoint equalities occur for a null set of $x$, since the two endpoint equations involve $(p\pm r\sqrt{1-x^2})^2=u^2(z_\parallel+rx)^2$ and neither holds identically.
* If $p<r/4$, the shell requires $|a_\perp|\le1/4+u/r<0.251$. In each of the two pole charts set $y=z_\perp+r a_\perp=\rho\omega$. Haar density relative to $d^3y$ is $1/(2\pi^2r^3\sqrt{1-|a_\perp|^2})$. Along the ray $|\partial_\rho b|<0.27$ in this region. The equation $\rho=ub>0$ has at most one root per chart and ray, with $|\partial_\rho L|\ge\rho$ there. The volume element contributes $\rho^2$, leaving at most $\rho\le u$ times the chart density. A root tending to zero contributes zero in the limit. Both charts together are well within the stated allowance.

These formulas give continuity by dominated convergence, including for $|\dot\theta|\le1$ since the angular derivative is continuous where $V\ne0$ and $0<\theta<\pi$. They work in local moving frames for $C$, with either chart argument valid in a neighbourhood of the split threshold by slightly enlarging its constants. The zero of $V$ adds no mass.

The kernel height is at most $100\tau^{-3}$ by integrating the Gaussian over the ball of radius $\tau$ in normalized Haar measure. The radial profile of $k_\epsilon$ is decreasing and has total variation bounded by that height. Since $100\tau<10^{-12}$, the shell bound gives, very conservatively,

$$
\sup_{z,C,\epsilon}\int|\dot k_\epsilon|\,da\le10^{10}\tau^{-4}
$$

at fixed $\tau$. The weighted shell formula also gives the derivative limit at the hard edge. The negative radial derivative converges as a measure to the interior derivative with its sign reversed plus the missing jump mass at $100\tau$. For the tiny interval at zero, use the bounded angular density and the vanishing variation of the smooth Gaussian there. For two disjoint faces apply the calculation in the two axial variables, with the smooth Wilson factor as a test function. The other kernels are bounded for fixed $\tau$ and fixed finite volume. This gives continuous limiting single and mixed derivatives, with a dominating bound independent of the smoothing width. Integrate the smoothed derivatives along parameter intervals and pass to the limit to identify them with the derivatives of the original partition function. One may smooth just the differentiated faces.

### 4. Enlarge the measure only on exceptional configurations

At each selected face define a positive local weight

$$
p_\epsilon=k+(1-\chi)|\dot k_\epsilon|.
$$

Use the original $k$ at every other face. Let $\nu$ be the resulting normalized law. This alteration preserves the original support and all based gauge symmetries. It vanishes on the entire $K$ chart. It only changes the internal weight of a cluster containing an endpoint defect. In particular no changed term contains a free group in the collar decomposition.

**Required extension of K.** Repeat Lemma 1 for this law. After the action comparison in Review 144 the repaired action is independent of the discarded inner face links. For each selected face incident on the cluster being removed, integrate its axial link first. With all other links fixed the bound in step 3 replaces the original factor $\sup k$ by at most $\sup k+10^{10}\tau^{-4}$. No other face kernel uses that link. A selected face in another frozen cluster is unchanged and cancels. In the lower comparison $p_\epsilon\ge k$, so the original lower estimate suffices. The extra logarithmic cost is at most $4{,}000{,}100$ per selected face, since $\sup k\ge1$ and $\tau\ge e^{-10^6}$. At most two faces are selected, regardless of volume or cluster size.

At $\beta_0=9^{23}$ even $3.45\cdot10^{10}$ per defect before the cut, minus $3\cdot10^{-17}\beta_0$ for the cut, minus $\beta_0/(3\cdot10^{11})$ and both new costs, leaves more than $4.94\cdot10^9$. The linear gain after the cut and price still dominates the original logarithmic cost as $\beta$ grows. For example, using $5.555\cdot10^{-12}-8.014\cdot10^{-13}-3\cdot10^{-17}-1/(3\cdot10^{11})>10^{-12}$, the derivative of the remaining logarithmic cost is at most $1100/\beta$. Hence the same $q=\exp(-\beta/(3\cdot10^{11}))$ is available.

The conditional free-group potential is unchanged. In the ratio of two insertion intensities the altered factors belonging to one cluster cancel, exactly as in Lemma 2. Lemma 3 uses the unchanged conditional measure. Lemma 4 needs only the resulting integrated rate bounds. This is the reason K's argument should extend with the same constants and endpoint defect probabilities at most $2q$. This extension is a proof obligation for the replacement and should be read independently.

### 5. Recover the mixed derivative

On the support of $p_\epsilon$ put

$$
B=\frac{k}{p_\epsilon},\qquad
D=\frac{F k_\epsilon+(1-\chi)\dot k_\epsilon}{p_\epsilon}.
$$

Define both as zero off the support. Then $0\le B\le1$ and $|D|\le2\beta$ by taking a weighted average of the regular and residual parts. Both observables use only the endpoint pair. With expectation under $\nu$, let $P=E[BB']$. Except when one of the four endpoints is a defect both factors equal one almost surely. Thus $P\ge1-8q>1/2$.

Dividing by the auxiliary partition function, the original partition function gives $P$. Its approximating single derivative integrals give $E[DB']$ and $E[BD']$, and the mixed integral gives $E[DD']$. This follows by the separate integrations by parts in step 2. Neither insertion depends on the other axial link. The single derivative uses the original kernel at the other face. The desired mixed derivative of $-\log \mathcal Z$ is the limit of

$$
-\frac{E[DD']E[BB']-E[DB']E[BD']}{P^2}.
$$

By the proposed extension of K each cross-face covariance is bounded by the two sup norms times $H_d=110002e^{-d/25}$. Replace each joint expectation by the product of its marginals one at a time. The resulting product terms cancel. The four errors are each at most $4\beta^2H_d$. Since $P^{-2}\le4$, the bound is at most

$$
64\cdot110002\,\beta^2 e^{-d/25}<3.2\cdot10^9\,\beta^2 e^{-d/25}.
$$

This would recover the stated numerical allowance for L **if the extension and the analytic inputs above pass review**. This calculation does not justify the original rotation of all 27 links.

## IV. Additional check on the imported density bound

The Draft 9 programs take the log-density bound as input. Here is an analytic estimate with slack. Use Euclidean link and group coordinates before the weighted rescaling. For an invertible $m$-dimensional matrix $M$ along a unit line use

$$
|(\log|\det M|)''|\le m\left(\|M^{-1}\|\|M''\|+\|M^{-1}\|^2\|M'\|^2\right).
$$

**Block.** In right-trivialized velocities, the gauge and slice derivative on link $xy$ has the form $\eta_x-\operatorname{Ad}(e^{b_\ell})\eta_y+\operatorname{dexp}_{b_\ell}t_\ell$, with $t$ in the linear slice. At zero the two spaces are orthogonal, and the anchored gradient bound checked in Review 144 gives $\|M_0^{-1}\|\le\sqrt{20}$. Each site occurs as target at most four times. The first and second derivatives of the rotation have operator norm at most 2 and 4 in unit directions, by differentiating the exponential of a skew operator. Integrating the rotation over the unit interval for the right-trivialized exponential gives 1 and $4/3$. Therefore the block derivative matrix has $\|M'\|\le5$, $\|M''\|\le10$, and $\|M-M_0\|\le5\max|b_\ell|$. On $K$, $\|M^{-1}\|<5$. The log-density Hessian is bounded by $648(5\cdot10+25^2)<440000$.

**Face.** Write $H(s,b,x,v)$ for the imaginary part of the mean product times $e^{-v}$, with the final factor inside the imaginary part. The equation $H=0$ defines the shift. The insertion estimate for paths of total length below $0.001$ gives $\|H_s-I\|,\|H_v+I\|<0.001$. Both inverses have norm below $1.002$. In an unscaled unit direction on the two blocks and face, the sum of input speeds per path before differentiating the shift is at most 12. Thus $|s'|<13$, total speed is at most 25 and $|s''|\le1.002\cdot25^2<700$. These estimates use at most ten internal steps, one crossing, and the factor $e^{-v}$. Repeated differentiation of a product of unit quaternions bounds the multilinear derivatives by products of the corresponding sums of speeds. In particular $H_s$ and $H_v$ along the solution have first derivative at most 25 and second derivative at most $25^2+700$.

Up to constants the face Jacobian in Lebesgue coordinates is the product of the 27 radial factors $j(x_\ell+s)$ and $|\det H_v|/|\det H_s|$, where $j(y)=(\sin|y|/|y|)^2$. Using Haar coordinates for $e^v$ adds a reciprocal $j(v)$. On the stated ball $|\nabla\log j|\le1$ and $\|D^2\log j\|\le2$, for example by the integral of $\cos(t|y|)$ from zero to one for the sinc function. The two determinants together contribute at most $2\cdot3(2\cdot1325+50^2)$. The radial terms contribute at most $27(2\cdot14^2+700)+2$. Their sum is below 80000 per face.

Each block is in at most eight such face bounds. Polarizing the local quadratic bounds gives the same operator norms for mixed directions. In a weighted pairing the weights across one local face term cost at most $e^{1/24}$ by subtracting the local minimum of the exponent. Even twice the unweighted total $440000+8\cdot80000$ is far below the $10^{12}$ allowance. This estimate assumes the coordinate and determinant formulas of Review 144.

## V. Reproduction and review priorities

| Local test on the pinned files | Outcome |
|---|---|
| Draft 9, both reference outputs | Byte-identical. All 18 compared values within the specified tolerance. |
| Draft 9, 29 deliberately changed copies | 13 refused, 16 detected by comparison. |
| Draft 10, both reference outputs | Byte-identical. All 8 compared values within the specified tolerance. |
| Draft 10, 22 deliberately changed copies | 20 refused, 2 detected by comparison. |
| New independent face test | 41,892 path choices, 5,000 exact tangent and projection checks, and the displayed budget tests passed. |

The two suites check arithmetic and selected changes to their programs. The rotation identity in §6 is absent from both. Running the independent test requires only Python 3.

~~~sh
python3 -I -B ym4_draft10_face_check.py
~~~

The pinned originals are [Draft 9 tests](https://github.com/JesseBrown1980/Gitram-3/tree/a2d931c9de837b5c42312a7c1c7cecd8bf7878d7/search/nonlinear/decay) and [Draft 10 tests](https://github.com/JesseBrown1980/Gitram-3/tree/a2d931c9de837b5c42312a7c1c7cecd8bf7878d7/search/nonlinear/gas). The four-way [main replay after PR 370](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof/actions/runs/53184712989) also passed. It predates both new drafts.

For the next reading, assess K through §5 independently first. Then check whether the axial shell estimate in III.3 and the conditional comparison in III.4 suffice to justify L. Keep separate verdicts for K, the original proof of L, and the proposed replacement. No repository state or proof status was changed by this reading.
