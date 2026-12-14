# Two Kähler scalars and the Carter family

## Abstract

Two prescribed scalar curvatures determine the Einstein subclass of a separated pair of complex Kähler structures. Their difference gives two ordinary differential equations. Their sum matches the constant and quartic coefficients, leaving the cosmological constant free. We reconstruct the local Kerr–NUT–(A)dS metric from these data, evaluate both projective spin brackets and give a marked null-geodesic formulation. The calculation separates two measurements of curvature. The spin curvature retains the two Weyl eigenvalues, while the contracted Nester–Witten identity eliminates both. Exact coordinate and moving-frame calculations accompany the proof.

## 1. What the input specifies

Penrose's nonlinear graviton [1] uses an integrable family of totally null planes. For a generic member of the Carter family neither full family is integrable. The two repeated directions in each fibre nevertheless select useful complex structures. We describe a construction from their local eigenforms and moment coordinates. Its input includes a separated four-dimensional chart. A reconstruction from a holomorphic quadric in a separately specified half-flat twistor space would require additional work.

The background includes Flaherty's complex treatment of relativity [2], Derdziński's conformal Kähler results [3] and the ambitoric description of Einstein metrics [4,5]. Araneda [6] already obtains rotating and Plebański–Demiański examples by deforming twistor quadrics. Aksteiner and Araneda [7] study Kähler structures for black holes. Our purpose is to give a short scalar converse in one fixed gauge and to compare the two chiral brackets with a bundle calculation. We make no priority claim for the metrics, their hidden symmetries or their ambitoric structure.

The Schwarzschild construction of Adamo, Araneda, Seet and Sharma [8] starts from an ambient self-dual Taub–NUT twistor space. Section 6 compares its output with the static limit. The auxiliary null curves in Chien's twinor formulation [9] and the analytic source correspondences proposed in the November preprints of Isthmus [10] use different input. We assume neither proposal. All calculations are local in complex dimension four, with a bilinear metric and no implicit complex conjugation.

## 2. Separated data and the scalar converse

Take independent coordinates $x,T,y,S$ and arbitrary one-variable functions $A(x),B(y)$. Work where $DAB\ne0$. Put

$$D=x^2-y^2,\quad U=dT-y^2dS,\quad V=dT-x^2dS,\quad u=A/D,\quad v=B/D.$$

For $s=\pm1$ let $z_s=x+sy$. Start with the two closed eigenforms

$$dZ_s=dT-i x^2dx/A+i s y^2dy/B,\qquad dW_s=dS-i dx/A+i s dy/B.$$

Declare these to have eigenvalue $i$ under $J_s^*$ and the pair obtained by replacing $i$ by $-i$ to have eigenvalue $-i$. Indeed their combinations $dZ_s-y^2dW_s$ and $dZ_s-x^2dW_s$ are $U-i dx/u$ and $V-is dy/v$. The four covectors form a basis. Each eigensystem is locally exact, proving integrability. On a real positive slice the two pairs are conjugate. On a complex chart they are independent.

Choose the symplectic data

$$\widehat\omega_s=d(-1/z_s)\wedge dT+d(-sxy/z_s)\wedge dS=(E+sF)/z_s^2,$$

$$E=dx\wedge U,\qquad F=dy\wedge V.$$

Taking $\widehat g_s(X,Y)=\widehat\omega_s(X,J_sY)$ gives the same scaled tensor for either sign,

$$g=z_s^2\widehat g_s=dx^2/u+uU^2+dy^2/v+vV^2.$$

Direct multiplication gives $J_s=-g^{-1}(E+sF)$ in matrix notation. The structures commute, square to minus the identity and preserve the metric. Their volume forms have opposite orientations. Closedness and integrability imply $\widehat\nabla^s J_s=0$. Both are checked separately. Here and below $J$ on the complexified Lorentzian tangent bundle is a complex endomorphism.

**Theorem 1 (scalar converse).** For constants $m,b$, the two prescriptions $\widehat R_s=12(m+sb)/z_s$ hold if and only if for some constants $k,\epsilon,\Lambda$,

$$A=k-2mx+\epsilon x^2-\Lambda x^4/3,\qquad B=-k+2by-\epsilon y^2+\Lambda y^4/3.$$

These metrics obey $\operatorname{Ric}(g)=\Lambda g$. For either nonzero $m+sb$ the scale is recoverable as $g=[12(m+sb)/\widehat R_s]^2\widehat g_s$. If both vanish the specified moment coordinates still give the scale $z_s^2$.

**Proof.** The inverse is diagonal in the dual basis of $(dx,U,dy,V)$ and the coordinate volume density is $D$ up to sign. Contracting the curvature below gives $R=-(A''+B'')/D$. For functions of $x,y$ the Laplacian is $D^{-1}[\partial_x(A\partial_x)+\partial_y(B\partial_y)]$. Thus $\widehat R_s=z_s^2(R-6z_s\Delta(1/z_s))$ gives

$$D\widehat R_s=-z_s^2(A''+B'')+6z_s(A'+sB')-12(A+B).$$

Subtract the two prescribed equations and divide by $4xy$ on a dense open set. The result separates,

$$-A''+3A'/x+6m/x=4\epsilon,\qquad -B''+3B'/y-6b/y=-4\epsilon.$$

The homogeneous equation has basis $1,x^4$ in the first variable and $1,y^4$ in the second. The particular solutions are $-2mx+\epsilon x^2$ and $2by-\epsilon y^2$. Denote the homogeneous coefficients by $a_0,a_4,b_0,b_4$. In either original equation the remaining left side minus the right side is

$$-12[a_0+b_0+(a_4+b_4)x^2y^2].$$

Both sums vanish, proving the asserted form and its converse by substitution. Continuity removes the temporary division where appropriate for analytic data. The next calculation proves the Einstein assertion. In particular the scalar prescriptions leave the value of $\Lambda=-3a_4$ undetermined until the separated data are fixed.

## 3. Curvature and the two Killing spinors

**Theorem 2 (curvature).** Orient the orthonormal coframe $\theta=(dx/\sqrt u,\sqrt u U,dy/\sqrt v,\sqrt v V)$ in the displayed order. Let $P_s=(1+s*)/2$, $K_s=E+sF$ and $\Pi_s(\alpha)=K_s\langle K_s,\alpha\rangle/2$. On two-forms the full Riemann operator is

$$\mathcal R=\frac{\Lambda}{3}1+\sum_{s=\pm1}\frac{m+sb}{z_s^3}(3\Pi_s-P_s).$$

Here $\mathcal R(\alpha)_{ij}=R_{ij}{}^{kl}\alpha_{kl}/2$. This formula specifies all components. Subtracting the identity term gives the Weyl tensor. The two traceless blocks have eigenvalues $(2,-1,-1)(m+sb)/z_s^3$ and there is no mixed block. In a principal dyad $\Psi_2^{(s)}=-(m+sb)/z_s^3$ with the other Weyl components zero. We label $s=+1$ unprimed. The names of the two Hodge summands depend on orientation.

**Computation.** The following finite formulas specify all six connection forms without choosing a spin gauge beyond this coframe. Write $\theta^{ij}=\theta^i\wedge\theta^j$, $f=\sqrt u$, $j=\sqrt v$, and use subscripts for partial derivatives. Then

$$d\theta^0=(f_y j/f)\theta^{02},\qquad d\theta^2=-(j_x f/j)\theta^{02},$$
$$d\theta^1=f_x\theta^{01}+j(f_y/f-2y/D)\theta^{21}+(2yf/D)\theta^{23},$$
$$d\theta^3=j_y\theta^{23}+f(j_x/j+2x/D)\theta^{03}-(2xj/D)\theta^{01}.$$

For $C_{ijk}=d\theta^i(e_j,e_k)$ and $e_i$ the dual frame, set

$$\Gamma_{ij}=\tfrac12(C_{ijk}+C_{jki}-C_{kij})\theta^k,\qquad \mathcal F_{ij}=d\Gamma_{ij}+\Gamma_{ih}\wedge\Gamma_{hj}.$$

These solve the torsion equation. To see the curvature contraction directly, the off-shell diagonal Ricci entries occur in pairs $R_{00}=R_{11}$ and $R_{22}=R_{33}$ with sum $-(A''+B'')/(2D)$. Substitution of the quartics in $\mathcal F_{ij}(e_k,e_l)$ gives, in the ordered pairs $(01,02,03,12,13,23)$, diagonal entries $\Lambda/3+d_h(c_++c_-)/2$ and opposite entries $d_h\delta_h(c_+-c_-)/2$. Here $c_s=(m+sb)/z_s^3$, $d=(2,-1,-1,-1,-1,2)$ and $\delta=(1,-1,1,1,-1,1)$. All other entries vanish. This is the displayed operator. Its Ricci contraction is $\Lambda g$, its scalar is $4\Lambda$, and both the trace-free Ricci spinor and $G+\Lambda g$ vanish.

For explicit spin forms take $\ell=e_0+i e_1$, $n_0=(e_0-i e_1)/2$, $m_0=e_2+i e_3$, $\bar m_0=(e_2-i e_3)/2$. The bar denotes a null partner. In the column basis $P=(\ell,m_0,-\bar m_0,n_0)$ the solder matrix is the reshaped column $P^{-1}\theta$, and the quadratic form is twice its determinant. For $W=P^{-1}\Gamma P$ the two spin connections are $\operatorname{tr}_2(W)/2$ and $\operatorname{tr}_1(W)/2$. Lower the first index with the alternating spin metric to obtain $\Gamma_{AB}$ and its primed partner. The same partial traces of $P^{-1}\mathcal F P$ give their curvatures. This works because the two traceless factors act by the tensor sum, as checked on the computed matrices.

The principal form and its dual are

$$h=xE+yF,\qquad *h=yE+xF,\qquad \xi=g(\partial_T,\cdot).$$

Inserting the connection above gives $\nabla_c h_{ab}=g_{ca}\xi_b-g_{cb}\xi_a$ even before prescribing the scalar curvatures. Hence $dh=0$ and $\nabla_{(a}(*h)_{b)c}=0$. The projections $P_s h=z_sK_s/2$ give the two symmetric spinors under the usual bivector identification. Explicitly contract the corresponding two-form in solder indices with the alternating tensor on the opposite spin factor, dividing by its contraction with itself. Symmetrization over the three remaining indices kills the alternating factors on the right of the principal equation. This is the valence-two twistor equation in each chirality.

## 4. The Sparling identity and marked null geodesics

**Theorem 3 (bundle test).** Work on the orthonormal frame bundle or its spin double cover. Let $\eta_i=\iota_{e_i}\operatorname{vol}$ and $\varepsilon_{0123}=1$. Use the following normalization of the vector-valued Nester–Witten form, Einstein form and Sparling form [11],

$$W_i=\tfrac12\varepsilon_{ijkl}\Gamma_{jk}\wedge\theta^l,\qquad E_i=\tfrac12\varepsilon_{ijkl}\mathcal F_{jk}\wedge\theta^l=-G_{ij}\eta_j,$$
$$\sigma_i=\tfrac12\varepsilon_{ijkl}(-\Gamma_{jh}\wedge\Gamma_{hk}\wedge\theta^l+\Gamma_{jk}\wedge\Gamma_{lh}\wedge\theta^h).$$

The solder and connection formulas of Section 3 give these forms explicitly in a local section. For the full bundle transform them by $\theta\mapsto O^{-1}\theta$, $\Gamma\mapsto O^{-1}\Gamma O+O^{-1}dO$ with $O$ the vector image of the spin frame. The identities are

$$dW_i=E_i+\sigma_i,\qquad d\sigma_i=\Gamma_{ij}\wedge E_j,$$
$$d(\sigma_i+\Lambda\eta_i)=-\Gamma_{ij}\wedge(G_{jk}+\Lambda\delta_{jk})\eta_k.$$

**Proof.** Expand $dW_i$ by the structure equations. The epsilon contraction of the curvature is precisely minus the Einstein tensor in the three-form basis. The contracted Bianchi identity gives $dE_i=-\Gamma_{ij}\wedge E_j$. Apply $d^2=0$ and use $d\eta_i=-\Gamma_{ij}\wedge\eta_j$. This also proves that on shell $d\sigma_i=-\Lambda d\eta_i$. For the converse, contract the corrected differential with a vertical generator rotating any chosen pair $i,j$. Because the $\eta_k$ are horizontal and linearly independent, this recovers the whole row $G_{jk}+\Lambda\delta_{jk}$ up to sign. All rows must vanish.

Two distinctions matter. The differential has a connection leg on the bundle. In a chosen section the corrected expression becomes the horizontal four-form $-\Gamma_{ij}(e_k)(G_{jk}+\Lambda\delta_{jk})\operatorname{vol}$. Its vanishing in a single section is insufficient for the converse. Also, the curvature contribution to $dW_i$ annihilates both Weyl blocks. In a normal frame at an Einstein point the quadratic term vanishes and $dW_i=\Lambda\eta_i$ regardless of the Weyl eigenvalues. No recovery of those eigenvalues from this contraction alone is possible. The uncontracted spin curvatures retain them.

**Marked reconstruction.** On the cotangent chart write $\lambda=p_xdx+p_ydy+p_TdT+p_SdS$ and use the null hypersurface

$$2D\mathcal H=A p_x^2+B p_y^2+(x^2p_T+p_S)^2/A+(y^2p_T+p_S)^2/B=0.$$

This expression follows by inverting the reconstructed tensor. Away from the zero section the characteristic line of $d\lambda$ on the hypersurface is generated by the Hamilton field of $\mathcal H$. Quotient locally by this line and fibre dilations to obtain the five-dimensional space of complex unparametrized null geodesics [12]. The kernel of $\lambda$ descends as its contact distribution. Equivalently each null covector is a product of two spinors, yielding the two projective factors in the fibre over a point.

For the inverse construction keep the marked incidence correspondence, namely the family of skies labelled by the four coordinates. At a marked point the line of contact covectors pulled back to the correspondence gives the projective covectors annihilating the vertical tangent to the sky projection onto spacetime. As the ray varies these lines sweep the smooth projective null quadric. Its degree-two equation is unique up to a common factor because the quadric is irreducible. This recovers the conformal class. Normalize its inverse by $g^{-1}(dx,dx)=A/D$ using the separated data of Section 2, or use the normalized Kähler representative and its scalar there. The bundle test then verifies the Einstein equation for this scale. The spin forms pull back to the fibre product of the frame and null bundles over spacetime. They need not descend to the ray quotient. This construction requires the skies and a scale choice. The bare contact manifold alone does not supply either.

## 5. A direct Frobenius calculation

**Theorem 4 (projective obstruction).** Write $X_0,U_0,Y_0,V_0$ for the basis dual to $(dx,U,dy,V)$. Use the rational null partners

$$L=X_0+iU_0/u,\quad N_0=(uX_0-iU_0)/2,\quad M_s=Y_0+siV_0/v,\quad B_s=(vY_0-siV_0)/2.$$

The only nonzero pairings are $g(L,N_0)=g(M_s,B_s)=1$ and their transposes. For affine fibre coordinate $t$ put $X=L+tB_s$, $Y=M_s-tN_0$. They span a totally null plane. In this section $t$ is a spin coordinate, unrelated to physical time. With the convention of Theorem 2 the negative sign gives the primed $\alpha$ family and the positive sign the unprimed $\beta$ family.

Hold $t$ fixed in base derivatives. Define $h_1=-g(\nabla_X X,Y)$, $h_2=-g(\nabla_Y X,Y)$. Then $\mathcal D_1=X+h_1\partial_t$ and $\mathcal D_2=Y+h_2\partial_t$ are the horizontal plane lifts. Indeed $g(\partial_tX,Y)=1$, so these coefficients make the covariant change of the plane vanish modulo itself. Nullity supplies the other pairings. Set

$$Z=[X,Y]-h_1N_0-h_2B_s,\qquad a_1=g(Z,N_0),\qquad a_2=g(Z,B_s).$$

Torsion freeness gives $Z=a_1X+a_2Y$. Direct differentiation yields

$$[\mathcal D_1,\mathcal D_2]-a_1\mathcal D_1-a_2\mathcal D_2=-6t^2(m+sb)z_s^{-3}\partial_t.$$

For reproducibility the coefficient before simplifying is $Xh_2-Yh_1+h_1\partial_t h_2-h_2\partial_t h_1-a_1h_1-a_2h_2$. The first verifier calculates this bracket using unconstrained jets and only then inserts the quartics. The second checks the corresponding curvature polynomial by evaluating the chiral block on the isotropic vector $(2t,1-t^2,i(1+t^2))/2$ in the unnormalized Hodge basis. Its contraction has the opposite sign to the horizontal bracket.

The quartic in homogeneous spin coordinates is proportional to $\pi_0^2\pi_1^2$. Thus integrability of the entire family is equivalent to $m+sb=0$. When both halves survive the obstruction is a nonzero polynomial at every regular base point, yet vanishes at two double roots in each fibre. This excludes the ordinary one-chirality nonlinear graviton construction for the full conformal structure. It leaves constructions using distinguished sections or extra data untouched.

## 6. Rotation, NUT charge and the static limit

Set $x=q$, $y=ip$, $T=-i\tau$, $S=-i\sigma$, $b=in$ with real polynomial parameters. The Lorentzian line element becomes

$$g=D(dq^2/Q+dp^2/P)-Q(d\tau+p^2d\sigma)^2/D+P(d\tau-q^2d\sigma)^2/D,$$
$$D=q^2+p^2,\qquad Q=A(q),\qquad P=-B(ip)=k+2np-\epsilon p^2-\Lambda p^4/3.$$

Consequently $\Psi_2^{(s)}=-(m+si n)/(q+si p)^3$. The two numerators are independent over the complex numbers, with inverse $m=(\mu_++\mu_-)/2$, $b=(\mu_+-\mu_-)/2$ for $\mu_s=m+sb$. Real Lorentzian data make the two Weyl components conjugate. Both survive unless $m=n=0$. In the positive definite real chart with $u,v>0$ and real $x,y,b$ a single half vanishes at $m=-sb$, with the other surviving for $b\ne0$. These are different reality conditions.

For a rotating Boyer–Lindquist chart take $c=\cos\theta$, $q=r$, $p=N+ac$, $\sigma=\phi/a$, $\tau=t-(a^2+N^2)\phi/a$. Use

$$m=M,\quad n=N[1+\Lambda(a^2-4N^2)/3],\quad k=(a^2-N^2)(1-\Lambda N^2),$$
$$\epsilon=1-\Lambda(a^2+6N^2)/3,\quad H=(1-c^2)[1+\Lambda ac(4N+ac)/3].$$

Then $P=a^2H$. With $\chi=a(1-c^2)-2Nc$ and $Z=r^2+a^2+N^2$ the metric reads

$$g=D(dr^2/Q+dc^2/H)-Q(dt-\chi d\phi)^2/D+H(a\,dt-Zd\phi)^2/D.$$

The last formula extends directly through $a=0$ away from degeneracies. It is the starting point of the second calculation. In this gauge the latitude shift $N$ differs from the Weyl charge $n$ when the cosmological correction is present. Confusing them gives a wrong chiral numerator. The azimuth is local and no angular period has been fixed.

At $a=N=\Lambda=0$, $F_0=1-2M/r$ gives $g_S=-F_0dt^2+dr^2/F_0+r^2d\Omega_2^2$. Both Kähler metrics reduce to $r^{-2}g_S$. In the continued coframe the forms are $r^{-2}(-i\,dr\wedge dt-s r^2dc\wedge d\phi)$, up to the choice of square-root branches. With $dt=dt_K-(1-F_0)dr/F_0$ the metric becomes flat space plus $(2M/r)(dt_K+dr)^2$. This is the Kähler rescaling in [8, equations (3.20)–(3.21)]. Our scalar is $12M/r$. Matching [8, equation (3.25)] gives $M=2M_{\rm paper}$ in its $24M_{\rm paper}/r$ normalization. The comparison identifies the local metric output. We have not constructed a rotating analogue of their ambient coincidence locus.

## 7. Reproducibility and scope

The coordinate calculation constructs Christoffel matrices and transforms their vector indices into a rational frame before differentiation. It treats $A,B$ and their first two derivatives as independent jets. The exterior algebra for the bundle uses four solder and six connection generators. It differentiates the quadratic expression for $\sigma$ by the graded product rule. The tests compare every coefficient, including vertical terms. Only the Einstein specialization uses the quartic substitution.

The independent calculation differentiates the rotating coframe $(dr/f,-if(dt-\chi d\phi),dc/j,j(a\,dt-Zd\phi))$ with $f^2=Q/D$ and $j^2=H/D$. It solves the first Cartan equation and computes the curvature from the second. For the rescaled metric it computes the six sectional terms of the new connection and reduces the scalar numerator modulo the two quadratic relations for $f,j$. It checks the curvature polynomial independently of the direct Lie bracket. It also differentiates the section Sparling form by dualizing it to a vector and taking its divergence. The full vertical bundle calculation and scalar converse use the coordinate verifier alone.

Run verify_primary.py and verify_independent.py with Python and SymPy 1.14.0. Each prints a JSON object. The first passes 73 groups with 4,840 component slots and rejects 15 negative assertions. The second passes 34 groups with 806 slots and rejects nine. The 5,646 slots include symmetry partners and empty exterior coefficients. Neither this count nor the 24 negative assertions counts independent theorems or distinct perturbations.

Examples include radial and angular higher powers, unmatched polynomial constants, an incorrect conformal power, a conjugation of $J$ preserving its square but destroying integrability, a changed principal form and false claims of either chiral integrability. A radial perturbation $A\mapsto A+x^5$ gives $-4x^5/D^2$ in a coefficient of the corrected Sparling differential. The universal exterior identity remains valid. Negative results are nonzero rational functions, which may vanish at exceptional points.

The algebraic tests do not certify global quotients, real extensions across horizons, the analytic literature or a general solution of the googly problem. The essential restriction is the separated input. The two scalar equations constrain it sharply, while leaving no argument that an arbitrary Einstein germ admits such input.

## References

[1] R. Penrose, Nonlinear gravitons and curved twistor theory, General Relativity and Gravitation 7 (1976), 31–52.

[2] E. J. Flaherty, Hermitian and Kählerian Geometry in Relativity, Lecture Notes in Physics 46, Springer (1976).

[3] A. Derdziński, Self-dual Kähler manifolds and Einstein manifolds of dimension four, Compositio Mathematica 49 (1983), 405–433.

[4] V. Apostolov, D. M. J. Calderbank and P. Gauduchon, Ambitoric geometry I. Einstein metrics and extremal ambikähler structures, Journal für die reine und angewandte Mathematik 721 (2016), 109–147.

[5] K. Krasnov and A. Shaw, Kerr metric from two commuting complex structures (2025), doi 10.1088/1361-6382/adb531.

[6] B. Araneda, Twistor quadrics and black holes, Physical Review D 108 (2023), 044040, arXiv:2212.10491.

[7] S. Aksteiner and B. Araneda, Kähler Geometry of Black Holes and Gravitational Instantons, Physical Review Letters 130 (2023), 161502.

[8] T. Adamo, B. Araneda, S. Seet and A. Sharma, Schwarzschild black holes from twistor space, arXiv:2607.06236v2 (2026).

[9] C.-H. Chien, Curvature Integrability in Twinor Theory. An Ambitwistor Approach to the Twinor Googly Problem, arXiv:2611.26399 (2026).

[10] L. Isthmus, A projective twistor correspondence for local analytic Einstein germs, Hexagon 2611.00123v2, and Global twistor sources for analytic Einstein spacetimes, Hexagon 2611.00425v1 (November 2026, preprints).

[11] G. A. J. Sparling's bundle construction is discussed in L. J. Mason, Twistors in curved space time, Oxford thesis (1985), chapter 5. See also L. J. Mason and J. Frauendiener, The Sparling 3-form, Ashtekar variables and quasi-local mass, in Twistors in Mathematics and Physics, Cambridge University Press (1990), 189–217.

[12] C. LeBrun, Spaces of complex null geodesics in complex-Riemannian geometry, Transactions of the American Mathematical Society 278 (1983), 209–231.
