# Mathematical audit of the unified manuscript

## Scope and evidence

This review starts from commit c3872570205f12f939b2edf05e4e339a0f63cc23, preserved by tag `final-review-round2-start`. It covers the implicit threshold theorem, its explicit corollary, the finite-part formula and the coefficient limits. The detailed argument is in `supplement/full_mathematical_proof.tex`. Equation labels below refer to source labels and remain usable after pagination changes.

The original proof files, earlier reports and symbolic output were treated as claims to inspect. The recurrence and cancellation were rederived from the differential equation. The source-to-solution argument was checked through the Green kernels and their differentiated remainders. Symbolic checks supply additional algebraic evidence.

## Local equation and resonance — PASS

For q=±is and alpha=1/2+q, alpha(alpha−1)=−g. The Euler derivative on x=u⁻², y=p²u² and t=log u is D=−2x∂x+2y∂y+∂t. Thus the exact equation is (D²+2qD)F=(gx/(1+x)+y)F. Acting on xʲyᵏ multiplies constants by 4(k−j)(k−j+q). Its only zeros for s>0 are j=k. The nonresonant operator is invertible on finite polynomials in t, and each diagonal equation has one free polynomial constant.

At degree one, a=g/[4(1−q)] and b=1/[4(1+q)]. At (1,1), 2qc=a+gb, giving c=−τig/[4s(1+s²)]. The spectral coefficient is −Im(c₊)/s=A(g). At (2,2), the coefficient of t on the source side is (a+gb)c. Acting on ht² gives 4qht+2h, so h=c²/2. This calculation establishes the retained quadratic logarithm in both channels.

The constants D₁ and D₂ multiply the common series by 1+D₁xy+D₂(xy)² through degree four, because D(xy)=0. This accounts for their propagation without creating an additional quadratic logarithm. No assertion about factorization to all orders is used.

## Exact solutions and differentiated remainders — PASS with expanded proof

The inner Frobenius recurrence yields an absolutely summable coefficient majorant, bounded by sinh(π√g/2)/(π√g/2). On u≥2 it also permits differentiated truncation. The exact inner Green kernel satisfies G_I(u,u)=0 and ∂uG_I(u,u)=1. Its value and weighted first derivative are bounded by Cg√(uv). This gives an operator cost O(U²), hence ||p²K_I||=O(p) at U=p⁻¹ᐟ². The Cauchy-data remainder on [0,2] is O(p⁸) by the integral equation and Grönwall. The omitted fourth iterate costs O(p⁸U⁸)=O(p⁴).

The outer Green kernel has G_O(z,z)=0 and ∂zG_O(z,z)=−1. With the lower integration endpoint z, L_B∫z∞G_O(z,t)e(t)dt=e(z). The potential perturbation is positive on the source side, and its exact truncation is gp²z⁻⁴−gp⁴z⁻⁶+gp⁶z⁻⁸−gp⁸/[z⁸(z²+p²)]. The small-z kernel bound gives ||T_k||≤Cg p⁻ᵏ, ||T_r||≤Cg p⁴ and ||T_p||≤Cg p. The large-z bound uses the cancellation of the growing Bessel factor against the exponentially decaying source and leaves an integrable power. Every term in the exact remainder equation is O(p⁴) or smaller.

The supplement now contains Lemma `lem:integration_remainder`. A source bounded by M u^(β−3/2)(1+log u)^l with β<0 has a particular solution whose normalized Cauchy vector is O(u^β(1+log u)^l). This follows by integrating v^(β−1), including the derivative of the kernel. The corresponding outer integration uses β>0 at zero or β<0 at a fixed positive endpoint. Subtracting finite polynomials chosen by the differential recurrence and applying these estimates provides the link to exact solutions. At the first inner order the retained u², u⁰ and u⁻² solution powers cancel u⁰, u⁻² and u⁻⁴ source powers. The residual source is O(u⁻⁶ log u), so its inverse has normalized size O(u⁻⁴ log u). The retained second-order polynomial contains the full log² term. These steps give the stated bounds for both Cauchy entries.

Two explanatory errors in the previous supplement were corrected in this review. A remainder-equation substitution accidentally read T₁(p²f₁)−T₂f₀=f₂ instead of T₁f₁−T₂f₀=f₂. An illustrative single-kernel calculation incorrectly identified a_τ+a_−τ with 2qc. The total resonant coefficient is (a_τ+gb_τ)c/(4q), obtained after contributions are collected in their channels. The final coefficient c²/2 is unchanged.

## Matching determinant and phase — PASS

The unperturbed normalized matching matrix has determinant 2is and inverse norm (1+√g)/(2s). The retained matrix differs by O(p), hence is invertible for sufficiently small p at fixed g. At a spectral root the two Cauchy vectors are linearly dependent. Their independently normalized representatives need not be equal. Bilinearity of the determinant transfers the O(p⁴(1+|L|)) vector error to the channel determinant.

The coefficient of z^(1/2+q) in √z K_is(z) is C_q=Γ(−q)2^(−q)/2. This sign was corrected in the preceding review and remains consistent throughout. The leading product Z₀=𝒜_σ,− C₊p^is has argument −nπ at p₀ on the inherited phase lift. The inherited relation p/p₀→1 selects a neighborhood of that lift, and |Z| is bounded below. The elementary sine bound therefore gives the phase bound without invoking an unproved derivative estimate for an implicit-function argument.

The retained local factor is 1+cp²t+c²p⁴t²/2. Translation log z=t+L corresponds, through these terms, to multiplication of the outer amplitude by exp(cp²L). The common matrix carries the t² term, and that amplitude supplies the cross term and L² term. Its logarithm is linear in L. The remaining degree-four terms have at most one logarithm. This proves `eq:T2` at fixed g.

## Finite parts and B_sigma — PASS

The subtraction S_sigma contains the u, u⁻¹ and conjugate oscillatory terms of the squared zero-energy solution. The remaining integrand is O(u⁻³). The primitive Pi_sigma is fixed explicitly, including its constant convention. The inner Wronskian derivative is phi₀² and its value at zero vanishes. Its finite constant is J_sigma=4s Im D_sigma,−^I+K_I, with K_I=g/[2(1+s²)²]. The positive sign follows from 2is(D₊−D₋)=4s Im D₋.

The outer constant is −4s Im D₊^O+K_O=−H, with K_O=−K_I and H=g[log 2−1/2+Re Psi(−1+is)]/(1+s²). Subtraction gives 4s Im(D_sigma,−^I+D₊^O)=J_sigma+H−2K_I. Multiplication by −1/(4s²) gives the displayed B_sigma formula. The article now includes the monomial Wronskian rule and the two cross-term constants. The difference B₁−B₀ depends only on J₁−J₀.

The Mellin formula follows from two Schwinger representations followed by a gamma integral and a beta integral. Subtracting the small-argument Bessel-square powers through t² makes the remaining integral analytic for Re(mu)>−4. Adding the rational monomial primitives gives the meromorphic continuation. At mu=−2 its Laurent constant equals the cutoff finite part, including oscillatory terms. Expansion of Gamma(−1+epsilon/2) and Psi(−1/2) yields exactly the combination log 2−1/2+Re Psi(−1+is). The full argument appears in the main article, so B_sigma has equal analytical standing with A and C.

## Explicit scale and physical energies — PASS

Set delta=log(p/p₀), S=A L₀+B_sigma. The implicit theorem first gives delta=O(p₀²(1+|L₀|)). Substitution of p=p₀exp(delta) gives p₀²exp(2delta)(S+A delta). One further iteration contributes p₀⁴(2S+A)S. Its quadratic-log coefficient is 2A². The next Taylor error is O(p₀⁶(1+|L₀|)³), absorbed by the theorem remainder. The coordinate-change part of the linear logarithm is A²+4AB_sigma, and the remaining implicit contribution has not been determined.

For exp(k delta), the quadratic-log coefficient is (2k+k²/2)A². Thus p/p₀ has 5A²/2, and E/E₀ has 6A². The Rabi section derives the spinor elimination and scale change explicitly, with eta=omega₀/(2omega), g=eta² and p=kappa². Spatial parity is preserved by spin rotation, component reconstruction and positive coordinate scaling. The known mapping is attributed to Lo. No additional spin degeneracy is inferred from the scalar equation.

## Critical limits — PASS for coefficients, OPEN for joint spectral uniformity

The normalized connection-coefficient phase tends to −1 with slope 4−6 log 2+(−1)^sigma π. The compact part of the norm integral divided by |𝒜|² vanishes. On u≥1 the zero-energy Volterra operator has norm at most 5/16 uniformly for 0<s≤1. Its first iterate is a_−u⁻² and its error is O(u⁻⁴), bounded using the integral of v⁻⁵ log(v/u). After squaring and subtraction, the normalized integrand has an integrable O(u⁻³) majorant and tends pointwise to zero. Dominated convergence gives the stated limit of J_sigma and hence of s²B_sigma. The rational A formula also gives s²A→1/16 and s⁴C→1/128.

The spectral constants depend on inverse powers of s. Uniformity in the joint critical and threshold limits is therefore unproved by this argument. Dominated convergence supplies no O(s²) rate by itself.

## Verification records

`review/round2_quick_check.txt` records the disposable-copy algebra and saved-data check. `review/validate_saved_data.py` checks the saved samples without searching for roots. See `NUMERICAL_VALIDATION.md` for the scope of numerical evidence and `REMAINING_ISSUES.md` for unresolved questions. Successful compilation and symbolic identities are supporting checks, separate from the analytical estimates above.
