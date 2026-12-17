# Numerical validation and uncertainty scope

## Data and reproduction

The current analysis uses the existing coefficient, eigenvalue, convergence and near-critical tables in `supplement/data/`. The 126 root records reduce to 123 distinct triples (g,sigma,n), with later precision records taking precedence. The fixed threshold rule n≥1 and p₀<0.15 selects 101 levels at eight couplings in two parities. The other 22 levels are excluded from threshold diagnostics.

Run `python review/validate_saved_data.py` for data counts, status checks, deepest-level diagnostics and a comparison of the actual boundary formulas at two saved roots. It writes `review/saved_data_validation.json`. Run `python quick_check.py` for the temporary-copy algebra and diagnostic reconstruction. Plot generation uses `python supplement/code/v13_plots.py --fig-dir build/plots`. These commands do not search for eigenvalues. Original CSVs are retained byte for byte.

## Four approximants

For each saved root use p_app=p₀ exp(S), with S successively equal to 0, A p₀²L₀, A p₀²L₀+B_sigma p₀², and A p₀²L₀+B_sigma p₀²+C p₀⁴L₀². The revised figure shows relative momentum errors in four panels, with a separate panel for each selected coupling and parity. Every contribution is evaluated from decimal strings at 120-digit precision before conversion to plotting coordinates. The displayed table uses the same approximants. This identifies the improvement due to B_sigma independently of the fourth-order term.

Qp=Rp/(p⁴L²) should tend to zero. Q₀=R₀/(p₀⁴L₀²) should tend to C. T₀=(R₀−C p₀⁴L₀²)/[p₀⁴(1+|L₀|)] tests the stronger remainder scale. Finite sequences test these predictions. Their endpoints do not establish mathematical limits. For example, the deepest saved g=5 odd level has Q₀/C about 1.346 and Qp/C about −0.0333. The relatively slow inverse-logarithmic convergence remains visible.

The 18 near-critical records compare the normalized integral and s²B_sigma with their analytical limits. The observed O(s²) rate is empirical. It is not inferred from dominated convergence.

## Resolution criteria

The original thresholds are retained exactly. R₀ and T₀ require estimated relative uncertainty at most 5%. The Qp and Q₀ uncertainty estimates must be at most 0.5% of C. All 101 threshold levels pass the R₀, Qp and Q₀ criteria. Exactly 100 pass the T₀ criterion. The point (g=0.5,sigma=0,n=6) has approximately 5.705% relative T₀ uncertainty and remains unresolved. It is marked with an open symbol in the remainder plot.

The uncertainty propagation includes sensitivity to p, p₀, A and B_sigma and to the diagnostic denominators. For p<1, d[p⁴(1+|log p|)]/dp=p³[4(1+|log p|)−1]. The saved-data checker also confirms that each rounded root error estimate is at least the maximum of the two cutoff/refinement changes and the intermethod difference, within the rounding of the error strings.

## Actual outer boundary conditions

Reading `v10_run.py` reveals that an earlier manuscript statement about a common Bessel condition for both main solvers was inaccurate.

| Calculation | Variables and boundary |
| --- | --- |
| Method 1 | Liouville coordinate u=sinh t and Prüfer phase, initialized from the derivative of √z K_is(z) at z=Y. |
| Method 2 | Logarithmic coordinate xi=log(1+u), inward/outward normalized Wronskian. Its outer derivative is −k−k′/(2k)+(3k′²−2kk″)/(8k³), with k²=p²−g/(1+u²). This uses the full Lorentzian potential. |
| Taylor check | An order-36 integration in u, using the Bessel boundary at Y=38 on the eight-level subset. |

The first two methods share the origin parity conditions, the physical recessive outer solution and the Bulirsch–Stoer–Gragg integration machinery. They use different state representations and different finite-cutoff approximations. The third calculation tests discretization but shares the Bessel approximation with Method 1. The revision states these dependencies explicitly.

Saved checks move Y outward by eight and tighten precision and tolerance. Method 2 also changes the matching point. The convergence table tests further matching-point variation and Taylor integration. These checks reduce the chance of an undetected finite-cutoff bias, while their combined changes do not isolate every source of error.

The targeted comparison in `saved_data_validation.json` evaluates both boundary derivatives at the same saved root and Y. Dividing the u-derivative by p gives a dimensionless derivative. At (0.5,0,6), Y=100, the two formulas differ by 7.3195×10⁻¹¹. At (5,1,8), Y=65, the difference is 6.2569×10⁻⁹. These are boundary derivative differences, not relative eigenvalue errors. Inward propagation through the forbidden region attenuates the associated growing-solution admixture. The leading Lorentzian correction to the Bessel derivative has scale g p²/(2Y⁴), approximately 8.72×10⁻⁴³ and 1.80×10⁻¹⁷ in these two cases. This scale follows by linearizing the outer Riccati equation and using exponential decay over an interval of order one. It is reported as an asymptotic diagnostic, with no certified conversion to an eigenvalue bound.

## What is guaranteed and what is estimated

The Frobenius modulus sum gives an analytical tail bound for the coefficient integral. Its largest reported contribution to B_sigma is below 9.95×10⁻³⁹ on the grid. The maximum combined coefficient estimate is below 3.02×10⁻³⁷ and includes quadrature sensitivity. Arbitrary-precision floating-point evaluation of an analytical bound is not directed-rounding interval certification. Solver agreement, cutoff changes and quadrature changes likewise provide sensitivity estimates. The article does not claim a rigorous absolute error bound for each saved eigenvalue.

No bulk spectrum, quadrature grid or new spectral coefficient was computed in this review. The earlier supplied manuscript includes lower-precision phase and shooting records and historical B tables. Those remain in `reference/next_order_source/reproducibility/` and are not substituted for the final high-precision inputs.
