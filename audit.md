# Verification notes

## Physics and normalization

The reference equations are listed in Section 15. In the electrostatic limit the factor 1/(4π²) comes from the positive frequencies and the planar wavevectors. A change to squared frequency contributes a factor of one half in the measure. The derivative of the thermal occupation energy supplies the squared hyperbolic factor. Incorporating the remaining power of frequency gives the Wien maximizer 2.57567890992033… . Thus P(s) is a normalized conductance per static reflection for identical half-spaces. A comparison of P at two static values gives no direct ordering of their unnormalized conductances.

The three papers were checked for their optimization classes, sum rules and frequency conventions. The particular question with a prescribed static value, normalization by that value and comparison across all pairs was not located there. Searches of the Physics Commons catalog and existing proposals found related radiative bounds with different observables or constraints. This is a search record and cannot rule out missed prior work.

## Analytic checks

* On the real axis, an isolated perfect channel at a zero of the denominator has no weight in the wavevector integral. The continuous value of F is zero. The ratio F/Y can have a nonzero boundary value there. Keeping this distinction matters for the upper certificate.
* The positive Stieltjes measure may have a singular part. Integrating the boundary imaginary part sees only the absolutely continuous part. Using an inequality rather than assuming saturation keeps the upper bound valid. Three transforms of a two-atom measure check the static value using the new pole positions and residues.
* The obstacle construction uses no simply connectedness assumption for the continuation domain. The lift of the small half-disk is injective, the continuation across its diameter follows from reflection of the log modulus, and the normalization at zero removes the remaining affine freedom. The bounded covering has almost-everywhere boundary values. Convergence to an interior point along a vertical segment would force convergence inside a single sheet. These steps give a measure supported in a fixed bounded interval as the outer radius grows.
* The upper limit of the obstacles is finite by the linear bound in height. Interior derivatives converge after odd harmonic reflection in the common inner half-disk. Near the negative frequency axis used in the static sum rule, the full argument of U lies inside that neighborhood for sufficiently small static values. Outside this regime the numerical intercept and the independent thermal estimate suffice.
* The lower construction rescales even measures before taking the dilute limit. Evenness eliminates the linear term from the static inverse and the thermal integral. The error constants are uniform because the supports are bounded. No single optimizer or spectral density is assumed.
* At 0.07 both upper-bound arguments apply. The strict estimates in the proof are applied to individual trials before taking suprema, so the statements about suprema retain non-strict inequalities.

## Numerical checks

The first covering used 112-bit balls and second derivative bounds. It accepted 42,691 squares, with maximum depth 17. The alternate 166-bit gradient calculation used 168,510 gradient cells, 865,322 axis cells, 813 origin cells, 189 near-pole cells and two branch cells. These two methods share the tail bound, branch estimate and the underlying Arb library. Their local remainders, value evaluations and subdivisions differ.

The trial integral uses 192-bit arithmetic with an inversion formula for the dilogarithm. The discarded central angle has width 2⁻⁶⁰ and a bound included in each result. As a cross-check, Gauss–Legendre rules of orders 90, 180 and 360 integrated the imaginary reflection to recompute the static scale and evaluated the channel formula directly. The five finite trials agreed within 5 × 10⁻¹⁴. This last comparison uses floating point and does not enter the proof.

The direct wavevector integrals in [checks.py](checks.py) split the range at 1, 4, 12 and 62. Beyond 62 the squared denominator is at least 1/4 at every test point. The tail bound follows by integrating 16Y² q exp(−2q). The ten enclosures overlap the closed form and differ by less than 10⁻³⁸. Five invalid bands, six malformed node lists and five false or insufficient certificates were rejected.

The pair checker gives a trial above 0.83518945959 at 0.04 and an upper bound below 0.83517669611 at 0.14. Reversing the two inputs is inconclusive as expected. These comparisons use the full sum of rational kernels at the upper static value. The paper uses a looser quadratic estimate that also covers a continuum of larger values.

The universal covering, variational limits and inequalities require expert review. The programs certify numerical parts of the proposed proof and can test additional trial data.
