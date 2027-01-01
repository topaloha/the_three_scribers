/-
  Kernel-checked identities of 2027-01-01 (SKELETON G8, D4, A59 σ2.12m to σ2.12n; ENGINE T5, T5′).
  Core Lean 4.24.0, no Mathlib: every statement is a polynomial identity over Int, proved by `grind`.
  A rational identity is stated with its denominators cleared; where homogeneity matters k = a/b.
-/
namespace ToD

/-- T5: γ² = N/D with N = (k+4)²(k−2)², D = 4k(k+1)(k−8); γ² − 1 and γ² − 9 are squares over D. -/
theorem T5_minus_one (k : Int) : (k+4)^2*(k-2)^2 - 4*k*(k+1)*(k-8) = (k^2+8)^2 := by grind
theorem T5_minus_nine (k : Int) : (k+4)^2*(k-2)^2 - 36*k*(k+1)*(k-8) = (k^2-16*k-8)^2 := by grind

/-- T5′: Joyce's parametrization at ξ² = 1/(k+1), 36ξ²(1−9ξ²)(1−ξ²)/(1−9ξ⁴)² = 9/γ², with u = k + 1 and denominators cleared. -/
theorem joyce_eq_T5 (k : Int) :
    36*((k+1)-9)*((k+1)-1)*(k+1) * ((k+4)^2*(k-2)^2) = 9*(4*k*(k+1)*(k-8)) * ((k+1)^2-9)^2 := by grind

/-- γ² in homogeneous form, k = a/b: G(a, b) = Nh/Dh, invariant under W₂, W₃, W₆. -/
def Nh (a b : Int) : Int := (a+4*b)^2*(a-2*b)^2
def Dh (a b : Int) : Int := 4*a*b*(a+b)*(a-8*b)
theorem gamma2_W2 (a b : Int) : Nh (-8*b) a * Dh a b = Nh a b * Dh (-8*b) a := by unfold Nh Dh; grind
theorem gamma2_W3 (a b : Int) : Nh (8*b-a) (a+b) * Dh a b = Nh a b * Dh (8*b-a) (a+b) := by unfold Nh Dh; grind
theorem gamma2_W6 (a b : Int) : Nh (8*(a+b)) (a-8*b) * Dh a b = Nh a b * Dh (8*(a+b)) (a-8*b) := by unfold Nh Dh; grind

/-- The critical points of k ↦ γ² are the fixed points of the three involutions:
    N′D − ND′ = 4(k−2)(k+4)(k²+8)(k²−16k−8), and the numerators of W₃k − k, W₂k − k, W₆k − k
    are −(a+4b)(a−2b), −(a²+8b²), −(a²−16ab−8b²). -/
theorem gamma2_critical (k : Int) :
    (2*(k+4)*(k-2)^2 + 2*(k+4)^2*(k-2)) * (4*k*(k+1)*(k-8))
      - (k+4)^2*(k-2)^2 * (4*((k+1)*(k-8) + k*(k-8) + k*(k+1)))
      = 4*(k-2)*(k+4)*(k^2+8)*(k^2-16*k-8) := by grind
theorem W3_fixed (a b : Int) : (8*b-a)*b - a*(a+b) = -((a+4*b)*(a-2*b)) := by grind
theorem W2_fixed (a b : Int) : (-8*b)*b - a*a = -(a^2 + 8*b^2) := by grind
theorem W6_fixed (a b : Int) : 8*(a+b)*b - a*(a-8*b) = -(a^2 - 16*a*b - 8*b^2) := by grind

/-- The two rooms on the hub (D4 σ2.12n): s = 4p − 1, k = 2s/p (a = 2s, b = p). -/
theorem room_mu2 (p : Int) : 8*p - 2*(4*p-1) = 2 := by grind
theorem room_z (p : Int) :
    p*(2*(4*p-1) - 8*p) * ((4*p-1)*(9*p-2)) = -p * (2*(4*p-1)*(2*(4*p-1)+p)) := by grind
theorem room_gamma2 (p : Int) :
    Nh (2*(4*p-1)) p * (p*(4*p-1)*(9*p-2)) = -(((4*p-1)+2*p)*((4*p-1)-p))^2 * Dh (2*(4*p-1)) p := by
  unfold Nh Dh; grind
theorem room_square (p : Int) : (p+2)^2 - (9*p-2) = (p-2)*(p-3) := by grind

/-- A59 σ2.12m, the last step of Bol's identity: ℓ = x³(x⁴ − 34x² + 1) = −x³r² with r² = −1 + 34x² − x⁴. -/
theorem bol_lead (x : Int) : x^3*(x^4 - 34*x^2 + 1) = -(x^3 * (-1 + 34*x^2 - x^4)) := by grind

end ToD
