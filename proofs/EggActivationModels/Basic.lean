/-
SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama
-/
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# CaMKII activity stays a fraction

`camkii_decoder` integrates the CaMKII model `dA/dt = (1 − A)·h/τ_on − A/τ_off`
with explicit Euler steps of size `dt`, where `h = Ca^n/(K^n + Ca^n)` is a Hill
function of the calcium level. An Euler step can overshoot: with too large a
`dt` the simulated activity leaves `[0, 1]` and no longer means "the fraction of
CaMKII that is active". This file proves a sufficient condition under which it
cannot, `dt·(1/τ_on + 1/τ_off) ≤ 1`, which the Rust code checks before it runs.
(It is not necessary: `dt ≤ min(τ_on, τ_off)` already keeps a step in `[0, 1]`;
the stricter condition also stops a step overshooting the level it heads for.)

Definitions mirror the Rust functions. Every theorem named in `claims.yaml`
lives in the `EggActivationModels` namespace.
-/

namespace EggActivationModels

/-- One explicit Euler step of the CaMKII model from activity `a` with Hill input `h`,
as in the loop of `camkii_decoder`. -/
noncomputable def eulerStep (a h dt tauOn tauOff : ℝ) : ℝ :=
  a + dt * ((1 - a) * h / tauOn - a / tauOff)

/-- The Hill function `Ca^n/(K^n + Ca^n)`, with real powers. -/
noncomputable def hill (ca k n : ℝ) : ℝ :=
  ca ^ n / (k ^ n + ca ^ n)

/-- The simulated activity for the calcium samples `ca`: `A 0 = 0`, and `A (i + 1)` is one
Euler step from `A i` with the Hill input of sample `i + 1`, as in `camkii_decoder`. -/
noncomputable def activity (ca : ℕ → ℝ) (k n dt tauOn tauOff : ℝ) : ℕ → ℝ
  | 0 => 0
  | i + 1 => eulerStep (activity ca k n dt tauOn tauOff i) (hill (ca (i + 1)) k n) dt tauOn tauOff

/-- `egg:EULER-STEP-IS-FRACTION`: if `0 ≤ a ≤ 1`, `0 ≤ h ≤ 1`, `τ_on, τ_off > 0`,
`dt ≥ 0` and `dt·(1/τ_on + 1/τ_off) ≤ 1`, one Euler step stays in `[0, 1]`. -/
theorem eulerStep_mem {a h dt tauOn tauOff : ℝ} (ha₀ : 0 ≤ a) (ha₁ : a ≤ 1) (hh₀ : 0 ≤ h)
    (hh₁ : h ≤ 1) (hon : 0 < tauOn) (hoff : 0 < tauOff) (hdt : 0 ≤ dt)
    (hstable : dt * (1 / tauOn + 1 / tauOff) ≤ 1) :
    0 ≤ eulerStep a h dt tauOn tauOff ∧ eulerStep a h dt tauOn tauOff ≤ 1 := by
  -- With u = dt/τ_on and v = dt/τ_off the step is a + (1 − a)·h·u − a·v, and u + v ≤ 1.
  have hu : 0 ≤ dt / tauOn := div_nonneg hdt hon.le
  have hv : 0 ≤ dt / tauOff := div_nonneg hdt hoff.le
  have huv : dt / tauOn + dt / tauOff ≤ 1 := by
    calc dt / tauOn + dt / tauOff = dt * (1 / tauOn + 1 / tauOff) := by ring
      _ ≤ 1 := hstable
  have key : eulerStep a h dt tauOn tauOff = a + (1 - a) * h * (dt / tauOn) - a * (dt / tauOff) := by
    unfold eulerStep
    ring
  have h1a : 0 ≤ 1 - a := sub_nonneg.2 ha₁
  have hhu : h * (dt / tauOn) ≤ dt / tauOn := by
    simpa using mul_le_mul_of_nonneg_right hh₁ hu
  rw [key]
  constructor
  · -- (1 − a)·h·u + a·(1 − v) ≥ 0
    nlinarith [mul_nonneg (mul_nonneg h1a hh₀) hu, mul_nonneg ha₀ (by linarith : 0 ≤ 1 - dt / tauOff)]
  · -- 1 − step = (1 − a)·(1 − h·u) + a·v ≥ 0
    nlinarith [mul_nonneg h1a (by linarith : 0 ≤ 1 - h * (dt / tauOn)), mul_nonneg ha₀ hv]

/-- For `Ca ≥ 0` and `K > 0` the Hill input is in `[0, 1)`, whatever the exponent `n`. -/
theorem hill_mem {ca k n : ℝ} (hca : 0 ≤ ca) (hk : 0 < k) : 0 ≤ hill ca k n ∧ hill ca k n < 1 := by
  have hx : 0 ≤ ca ^ n := Real.rpow_nonneg hca n
  have hkn : 0 < k ^ n := Real.rpow_pos_of_pos hk n
  have hd : 0 < k ^ n + ca ^ n := by linarith
  refine ⟨div_nonneg hx hd.le, ?_⟩
  rw [hill, div_lt_one hd]
  linarith

/-- `egg:CAMKII-ACTIVITY-IS-FRACTION`: for any calcium samples `Ca ≥ 0`, `K > 0`, any Hill
exponent, `τ_on, τ_off > 0` and a step `dt ≥ 0` with `dt·(1/τ_on + 1/τ_off) ≤ 1`, the
simulated activity is in `[0, 1]` at every step. -/
theorem activity_mem {ca : ℕ → ℝ} {k n dt tauOn tauOff : ℝ} (hca : ∀ i, 0 ≤ ca i) (hk : 0 < k)
    (hon : 0 < tauOn) (hoff : 0 < tauOff) (hdt : 0 ≤ dt)
    (hstable : dt * (1 / tauOn + 1 / tauOff) ≤ 1) :
    ∀ i, 0 ≤ activity ca k n dt tauOn tauOff i ∧ activity ca k n dt tauOn tauOff i ≤ 1
  | 0 => by simp [activity]
  | i + 1 => by
    have ih := activity_mem (n := n) hca hk hon hoff hdt hstable i
    have hh := hill_mem (n := n) (hca (i + 1)) hk
    rw [activity]
    exact eulerStep_mem ih.1 ih.2 hh.1 hh.2.le hon hoff hdt hstable

end EggActivationModels
