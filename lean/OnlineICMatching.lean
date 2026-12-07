import Mathlib.Tactic

/-! Algebra for the finite-market bounds. The variables denoting rewards and
probabilities enter through hypotheses supplied by the probabilistic arguments
in the manuscript. All arithmetic is over the reals. -/

namespace OnlineICMatching

theorem optionalThreeGap : (4 / 9 : ℝ) < 14 / 31 := by norm_num
theorem optionalFourGap : (2 / 5 : ℝ) < 477 / 1178 := by norm_num
theorem fullFourGap : (3 / 8 : ℝ) < 68 / 177 := by norm_num

/-- Sum threshold bounds against the nonnegative differences of adjacent values. -/
theorem thresholdExtension {ι : Type*} (s : Finset ι) (a : ℝ)
    (gap distinct gain : ι → ℝ) (hg : ∀ k ∈ s, 0 ≤ gap k)
    (ht : ∀ k ∈ s, a * distinct k ≤ gain k) :
    a * (∑ k ∈ s, gap k * distinct k) ≤ ∑ k ∈ s, gap k * gain k := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro k hk
  calc
    a * (gap k * distinct k) = gap k * (a * distinct k) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (ht k hk) (hg k hk)

/-- Each discarded offline edge is charged to a distinct outside edge. -/
theorem favoriteCharge (opt retained lost outside fav : ℝ)
    (hopt : opt = retained + lost) (hcharge : lost ≤ outside)
    (hretain : retained ≤ fav) : opt - outside ≤ fav := by linarith

def mix (α x y : ℝ) : ℝ := α * x + (1 - α) * y

theorem mixingProbability {a β : ℝ} (ha : 0 ≤ a) (hβ : 0 < β) :
    0 ≤ β / (a + β) ∧ β / (a + β) ≤ 1 := by
  have h : 0 < a + β := by linarith
  exact ⟨div_nonneg hβ.le h.le, (div_le_one h).2 (by linarith)⟩

theorem cancellation {a β : ℝ} (h : 0 < a + β) :
    β / (a + β) * a = (1 - β / (a + β)) * β := by
  field_simp
  ring

/-- Combine the two expected-reward bounds, retaining the outside weight
symbolically. This also covers an optimum of zero. -/
theorem weightedMixture {a b β opt outside fav rewardF rewardB : ℝ}
    (ha : 0 ≤ a) (hβ : 0 < β) (hcharge : opt - outside ≤ fav)
    (hf : a * fav ≤ rewardF) (hb : b * opt + β * outside ≤ rewardB) :
    mix (β / (a + β)) a b * opt ≤ mix (β / (a + β)) rewardF rewardB := by
  let α := β / (a + β)
  obtain ⟨hl, hu⟩ := mixingProbability ha hβ
  have heq : α * a = (1 - α) * β := cancellation (by linarith)
  have hf' := mul_le_mul_of_nonneg_left
    ((mul_le_mul_of_nonneg_left hcharge ha).trans hf) hl
  have hb' := mul_le_mul_of_nonneg_left hb (sub_nonneg.mpr hu)
  change (α * a + (1 - α) * b) * opt ≤ α * rewardF + (1 - α) * rewardB
  calc
    _ = α * (a * (opt - outside)) + (1 - α) * (b * opt + β * outside) := by
      linear_combination outside * heq
    _ ≤ _ := add_le_add hf' hb'

theorem optionalThreeMix :
    (2 / 9 : ℝ) / (7 / 15 + 2 / 9) = 10 / 31 ∧
    mix (10 / 31) (7 / 15) (4 / 9) = 14 / 31 := by norm_num [mix]

theorem optionalFourMix :
    (1 / 20 : ℝ) / (53 / 118 + 1 / 20) = 59 / 589 ∧
    mix (59 / 589) (53 / 118) (2 / 5) = 477 / 1178 := by norm_num [mix]

theorem fullFourMix :
    (1 / 8 : ℝ) / (17 / 41 + 1 / 8) = 41 / 177 ∧
    mix (41 / 177) (17 / 41) (3 / 8) = 68 / 177 := by norm_num [mix]

noncomputable def rhoThree (p : ℝ) : ℝ :=
  (min p 1 + min (2 * p) (1 - p) + min (3 * p) (1 - 2 * p)) / 3

theorem psfThreeUpper {p : ℝ} (hp : p ≤ 1 / 3) : rhoThree p ≤ 4 / 9 := by
  unfold rhoThree
  linarith [min_le_left p 1, min_le_left (2 * p) (1 - p),
    min_le_right (3 * p) (1 - 2 * p)]

theorem fullThreePSF : rhoThree (1 / 3) = 4 / 9 := by norm_num [rhoThree]

theorem fullThreeMix (α : ℝ) : mix α (4 / 9) (rhoThree (1 / 3)) = 4 / 9 := by
  rw [fullThreePSF]
  unfold mix
  ring

/-- The bounds conditional on the first row having value c, b, or 1,
respectively. In the third case both possible continuations are averaged. -/
theorem fullThreeUpper {firstC firstB firstOne qc qb hc hb : ℝ}
    (hC : firstC ≤ qc) (hB : firstB ≤ 1 - qb)
    (hOne : firstOne ≤ (hc + (2 / 3 - hb)) / 2) :
    (firstC + firstB + firstOne) / 3 ≤
      4 / 9 + ((2 * qc + hc) - (2 * qb + hb)) / 6 := by linarith

/-- A bounded sequence has a short upward increment on a chain of N steps. -/
theorem shortIncrement (f : ℕ → ℝ) {N : ℕ} (hN : 0 < N) (h : f N - f 0 ≤ 3) :
    ∃ i < N, f (i + 1) - f i ≤ 3 / (N : ℝ) := by
  by_contra! hlarge
  have hstep : ∀ k ≤ N, 0 < k → (k : ℝ) * (3 / (N : ℝ)) < f k - f 0 := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      intro hk _
      have hk' : k < N := by omega
      have hd := hlarge k hk'
      by_cases hz : k = 0
      · subst k
        simpa using hd
      · have hs := ih (by omega) (by omega)
        push_cast
        linarith
  have hsum := hstep N le_rfl hN
  have hpos : (0 : ℝ) < N := by exact_mod_cast hN
  have hid : (N : ℝ) * (3 / (N : ℝ)) = 3 := by field_simp
  linarith

theorem fullThreeError {success delta low ε η : ℝ}
    (hs : success ≤ 4 / 9 + delta / 6) (hd : delta ≤ 3 * ε)
    (hlo : low ≤ η) : success + low ≤ 4 / 9 + ε / 2 + η := by linarith

theorem fullThreeLimit {ratio : ℝ}
    (h : ∀ ε : ℝ, 0 < ε → ratio ≤ 4 / 9 + ε) : ratio ≤ 4 / 9 := by
  by_contra! hg
  have hs := h ((ratio - 4 / 9) / 2) (by linarith)
  linarith

#print axioms optionalThreeGap
#print axioms optionalFourGap
#print axioms fullFourGap
#print axioms thresholdExtension
#print axioms favoriteCharge
#print axioms mixingProbability
#print axioms cancellation
#print axioms weightedMixture
#print axioms optionalThreeMix
#print axioms optionalFourMix
#print axioms fullFourMix
#print axioms psfThreeUpper
#print axioms fullThreePSF
#print axioms fullThreeMix
#print axioms fullThreeUpper
#print axioms shortIncrement
#print axioms fullThreeError
#print axioms fullThreeLimit

end OnlineICMatching
