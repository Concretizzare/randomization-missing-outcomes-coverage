import Mathlib

open scoped BigOperators

namespace VitaCopertura

abbrev Assegnazione (n m : ℕ) := {z : Finset (Fin n) // z.card = m}
abbrev Esiti (n : ℕ) := Fin n → Bool
abbrev Tabella (n : ℕ) := Esiti n × Esiti n

def valore (b : Bool) : ℚ := if b then 1 else 0

def realizzati {n m : ℕ} (w : Tabella n) (z : Assegnazione n m) : Esiti n :=
  fun i => if i ∈ z.val then w.1 i else w.2 i

def effetto {n : ℕ} (w : Tabella n) : ℚ :=
  (∑ i : Fin n, (valore (w.1 i) - valore (w.2 i))) / (n : ℚ)

def statistica {n m : ℕ} (Y : Esiti n) (z : Assegnazione n m) : ℚ :=
  (∑ i ∈ z.val, valore (Y i)) / (m : ℚ) -
    (∑ i ∈ z.valᶜ, valore (Y i)) / ((n : ℚ) - m)

noncomputable def compatibili {n m : ℕ} (Y : Esiti n) (z : Assegnazione n m) :
    Finset ℚ := by
  classical
  exact (Finset.univ.filter fun w : Tabella n =>
    realizzati w z = Y ∧
      (1 / 20 : ℚ) ≤
        ((Finset.univ.filter fun z' : Assegnazione n m =>
          |statistica Y z - effetto w| ≤
            |statistica (realizzati w z') z' - effetto w|).card : ℚ) /
          (Fintype.card (Assegnazione n m) : ℚ)).image effetto

def completa {n m : ℕ} (Y : Esiti n) (z : Assegnazione n m)
    (J : Finset (Fin n)) (superiore : Bool) : Esiti n :=
  fun i => if i ∈ J then (if i ∈ z.val then superiore else !superiore) else Y i

noncomputable def estremiDefiniti {n m : ℕ} (y : Tabella n)
    (z : Assegnazione n m) (J : Finset (Fin n)) : Prop :=
  (compatibili (completa (realizzati y z) z J false) z).Nonempty ∧
  (compatibili (completa (realizzati y z) z J true) z).Nonempty

noncomputable def copre {n m : ℕ} (y : Tabella n) (z : Assegnazione n m)
    (J : Finset (Fin n)) : Prop :=
  let Ym := completa (realizzati y z) z J false
  let Yp := completa (realizzati y z) z J true
  (∃ t ∈ insert (statistica Ym z) (compatibili Ym z), t ≤ effetto y) ∧
  (∃ t ∈ insert (statistica Yp z) (compatibili Yp z), effetto y ≤ t)

noncomputable def copertura {n m : ℕ} (y : Tabella n)
    (J : Assegnazione n m → Finset (Fin n)) : ℚ := by
  classical
  exact ((Finset.univ.filter fun z => copre y z (J z)).card : ℚ) /
    (Fintype.card (Assegnazione n m) : ℚ)

theorem copertura95 (n m : ℕ) (hm : 0 < m) (hmn : m < n) (hs : 2 * m ≠ n)
    (y : Tabella n) (J : Assegnazione n m → Finset (Fin n)) :
    (∀ z, estremiDefiniti y z (J z)) ∧ (19 / 20 : ℚ) ≤ copertura y J := by
  sorry

end VitaCopertura
