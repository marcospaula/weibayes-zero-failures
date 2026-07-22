# Weibayes with zero failures — the full calculation, open for audit

A reliability study where **nothing failed**, worked out in the open: every number here has its
formula, its input, and a check you can run yourself.

> **The problem.** A component was redesigned. After the change: **60 units in service, 79,371
> accumulated hours, zero failures.** Good news — and a hard problem for anyone who has to measure the
> gain, because with no failures a two-parameter Weibull has nothing to fit.
>
> The way out is **Weibayes** (1-parameter Weibull): fix the shape parameter `β` from prior knowledge
> and estimate only the characteristic life `η`. The answer then depends on **decisions**, not only on
> data. This repository quantifies how much.

## ▶ Reproduce it

```bash
python3 verify.py     # standard library only, no dependencies
```

The script has **no access to the raw lifetimes** and still reproduces every result. For the
1-parameter Weibull, two series are **sufficient statistics**:

```
S(β)  = Σ tᵢ^β            →  η  = (S / K)^(1/β)
S1(β) = Σ tᵢ^β · ln tᵢ    →  t* = exp(S1 / S)      ← the pivot point
```

Both are in `data/00_sufficient_statistics.csv`, on a β grid from 1.00 to 3.00. Publishing these
instead of the individual lifetimes keeps the underlying data closed while leaving every calculation
fully checkable.

## The files

| file | what it is |
|---|---|
| `verify.py` | reproduces every result below, from the sufficient statistics |
| `data/00_sufficient_statistics.csv` | `S` and `S1` per β — **these reproduce everything** |
| `data/03_eta_by_beta.csv` | η under both conventions + gain, β 1.00→3.00 |
| `data/04_blife_by_beta.csv` | B1 / B5 / B6 / B10 / B50 / η per β |
| `data/05_pivot_by_beta.csv` | tangent pivot and its quantile per β |
| `data/06_sensitivity_beta_1_to_2.csv` | change and log-distance to the pivot |

---

## 1. The inputs

| | |
|---|---|
| **Source** | Appendix A of the monograph cited below — anonymised at source: PN and SN appear as `XYZ`/`123` |
| **N** | 60 units |
| **State** | **all suspended** (right-censored) — **zero failures** |
| **Σtᵢ** | 79,371 h |
| **Largest observation** | 2,623 h |
| **Mean** | 1,322.85 h |
| **Baseline η** (before the change) | 7,258 h — the published reference value |

---

## 2. The estimator, and reconstructing the convention

Weibayes = 1-parameter Weibull: `γ = 0`, `β` fixed a priori, `η` the only unknown.

```
η = ( Σ tᵢ^β / K )^(1/β)
```

`K` is a **convention**, and it is not unique. **The original study does not state which one it used** —
so it was reconstructed:

| Convention | K | Who uses it |
|---|---:|---|
| `r = 1` — *"what if one unit failed right now?"* (63.2 % bound) | **1.0000** | `WeibullR` (CRAN), Abernethy's default |
| **95 % lower confidence bound** | **2.9957** | Weibull++ — **and the original study** |

```
K = −ln(1 − C) = −ln(0.05) = 2.99573
η(β=1) = 79,371 / 2.99573 = 26,494.7 h   →  26,495 h as published ✓
```

> ✅ **Matches to the unit** *(`verify.py`, block 1)*. That is what licenses varying β and still calling
> it the study's own calculation with only the assumption changed.
>
> ⚠️ **The ratio between the two conventions is a constant 2.9957 ≈ 3.00×**, for any β. Same data, same
> formula, same β — a threefold difference in the headline number, from the convention alone.

**B-lives:** `B_p = η · (−ln(1−p))^(1/β)`

---

## 3. The β at which the gain disappears

Apparent gain = `η(β) / η_baseline`. Solving `η(β) = 7,258 h` by bisection:

```
β_crossover = 1.868
```

| β | η (h) | gain |
|---:|---:|---:|
| **1.0** *(assumed by the study)* | 26,495 | **3.65×** |
| 1.2 | 16,504 | 2.27× |
| 1.5 | 10,369 | 1.43× |
| **1.868** | 7,258 | **1.00×** ⚠ |
| 2.0 | 6,606 | 0.91× |

*(`verify.py`, block 3 · full series in `data/03_eta_by_beta.csv`)*

---

## 4. The pivot point — derivation

On Weibull scale, `y = ln(−ln(1−F)) = β·(ln t − ln η)`. Since `β·ln η = ln(Σtᵢ^β) − ln K`:

```
y(β, t) = β·ln t − ln(Σ tᵢ^β) + ln K
```

The **pivot** is the `t` where `y` does not depend on β:

```
∂y/∂β = ln t − Σtᵢ^β·ln tᵢ / Σtᵢ^β = 0

  ⇒  ln t* = Σ tᵢ^β·ln tᵢ / Σ tᵢ^β      ← geometric mean of the tᵢ WEIGHTED BY tᵢ^β
```

Differentiating `ln η` and substituting:

```
d(ln η)/dβ = −(1/β²)·ln(Σtᵢ^β/K) + (1/β)·(Σtᵢ^β·ln tᵢ / Σtᵢ^β)
           = (1/β)·(ln t* − ln η)

  ⇒  dη/dβ > 0  ⟺  t* > η  ⟺  pivot ABOVE 63.2 %
```

**Two consequences:**

1. **`K` cancels in `∂y/∂β`** (it enters as `+ln K`, constant in β) ⇒ the confidence convention **does
   not move the pivot in time**. `K` moves `η`, and since the sign is `sign(t* − η)`, changing `K`
   *can* flip the direction — but by displacing `η`, not the pivot.
2. The correct sign rule is **the inverse** of the one printed in Marquart §5 *(see §6)*.

### Tangent vs. secant pivot

| | definition | value |
|---|---|---:|
| **tangent** (derivation above) | stationary point **at one** β | β=1 → **1,519 h** (B5.6) · β=2 → **1,759 h** (B6.8) |
| **secant** (Eq. 8 of the paper) | exact intersection of **two** β curves | β 1→2 → **1,647 h** = **B6.0** |

```
t*_secant(β₁,β₂) = exp[ (β₂·ln η(β₂) − β₁·ln η(β₁)) / (β₂ − β₁) ]
```

⇒ the secant falls **between** the tangents, in both time and quantile *(`verify.py`, block 4)*. So the
pivot is not strictly fixed — **it drifts slowly with β**.

---

## 5. Sensitivity (β from 1 to 2)

| metric | β = 1.0 | β = 2.0 | change | ln(B/pivot) |
|---|---:|---:|---:|---:|
| B1 | 266.3 h | 662.2 h | **+148.7 %** | −1.82 |
| B5 | 1,359.0 h | 1,496.1 h | +10.1 % | −0.19 |
| **B6 — the pivot** | **1,639.4 h** | **1,643.2 h** | **+0.2 %** ✅ | **−0.005** |
| B10 | 2,791.5 h | 2,144.2 h | −23.2 % | +0.53 |
| B50 | 18,364.7 h | 5,499.6 h | −70.1 % | +2.41 |
| **η (B63.21)** | **26,494.7 h** | **6,605.7 h** | **−75.1 %** | +2.78 |

> ⚠️ **η is B(1−1/e) = B63.2121 %, not B63.2.** Using the rounded 0.632 shifts the value by 0.033 % —
> small, but this is a calculation record, so it is computed exactly. `verify.py` asserts it.

**Extrapolation factor:** `η / t_max = 26,495 / 2,623 = 10.1×` — η sits **an order of magnitude beyond
the largest observation**, in a study where **nothing failed**. That is where the assumption, not the
data, is doing the work.

*(`data/06_sensitivity_beta_1_to_2.csv`)*

---

## 6. Marquart's sign rule — tested, and inverted

The paper states (§5): *"If the pivot point (fraction of the sample failing) is below 63.2% η will
**increase** with increasing β."* **The derivation in §4 says the opposite.**

Test using **the paper's own Equation 9**, `η = t_c / [−ln(n_c/N)]^(1/β)`, with no outside assumption:

| n_c/N | fraction failing | position | η(β=1) → η(β=2) | result |
|---|---:|---|---|---|
| 8/10 | 20 % | **below** 63.2 % | 4,481 h → 2,117 h | **DECREASES** |
| 2/10 | 80 % | **above** 63.2 % | 621 h → 788 h | **INCREASES** |

⇒ the **63.2 % boundary is correct**; **the direction is reversed** *(`verify.py`, block 7)*.

> ✅ **And the paper contradicts itself two columns later**, discussing RBA-ML: *"if the amount of
> type-II censoring is ~37 % or lower, the bias … will be positive … since the distribution will pivot
> about a point **higher** than the value of η."* Censoring ≤37 % ⇒ failing ≥63 % ⇒ pivot above η ⇒ η
> **increases** with β — **which is the derivation**. So: **the paper's model is right; one sentence
> came out with the sign flipped.**
>
> 🔴 **A hypothesis that did not survive:** the divergence was first blamed on the **denominator**
> (`N` vs `r`). Wrong — the denominator **cancels** at the pivot (§4, consequence 1).
>
> ⚠️ **Not checked:** figures 8–10 of the paper (they are plots) and Eq. 10 as printed. Nothing above
> depends on them.

---

## 7. What `verify.py` checks

1. `Σt = 79,371 h` and `η(β=1) = 26,494.7 h` ≡ **26,495 h published** — the original convention reproduced
2. the two conventions differ by a constant factor `K = 2.9957`
3. `β_crossover` between 1.85 and 1.90 ⇒ `η = η_baseline = 7,258 h`
4. secant pivot **between** the tangents: 1,519 < 1,647 < 1,759 h
5. `sign(dη/dβ) = sign(ln t* − ln η)` in **12/12** cases (2 conventions × 6 values of β)
6. the sensitivity figures of §5, and `η / t_max = 10.1×`
7. Eq. 9 of the paper: η rises **⟺** pivot above 63.2 % — the inverse of the printed sentence

---

## 8. What is *not* settled

- **A confidence interval on β itself.** The sensitivity here is **deterministic** (a sweep over a
  grid). The honest treatment is to give β a distribution — which is what *Aron, Guo, Mettas & Ogden,
  "Improving the 1-Parameter Weibull: A Bayesian Approach", RAMS 2009* does. **Not read** (IEEE).
- **The sensitivity question has a paper of its own**, also unread: *Nicholls & Lein, "Weibayes
  Testing: What is the Impact if Assumed Beta is Incorrect?", RAMS 2009*.
- **Repairable vs. non-repairable.** The study treats the item as non-repairable (Weibull on times to
  failure). A system that is repaired and returns to service calls for a counting process (ROCOF,
  NHPP), where β and MTBF do not mean the same thing.

---

## The practical rule this leads to

1. **With zero failures, do not report `η`.** Report **B5–B10**, or `R(t)` at the decision horizon —
   inside the range of the data.
2. **Publish three things with every Weibayes result:** the **assumed β**, the **confidence
   convention**, and the **extrapolation factor `η / t_max`**. Without all three the number is not
   interpretable.
3. **If `η / t_max > ~5`, treat it as a warning.** Here it was 10.1×.
4. **Run the β sensitivity.** It costs minutes. If the conclusion survives, you gained an audit-proof
   argument; if it does not, you needed to know.

And the original conclusion does survive: the redesigned item is better under **every** plausible β and
**every** metric. The **direction** was robust. It was the **magnitude** that was never established.

## Sources

- **Abernethy, R. B.** (2006). *The New Weibull Handbook*, 5th ed. — ch. 6, Weibayes.
- **Marquart, T. A.** (2012). "Best Practices for Fitting the 1-Parameter Weibull Distribution."
  *Annual Reliability and Maintainability Symposium (RAMS)*, IEEE. — Eq. 8, 9 and 10, the pivot point.
- **de Paula, M.** (2018). *Repondo a confiabilidade do sistema de piloto automático de aeronaves:
  confiabilidade do servomotor após as melhorias implantadas pelo fabricante.* Specialization
  monograph, **Universidade Tecnológica Federal do Paraná (UTFPR)**, Curitiba. — the case study these
  numbers come from. An earlier stage of the same work was presented at the **15th International
  Reliability Symposium (SIC), 2017**.

*The operator, the aircraft type, the OEM and the part number are deliberately not identified here,
and are not named in the monograph either.*

## License

[MIT](LICENSE).
