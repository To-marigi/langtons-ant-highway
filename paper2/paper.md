# Transients of Langton's ant as renewal of chaotic exploration

*Kenichi Osaki (ORCID 0009-0003-9256-7089)*

*Version 1.0.0, 2026-12-11. Every number is taken from the result files named in each section. The section numbers in brackets, such as [F§7], refer to the working notes `FINDINGS_2.md`, which hold the full tables. The measurements of §3, §§4.2–4.6, §§4.8–4.10 and §§5–8 were preregistered; §4.1 and §4.7 are exploratory, §§4.3, 4.5 and 4.9 contain exploratory and post-hoc paragraphs, so marked, and §4.6 combines an exact enumeration, an exploratory observation and a preregistered recomputation; §2.3 summarises the companion note. §3 and §4.1 restate results first reported in the companion note's public data package; the new measurements of this paper are those of §§4.2–8. Post-hoc analyses are labelled as such.*

## Abstract

Langton's ant wanders chaotically before it builds its period-104 highway. We ask what sets the length of this transient and how fast the chaotic phase explores the plane. We answer with preregistered measurements.

We start from a decomposition first reported in the data package of a companion note: on 5×5 initial colourings, capture is rate-limited by how often the chaos produces long legal runs, that is, runs of turns that are locally consistent with the highway, and a legal run of at least 104 steps becomes the highway with probability 0.950. The new measurements begin here. On a fresh sample of 10⁶ configurations, the hazard per newly visited cell falls by about 17 % over 1,000–6,000 explored cells. About 87 % of this fall is carried by a decline in the frequency of long legal runs (95 % CI 84–89 %). The success probability of those runs falls by only about 13 % of the drift. When runs are counted by their alignment with the highway word rather than by 10-letter windows, 99.8 % of attempts of length ≥ 104 succeed, and the frequency share of the drift is essentially unchanged (0.87). Following runs from length 22, the drift sits in their survival to length 114, not in their births. Early failure far from capture rises within an orbit rather than through selection of orbits. On the success side, whether a run that reaches length 100 succeeds is almost fixed by its first 30 turns. When a run with a bad start fails after length 100, a single cell decides it: flipping that cell rescues 91 % of such runs. In most cases that cell lies on the ant's track just before the run, and the run returns to it after step 100. Reaching a good start is not capture: breaking a successful run with one flipped cell sends the orbit back to chaos in about three quarters of cases. Runs with good starts that fail before length 100 carry the drift. Exploratory analysis shows that their fate is fixed when they reach step 22: the run succeeds exactly when no cell ahead on its highway continuation has the wrong colour. The killing cells are mostly old debris. A preregistered measurement explains most of why this gets worse with exploration. Good-entrance runs whose highway would point back into the explored region almost never succeed (0.014), and their share rises with exploration, also within an orbit (8.6 % → 15.5 %). This change in composition carries about 60 % of the decline in good-entrance survival (0.63, 95 % CI 0.56–0.71). A last preregistered measurement asks whether chances of capture persist as the explored region grows. A good-entrance run almost never succeeds unless the cell one highway period ahead of it is unvisited (0.0004 against 0.341). The share of growth intervals of the explored region's bounding box that offer such a run rises with exploration (8.8 % → 12.3 %), while its success per attempt falls slowly. On 2×10⁶ configurations this slope straddled our preregistered equivalence margin of 0.01 per unit of log A; a separately preregistered sample of 8×10⁶ placed it inside the margin (−0.0075, 95 % CI −0.0089 to −0.0062). In that sample a run with no mine on its main path at step 22 always succeeded (no exception among 8.0×10⁶ such runs), and the share of intervals offering such a run, which is the chance of capture per interval, did not decline over 1,000–6,000 explored cells. On sparse 401×401 boxes, where explored areas reach tens of thousands, the success of clear-path attempts levels off near 0.24 above 8,000 explored cells (slope −0.002 per unit of log A, preregistered); what keeps falling there is the share of attempts with a clear path. Why the debris has the colours it has remains open.

On random backgrounds, in which each cell is black independently with probability q, the growth exponent of the visited set rises from 0.86 to 0.92 as q goes from 1/9 to 1/2. This is the setting of the flipping-rotator Lorentz lattice gas, where an exponent 7/8 had been reported. At low density (q ≤ 0.03), highways form and break. Removing the highway segments from the clock does not recover the exponent of pure chaos: it is not monotone in q and does not connect to the all-white value 0.749. The excess is carried over by location. After a highway breaks and before the ant returns to the old cloud, the chaos gains new cells much closer to the rate of a fresh start than to that of a continuing cloud (location index 0.72–0.85 on a scale from 0 to 1). Treating the first 208 steps after each break as highway removes only 6 % of the excess.

A renewal model makes this quantitative. It treats each post-break epoch as a fresh cloud and merges it with the old cloud on return. The fresh growth law is measured on an independent sample. Given the observed epoch structure, the model reproduces the exponent within ±0.01 at the three lowest densities. The predicted mean curve deviates by at most 0.035 in log at q = 0.001 and 0.002, and by 0.052 at q = 0.003, where it fails our preregistered tolerance of 0.05. Post hoc, the direction of that miss points to the merging rule.

None of this is a proof. The open core of the highway conjecture is why chaos keeps producing long legal runs at a rate per explored cell that stays bounded away from zero.

---

## 1. Introduction

Langton's ant [Langton 1986] moves on the square lattice. On a white cell it turns right, on a black cell it turns left, and in both cases it flips the colour of the cell and steps forward. From the all-white plane it moves chaotically for about 10⁴ steps (a transient of 9,978 steps in the convention of the companion note) and then builds a periodic "highway" that repeats every 104 steps and drifts diagonally forever. The highway conjecture says that the ant builds this highway from every finite initial colouring. It is open.

In statistical physics the ant is a Lorentz lattice gas: a particle on a lattice whose sites carry flipping rotators [Meng & Cohen 1994; Grosfils et al. 1999]. For random rotator configurations Mishra et al. [2016] reported that the number of distinct visited sites grows as A(t) ∼ t^{7/8}, with an exponent independent of the rotator ratio.

A companion note [Osaki, NOTE] certifies the highway for all sparse initial colourings up to six black cells in an 11×11 box, and for every colouring of the 5×5 box. It also reports transient statistics on the 5×5 census (summarised in §2.3). Its public data package also contains a decomposition of capture into attempts and their success, and an exploratory frailty fit, which we restate in §3 and §4.1 as the basis for what follows [Osaki, data package]. The present paper asks what those statistics are made of. We address three questions.

1. **What limits capture?** Is the transient long because long legal runs are rare, or because they usually fail?
2. **How does the chaotic phase grow?** Survivors in the 5×5 census grow as Ā(t) ≈ 1.53·t^0.734, whereas the Lorentz-gas value is 7/8. What accounts for the difference?
3. **Is there a simple mechanism behind the growth at low density,** where highways repeatedly form and break?

**Method.** The measurements of §3, §§4.2–4.6, §§4.8–4.10 and §§5–8 were preregistered: the definitions, estimators and decision criteria were fixed in a document committed to version control before the measurement was run. Deviations are reported next to the results, and post-hoc analyses are labelled. The frailty fit of §4.1 and the analysis of §4.7 are exploratory, as are the paragraphs marked so in §§4.3, 4.5, 4.9 and 9. We report verdicts in the preregistered wording ("supported", "partially supported", "not supported"; for the equivalence tests of §§4.9–4.10, "does not decline", "declines", "undecided"), including the cases where our own expectations failed.

**Contributions.** §3 and §4.1 restate earlier results and are not counted as contributions of this paper. The new contributions are the measurements of §§4.2–8 and their combination into a single picture.

**Summary of findings.**
- Capture is rate-limited by the frequency of long legal runs (§3, restated). The decline of the hazard with exploration is carried mostly by that frequency (§4.2, new).
- That frequency falls through the survival of runs from length 22 to 114, not through their births, and early failure far from capture rises within an orbit (§§4.3–4.4, new).
- Among runs reaching length 100, success is almost fixed by a run's first 30 turns. A run with a bad start that fails after length 100 is decided by one cell on the ant's recent track (§4.5, new). This explains the residual failure of long runs, not the frequency drift. A good start is a narrow gate: breaking a successful run with one flipped cell sends the orbit back to chaos in about three quarters of cases (§4.5, new).
- Most window-defined failures of long runs were never on the highway: counted by alignment with the highway word, 99.8 % of attempts succeed. An entrance-level abstraction is sound but cannot separate good from bad entrances; that information lies in the debris (§4.6, new).
- For runs with good entrances, the fate is fixed by the board at step 22: a run survives exactly when no cell ahead on its main path has the wrong colour. The killing cells are mostly old debris, and in two thirds of the cases a cell the path needs black is white. Mines come in positively correlated clumps, so treating debris cells as independent underestimates mine-free runs by a factor of 2–6 (§4.7, new, exploratory).
- Runs with good entrances whose highway points back into the explored region almost never succeed, and their rising share carries about 60 % of the decline in good-entrance survival (§4.8, new).
- A good-entrance run almost never succeeds unless the highway path one period ahead is unvisited, and it always succeeds if its main path holds no mine at step 22. Chances of such runs per growth interval of the explored region do not decline with exploration; success per clear-path attempt falls slowly, inside a preregistered equivalence margin on the larger of two samples (§4.9, new).
- On sparse large boxes the explored area reaches tens of thousands. There, success per clear-path attempt levels off, and the remaining decline comes from fewer attempts having a clear path (§4.10, new).
- On random backgrounds with q ≥ 1/9 the growth exponent rises with the density of black cells (§5).
- At low density, removing highway segments from the clock leaves a carry-over effect tied to location (§6–7).
- A renewal model with merging captures this effect, with a residual pointing to the merging rule (§8).
- Three negative results bear on a proof (§9): the transient length shows no residue signature of the period 104 = 8·13 (a one-shot check), the rate at which the chaos re-reads old cells does not decline before capture but stops abruptly at capture, and loop erasure in the sense of rotor walks does not carry over to the ant (both exploratory).

## 2. Setting and clocks

### 2.1 Model and conventions
The ant starts at the origin facing north. Headings are 0 = north, 1 = east, 2 = south, 3 = west. A white cell turns the ant right and a black cell turns it left; the cell is then flipped and the ant moves one step. We write r_u for the colour read at step u, and h_u, p_u for the heading and position before step u.

Two families of initial conditions are used.
- **Box configurations** (§3–4). The ant sits at the centre of a 5×5 box. Each of the 2²⁵ = 33,554,432 colourings of the box is a configuration; the plane outside is white. For every box configuration the transient T is known exactly from the certified census of the companion note.
- **Random backgrounds** (§5–8). Each cell is black independently with probability q. The colour of a cell is drawn when the ant first visits it, which is equivalent to an i.i.d. field.

### 2.2 Three clocks
- **Real time** t, the number of steps.
- **Explored cells** A, the number of distinct cells visited so far. The companion note showed that the hazard of capture is far more nearly constant on this clock than on real time.
- **Chaos clock** τ (random backgrounds only), the number of steps outside highway segments (§2.4).

### 2.3 What is already known from the 5×5 census
From the companion note (measurement, not theorem):
- The hazard of capture per newly visited cell flattens to about 1.3–1.4·10⁻³ in the tail.
- Among survivors Ā(t) ≈ 1.53·t^0.734, and −ln S(t) ≈ 0.564 + λĀ(t) with λ = 1.334·10⁻³ fits the survival function to within 2–5 % on t ∈ [10⁴, 1.1·10⁵].
- The hazard is not exactly constant: it drifts by about 15 % over this range.
- The transient is essentially uncorrelated with the initial black-cell count or perimeter.
- Configurations are not independent samples: they fall into orbit families (configurations on the same orbit up to a time shift; every configuration that meets another box configuration does so within 54 steps). The ratio of families to configurations is about 0.58 at every threshold. We use family-level resampling where it matters.

### 2.4 Operational highway segments on random backgrounds
On random backgrounds a highway can form and later break when it meets a black cell. We use an operational definition, not the certificate of the companion note (which also requires separation from all earlier debris).
- A *mismatch* is a time u ≥ 104 with r_u ≠ r_{u−104}.
- Between consecutive mismatches m < e, the interval is a *highway segment* if e − m − 1 ≥ 104 and, at some time t in it, h_t = h_{t−104} and p_t − p_{t−104} ∈ {(±2, ±2)}.
- The segment is [m − 103, e). The periodic motion begins 104 steps before the read agreement does, which is the same convention as the transient s − 103 of the certificate.
- An unfinished final segment is closed at the end of the run.

On the all-white plane this definition places the first segment at step 9,978 (counting steps from 1), which equals the certified transient.

The **chaos clock** τ counts the steps outside segments. **A_c(τ)** counts first visits made at chaos steps. A cell first visited during a highway segment is marked as visited but not counted, so a later chaotic revisit does not count either.

## 3. Capture is rate-limited by the frequency of long legal runs
*[F§5; preregistration `PREREG_attempts.md`; code `attempts.py`, `attempts_analysis.py`.]*

This decomposition was first reported in the public data package of the companion note [Osaki, data package, doi:10.5281/zenodo.25009120]. We restate it here as the basis for the results that follow.

### 3.1 Definitions
A window of ten consecutive turns is *legal* if it occurs in the turn word of the standard highway (the set ℒ₁₀ of Ke [2026]). A *legal run* is the stretch between two illegal windows. An *attempt* is a legal run of length at least L_att. The main threshold is L_att = 104, one highway period; 52, 156 and 208 are sensitivity thresholds. The final legal run, which never ends, is the success; all earlier attempts are failures. Each orbit therefore has exactly one success.

The capture rate per explored cell decomposes exactly as

  λ̂ = (attempts per explored cell) × (success probability).

### 3.2 Results
We sampled 200,000 box configurations at random and ran each to T + 300. No orbit reached the lattice edge and none exceeded the run-record limit. (A later audit confirmed that no orbit came near the limit: at most 28 runs of length ≥ 52 were recorded per orbit, against a limit of 63.)

Table 1. Decomposition by threshold.

| L_att | attempts per 10³ cells | success probability | orbits with ≥ 1 failure |
|---|---|---|---|
| 52 | 5.18 | 0.315 | 79.1 % |
| **104** | **1.72** | **0.950** | **5.1 %** |
| 156 | 1.63 | 0.998 | 0.19 % |
| 208 | 1.63 | 0.999 | 0.08 % |

- At the main threshold, 95 % of legal runs of length ≥ 104 become the highway; at 156 the fraction is 99.8 %. Short runs are different: at 52 only about 30 % succeed.
- The overall capture rate is 1.630 per 10³ cells. This is a lifetime average and includes the high early hazard; the tail hazard of §2.3 is a different quantity.

**Geometry of failure (preregistered hypothesis H_geo).** For attempts of length ≥ 104 we measured the exit distance k_exit: the number of highway periods after which the drift line from the start of the run leaves the bounding box of the black cells at that time, widened by 20.
- All 459 highway-type failures (those whose first 104 steps drift by (±2, ±2)) satisfy run length / 104 ≤ k_exit + 1. They break before clearing the debris.
- The success rate falls monotonically with k_exit: 0.999 (10–15 periods), 0.936 (15–20), 0.593 (20–30), 0.33 (30–50; 3 cases).
- Both preregistered conditions held, so H_geo is supported (Fig. 1).

![**Fig. 1.** Success probability of highway-type attempts (legal runs of length ≥ 104 whose first 104 steps drift by (±2, ±2)) by exit distance k_exit, on the §3 sample. Bars are 95 % Wilson intervals; n is the number of attempts in each bin. Source: `attempts_analysis.json`.](figures/fig1_kexit.pdf){#fig:kexit width=60%}


**A defect of the preregistered definition.** The drift test over the first 104 steps classified about 5 % of successful runs (10,122) as non-highway. After the last illegal window the ant may pass through the acyclic part of Ke's word graph, of up to 137 steps, before the periodic regime. The geometric analysis therefore covers only the 459 highway-type failures, not the 9,992 non-highway-type failures of length ≥ 104. §4.6 shows that 95 % of all failures of length ≥ 104 are runs that never followed the highway word for 104 steps. Counted by their alignment with the highway word, attempts of length ≥ 104 succeed with probability 0.998.

**Heterogeneity of the success probability.** The preregistered index is the variance of the number of failures relative to the geometric distribution with the same success probability; a value above 1 indicates heterogeneity in p. It is 0.936 (0.931–0.940) at L_att = 104, that is, slightly underdispersed, and 1.017 (1.001–1.039) at 156, slightly overdispersed. At the main threshold there is no evidence for heterogeneity in the success probability; at 156 the excess is at most a few per cent. (A second preregistered index, the dispersion of the attempt count, was ill-posed and is not interpreted.)

**Reading.** At the main threshold, capture is governed by how often long legal runs occur, not by whether they survive. The highway-type failures (459 of the 10,451 failures of length ≥ 104) are geometric: they happen when the debris is deep. The other failures were not analysed geometrically.

## 4. What carries the drift of the hazard
*[F§4, F§10; preregistration `PREREG_heterogeneity.md`; code `frailty_test.py`, `heterogeneity.py`.]*

### 4.1 A frailty description (exploratory)
This frailty fit was first reported in the public data package of the companion note [Osaki, data package, doi:10.5281/zenodo.25009120]. We restate it here as the basis for §4.2. The analysis was not preregistered. On a random sample of 200,000 box configurations we left-truncated the explored-cell count at capture, A_cap, at a₀ and fitted three models to A_cap − a₀ by maximum likelihood.

| a₀ | n | exponential λ (/10³) | gamma frailty λ, θ | LR vs exp. | Weibull k | LR vs exp. |
|---|---|---|---|---|---|---|
| 1,000 | 35,140 | 1.453 | 1.525, 0.047 | 78.9 | 0.972 | 49.5 |
| 1,600 | 14,293 | 1.385 | 1.442, 0.039 | 21.5 | 0.975 | 15.7 |

(LR = 2 Δ log-likelihood, one degree of freedom.)
- A constant hazard is rejected at both thresholds.
- A gamma frailty with a single variance parameter θ ≈ 0.04–0.05 reproduces the interval hazards: at a₀ = 1,000, the observed 1.516 → 1.482 → 1.430 → 1.404 → 1.322 → 1.324 → 1.203 (per 10³ cells) against the fitted 1.509 → … → 1.184, each within about one standard error (Fig. 2).
- A Weibull hazard with the same number of parameters misses the tail interval (A = 4,000–6,000: predicted 1.36, observed 1.20 ± 0.05) and has a log-likelihood about 15 lower.
- θ ≈ 0.045 corresponds to a coefficient of variation of about 21 % in the per-configuration capture rate.

![**Fig. 2.** Interval hazards of capture per 10³ newly explored cells, left-truncated at a₀ = 1,000 (left) and a₀ = 1,600 (right), with the three maximum-likelihood fits of §4.1. Points are the observed hazards at bin midpoints with ±1.96 standard errors. Exploratory. Source: `frailty_test.json`.](figures/fig2_frailty.pdf){#fig:frailty width=100%}


A single marginal survival curve cannot distinguish frailty from other forms of decreasing hazard: unobserved heterogeneity alone makes a population hazard fall [Vaupel et al. 1979], and separating it from true duration dependence requires observed covariates [Elbers & Ridder 1982]. We therefore ask a more operational question.

### 4.2 Which factor carries the drift (preregistered)
**Design.**
- A fresh sample of 10⁶ box configurations (seed 20261213), excluding every orbit family that contained a configuration of the earlier samples. This leaves 978,687 families in the sample.
- Explored-cell bins [1000, 1500), [1500, 2000), [2000, 2500), [2500, 3000), [3000, 4000), [4000, 6000).
- In each bin b: the exposure E_b (new cells explored in the bin before capture, summed over orbits), the number of attempts K_b and of successes S_b. Then h_b = S_b/E_b, α_b = K_b/E_b, p_b = S_b/K_b, so that h_b = α_b p_b exactly.
- Regressing log h, log α and log p on log A with exposure weights gives slopes b_h = b_α + b_p. The frequency share is S_α = b_α / b_h.
- The claim is fixed in advance at L_att = 104. Its algebraic meaning there: since about 95 % of attempts succeed, S_α ≥ 0.5 means exactly that the success probability falls by less than half of the measured drift.
- **On the ceiling.** At p ≈ 0.95 the success probability cannot rise much, but it can fall. Heterogeneity in p would make it fall among survivors, and so would deeper debris under H_geo. A nearly flat p is therefore informative.
- Confidence intervals: 1,000 bootstrap resamples of orbit families.

**Results.** No orbit reached the record limit (at most 33 runs per orbit against 255) and none reached the lattice edge. Deviation: the preregistration stated that the final run starts within a few steps of T; it actually starts between T − 8 and T + 42 steps. Placing each success at A_cap therefore shifts it by at most about 42 cells, small against bin widths of at least 500; this sensitivity was not recomputed.

Table 2. Hazard decomposition at L_att = 104.

| A | exposure | successes | h (/10³) | α (/10³) | p |
|---|---|---|---|---|---|
| 1000–1500 | 62,003,536 | 94,440 | 1.523 | 1.611 | 0.946 |
| 1500–2000 | 29,636,732 | 42,575 | 1.437 | 1.528 | 0.940 |
| 2000–2500 | 14,642,628 | 20,389 | 1.392 | 1.487 | 0.936 |
| 2500–3000 | 7,342,439 | 10,015 | 1.364 | 1.460 | 0.934 |
| 3000–4000 | 5,669,637 | 7,581 | 1.337 | 1.443 | 0.926 |
| 4000–6000 | 1,947,265 | 2,463 | 1.265 | 1.377 | 0.919 |

- The drift exists: b_h = −0.137 (−0.152 to −0.122).
- b_α = −0.118 (−0.133 to −0.103), b_p = −0.018 (−0.022 to −0.015).
- **S_α = 0.866 (0.836 to 0.893).** The verdict is "the drift is carried mainly by the frequency of attempts" (supported).
- Over A = 1,000–6,000 the hazard falls by about 17 % while the success probability falls from 0.946 to 0.919, about 13 % of the drift. The fall in p is statistically significant, so p is not constant.
- At L_att = 52 (reported, not judged), where both factors have room, S_α = 0.583 (0.532 to 0.635). At 156, S_α = 0.893.

**What this does and does not show.** The decomposition says which factor the drift appears in, not where heterogeneity lies. A falling attempt rate could come from selection on heterogeneous configurations or from a homogeneous change as the explored region grows; a slightly falling success rate could also arise from H_geo, which we have not tested here. We claim only that the drift is carried by the frequency of long legal runs. §4.4 addresses the selection question for one proxy only: early failure of runs with good entrances far from capture rises within an orbit.

**Post-hoc.** The failure rate per explored cell, α − h, falls with A for L_att = 52 (3.41 → 3.15 per 10³) but rises for L_att = 104 (0.088 → 0.112) and 156 (0.007 → 0.036). Long legal runs fail slightly more often as debris accumulates, in line with H_geo.

### 4.3 Where the frequency drift sits: survival from length 22 (preregistered)
*[F§11–13; preregistration `PREREG_fate.md`; code `fate_confirm.py`.]*

§4.2 located the drift in the frequency of long legal runs. Here we ask at which stage of a run's life the frequency falls.

**Conventions for §§4.3–4.5.** Write a window by the time of its last turn. Let lastv be the time of the illegal window that ends the previous run, and use the relative time rel = t − lastv. The run starts at rel = 1; its *step s* is the turn at rel = s. A run has *length* ℓ if the windows ending at rel = 1, …, ℓ are legal and the one ending at rel = ℓ + 1 is not, so it fails at step ℓ + 1. The run's *word* is its turn letters from rel = −8 on, the first letter of its first legal window. In these sections a run *succeeds* if it reaches length 114, which is almost always capture (F§11). This differs from §3 and §4.2, where success means that an attempt of length ≥ 104 is the final run.

**Entrances.** We call the first 30 turn letters of a run's word its *entrance*; it covers steps 1–21. An exploratory pass on the §3 sample (F§11–12) found that the success of runs reaching length 100 is almost determined by the entrance. Per entrance, the success probability is either ≥ 0.958 or ≤ 0.061. From that pass we froze two lists: 15 good entrances (G) and 9 bad entrances (B). We then tested them on a fresh sample of 10⁶ configurations (seed 20261214), excluding the families of all earlier samples.

**Results.**
- Runs reaching length 100 with a G entrance succeeded with probability 0.9956 (0.9955–0.9957). With a B entrance the probability was 0.050 (0.048–0.052). Every individual entrance with at least 100 runs met its threshold.
- Outside the 54 entrances seen in the exploratory pass lie 0.0028 % of runs reaching length 100.
- A census-wide check (post hoc, all 33,554,432 box configurations; `census_word_check.py`) gives the same picture. Runs reaching length 100 have 83 distinct entrances. All 54 of the exploratory pass occur, and the other 29 carry 1,043 of 35,349,828 such runs (0.0030 %). In every configuration the 104 reads from T + 300 on are the standard highway word.
- For G entrances, write the rate of runs reaching length 114 per explored cell as r = n · P. Here n is the birth rate of runs reaching length 22 and P is the survival probability from 22 to 114. On log A the slopes are:
  - b_r = −0.112 (−0.126 to −0.098);
  - b_n = +0.020 (+0.012 to +0.029);
  - b_P = −0.132.
  The survival share is S_P = 1.18 (1.10 to 1.28). The drift is carried entirely by survival from 22 to 114, and births rise slightly.
- Robustness: shifting the word start by −4, −13 and −18 steps leaves the bimodality intact. At most 0.56 % of runs belong to entrances with intermediate success.

### 4.4 Early failure far from capture rises within an orbit (preregistered)
*[F§14; preregistration `PREREG_drift.md`; code `drift_confirm.py`.]*

A falling survival probability could come from two sources. One is selection: orbits differ, and late-captured orbits dominate large A. The other is a within-orbit change. Comparing runs before and after within an orbit is biased, because reaching length 114 almost always means capture. We therefore measured early failure, 1[failure before length 30]. It carries about two thirds of the survival drift. We measured it only for G runs whose birth lies at least 1,000 explored cells before capture, on a fresh sample (seed 20261215).
- Pooled slope on log A: 0.078 (0.069–0.087).
- Within-orbit slope: 0.079 (0.066–0.093).
- Ratio ρ = 1.02 (0.89–1.15). For this proxy the verdict is within-orbit change ("environment"). It does not cover the remaining third of the survival drift (lengths 30–114) or runs near capture.
- The ratio stayed between 0.88 and 1.03 under the reported variations of the capture margin and the threshold.
- Comparing cohorts at fixed A shows no consistent selection gradient.
- What this cannot separate: A and elapsed time. "Within-orbit" means something that changes along an orbit, not necessarily the amount of debris.

### 4.5 What decides a failing run (preregistered)
*[F§15–17; preregistrations `PREREG_counterfactual.md`, `PREREG_geometry.md`; code `cf_confirm.py`, `geom_confirm.py`.]*

**Scope.** §§4.3–4.4 place the drift in early failures of runs with good entrances, before length 100. This section concerns a different population: runs with bad entrances that fail after length 100. They are about 5 % of runs reaching length 100, so this section accounts for the residual failure of long runs (the success side of §4.2), not for the frequency drift. Why good-entrance runs fail before length 100 remains open.

**Counterfactual flips.** At the start of a run, before its first read, we flipped the colour of one cell and re-ran the same run on the edited board. We used a fresh sample (seed 20261216) and took all 48,685 B runs that reached length 100 and then failed.
- Flipping the cell read at the failing step rescued 0.909 (0.906–0.912) of them to length 114.
- Among rescuing single flips, 0.994 were that cell itself, with the entrance unchanged.
- At most two flips sufficed for 0.979 of the runs.
- Rescued runs stayed legal to length 400 in 99.7 % of cases.
- In 71 % of the rescues, the deciding cell had last been read at rel = −13. In 91 % it was first read inside the run at step 107.

**Geometry of the deciding read (preregistered).** An exploratory pass on the §3 sample (F§16) was confirmed on a fresh sample of 10⁶ configurations (seed 20261217), excluding the families of all earlier samples (F§17). We reconstruct the ant's path from the turn letters alone. The colour of a re-read cell equals the letter of its previous visit; this is an identity of the rule, and we used it as a code check on 1.6 × 10⁷ recorded re-reads.
- A *late re-read* is a read at steps 100–113 of a cell whose previous visit lies at rel = −60 to −9, that is, on the ant's track just before the word. Among runs reaching length 100, late re-reads occur in 0.875 (0.872–0.878) of B runs and in 8 of 100,095 G runs.
- For the dominant bad entrance (81 % of B runs reaching length 100), the path returns at step 107 to the cell visited at rel = −13, in 0.819 (0.815–0.822) of runs that reach that step. When the earlier letter there is L, the run fails at step 107 by construction (31,730 runs). The empirical content is the return itself and the fact that all 2,178 runs with R reached length 114 (lower bound 0.998).
- The entrance's success probability among runs that reach step 107 decomposes as 0.819 × 0.064 (returning runs whose letter is R) + 0.181 × 0.053 (runs that do not return) ≈ 0.062. The share of R falls along the run: 0.268 at length 22, 0.111 at step 107, 0.064 among returners.
- Two other bad entrances return at step 107 to the cell visited at rel = −9. That letter opens the illegal window just before the run, so it is forced to be L, and those entrances fail whenever the path returns there. For the remaining six bad entrances, late re-reads occur in 0.33–1.00 of runs, depending on the entrance. For four of them, most failures are not explained this way. This was reported, not judged.
- Deviation: the preregistration required that no orbit reach the record cap. Two G orbits reached the cap of 48 runs (no B orbit did). Only the G side of the late re-read count could be affected. Recomputed with a cap of 400 (`geom_confirm_overflow.py`), no orbit overflowed, late re-reads occurred in 8 of 100,097 G runs reaching length 100, and the verdict is unchanged.

On this account, an entrance is bad because its legal continuation returns, after step 100, to a cell on the ant's recent track whose colour the entrance does not fix.

**Why the right letter rarely survives to step 107 (exploratory).** On the discovery sample (F§18) we followed the dominant bad entrance from length 22 by its letter at rel = −13. Runs with R fail at step 23, just after the entrance, in 35 % of cases, against 11 % for L, and fail at steps 30–99 twice as often (41 % against 20 %). Only 23 % of R runs reach the read at step 107, against 69 % of L runs. Most of these early failures read cells not visited in the 60 steps before the run. The letter at rel = −13 turns the rest of the path by 180° relative to the earlier track, so it changes which earlier cells the run meets. The entrance is therefore squeezed between early failure (R) and failure at step 107 (L). Its low success does not come from R being rare at birth (27 % at length 22).

**What this does not show.** The flips are edits of the board, not something the dynamics does. How often the dynamics supplies the right colour is a separate question; we report the share of R but not its cause. Cells visited more than 60 steps earlier, and fresh cells, are outside the geometric account. We also tried an operational "inventory", the number of greedy repairs a failing G run needs (F§16). Greedy repair often fails where an exact two-flip repair exists, so this quantity is not usable, and we do not report it. The paragraph on the letter at rel = −13 is exploratory; whether its early failures read fresh cells or debris older than 60 steps is not resolved by the record.

**A good entrance is a narrow gate (preregistered).** *[F§19; preregistration `PREREG_echo.md`, two stages, both committed before the measurement; code `echo_confirm.py`.]* The counterfactual flips above use a run-level outcome: does this run reach length 114? For a successful run that outcome carries no information, because changing any colour the run reads changes its word, and the run stops being legal. We therefore used an orbit-level outcome: the time until a run reaching length 114 starts. At the start of a run, before its first read, we flipped one cell chosen by its age Δ: the cell read Δ steps before the illegal window that precedes the run (Δ = 0–60) and not read again since. We then followed the orbit for up to 10⁶ steps. The sample was fresh (10⁶ configurations, seed 20261218, excluding the families of all earlier samples), with 999,043 successful G runs and 49,033 B runs that reached length 100 and then failed.
- **Breaking a good run sends the orbit back to chaos.** Among flips that broke a successful G run (flips of a cell re-read at step 22 or later), a run reaching length 114 started within 200 steps of the failing read in only 0.2418 (0.2415–0.2421) of cases. The median recovery time was 1,828 steps (quartiles 258 and 5,692), the same order as a whole 5×5 transient (mean 4,251 steps).
- The old cells whose flip rescues a failed B run lie at Δ = 9, 13 or 17 in 0.942 (0.940–0.945) of rescues. This re-confirms the geometric account above within Δ ≤ 60.
- Successful G runs almost never re-read the cells of Δ = 9–13 at step 22 or later: 0.0027 (0.0026–0.0028). These are the cells that decide B runs.

So a good entrance is not a basin that absorbs nearby perturbations. One changed colour on the path of a run about to be captured typically costs a fresh period of chaos. One orbit exceeded the preregistered record cap of four target runs; recomputed with a cap of 16, all three verdicts are unchanged (`echo_overflow.py`).

**Why the deciding ages are spaced by 4.** Every return of the ant to a cell takes a multiple of 4 steps. Horizontal and vertical moves alternate, so a closed walk of n steps has n/2 horizontal moves; these must sum to zero, so n/2 is even. (On random backgrounds with q = 0–0.5, none of 2,233,859 recorded returns violated this.) The deciding read of B runs is at step 107, so the cell it re-reads has an age Δ with 107 + Δ ≡ 0 (mod 4), that is Δ ≡ 1 (mod 4): 9, 13, 17, 21, and so on. Re-tallying the reported rescue rates of the echo measurement by Δ mod 4 (post hoc) gives 0.839 for Δ ≡ 1 (38,246 of 45,602 flips with a re-read), 0.088 for Δ ≡ 0, 0.037 for Δ ≡ 2, and 1 of 10,005 for Δ ≡ 3. Along the series Δ ≡ 1, the rescue rate falls smoothly with age, without a cut. The spacing is a consequence of the rule, not a fitted pattern. Why flips at Δ ≡ 3 almost never rescue is not derived.

**What the echo measurement does not show.** The flips are edits of the board. Length 114 is close to capture but not the same, and the edited boards are not covered by the exhaustive 5×5 check. Counts are per flip, and several flips come from one run, so the intervals are family bootstraps. Recovery after a natural failure of a run reaching length 100 is 5–10 times faster at matched explored area; we report this but do not interpret it, because natural failures are mostly B runs and the two groups differ in composition.

### 4.6 What an entrance-level description cannot see (exact enumeration; preregistered recomputation)
*[F§21–22; preregistration `PREREG_alignment.md`; code `entrance_tree.py`, `entrance_alignment*.py`, `align_sim.py`, `align_confirm.py`.]*

**A sound abstraction that cannot separate good from bad (exact).** For each of the 24 frozen entrances we enumerated, from the rule alone, every continuation from step 22 to length 114. A read of a cell visited since rel = −8 has a forced letter; any other read (a cell on the track before the word, or a fresh one) branches on its colour; an illegal window ends the branch. Every actual run follows a path of this tree, so the abstraction is sound by construction. All 20,501 recorded runs that reached length 114 on the §3 sample matched an enumerated success path.
- Each entrance has 7–46 success paths, and each demands the colours of at least 28–34 cells outside the word. Good and bad entrances do not differ in these counts.
- The recorded successes use exactly one path per entrance: the continuation that forms a single factor of the highway word.

So an entrance-level description is sound but blind. The dynamics collapses many admissible continuations to one, and the information that does so lies in the colours of the debris, not in the entrance.

**Alignment with the highway word (exploratory).** Let the *offset* of an entrance be the number of leading letters to drop before the rest is a factor of the periodic highway word. It is computed from the entrance alone.
- Good entrances have offset 0–3, except one with offset 18 (success 0.96).
- Bad entrances have offset 11–18: they pass every 10-letter window but join the highway word only at rel = 8–11.
- All 9,623 recorded bad-entrance failures after length 100 had followed the highway word for fewer than 104 steps (mostly 99).

**Attempts counted by alignment (preregistered).** We define the *aligned length* of a run as the length of the longest suffix of the turn word that is a factor of the highway word, in the same units as the window length. We recomputed §3 with this definition on the §13 and §17 samples, 2 × 10⁶ configurations that had not been used for aligned quantities.
- Aligned attempts of length ≥ 104 succeed with probability 0.99759 (0.99753–0.99766), against 0.9496 for window-defined attempts on the same orbits. An aligned length of 104 corresponds to a window length of about 114: window-defined attempts of length ≥ 114 succeed with 0.9977.
- 95 % of the window-defined failures of length ≥ 104 never reached an aligned length of 104. For bad entrances this follows from the offset.
- The aligned success probability still falls with exploration: 0.994 → 0.966 over 1,000–6,000 explored cells, slope b_p = −0.0180 (−0.0193 to −0.0166), against −0.020 for windows. These remaining failures are runs that followed the highway word for at least 104 steps and then broke, so this measures H_geo without the window artefact.
- The frequency share of the drift is S_α = 0.857 for windows and 0.872 for aligned attempts. The conclusion of §4.2 does not depend on the definition.

**What this does and does not show.** The 0.950 of §3 is a property of the 10-letter window together with the threshold 104, and we keep it as a window-defined quantity. The confirmation samples had been used for window-defined quantities before. The preregistration's statement that the bad-entrance part of the failures is purely arithmetic missed 20 bad-entrance runs that failed beyond length 114. These were genuine highway breaks; they do not affect the verdicts.

### 4.7 Where good entrances die: mines ahead on the board (exploratory)
*[F§23; code `explore_gfail_rec.py`, `explore_gfail_analysis.py`, `explore_mines.py`, `explore_mines_analysis.py`; s5 sample, first 50,000 configurations.]*

The drift sits in runs with good entrances that fail before length 100 (§§4.3–4.4). We asked where in the tree of §4.6 they die, and which cells kill them. This section is exploratory.

**The fate of a run is fixed at step 22.** Take a run with a good entrance at the moment it has read step 22, and follow the entrance's main path: the unique continuation that forms a single factor of the highway word (§4.6). On this path, a read of an external cell (not visited since rel = −8) cannot change colour before the run reaches it, as long as the run stays on the path. So the board at step 22 already tells which external reads ahead have the wrong colour. We call these *mines*.

We followed 145,199 runs that were still on the main path at step 22; another 2.5 % had already left it and were excluded.
- Every run with no mine reached length 114 (49,933 runs).
- No run failed before its first mine. 91.7 % failed at the first mine; the rest took a different legal letter there and failed later. One run left the path at a mine and still succeeded along another path.

**Where they die.** Failures concentrate on a few external reads of the main path. For each entrance, the three most frequent killing steps account for 59–93 % of its failures before length 100. One entrance behaves like the bad ones of §4.5. In 97 % of its runs that reach step 93, the run dies there on a cell read 11 steps before the run started, so only 1.8 % of its runs from length 22 reach 114.

**Which cells kill.** A run has on average 28.4 external reads ahead. 20.5 of them must be white and 8.0 must be black, and 97 % of the black-needed cells have been visited before. The main path is therefore not a road into fresh white ground: it leans on black cells already left near the entrance. Among the mines that killed a run:

| Killing mine | Share | Old debris (read before rel = −60) | Recent track (rel −60 to −9) | Fresh |
|---|---|---|---|---|
| Must be white, is black | 0.36 | 0.97 | 0.02 | 0.01 |
| Must be black, is white | 0.64 | 0.67 | 0.24 | 0.10 |
| All | 1 | 0.78 | 0.16 | 0.07 |

The median killing cell was last read 289 steps before the run started (10–90 %: 12–2,374 steps). Success from length 21 varies from 0.02 to 0.81 across entrances, so pooled figures mix entrances.

**Drift.** Within entrances, runs that start after 2,000–6,000 explored cells succeed from length 21 less often than runs after 1,000–1,500: the difference is −0.015 (−0.023 to −0.006; orbit bootstrap, 200 replicates, approximate). Old-debris cells ahead that must be white become more numerous with exploration, 4.6 → 5.6 on average. We have not attributed the drop to either type of mine here; §4.8 attributes most of the drift to the direction of the highway relative to the explored region.

**Reading.** On the run layer the question is closed: whether a good-entrance run survives is decided exactly by whether the board at step 22 holds a mine on its path ahead. The killing cells are mostly old debris, hundreds to thousands of steps old. In two thirds of the cases, a cell that should be black, part of the debris the path relies on, turns out to be white. The remaining question is the statistics of the debris colours, which is the obstacle identified in §4.6.

**Mines come in clumps (exploratory).** *[F§24; code `explore_closure_rec.py`, `explore_closure_analysis.py`; same runs.]* The simplest statistical description of the debris would treat the colours of the cells ahead as independent, given suitable marginals. We compared, for each entrance, the observed probability of no mine with the prediction of such closures (ratio observed / predicted; orbit bootstrap, 200 replicates).
- With marginals by position on the main path, mine-free runs are underestimated by a factor of 5.78 (5.63–5.95), and by more than four orders of magnitude for one entrance.
- Given, run by run, which cells are visited and how old they are, and treating only the colours as independent, the factor is still 2.25 (2.22–2.27). Only one entrance (the self-defeating one above) falls below 1 (0.78).
- Using the actual colours of cells up to age L and independent marginals beyond, the factor is 2.12 at L = 60, 1.31 at L = 300, and within 1.1 only from L = 1,000. At that lag few cells remain independent (0.089 of the external reads), so this is no evidence that old cells are independent.
- The correlations are almost all positive. They are strongest between steps adjacent on the main path: the four largest pairs of each of 12 entrances have log odds ratios of +2 to +6 in 44 of 48 cases, with one negative pair.
- The mine rate per cell rises with age: 0.009 for fresh cells, 0.157 for ages 9–60, 0.247 for 61–300, 0.339 for 301–1,000, and 0.377 above.

An earlier track leaves runs of consistent colours on neighbouring cells, so mines tend to come all together or not at all. The correlation favours capture: mine-free runs are much more common than under independence. A mean-field description of the debris would therefore need at least fragments of track (pairs of neighbouring cells), not single-cell densities, as its state. The age bins and lags were chosen after seeing the data.

### 4.8 Which way the highway points: inward runs and the drift (preregistered)
*[F§25; preregistration `PREREG_direction.md` with a pre-measurement addendum; code `direction_confirm.py`; exploratory basis in `HYPOTHESES_RECHECK.md`; figure data `paper2/figdata/direction.json`.]*

§4.7 fixed the fate of a good-entrance run at step 22 but did not say why mines become more frequent with exploration. An exploratory pass on the §3 sample suggested a geometric answer: whether the highway that the run would build points into the region the ant has already explored. We preregistered this and tested it on a fresh sample of 10⁶ configurations (seed 20261219), excluding the families of all earlier samples.

**Definitions.** We take the G runs of §4.3 that reached length 21 and whose letter at step 22 follows the main path (§4.7), and measure them right after the read at step 22. The *highway direction* v of a run is computed from its entrance alone: we walk the main path and its continuation along the highway word and rotate the resulting diagonal displacement into the ant's heading on the board. A run is *inward* if v has positive cosine with the vector from the ant to the centroid of the visited set. The judged range is 1,000 ≤ A_birth < 6,000 explored cells (598,856 runs, 61,965 inward). Intervals are family-bootstrap 95 % intervals with 1,000 replicates.

**Results.** All five hypotheses were supported.
- Inward runs almost never succeed: success to length 114 is 0.0144 (0.0134–0.0154).
- The inward share rises with exploration, from 0.086 at A_birth 1,000–1,500 to 0.155 at 3,000–6,000 (Fig. 3a). Its slope on log A_birth within entrances is +0.0606 (+0.0578 to +0.0631).
- The rise also happens within an orbit. Among failed runs born at least 1,000 explored cells before capture, the within-orbit slope is +0.0811 (+0.0687 to +0.0938), so it is not selection of orbits.
- Composition share: the success probability of G runs falls from 0.305 to 0.269 between those two ranges. The change in the inward share alone accounts for C = 0.626 (0.559–0.714) of this fall; standardised within entrances, 0.726 (0.628–0.850).
- Outward runs still decline, slope −0.0106 (−0.0139 to −0.0075) within entrances, so the rest of the fall happens inside outward runs.
- Within inward runs, success rises slightly with exploration (slope +0.018 within entrances, reported), from below 0.001 at A_birth < 500 to about 0.03 above 3,000; inward runs stay far below outward ones at every A_birth.
- The verdicts did not change without the entrance of §4.7 that behaves like a bad one or with the judged range widened to [0, 6,000) or [1,000, ∞).

![**Fig. 3.** Highway direction and success of good-entrance runs (§4.8). (a) Share of inward runs and (b) success to length 114 of outward and inward runs, by bins of A_birth plotted at the bin median; bands are family-bootstrap 95 % intervals and grey shading marks the judged range. (c) Success of outward and inward runs in the judged range, grouped by the number of visited cells in the 15×15 box ahead of the ant along v (decile groups; tied deciles merged). Panel (c) is reported, not judged. Source: `paper2/figdata/direction.json`.](figures/fig3_direction.pdf){#fig:direction width=100%}


**Validity and a deviation.** As a validity condition we checked that v matches the actual direction of the highway after capture. The preregistration required this for every run reaching length 114. The code check on the §3 sample showed that this fails for runs that reach 114 and later break (307 mismatches, all on runs that were not captured), while all 199,360 captured runs matched. Before the main run we restricted the check to captured runs in a dated addendum, leaving hypotheses and thresholds unchanged. In the main run all 996,948 captured runs matched.

**What carries the inward disadvantage (reported, not judged).** Inward runs carry a mine in 98.6 % of cases (outward 67.1 %), with 10.7 mines on average (outward 3.7). Their first mine is a cell that must be white but is black in 80 % of cases (outward 40 %), that is, old track lying ahead. Comparing outward and inward runs within strata of entrance, the visited fraction of a 15×15 box ahead of the ant along v, and the visited fraction of the 21×21 box around it, the success gap shrinks from 0.315 to 0.028 (Fig. 3c shows the forward box alone; 252 strata covering 61,433 of the 61,965 inward runs). Stratifying by the 21×21 box alone leaves most of the gap. So the disadvantage is mostly explained by debris ahead along the highway direction, not by the density around the ant. The centroid direction is a coarse proxy for it.

**What this does and does not show.** The measurement is observational. Pointing inward is not shown to cause failure, and it is strongly correlated with the debris ahead. The stratified comparison was not judged. The composition share compares two ranges of A_birth and moves from 0.55 to 0.63 with the choice of baseline. The within-orbit test selects runs by A_cap, the explored area at which the orbit later reaches length 114, so it conditions on future information: it describes a slope inside an orbit and cannot be used to predict success. As in §4.4, explored area and elapsed time cannot be separated.

**Reading.** About 60 % of the drift in good-entrance survival comes from a change in composition. As the explored region grows, more good entrances arise with their highway pointing back into it, and those runs meet old track ahead and die. The rest comes from outward runs.

### 4.9 Frontier intervals and runs with a clear path (preregistered)
*[F§26; preregistration `PREREG_frontier.md`; code `frontier_confirm.py`, recorder `explore_frontier.py`; exploratory basis `explore_frontier_analysis.py`.]*

Every trajectory of the ant is unbounded [Bunimovich & Troubetzkoy 1992], so the bounding box of the visited set grows infinitely often. If each growth interval offered a chance of capture bounded below independently of the explored area, almost every configuration would be captured. A finite range of A cannot show such a bound, but it can show whether the chances visibly fade. We preregistered two factors of this mechanism and measured them on a fresh sample of 2×10⁶ configurations (seed 20261220), excluding the families of all earlier samples.

**Definitions.** Runs, A_birth, the highway direction v and success are those of §4.8. Let p be the cell read at step 22. A run is in class *C* if the cell p + 2v, one highway period ahead along the highway path, has never been visited. The class and its threshold were chosen on the §3 sample, where a cruder version based on the distance to the bounding box separated success only weakly. An *interval* runs from one growth of the bounding box of the visited set (including the initial 5×5 box) to the next. Intervals that begin while a run born earlier is still undecided are merged into the interval of its birth. A_start is the explored area at the start of a merged interval. We tested two slopes on log A over 1,000 ≤ A < 6,000 explored cells, as linear probability models with family-bootstrap 95 % intervals (1,000 replicates).
- (F1) success of C runs on log A_birth, within entrances;
- (F2) the share of merged intervals, before capture, that contain at least one C run, on log A_start.

Each slope was judged against an equivalence margin of 0.01: "does not decline" if the interval lies above −0.01, "declines" if it lies below, and "undecided" otherwise. Only if both slopes do not decline would we call the data consistent with a per-interval chance bounded below.

**Results.** The run was valid (bounding-box identity and record overflows all clean). It covers 1,200,093 runs in the judged range, 1,045,317 of them in C, and 7,543,871 merged intervals before capture.
- F2 does not decline: the slope is +0.0298 (+0.0292 to +0.0306). The share of intervals offering a C run rises from 0.088 at A_start 1,000–1,500 to 0.123 at 3,000–6,000.
- F1 is undecided: the slope is −0.0084 (−0.0105 to −0.0060). The interval excludes zero and straddles the margin. Success of C runs moves from 0.344 to 0.334 between the same ranges. In the preregistration we had noted this boundary risk in advance.
- By the preregistered rule the joint verdict is undecided.

**Follow-up on a larger sample (separately preregistered).** Because the estimate lay inside the margin, we did not add to these records. We preregistered a new measurement on 8×10⁶ configurations (seed 20261221; `PREREG_frontier2.md`, code `frontier2_confirm.py`, F§27). It also tested the step-22 criterion of §4.7 on this population: class *Z* is the set of runs with no mine on their main path at step 22. The run was valid.
- Zero mines and success coincide: no Z run failed (of 7,992,757), and 141 of 15,262,359 runs with a mine succeeded (9×10⁻⁶). The criterion was supported.
- F1 does not decline: −0.0075 (−0.0089 to −0.0062). F2 does not decline: +0.0301 (+0.0297 to +0.0305). By the preregistered rule, the data are consistent, over this range, with a per-interval chance bounded below.
- The share of intervals that contain a Z run does not decline: +0.0152 (+0.0149 to +0.0155), against a margin of 0.004; it rises from 0.041 to 0.059. Since Z coincides with success, this is the chance of capture per interval.
- Reported: the decline of C success is the decline of P(Z | C), because the mean number of mines in C runs rises with exploration (+0.086 per unit of log A). Post hoc, success of C runs keeps falling at a similar pace up to the top of the range (0.344, 0.340, 0.337, 0.331, and 0.326 above 6,000 explored cells), with no sign of levelling off.
- Post hoc: intervals lengthen with exploration (mean 28.9 → 47.4 new cells; median 15 → 18). Per new cell, outside the capture interval, C runs become slightly rarer (2.15 → 2.06 per 1,000 cells), and capture per new cell falls by about 10 %, in line with §4.2. The chances grow per interval because intervals grow; per cell they fall slowly.

**Reported, not judged.** Class C is almost necessary for success: C runs succeed with probability 0.341, all others with 0.0004 (within-entrance difference +0.339). It is related to, but not the same as, the direction of §4.8: outward runs outside C succeed with 0.0006, inward runs in C with 0.033, and outward runs in C with 0.358. For comparison, the success slope of all runs in the judged range is −0.0284 (−0.0304 to −0.0265), so the slope within C is about 0.3 of it. The share of runs in C falls from 0.889 to 0.814. The raw probability that an interval contains the birth of the capturing run rises from 0.041 to 0.058; the follow-up shows that this is mainly because intervals become longer, not because intervals of similar length hold more runs. Without merging, the share of intervals with a C run has slope +0.0305.

**Why one cell separates so well (exploratory).** *[F§28; code `explore_p2v.py`, `explore_p2v_analysis.py`; §3 sample, 582,944 runs.]* The cell p + 2v is mostly not on the main path. For 10 of the 15 good entrances the main path never reads it; where it does, a visited p + 2v is a mine at that read in 13 % of cases, and it is the first mine in 1.2 % of runs. A visited p + 2v instead marks old debris over the strip of the highway path. In runs where it has been visited, the main path reads more old cells (median 22–30 per entrance, against 7–14) and carries 10.7–14.2 mines on average (0.6–7.2 when p + 2v is unvisited). Matched by entrance and by the number of old cells on the main path, the success difference between visited and unvisited p + 2v shrinks to 0.004 (covering 24,692 of the 35,644 runs with a visited p + 2v). Its last visit always predates the run's own word. The share of runs with a visited p + 2v rises with exploration (0.043 at A_birth below 1,000, 0.110 at 1,000–1,500, 0.186 at 3,000–6,000), and the median age of that visit grows from 632 to 3,740 steps.

**What this does and does not show.** The class is defined by one cell, so it says that the first highway cell ahead is not debris, not that the region ahead is fresh. The measurement is observational and covers a sixfold range of A. A slow decline and a positive floor cannot be told apart in that range.

**Reading.** The chances do not fade per interval: intervals of frontier growth offer clear-path and mine-free runs at least as often as exploration proceeds, though partly because the intervals themselves grow. Success per clear-path attempt still declines, slowly (inside our margin on the larger sample) and by about 0.3 of the overall slope. The gap to an "almost every configuration" statement is now narrower. It is whether that slow decline continues beyond the range we can sample: larger initial boxes up to 21×21 did not lengthen the tail of the transient (F§28, exploratory), but sparse large boxes do (§4.10).

### 4.10 A wider range of explored area: sparse large boxes (preregistered)
*[F§29; preregistration `PREREG_sparse.md`; code `sparse_confirm.py`, recorder `explore_bigbox2.py`; exploratory basis `explore_sparse.py`, `explore_bigbox.py`.]*

On 5×5 boxes the explored area at capture rarely exceeds 6,000 cells, and boxes up to 21×21 filled at density 1/2 do not lengthen the tail of the transient (F§28). Whether the slow decline of §4.9 continues therefore cannot be settled on that population. We changed the population. In a 401×401 box whose cells are black independently with probability 0.01 (white outside), highways repeatedly form, run into black cells and break, and the explored area at capture reaches tens of thousands. We measured the same quantities there on 20,000 orbits (seed 20261222). Capture is called when a legal run reaches length 2,000, and runs are recorded from A_birth = 2,000 on. Intervals are orbit-bootstrap 95 % intervals (1,000 replicates).

**Results.** The run was valid; all orbits were captured, with explored area at capture 8,123 / 27,889 / 55,131 at the 10th / 50th / 90th percentiles. It covers 1,231,421 clear-path (C) runs above 8,000 explored cells.
- (E1) Above 8,000 explored cells the success of C runs does not decline at the margin 0.01: slope −0.0020 (−0.0033 to −0.0007) per unit of log A_birth, within entrances.
- (E2) The decline weakens with exploration. The slope over 2,000–8,000 is −0.0069 (−0.0107 to −0.0031), and the difference is +0.0049 (+0.0009 to +0.0089). Supported.
- Reported: success of C runs is 0.254, 0.249, 0.243, 0.240, 0.240 and 0.243 in the bins 2,000–4,000 through ≥ 64,000 explored cells. Runs outside C succeed with probability about 0.001. The share of runs in C keeps falling, faster above 8,000 (0.84 at 2,000–4,000 explored cells, 0.77 at 8,000–16,000 and 0.60 at ≥ 64,000), and the success of all runs falls at the same pace above and below 8,000 (−0.017). In this population a mine on the main path does not quite exclude success (0.9 % of runs with a mine succeed), plausibly because unvisited black cells in the box count as mines.

**What this does and does not show.** The population differs from the 5×5 boxes: the box carries scattered black cells from the start, and the explored area includes the tracks of broken highways. The result is not a continuation of §4.9 but the same measurement in a regime that reaches large explored areas. The slope above 8,000 is small but not zero.

**Reading.** In this population, the success of a clear-path attempt stops declining and settles near 0.24. What keeps falling is the share of attempts that have a clear path. For an "almost every" statement the open quantity is therefore the supply of clear-path attempts per growth interval, which we measured only on the 5×5 range (§4.9).

## 5. Random backgrounds and the Lorentz lattice gas
*[F§6; preregistration `PREREG_bridge.md`; code `bridge_mishra.py`; curves `paper2/figdata/bridge.json`.]*

The square-lattice Lorentz gas with flipping rotators is the ant. A completely random configuration with rotator ratio r = C_L/C_R corresponds to a background that is black with probability q = r/(1 + r). Mishra et al. [2016] report A(t) ∼ t^{7/8} independent of r. Their paper does not state the values of r in the relevant figures, the lattice size, the fitting window or error bars; we fixed these in advance.

We measured the unconditional mean ⟨A(t)⟩ for r = 1/8, 1/3 and 1 (q = 1/9, 1/4, 1/2), with 2,000 realisations each up to t = 10⁵, and fitted log⟨A⟩ against log t on [10³, 10⁵].

| r (q) | γ̂ | 95 % CI | local slopes per decade (10–10² / 10²–10³ / 10³–10⁴ / 10⁴–10⁵) |
|---|---|---|---|
| 1/8 (1/9) | 0.863 | 0.861–0.864 | 0.762 / 0.837 / 0.859 / 0.867 |
| 1/3 (1/4) | 0.908 | 0.906–0.910 | 0.796 / 0.878 / 0.901 / 0.914 |
| 1 (1/2) | 0.922 | 0.921–0.924 | 0.821 / 0.893 / 0.915 / 0.929 |

- Only r = 1/8 falls in the preregistered band 7/8 ± 0.03: "partially reproduced".
- The exponent rises with r, with non-overlapping intervals, and the local slopes keep rising with time (Fig. 4). Within t ≤ 10⁵ a single exponent is an approximation.
- Without the original conditions we cannot decide whether 7/8 and 0.86–0.92 genuinely disagree.
- Control: on the all-white plane, the local slopes before the highway are 0.712 / 0.739 / 0.760 per decade. After the highway forms, A(t) grows linearly.

![**Fig. 4.** Random backgrounds (§5). (a) Mean number of visited cells ⟨A(t)⟩ for q = 1/9, 1/4 and 1/2 (2,000 realisations each) and for the all-white plane; γ̂ is the fitted slope on [10³, 10⁵]. (b) Slope of ln⟨A⟩ on ln t over a sliding one-decade window; the all-white curve is shown only before the highway forms. Dashed: 7/8. Source: `paper2/figdata/bridge.json`.](figures/fig4_bridge.pdf){#fig:bridge width=100%}


The survivors' exponent 0.734 from the 5×5 census (§2.3) is close to the all-white chaotic value. A natural guess is that the difference from 7/8 is a matter of background density. §6 tests this guess and finds it incomplete.

## 6. Background density and the chaos clock
*[F§7; preregistration `PREREG_density.md`; code `density_sweep.py`; curves `paper2/figdata/density.json`.]*

At low density the ant forms highways that later break on a black cell. To separate the growth of chaos from the time spent on highways, we measured A_c on the chaos clock τ (§2.4).

**Design.** q ∈ {0.003, 0.01, 0.03, 0.1, 0.25, 0.5}, 2,000 realisations each, run until τ = 10⁵ (cap 10⁶ steps); γ_c = slope of log⟨A_c⟩ against log τ on [10³, 10⁵]. The all-white reference γ_white is the slope on t ∈ [10³, 9·10³] before the highway. Preregistered criteria for the hypothesis that background density explains the gap: (a) γ_c increases monotonically with q; (b) |γ_c(0.003) − γ_white| ≤ 0.05; (c) γ_c(0.5) ≥ 0.85.

**Results.** No realisation reached the board edge or the step cap. γ_white = 0.749.

| q | γ_c (95 % CI) | real-time γ | highway fraction (t < 10⁵) | segments per realisation |
|---|---|---|---|---|
| 0.003 | 0.847 (0.846–0.848) | 0.886 | 0.162 | 11.6 |
| 0.01 | 0.816 (0.814–0.817) | 0.828 | 0.040 | 6.4 |
| 0.03 | 0.801 (0.799–0.802) | 0.802 | 0.005 | 1.4 |
| 0.1 | 0.856 (0.854–0.857) | 0.856 | 0.000 | 0.01 |
| 0.25 | 0.908 (0.907–0.910) | 0.908 | 0 | 0 |
| 0.5 | 0.922 (0.921–0.923) | 0.922 | 0 | 0 |

- (a) fails: γ_c decreases from q = 0.003 to 0.03, with intervals separated in the reverse direction.
- (b) fails: 0.847 − 0.749 = 0.098. (Post hoc: comparing over the same decade [10³, 10⁴] still leaves 0.806 − 0.749 = 0.057, so the failure is not a window artefact.)
- (c) holds, but was already known from §5.
- Verdict: "partially supported". The substance is that the two new criteria failed (Fig. 5).

![**Fig. 5.** Growth exponents on [10³, 10⁵] against background density q (§6), on the chaos clock τ (with 95 % intervals) and in real time t. Dotted: the all-white value before the highway; dashed: 7/8. Source: `density_results.jsonl`.](figures/fig5_density.pdf){#fig:density width=62%}


*Post hoc.* At early times the ordering is regular: the local slope on [10², 10³] increases with q (0.748, 0.764, 0.792, 0.836, 0.878, 0.894) and approaches the all-white value as q → 0. The irregularity appears at late times, and is strongest where highways are most frequent. **Removing highway segments from the clock does not recover the growth of pure chaos.**

## 7. The carry-over is tied to location, not elapsed time
*[F§8; preregistration `PREREG_carryover.md`; code `carryover.py`.]*

We considered two explanations, both formulated after §6.
- (i) **Location.** A highway carries the ant to unvisited ground, and the chaos after a break starts afresh there.
- (ii) **Elapsed time.** Near-ballistic motion that does not qualify as a segment, such as remnants just after a break or aborted re-locks, is counted as chaos.

**Design.** Fresh realisations (seed 20261209; q ∈ {0.003, 0.01, 0.03}, 2,000 each). Chaos steps before the first segment are P; chaos steps after a segment [a, e) are B, with elapsed time k = u − e. A B step is *after return* once the ant has stood, since e, on a cell first visited before a.
- The location index λ compares the observed first visits O in B-before-return cells with two references: F, the count expected from a fresh start (the P rate at the same k), and C, the count expected if the old cloud simply continued (γ_white · A_c/τ). λ = (O − C)/(F − C) is 0 for continuation and 1 for a fresh restart.
- The elapsed-time share f_T(K) = (γ_c − γ_c′(K))/(γ_c − γ_white), where γ_c′(K) treats B steps with k < K as highway. The criterion combines f_T(208) with a direct signature: an excess of the read-match fraction r_u = r_{u−104} just after breaks.

**Results at q = 0.003.**
- λ = 0.722 (0.716–0.728) for k ∈ [208, 10³) and 0.845 (0.829–0.861) for k ∈ [10³, 10⁴). **Location effect present, close to a fresh restart.** The same verdict holds at q = 0.01 and 0.03 (λ ≈ 0.76–0.87).
- f_T(208) = 0.063 (0.061–0.064): **the elapsed-time effect is small.** Treating the first 208 steps after each break as highway lowers γ_c only from 0.848 to 0.841.
- The read-match signature passed only nominally. Just after breaks the match fraction is 0.508, the generic chaotic level, not a highway-like one. The excess over the reference arose because the reference (the very start of the run) is unusually low (0.39).
- Deviations: all rates and λ use only chaos steps with τ ≤ 10⁵, and because r_{u−104} is undefined for u < 104, the read-match reference was P at k ∈ [104, 208) only. Comparing like with like (B at k ∈ [104, 208)) leaves the excess at about 0.10–0.12.
- Accounting at q = 0.003, τ ≤ 10⁵: B-before-return steps are 42 % of chaos steps and 50 % of chaotic first visits.
- After a break the ant returns to the old cloud in 40 % of epochs at q = 0.003 (median k 747), 70 % at q = 0.01 and 94 % at q = 0.03.

That location dominates is so far an inference by elimination; §8 tests it as a mechanism.

## 8. A renewal model with merging
*[F§9; preregistration `PREREG_renewal.md`; code `renewal.py`; curves `paper2/figdata/renewal.json`.]*

### 8.1 Models
The common input is the fresh growth law a(k): the mean number of first visits after k steps of chaos started on an untouched background of density q. It is estimated from the P epochs of an independent sample (seed 20261211, 20,000 realisations per q), with censoring at the first highway taken into account. Beyond the point where fewer than 200 P epochs remain at risk (k_max ≈ 3.9·10⁴ to 10⁵), a(k) is continued as a power law fitted on [k_max/10, k_max].

On the judged sample (seed 20261210, 2,000 realisations per q) only the epoch boundaries on the chaos clock and the return times enter the models; first-visit counts are used only as the measurement to compare against.
- **M_cont** (control): one cloud throughout, A_c(τ) = a(τ).
- **M0** (pure renewal): every epoch is a new cloud growing as a(k), and contributions add.
- **M1** (renewal with merging; judged): before return a B epoch adds a(k) to the frozen total. On return, the whole cloud merges: with the model's own total A at that moment, the effective age is k_eff = a⁻¹(A), and the total then grows as a(k_eff + Δ).

M1 is a prediction conditional on the observed epoch structure, not a prediction from independent statistics alone.

**Criteria.** (R1) |γ̂_M1 − γ_c| ≤ 0.02 and a maximum deviation of the predicted mean curve of at most 5 % (in log) on τ ∈ [10³, 10⁵]. (R2) Only values of q at which M_cont misses γ_c by more than 0.05 are counted. We declared in advance that, at q = 0.003, M1 should overshoot by about 4.3 % because the restart measured in §7 is incomplete (λ < 1). This leaves an upward margin of under 1 %.

### 8.2 Results

| q | γ_c | γ̂_Mcont | γ̂_M0 | γ̂_M1 | γ̂_M1 − γ_c | max curve deviation, M1 | counted | (R1) |
|---|---|---|---|---|---|---|---|---|
| 0.001 | 0.866 | 0.779 | 0.891 | 0.870 | +0.004 | 0.035 | yes | holds |
| 0.002 | 0.857 | 0.775 | 0.884 | 0.854 | −0.003 | 0.034 | yes | holds |
| 0.003 | 0.847 | 0.773 | 0.877 | 0.839 | −0.008 | 0.052 | yes | fails |
| 0.01 | 0.818 | 0.779 | 0.853 | 0.803 | −0.015 | 0.066 | no | — |
| 0.03 | 0.802 | 0.796 | 0.820 | 0.798 | −0.004 | 0.016 | no | — |

- Verdict: "conditionally, partially supported". (R1) holds at q = 0.001 and 0.002. At q = 0.003 the exponent is within tolerance but the curve deviates by 0.052 (95 % CI 0.048–0.058).
- At the counted values of q, the share of the M1 prediction that relies on the extrapolated part of a(k) is 0.14–0.21, below the preregistered threshold of 0.25. The preregistration had expected the upper decade to rest almost entirely on extrapolation; it did not.
- Deviation: before the main run, a smoke test was run once on part of the judged seed (N = 100). Its output was truncated so that γ̂_M1 was not seen; the main run uses its own output only.
- M0 overshoots everywhere: by 0.017–0.035 in the exponent and by 0.095–0.176 in log at τ = 10⁵. Renewal without merging is clearly wrong.
- **The miss at q = 0.003 is downward, not upward.** The predicted curve lies above the measurement by 0.02–0.03 in log near τ ≈ 10⁴, less than the anticipated 0.043, and below it by 0.052 at τ = 10⁵ (Fig. 6).

![**Fig. 6.** Renewal models at the three counted densities (§8): logarithm of each model's mean ⟨A_c(τ)⟩ over the measured mean, on the judged window τ ∈ [10³, 10⁵]. The shaded band is the tolerance ±0.05 of criterion (R1). M_cont: one continuing cloud; M0: renewal without merging; M1: renewal with merging (judged). Source: `paper2/figdata/renewal.json`.](figures/fig6_renewal.pdf){#fig:renewal width=100%}


**Post-hoc.** For q ≤ 0.01, the downward miss at τ = 10⁵ (−0.001, −0.034, −0.052, −0.066 for q = 0.001, 0.002, 0.003, 0.01) follows the fraction of epochs that return to the old cloud (0.22, 0.32, 0.40, 0.70), not the extrapolated share (0.14, 0.18, 0.21, 0.15). This points to the merging rule: a merged cloud, made of several sub-clouds and highway trails, may grow faster than a single fresh cloud of the same size. We have not tested this.

## 9. Discussion

**0.734 versus 7/8.** Background density alone does not account for the difference. At high density (q ≥ 0.1) highways are rare (0.01 segments per realisation at q = 0.1, none above) and the exponent rises monotonically with q, towards 0.92 at q = 1/2. At low density the measured exponent is a mixture of fresh restarts and merged growth, organised by the highway epochs. The survivors of the 5×5 census grow on a white background with a small seed, close to the all-white chaotic value.

**A methodological point.** Removing highway segments from the clock is not enough to measure chaotic growth. A highway moves the ant, and the chaos that follows starts on fresh ground. Any measurement of chaotic exponents at low background density, or from sparse initial colourings, must treat this renewal explicitly.

**No arithmetic signature in the transient length.** The highway has period 104 = 8·13, and one might expect the transient T to carry a trace of it, for example a preference for particular residues modulo 13 or 104. We tested this once, with decision rules fixed before the tally (`VERIFY_v2_spec.md`; the hashes of the rules and the script are written at the head of the log before the results). The data were the companion note's systematic samples of sparse colourings of the 11×11 box with k = 1–6 black cells, 215,258 transients in all, complete for k = 1 and 2 [Osaki, data package]. T values are strongly lumped, so multinomial p-values are not usable. Each modulus was instead judged against control moduli, the odd numbers from 3 to 29 other than 13: it counted as biased only if its dispersion statistic exceeded every control and lay above the controls' linear trend by more than any control did. Neither 13 nor 104 stood out. The dispersion of T mod 13 was 3.32 against a control maximum of 11.38. The corresponding statistic for the joint residue modulo 8 and 13 was 5.37 against 6.59. No genuine gap appeared in the distribution of log T. On the full 5×5 census, examined after the idea was raised and therefore only exploratory, 13 also lies on the trend of the controls. The residue structure that does exist there, in T mod 4 by quadrant, follows from the rule. Horizontal and vertical moves alternate, so the time step modulo 4 is fixed by the parity class of the ant's position; this structure is concentrated in short transients. With about 5×10⁴ transients per k, the test excludes biases of more than a few percent but not effects of 1–3 %. We read the result as negative: the transient length carries no arithmetic signature of the highway period. This fits the picture of §§3–4, in which T is set by how long the chaos takes to produce a mine-free attempt, not by the structure of the highway.

**Reversibility gives no shortcut (exploratory).** *[F§20; code `explore_reversal.py`, `explore_live.py`, `explore_live2.py`, `highway_gaps.py`; discovery sample.]* The ant is reversible. Reversing its direction and applying the rule in the order move, read and turn, flip, retraces the orbit exactly, so the time-reversed ant is Langton's ant with the steps shifted by half a move; the turn letters come out reversed and with R and L exchanged. We confirmed this on 2,000 orbits run to T + 300 and back, with no exception. The property is probably known, but we have not found it in the literature. We tried two uses of it. First, Ke's language of legal windows is not closed under this reversal: 31 of its 84 legal 10-letter windows have legal reverses, and neither the highway word nor the two other periodic words of the language map to themselves or to each other. Reversal thus imposes no symmetry on entrances. Second, after capture the highway never re-reads a cell older than 116 steps, so we counted re-reads of cells older than 116 steps as reads of the record left by the chaos. Per step, these occur at a rate of 0.31–0.34 from 5,000 to 200 steps before capture, with no downward trend. The rate then falls to 0.24 in the last 100 steps, 0.10 in the first 100 steps of the highway, and 0.004 after that (41,636 orbits captured after step 6,000). A count of old cells still to be re-read seems to decline smoothly before capture, but that decline is built into its definition, since few cells can be read in a short remaining time. Capture is not a gradual using-up of the record. It happens within about 300 steps, which matches the narrow gate of §4.5.

**Rotor-walk structure does not carry over (exploratory).** *[`explore_odometer.py`, rules and results in `VERIFY_v2_spec.md`, `VERIFY_v2_RESULTS.md`; reconstructed orbits of the first 2,000 configurations of the discovery sample.]* The ant is a rotor walk with two rotor states, so we asked whether the structure theory of rotor walks applies. The flow balance at each cell and the ledger of final colours (initial colour plus the parity of departures) hold on every orbit, but both are identities. Erasing a loop from the forward orbit is not well defined: restoring the cells of a loop to their earlier colours returns the board to its state at the start of the loop, and the orbit then repeats. A stack model in which each cell holds its sequence of departures can erase loops. Unit-square cycles of the stack model (no cycle of length 2 exists: departures from one cell are always along one axis) satisfy the stack-model corollary in 40,000 of 40,000 cases. But none of the 40,000 erased stacks stays consistent with the ant's rule, as determinism requires for a fixed initial colouring. The first inconsistency occurs at the erased step itself in 51 % of cases and within 10 steps in 73 %. Loop erasure in the rotor-router sense therefore needs a counterfactual change of the initial colouring, which is a different measurement.

**Toward a proof.** The measurements isolate the component that a proof would have to control. Success of long legal runs is nearly certain, and the highway-type failures among them are geometric. What remains is a lemma stating that chaos produces long legal runs at a rate per explored cell bounded away from zero. (The rate is not constant: it falls by about 15 % over 1,000–6,000 explored cells, §4.2.) We do not claim such a lemma; it is the open core of the conjecture. §§4.5–4.6 close the success side. Counted by alignment with the highway word, 99.8 % of attempts of length ≥ 104 succeed. Most window-defined failures were never on the highway, and a run with a bad entrance fails, in the dominant case, because its continuation returns after step 100 to one cell on the ant's recent track. The genuine failures are highway breaks in deep debris, and they become slightly more frequent as exploration proceeds. The open lemma therefore concerns the frequency side: how often chaos produces good entrances and keeps them from failing before length 100. §§4.3–4.4 show that this is where the drift sits. §4.7 reduces it to the colours of the debris: a good-entrance run survives exactly when the board at step 22 holds no mine on its main path, and most mines are old debris. Reaching a good entrance is not enough: one flipped cell on the path of a successful run sends the orbit back to chaos in about three quarters of cases (§4.5). The lemma must concern passing the gate, not only reaching it. §4.8 shows that most of the drift is geometric. More good entrances arise with their highway pointing back into the explored region, where old track lies ahead. A frequency lemma would therefore have to bound how often good entrances point outward, not only how often they arise. §4.9 sharpens this. Runs whose highway path is clear one period ahead are offered at least as often per growth interval of the explored region as exploration proceeds, but their success per attempt still falls slowly (−0.0075 per unit of log A, inside our equivalence margin on 8×10⁶ configurations, and not levelling off within the range). A run succeeds exactly when its main path holds no mine at step 22, so the quantity to bound is the chance of a mine-free attempt per growth interval. An argument through frontier intervals would have to bound it from below. On sparse large boxes, where the explored area reaches tens of thousands, the success per clear-path attempt levels off (§4.10), so the quantity that still needs a bound is the supply of clear-path attempts per interval.

The exact enumeration of §4.6 shows where a proof along these lines must go. An abstraction at the level of entrances is sound, but it cannot tell good entrances from bad: all the information lies in the colours of the debris. A termination argument built on entrance types, for example size-change termination on an entrance-transition graph, would need an invariant of the debris. Such an invariant is essentially the conjecture itself. The failure side leads to the same place. Both the residual failures of §4.5 and the early failures of §4.7 are decided by cells left by earlier visits, so a proof must control the statistics of debris colours. Those statistics are not those of independent cells: mines are positively correlated along the path, and a closure on single-cell densities misses the chance of a mine-free run by a factor of 2–6 (§4.7). Nor did we find a smoothly decreasing global quantity of the kind a drift argument would use: re-reading of old cells stays level until capture (above). We regard this as the point where measurement stops being able to help.

**Limitations.**
- All random-background measurements stop at τ or t = 10⁵; local slopes still drift at that horizon.
- The highway segments are operational (§2.4), not certified.
- M1 is conditional on observed epoch boundaries and returns, and its merging rule is an assumption that the data partly contradict.
- The drift decomposition of §4.2 does not locate heterogeneity. The within-orbit result of §4.4 covers one proxy and cannot separate explored area from elapsed time.
- The counterfactual flips and the echo flips of §4.5 are edits of the board, not events of the dynamics. The paragraph on the letter at rel = −13 and the tally by Δ mod 4 are post hoc.
- §4.7 is exploratory, on part of the discovery sample. Its drift estimate uses an approximate bootstrap and is not attributed to a type of mine. The closure test covers the chance of success at the start of a run, not the evolution of the debris, and its age bins and lags were chosen post hoc.
- §4.8 is observational: the inward direction is correlated with debris ahead and is not shown to cause failure. Its validity check was restricted to captured runs by an addendum before the main run.
- §4.9 is observational and covers a sixfold range of A; its class C is defined by a single cell, chosen on the exploratory sample. "Does not decline" is an equivalence verdict at a margin of 0.01; the slope itself is not zero. Per-interval chances rise partly because intervals lengthen.
- §4.10 uses a different population (sparse 401×401 boxes) and a different capture criterion; it is not a continuation of the 5×5 results, and its mine criterion is not exact there.
- Box configurations and random backgrounds are different ensembles; we connect them only qualitatively.
- The residue test of §9 was a one-shot check with rules fixed in a specification file rather than a preregistration document, and its evidence of prior fixing is the order of work and logged hashes. It cannot exclude residue effects of 1–3 %. The reversibility and rotor-walk paragraphs of §9 are exploratory, test only the uses described, and the reversal property was not checked against the literature.
- Several analyses in §§6–8 were designed after looking at earlier results in the same line. Each was preregistered before its own measurement and run on fresh realisations, except the code checks.

## 10. Reproducibility
- Code: `attempts.py`, `attempts_analysis.py`, `frailty_test.py`, `heterogeneity.py`, `fate_confirm.py`, `drift_confirm.py`, `cf_confirm.py`, `geom_confirm.py`, `geom_confirm_overflow.py`, `entrance_tree.py`, `align_sim.py`, `align_confirm.py`, `explore_mines.py`, `direction_confirm.py`, `explore_frontier.py`, `frontier_confirm.py`, `frontier2_confirm.py`, `explore_bigbox2.py`, `sparse_confirm.py`, `echo_confirm.py`, `echo_overflow.py`, `explore_e1_letter.py`, `explore_closure_rec.py`, `explore_closure_analysis.py`, `explore_mod4.py`, `explore_reversal.py`, `explore_live.py`, `explore_live2.py`, `highway_gaps.py`, `explore_odometer.py`, `explore_p2v.py`, `explore_p2v_analysis.py`, `census_word_check.py`, `tcommon_lib.py`, `confirm_tcommon_m11.py`, `explore_tcommon.py`, `bridge_mishra.py`, `density_sweep.py`, `carryover.py`, `renewal.py`; figure data `paper2/figdata.py` (outputs in `paper2/figdata/`; figures `paper2/figures.py`, outputs in `paper2/figures/`; the §4.8 block reads the raw chunks of `direction_confirm.py`).
- Preregistrations: `PREREG_attempts.md`, `PREREG_heterogeneity.md`, `PREREG_fate.md`, `PREREG_drift.md`, `PREREG_counterfactual.md`, `PREREG_geometry.md`, `PREREG_echo.md`, `PREREG_alignment.md`, `PREREG_direction.md`, `PREREG_frontier.md`, `PREREG_frontier2.md`, `PREREG_sparse.md`, `PREREG_bridge.md`, `PREREG_density.md`, `PREREG_carryover.md`, `PREREG_renewal.md`. Each was committed before its measurement.
- Residue test and rotor-walk check of §9: rules `VERIFY_v2_spec.md`, results `VERIFY_v2_RESULTS.md`. The rules were fixed before the tally but committed only afterwards, together with the results; the hashes in `confirm_tcommon_m11.log` record their state at the time of the tally. The published copy of the rules differs from the hashed one in a single redacted line, a local file path.
- Seeds: 11 (attempts), 7 (A_cap sample), 20261213 (drift decomposition), 20261214 (entrances), 20261215 (within-orbit drift), 20261216 (counterfactual flips), 20261217 (geometry; the samples of 20261214 and 20261217 are reused for the alignment recomputation), 20261218 (echo), 20261219 (highway direction), 20261220 (frontier intervals), 20261221 (frontier follow-up), 20261222 (sparse boxes), 20261207 (bridge), 20261208 (density), 20261209 (carry-over), 20261210 / 20261211 (renewal).
- Code checks: `carryover_codecheck.py`, `renewal_codecheck.py`, `heterogeneity_check.log`, `fate_confirm_check*.json`, `drift_confirm_check.json`, `cf_confirm_check.json`, `geom_confirm_check.json`, `echo_confirm_check5.json`, `echo_confirm_check15.json`, `align_confirm_check.json`, `direction_confirm_check.json`, `frontier_confirm_check.json`, `frontier2_confirm_check.json`, `sparse_confirm_check.json`. Disclosed deviations are listed next to each result in the working notes.
- Analyses run but not used as claims: a re-check of 22 working hypotheses against the records, with post-hoc tallies on the confirmation samples and exploratory analyses on the discovery sample (`HYPOTHESES_RECHECK.md`; code `explore_hyprecheck_*.py`, `explore_hyp_geom.py`, `explore_hyp_geom_analysis.py`). Its exploratory finding on the direction of the highway led to the preregistered measurement of §4.8.
- Public archive of the companion package: doi:10.5281/zenodo.25009120 (v1.0.0, a single-commit snapshot).
- Working history of this paper: the commits of the measurement line, with their original messages and dates, are published as a git repository (https://github.com/To-marigi/langtons-ant-highway-history). The repository's README lists what was left out and what was redacted (three file versions, local paths only), and it includes a map from the commit hashes cited in the working notes to the published commits. In it, every preregistration listed above is committed before the results it governs. These commit times are recorded by git on the author's machine and are not certified by a third party, and the repository was first published after the measurements. The history therefore shows that the record is consistent, not when each commit was made. Later preregistrations are pushed before their measurement.

## References
- C. G. Langton, Studying artificial life with cellular automata, *Physica D* 22(1–3) (1986) 120–149, doi:10.1016/0167-2789(86)90237-X.
- H.-F. Meng, E. G. D. Cohen, Growth, self-randomization, and propagation in a Lorentz lattice gas, *Phys. Rev. E* 50(4) (1994) 2482–2487, doi:10.1103/PhysRevE.50.2482.
- L. Bunimovich, S. Troubetzkoy, Recurrence properties of Lorentz lattice gas cellular automata, *J. Stat. Phys.* 67(1–2) (1992) 289–302, doi:10.1007/BF01049035.
- P. Grosfils, J. P. Boon, E. G. D. Cohen, L. A. Bunimovich, Propagation and organization in lattice random media, *J. Stat. Phys.* 97(3–4) (1999) 575–608, doi:10.1023/A:1004611208149.
- S. Mishra, S. Bhattacharya, B. Webb, E. G. D. Cohen, Subdiffusion, anomalous diffusion and propagation of a particle moving in random and periodic media, *J. Stat. Phys.* 162(4) (2016) 855–868, doi:10.1007/s10955-016-1448-5; arXiv:1509.06481.
- H. Ke, Local Factor Rigidity and Mass–Defect Bounds for Langton's Ant, v0.1.1, preprint (2026), doi:10.5281/zenodo.23675965, https://www.kehao.me/papers/langtons-ant-factors/paper-v0.1.1.pdf.
- K. Osaki, Langton's ant: exhaustive census to six black cells, periodic-highway exclusion to period 52, and independent verification of recent finite computations, v1.0.0 (2026), doi:10.5281/zenodo.25009120 (the note is part of the data package below).
- K. Osaki, public data package accompanying the note above (code, preregistrations, results; contains the working notes FINDINGS_2 §§1–5 in Japanese), v1.0.0 (2026), doi:10.5281/zenodo.25009120.
- J. W. Vaupel, K. G. Manton, E. Stallard, The impact of heterogeneity in individual frailty on the dynamics of mortality, *Demography* 16(3) (1979) 439–454, doi:10.2307/2061224.
- C. Elbers, G. Ridder, True and spurious duration dependence: the identifiability of the proportional hazard model, *Rev. Econ. Stud.* 49(3) (1982) 403–409, doi:10.2307/2297364.
