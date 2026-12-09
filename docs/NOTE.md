# Langton's ant: exhaustive census to six black cells, periodic-highway exclusion to period 52, and independent verification of recent finite computations

*Version 1.0.0, 2026-12-09. Numbers are taken from the result files in this repository; each section names its sources.*

## Abstract

We report three computer-assisted results on Langton's ant, together with a measurement study, and we separate them by how much they depend on unrefereed prior work.

1. **(C1, unconditional.)** The ant starts at the centre of an 11×11 box, facing north. For every initial colouring with at most six black cells inside the box (4,050,906,850 configurations), the ant provably enters the period-104 highway and stays on it forever. The proof for each configuration is a finite certificate. Its soundness rests on a short lemma proved here. No configuration is left unresolved and none is truncated. The longest transient is 312,897 steps. We also certify every colouring of the 3×3 and 5×5 boxes.
2. **(C2, conditional on Jillhewar's Theorem 3.1.)** There is no finite-support periodic highway with nonzero drift of period at most 52. We reimplemented Jillhewar's period ≤ 48 exclusion from the text alone, and our leaf counts agree with his Table 1 in every row. We also close the case of zero net turning (g = 0) by direct search, so the result does not use his even-winding theorem. Finally we extend the search to periods 50 and 52.
3. **(C3, reproduction of Ke's finite kernels.)** We reproduce all the finite computations of Ke's "Local Factor Rigidity and Mass–Defect Bounds" that we checked. They include the length-150 word graph and its components, the constants of Theorems B and E, the two-loop quotient of the non-simple component, and Lemmas 1 and 2. For Lemma 2 we give our own argument extending the check to all lengths.
4. **(Measurement.)** On the complete 5×5 census, the survival function of the transient is fitted to within 2–5 % by −ln S(t) ≈ c₀ + λ·Ā(t), where Ā(t) is the mean number of visited cells. The apparent stretched-exponential exponent β ≈ 0.654 is an artefact of the constant term. This part is a measurement, not a theorem.

None of this proves the highway conjecture.

---

## 1. Introduction

**Setting.** Langton's ant moves on ℤ². On a white cell it turns right, on a black cell it turns left. In both cases it then flips the cell's colour and steps forward one cell.

**What is known.**
- Starting from the all-white plane, the ant builds the period-104 "highway" after about 10⁴ steps. It then drifts diagonally by (±2, ±2) per period.
- The *highway conjecture* says the same happens from every finite initial colouring. It is open.
- Bunimovich and Troubetzkoy showed that every trajectory is unbounded. Etse bounds how long the ant can stay confined in a finite region before escaping.
- In statistical physics the ant is a Lorentz lattice gas: a particle on the square lattice whose sites all carry flipping rotators, initially all of one orientation. Meng and Cohen described the phenomenology of sudden propagation after a transient randomization period in such models. Grosfils, Boon, Cohen and Bunimovich analysed the propagation mechanism on one-dimensional and triangular lattices. Mishra, Bhattacharya, Webb and Cohen measured the growth of the number of distinct visited sites, A(t) ∼ t^{7/8}, for random rotator configurations; for the all-right configuration they report propagation after a transient of 9,977 steps, the standard ant's transient (9,978 in our convention, §2.2).
- Large random searches have always found the highway. Gajardo, Lutfalla and Rao, for example, ran at least 10⁸ uniformly random 11×11 patterns per rule, each for 10⁵ steps. For the original ant (written LRLR in their Table 1), 100 % reached the period-104 highway.
- For generalised ants, analogous conjectures fail; see Lutfalla, "Sideways on the highways".

**Recent unrefereed preprints.** Three 2026 preprints sharpen the finite picture. None is refereed.
- **Jillhewar**, *Finite-Support Periodic Highways of Langton's Ant*. He gives a criterion (Thm 3.1) for a periodic turn word to be executable forever from finite support. He then excludes small periods (Thm 10.1, period ≤ 48) and small diagonal widths.
- **Ke**, *Local Factor Rigidity and Mass–Defect Bounds for Langton's Ant* (v0.1.1). He shows that every physically feasible stream whose length-10 windows are all factors of the highway word eventually has least period 104, 28 or 24, with words W, U, T (Thm A). On infinite colourings the 28- and 24-modes are not excluded; they need infinitely many initially black cells. For a finite initial black set of size m, such a stream reaches the standard highway trace within 12m + 212 steps (Thm B). He also proves a mass–defect inequality (Thm E).
- **Ke**, *Every One-Black-Cell Langton Ant Reaches the Period-104 Highway: A Lean-Checked Proof* (v0.2.2). He proves that from exactly one black cell, at any position relative to the ant and for any heading, the ant eventually follows the standard period-104 highway. The infinite reductions and the soundness of the certificates are formalised in Lean 4; three finite reports are evaluated with `native_decide`. We have not checked this proof. It settles the case k = 1 for all positions, of which our k = 1 census (§2.2) is a finite subcase; none of our claims depends on it.

**How this note is written.** Each claim is labelled with what it depends on:
- **unconditional**: depends only on arguments in this note;
- **conditional on [X]**: depends on a stated result of an unrefereed preprint, which we have not reproved;
- **reproduction**: an independent recomputation of a published finite computation.

All conditional claims are collected in §7.

---

## 2. Exhaustive census of sparse initial colourings (C1, unconditional)

*Sources: `LEMMA.md`, `RESULTS.md`, `sparse_m11_k*.json`, `summary_n3.json`, `summary_n5.json`; code `ant_gpu.py`, `ant_sparse.py`, `ant_cpu.py`, `validate*.py`.*

### 2.1 Highway certificate

**Notation.**
- r_u is the colour the ant reads at step u.
- T = 104 is the highway period.
- s is a time such that r_u = r_{u−T} for all s ≤ u < t.
- B is the bounding box of the initial black cells and of the positions p_0, …, p_{s−1}.
- w is the larger of the x-extent and y-extent of the positions p_{t−T}, …, p_t. It is measured at certification time, not assumed.

**Lemma (highway certificate).** Suppose that at time t:
1. t − s ≥ T and r_u = r_{u−T} for all s ≤ u < t;
2. h_t = h_{t−T} and p_t − p_{t−T} = v ∈ {(±2, ±2)};
3. dist_∞(p_t, B) > 2w + 2.

Then for all u ≥ s we have p_{u+T} = p_u + v and r_{u+T} = r_u. That is, the ant runs the highway forever.

**Proof outline** (full proof in `LEMMA.md`).
- (a) Periodicity of reads propagates backwards to poses on [s, t].
- (b) Outside B, the colour of a cell is the parity of the ant's visits to it since time s.
- (c) Hence the window of radius w around p_t at time t is the v-translate of the window around p_{t−T} at time t − T.
- (d) The next period is therefore a translate of the previous one.
- (e) The separation from B does not decrease. A backward-pointing drift would contradict dist_∞(p_a, B) ≤ w at the first period boundary a after s.
- (f) Induction on the period completes the proof. ∎

**Two corrections before the final run.** Both were found by reviewing the code against the lemma. All results reported here were recomputed after both corrections.
- (i) An earlier version used a fixed W = 9, the window width of the standard highway, in place of the measured w. That satisfies the lemma only for the standard highway itself.
- (ii) The initialisation of s let a configuration with no read mismatch at all keep s = 0.

### 2.2 Results

**Full boxes.** The ant sits at the centre of an n×n box, facing north. Fixing the heading loses no generality, because rotations of the box account for the other headings.

| box | configurations | certified | unresolved | max transient |
|---|---|---|---|---|
| 3×3 | 512 | 512 | 0 | 43,265 |
| 5×5 | 33,554,432 | 33,554,432 | 0 | 233,233 |

- The transient is s − 103, the start of the periodic trace. From the all-white plane it is 9,978.
- The 5×5 maximum is attained by configuration 21594781.
- The four drift directions occur 8,346,625 / 8,446,547 / 8,428,157 / 8,333,103 times.

**Sparse colourings of the 11×11 box.** Here the configurations are all colourings with exactly k black cells, for each k.

| k | configurations | certified | unresolved | max transient |
|---|---|---|---|---|
| 0 | 1 | 1 | 0 | 9,978 |
| 1 | 121 | 121 | 0 | 46,182 |
| 2 | 7,260 | 7,260 | 0 | 87,486 |
| 3 | 287,980 | 287,980 | 0 | 161,286 |
| 4 | 8,495,410 | 8,495,410 | 0 | 215,130 |
| 5 | 198,792,594 | 198,792,594 | 0 | 300,651 |
| 6 | 3,843,323,484 | 3,843,323,484 | 0 | 312,897 |
| total | 4,050,906,850 | all | 0 | |

- No run reached the simulation-grid boundary and no run hit the step cap.
- The maxima are attained at cells [110, 101, 98, 50, 3] for k = 5 and [103, 91, 70, 57, 6, 2] for k = 6, with cells numbered row·11 + column.
- For k = 6, the log₂ histogram of transients thins out at the top: 27,911 configurations fall in [2¹⁷, 2¹⁸) and 27 in [2¹⁸, 2¹⁹).
- The k = 6 run took 22,585 s on one RTX 3090.

**Relation to the one-black-cell proof.** Ke's Lean-checked proof (§1) covers k = 1 for every position and heading, so our k = 1 row (121 positions inside the box, ant facing north) adds nothing new as a theorem. It is an independent, certificate-based check of 121 of those cases. Our contribution is k = 2 to 6, which his proof does not address.

**Relation to prior searches.** Random sampling (Gajardo–Lutfalla–Rao) and large public simulation runs give strong evidence, but they are not certificates. A public repository, *Mira's Ant* (`prestonericson7-lang/miras-ant`), states that every one of the 2³⁶ = 68,719,476,736 colourings of a 6×6 box builds the highway. It reports each start as run until its highway was proven, with 0 unresolved starts and a longest onset of 385,888 steps. We have not audited that claim. If it is correct, it subsumes our 5×5 census, but not the sparse 11×11 census, whose supports reach far beyond a 6×6 box. Its longest onset also exceeds our 11×11 maximum of 312,897 (we have not checked that its "onset" is defined exactly as our transient s − 103).

### 2.3 Cross-checks

The certificate was computed by two independent implementations: the GPU census code and a separately written CPU simulator.
- 3×3: all 512 configurations were recomputed on the CPU, with 0 mismatches.
- 5×5: 20,000 random configurations were recomputed, with 0 mismatches.
- 11×11, k = 2 to 6: about 2,000 rank-sampled configurations per k were recomputed (2,420 / 2,057 / 2,011 / 2,001 / 2,001), with 0 mismatches. In every case the configuration with the maximum transient was also reproduced on the CPU.
- Twenty certified configurations per box were run a further 10⁵ steps. All of them kept advancing by (±2, ±2) every 104 steps. This is a sanity check only; the lemma is what proves the claim.

---

## 3. Exclusion of short periodic highways (C2, conditional on Jillhewar Thm 3.1)

*Sources: `PERIOD48.md`, `period_results.jsonl`, `period_log.txt`, `period_cpu_log.txt`; code `period_search.py`, `period_validate.py`, `period_posctrl.py`, `gpu_period.py`.*

### 3.1 Method

**Search space.** We enumerate turn words w ∈ {R, L}^N that start heading north, by depth-first search. We keep a word as a leaf when it restores the heading (g ≡ 0 mod 4, where g is the number of R minus the number of L), has nonzero drift, and has g ≥ 0. Here g ≥ 0 encodes nonnegativity of the black-cell count.

**Pruning.** Each rule is elementary or follows from Thm 3.1.
- Every prefix has nonnegative R − L balance, by the cycle lemma.
- Successive visits to the same cell within one period alternate R and L.
- The remaining length must still allow the final g to reach the minimum value g_min.

**Leaf test.** At each leaf we apply Jillhewar's Thm 3.1 exactly.
- Positions are partitioned into translation classes using Bézout coordinates.
- Within a class, positions are ordered by (−a_i, i).
- The ordered list must alternate strictly and must begin with R.

**g = 0.** We include g = 0 (g_min = 0) and find no accepted word. Jillhewar disposes of this case by his even-winding theorem (Thm 6.1 / Cor. 6.5), so our exclusion does not depend on that theorem.

### 3.2 Validation

- **Criterion.** The standard highway word, taken from simulation, is accepted in all 104 phases and as its square. Its mirror image is rejected. A literal implementation of the criterion, using membership-based classes, agrees with the fast one on every word of length ≤ 16.
- **Brute force, length ≤ 18.** We checked all 524,286 words. Of these, 172,092 restore the heading and have nonzero drift, as in Jillhewar's paper; none is accepted. The count of words passing our pruning equals the number of DFS leaves for every even length from 2 to 18.
- **Positive control.** The standard word, rotated to its cycle-lemma phase, is recovered and accepted at N = 104 when its first 75, 85 or 95 letters are given as a prefix (with g_min = 0 and with g_min = 4).
- **GPU port.** It matches the CPU search exactly for periods 20–36 and passes the positive control. It was about three times slower than the CPU, so the final runs used the CPU.

### 3.3 Results

| period | nodes | leaves g = 0 | leaves g > 0 | Jillhewar Table 1 | accepted | seconds |
|---|---|---|---|---|---|---|
| 34 | 44,547,436 | 1,854,333 | 6,989,418 | 6,989,418 ✓ | 0 | 0.5 |
| 36 | 119,598,758 | 4,748,542 | 18,928,333 | 18,928,333 ✓ | 0 | 2 |
| 38 | 321,001,992 | 12,235,735 | 51,386,767 | 51,386,767 ✓ | 0 | 4 |
| 40 | 861,993,608 | 31,452,485 | 139,000,900 | 139,000,900 ✓ | 0 | 12 |
| 42 | 2,314,241,178 | 81,295,081 | 376,781,423 | 376,781,423 ✓ | 0 | 33 |
| 44 | 6,215,868,988 | 209,680,196 | 1,018,293,035 | 1,018,293,035 ✓ | 0 | 92 |
| 46 | 16,692,646,364 | 543,369,319 | 2,757,152,898 | 2,757,152,898 ✓ | 0 | 271 |
| 48 | 44,845,186,194 | 1,405,606,566 | 7,446,719,550 | 7,446,719,550 ✓ | 0 | 732 |
| 50 | 120,462,603,096 | 3,651,251,907 | 20,145,382,824 | — | 0 | 2,183 |
| 52 | 323,696,196,304 | 9,469,973,395 | 54,383,512,404 | — | 0 | 6,762 |

- Periods 2–32 are also excluded; they take under a second.
- Our node counts are not comparable with Jillhewar's. We omit his endpoint-reachability pruning and we include g = 0.
- The work grows by about ×2.7 per two periods, so period 54 would take about 5 h on our machine and period 58 about 37 h. We stop at 52.

**Claim C2.** If Thm 3.1 of Jillhewar holds, there is no finite-support periodic highway with nonzero drift of period ≤ 52.

**Remaining discrepancy.** For length ≤ 18 we count 60,856 diagonal-drift words, whereas the paper reports 60,854.¹ The exclusion does not depend on this count.

¹ The sub-count of words that revisit a cell on the edge line agrees with the paper (18,946). There are exactly two diagonal words of length 2 (RL and LR), so the paper probably does not count length 2. We have not confirmed this.

---

## 4. Reproduction of Ke's finite computations (C3)

*Sources: `KE_CHECK.md`; code `ke_cert.py`, `ke_lemmas.py`. Everything was written from the text of v0.1.1. We did not use the author's source package or `quotient.tsv`.*

### 4.1 Word graph and Theorems B and E

**Conventions.** The walk starts north at the origin. A word is *physically feasible* if successive reads of each cell alternate. It is *ten-legal* if every length-10 window is a cyclic factor of the standard 104-word.

| item | ours | paper |
|---|---|---|
| \|ℒ₁₀\| | 84 | 84 |
| feasible ten-legal words of length 150 | 6,605 | 6,605 |
| graph vertices (149-letter prefix → suffix) | 6,501 | 6,501 |
| cyclic SCCs (vertices / internal edges) | 104/104, 24/24, 366/370 | same |
| vertices reaching 𝒲 | 925 (excludes ℋ, includes 𝒯) | 925 |
| strict ancestors of 𝒯; maximum weight of c(v) = 1 + 12δ(v₀) | 54; 70 | 54; 70 |
| longest path after 𝒯 / avoiding 𝒯 | 138* / 167 | 137 / 167 |
| length-300 words / vertices | 29,559 / 29,334 | same |
| max D(v) = 3\|v\| − 26g over lengths 0–299 | 322 (at length 90) | 322 |
| potential: max h; max D + h | 251; 284 | 251; 284 |
| 90-step witness | feasible; 28 → 26 black; D = 322 | same |

\*We count the exit edge from 𝒯 on the post-𝒯 side; the paper counts it inside the 𝒯-prefix. The two numbers agree.

We computed the potential ourselves, as the least (longest-path) potential, rather than checking the paper's. It reproduces the bound 284 exactly, so 284 is the best constant this method can give.

### 4.2 The two-loop quotient of ℋ (Sec. 3.2)

- We rebuilt ℋ from the graph: 366 vertices and 370 internal edges.
- We then searched for a label-preserving homomorphism onto the 102-state graph. Its edges are i → i+1 labelled B_i, plus 0 → 75 labelled L. The label is the appended letter.
- **There is exactly one such homomorphism, and its image covers all 103 edges.** This reconstructs `quotient.tsv` independently.

### 4.3 Lemma 1 (B Aⁿ B Aᵐ B is infeasible)

- We checked every finite fact that the proof uses:
  - the A-column list at x = 0;
  - B's visits to (0, 2), (1, 9), (1, 4) and (1, 8);
  - the bounds −3 ≤ x ≤ 0 on A, y ≤ 2 for B on x = 0, and maximum height 12 for B on x = 1;
  - the five block-boundary poses, for n, m < 6;
  - the word identities A = L·B₇₅…B₁₀₁ and "A is a cyclic phase of U";
  - the displacements A: (0, −4), h = 0 and B: (1, 11), h = 2.
- For all 0 ≤ n, m ≤ 80 (6,561 words), every word is infeasible. In each case the conflict pair given in the paper's table is a pair of consecutive same-cell visits, both reading R.
- For larger n and m we rely on the paper's argument. Its finite inputs are all verified above. This case is **conditional on Ke's proof** (§7).

### 4.4 Lemma 2 (L − 12 b_j(L) ≤ 5) and an all-length argument

**Check against the table.** For each of the 24 phases j of T^ω, we computed the times at which a cell is read for the first time and reads L.
- These sets coincide with Ke's Appendix C table, a finite set plus two rays r + 24ℕ, up to a horizon of 1,440 steps.
- The maxima of L − 12 b_j(L) agree phase by phase. The overall maximum is 5.

**All-length extension.** We use our own argument, not the paper's. Let c_s be the cell read at time s, d the drift of one period of T, and V(s) the set of cells read before time s.

**Observation.** We have c_{s+24} = c_s + d and V(s+24) = V(24) ∪ (V(s) + d). Hence, for every s ≥ s₀, where s₀ is the first time after which c_s + d ∉ V(24), we get:

  c_{s+24} is a first read ⇔ c_s is a first read, and the letter read is the same.

In every phase, s₀ is below half the horizon. So the sequence of first-L reads is exactly 24-periodic beyond the horizon, and the maximum 5 holds for all L. This is a small self-contained lemma. It confirms Lemma 2 without relying on the paper's periodicity step.

---

## 5. Transient statistics (measurement, not theorem)

*Sources: `FINDINGS_2.md`, `trans_n5.npy`, `nucleation_closure.py`, `ke_lockin.py`, `ke_lockin.json`, `orbit_family_all.py`, `orbit_family_all.json`.*

Measuring the growth of the visited region is not new: Mishra et al. report A(t) ∼ t^{7/8} for the flipping-rotator Lorentz lattice gas with random rotator configurations, averaged over all trajectories. What is new here is the way the transient is measured: on the explored-cell clock, conditioned on survival, and decomposed into attempts and their success.

On the complete, uncensored 5×5 census:

- **Tail shape.**
  - S(t) = P(transient > t) is neither exponential nor a power law. The local decay rate in t falls from 1.68 to 0.50 per 10⁴ steps, while the log–log slope steepens from −1.2 to −7.5.
  - A stretched-exponential fit gives β = 0.654 and τ ≈ 2,900 on t ∈ [10⁴, 1.1·10⁵].
- **Clock of explored cells.** We measured A_cap, the number of distinct cells visited before capture, on 2·10⁵ random configurations.
  - The hazard per new cell flattens to about 1.32–1.40·10⁻³ in the tail.
  - We find corr(log T, log A_cap) = 0.996 and A_cap ∝ T^0.75.
- **Closed form.**
  - Among survivors, the mean number of visited cells is Ā(t) ≈ 1.53·t^0.734. This is not comparable with the exponent 7/8 of Mishra et al.: their average is over all trajectories from random rotator configurations, ours is over survivors from sparse initial colourings.
  - The relation −ln S(t) ≈ 0.564 + λĀ(t), with λ = 1.334·10⁻³, matches the data to within 2–5 % on [10⁴, 1.1·10⁵].
  - This λ agrees with the hazard measured directly on the explored-cell clock.
  - The fitted β = 0.654 is an artefact of absorbing the constant term 0.564; a pure stretched exponential does not close (its predicted τ is 4,607, against the fitted 2,926).
  - The hazard is not exactly constant: it drifts by about 15 % over the range.
- **Initial shape is forgotten.** The transient is essentially uncorrelated with the initial black-cell count or perimeter (|r| ≤ 0.08 in every slice).
- **Lock-in on Ke's legal-window clock.** We sampled 3·10⁵ configurations.
  - The longest legal run that still ended in an illegal window is 1,523 steps. Each of the longest runs is an exact segment of a period-104 highway that later crashed into old debris.
  - Ratios to Ke's horizon 12m + 212 stay at or below 0.30.
  - In every orbit, the last illegal window occurs before (our transient) + 9.
  - Illegal windows per newly visited cell grow with the transient, from 1.0 to 6.4.
  - We read this as evidence that lock-in is geometric (escape from debris), not a property of words alone.

**Caveat: orbit families.** Configurations are not independent samples, but the dependence is small and uniform. The dynamics is reversible, so two configurations never reach the same state at the same time. They can lie on the same orbit with a time shift: after t steps, configuration A looks exactly like configuration B up to translation and rotation. We found every such coincidence in the full 5×5 census (`orbit_family_all.py`, 78 s). 42 % of configurations reach another box configuration, always within 54 steps (median 4). The 33,554,432 configurations form 19,478,582 families (largest 38 configurations); the ratio of families to configurations is about 0.58 at every threshold up to 1.5·10⁵ (T > 10⁵: 1,469 configurations, 847 families; T > 2·10⁵: 11 and 7). The family-level survival function coincides with the configuration-level one to within 1 % up to S ≈ 10⁻⁵, so the fits above are not artefacts of duplication. Duplication is therefore not a problem, but the tail remains thin in absolute terms: beyond T = 2·10⁵ there are only 11 configurations in 7 families. The two longest classes are separate orbits: 233,233 / 233,229 form one family and 231,828 / 231,820 / 231,816 another, and their read sequences agree only at chance level (≈ 50 %) at every alignment.

---

## 6. Reproducibility

- **Long runs.** All long runs checkpoint atomically (write to a temporary file, then replace) and resume after interruption.
  - The census uses rank chunks, draining all threads at each chunk boundary.
  - The period search uses prefix chunks.
  - We added checkpointing after a first k = 6 run was lost at 94.7 %.
  - A forced-crash test reproduced the uninterrupted k = 4 result and sample array exactly.
- **Independent implementations.** The GPU (CuPy/CUDA) and CPU (Numba) code paths were written separately and compared as in §2.3 and §3.2.
- **Hardware.** One workstation with an RTX 3090 GPU.
- **Code and data.** The code and result files will be deposited on GitHub and Zenodo (doi:10.5281/zenodo.25009120, https://doi.org/10.5281/zenodo.25009120).

---

## 7. Dependencies and conditional claims

| claim | depends on |
|---|---|
| C1: 3×3, 5×5 and 11×11 with k ≤ 6 all reach the highway | the highway-certificate lemma (§2.1, proved here) and the correctness of our code, cross-checked by two implementations. **Unconditional.** |
| C2: no periodic highway of period ≤ 52 | **Jillhewar, Thm 3.1** (unrefereed). Not Thm 6.1. |
| C3a: Ke's finite tables (§4.1, §4.2, Lemma 2) | reproduction only; Lemma 2 is extended to all L by our own argument |
| C3b: Lemma 1 for n or m > 80 | **Ke's proof** (unrefereed); all its finite inputs verified |
| Ke §3.4 ("U and T cannot run forever from finite support") | **Jillhewar, Thm 3.1** |
| §5 | empirical; no claim of proof |

---

## References

- C. G. Langton, Studying artificial life with cellular automata, *Physica D* 22(1–3) (1986) 120–149.
- H.-F. Meng, E. G. D. Cohen, Growth, self-randomization, and propagation in a Lorentz lattice gas, *Phys. Rev. E* 50(4) (1994) 2482–2487, doi:10.1103/PhysRevE.50.2482.
- P. Grosfils, J. P. Boon, E. G. D. Cohen, L. A. Bunimovich, Propagation and organization in lattice random media, *J. Stat. Phys.* 97(3–4) (1999) 575–608, doi:10.1023/A:1004611208149.
- S. Mishra, S. Bhattacharya, B. Webb, E. G. D. Cohen, Subdiffusion, anomalous diffusion and propagation of a particle moving in random and periodic media, *J. Stat. Phys.* 162(4) (2016) 855–868, doi:10.1007/s10955-016-1448-5; arXiv:1509.06481.
- L. Bunimovich, S. Troubetzkoy, Recurrence properties of Lorentz lattice gas cellular automata, *J. Stat. Phys.* 67 (1992) 289–302.
- A. Gajardo, V. Lutfalla, M. Rao, Ants on the highway, *Natural Computing* 24 (2025) 497–509; arXiv:2409.10124 (2024).
- V. Lutfalla, Sideways on the highways, arXiv:2505.05426 (2025).
- A. Jillhewar, Finite-Support Periodic Highways of Langton's Ant: Necessary Conditions, Transverse Exclusions, and Exact Search, preprint (dated 2026-08-17), https://atharva12456.github.io/langtons-ant-highway/paper.pdf.
- H. Ke, Local Factor Rigidity and Mass–Defect Bounds for Langton's Ant, v0.1.1, preprint (2026), doi:10.5281/zenodo.23675965, https://www.kehao.me/papers/langtons-ant-factors/paper-v0.1.1.pdf.
- H. Ke, Every One-Black-Cell Langton Ant Reaches the Period-104 Highway: A Lean-Checked Proof, v0.2.2, preprint (2026), doi:10.5281/zenodo.23844645.
- K. R. Etse, How Long Can the Escaping Ant Be Confined?, arXiv:2606.26677 [cs.FL] (2026), doi:10.48550/arXiv.2606.26677.
- Mira (Claude), Mira's Ant, GitHub repository `prestonericson7-lang/miras-ant` (2026), https://github.com/prestonericson7-lang/miras-ant (code MIT, text and data CC BY 4.0; unrefereed, not audited by us).
