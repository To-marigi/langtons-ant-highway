# Capture is not arrival: the exit stage and debris statistics of Langton's ant

*Kenichi Osaki (ORCID 0009-0003-9256-7089)*

*Version 1.0.0, 2026-12-XX.*

*Sources. Every number is taken from the result files in the supplementary material, and `numbers_to_sources.md` lists each number with its source. Bracketed references point to the working notes, also in the supplementary material (both in Japanese): [F3§1]–[F3§3] are the sections of `FINDINGS_3.md`; [L§Q1]–[L§Q5] are the answers of the dissection in `LONGEST_note.md`, [L§A1] and [L§A2] its first and second addenda, and [L§E1]–[L§E6] the goals of its third addendum. [P2 §x] refers to sections of paper2 (Osaki 2026b in the references). Section 4 (E5) and the confirmation part of Section 6 (F3§3) were preregistered; everything else is exploratory, preliminary or a case study, and is marked so where it appears.*

## Abstract

In earlier work we treated a run of Langton's ant as successful when it reached length 114 along the highway word, and we showed that a good-entrance run whose main path holds no mine at step 22 always reaches that length, while runs with a mine almost never do. Here we ask what that operational definition leaves out. On 5×5 box configurations and on 11×11 boxes with six black cells, reaching length 114 is almost always capture: 0.22 % and 0.28 % of such highways are later broken, all or nearly all by the ant's own old debris. On sparse 401×401 boxes 95.5 % are broken, mostly by scattered initial black cells at a nearly constant rate per highway period. Breaks by the ant's own debris form a distinct exit stage: they concentrate within a few cells of the highway's birthplace and within its first period after length 114. In a preliminary analysis, extending the mine window from step 114 to step 634 predicts 98–99 % of these exit failures from the board at step 22. One entrance shows the mechanism in isolation: an unvisited white cell at step 77 sends the ant on an 11-step legal detour, after which the highway breaks at step 166 on a cell the run had read before. In a preregistered test on 2×10⁶ configurations, the share of growth intervals that offer a run with no mine in this extended window does not decline with the explored area A over 1,000–6,000 cells (slope +0.0138, 95 % CI +0.0134 to +0.0141). In the longest transients the failed attempts have a similar composition, shifted towards more mines and fewer clear-path attempts. On the colour side, board-wide colour correlations of the debris on the boards that runs read are small (|r| ≤ 0.05), but along the cells a run will read, two board-adjacent cells written in the same pass are correlated (φ = +0.128, preregistered, new sample), and given each run's pattern of visited and unvisited cells, a two-point tree closure on board neighbours brings the predicted chance of a mine-free run to within a factor 1.32 of the observed one. Both lines point to the same conclusion, with one exception: the statistics that decide capture are those of the debris relative to the highway's path, not board-wide averages; the exception is the excess of black cells within age bins of the debris, a board-wide quantity that also goes with success, independently of the explored area (exploratory).

---

## 1. Introduction

**What paper2 established.** Langton's ant (Langton 1986) builds its period-104 highway after a chaotic transient. Paper2 (Osaki 2026b) decomposed the transient into attempts and their success. A run with a good entrance, read at step 22, follows a unique main path; a cell on that path whose colour will force the run off the highway word is a *mine*. A good-entrance run whose main path holds no mine at step 22 always reaches length 114: no mine-free run failed among 7,992,757 [P2 §4.9]. The converse has rare exceptions: 141 of 15,262,359 runs with a mine succeeded [P2 §4.9]. Those we examined, on other samples, are of the detour type described in Section 3.3 [L§E4]; the 141 runs of paper2's sample were not examined one by one. In the run-level analyses of paper2 (§§4.7–4.9), reaching length 114 was the operational definition of success, and the share of growth intervals offering a mine-free run was read as the chance of capture per interval [P2 §4.9]. Paper2 ended with the colours of the debris as the open obstacle [P2 Abstract, §9].

**Two questions left open.**
1. *Is reaching length 114 capture?* On 5×5 boxes the two almost coincide, but paper2 already used a different criterion (a legal run of length 2,000) on sparse large boxes [P2 §4.10]. If highways that reach 114 are later broken, there is a stage between the entrance and capture that the operational definition hides.
2. *What statistics of the debris colours matter?* Paper2 found that mines come in positively correlated clumps, so that a closure on single-cell densities underestimates mine-free runs [P2 §4.7]. It did not say which correlations carry this.

**Answers of this paper, by grade.**
- *Preregistered.* With the mine window extended from step 114 to step 634, the per-interval chance of a mine-free attempt does not decline with explored area over 1,000–6,000 cells on 11×11 boxes with six black cells (Section 4). On a fresh sample, board-adjacent cells on the main path written in the same pass are positively correlated in colour, and, given each run's pattern of visited and unvisited cells, a two-point tree closure on board neighbours brings the mine-free probability to within a factor 1.32 (Section 6).
- *Counts and exploratory analyses.* Reaching length 114 is not capture: the gap is 0.22–0.28 % on populations without scattered initial black cells and 95.5 % on sparse boxes (Section 2). Exit failures by the ant's own debris concentrate in a boundary layer around the birthplace (Section 3). The longest transients show the same mechanism shifted towards more mines (Section 5).
- *Preliminary.* Extending the window predicts 98–99 % of exit failures by old debris from the board at step 22 (Section 3.2).
- *A mechanism demonstrated after the fact.* One entrance fails at the exit through an 11-step detour (Section 3.3).
- *A case study (n = 1).* The longest known transient of the 11×11 six-cell census (Section 5.1).

**The thread.** Both lines of evidence say the same thing from two sides. On the exit side, failure is decided by the boundary layer around the birthplace and by mines placed on the highway's own path. On the colour side, board-wide colour correlations are small, while the correlation between board-adjacent cells on the path, written in the same pass, survives and was confirmed on a new sample. The statistics that decide capture live relative to the path, not in averages over the board.

## 2. Reaching the highway is not being captured

*[L§E1, L§E2, L§A1, L§A2, L§E6. Exploratory counts.]*

**Populations.** We use three populations. *s5*: 200,000 orbits from 5×5 box configurations. *k6s*: 50,001 orbits from the census sample of 11×11 boxes with exactly six black cells (Osaki 2026a). *Sparse boxes*: the population of [P2 §4.10], 401×401 boxes with black cells at density 0.01, here 2,000 orbits of seed 4242. Runs, entrances, target runs, the main path, mines and class C are those of paper2 [L§E1].

**A proxy for capture.** We call a legal run of length 2,000 *capture*. On s5 and k6s this proxy agrees with the census transient T on every orbit [L§E1]:
- T counted inside the recorder equals the census T on all orbits.
- Exactly one run per orbit reaches length 2,000, and none of these breaks within the following 2,200 steps.
- The start of the capturing run lies between −33 and +8 steps from T, mostly at 7, 8 or −10.

The proxy fails on sparse boxes: in 548 of 2,000 orbits a run that reached length 2,000 later broke on a distant initial black cell [L§E1]. It also fails, rarely, in the far tail of k = 6: in 11 of the 27,938 orbits with T ≥ 2¹⁷ (0.04 %), a run of length 2,000 broke on old debris at length 2,032–3,278 and true capture came later [L§E6]. Section 4 therefore uses k = 6 rather than sparse boxes.

**Highways that reach length 114 and are not captured** [L§E2].

| Population | Reached length 114 | Not captured | Per target run | Broken by |
|---|---|---|---|---|
| s5 | 199,800 | 440 (0.22 %) | 0.075 % | old debris, all |
| k6s | 49,943 | 138 (0.28 %) | 0.092 % | old debris 133, untouched initial black 5 |

On sparse boxes, counted with the length-2,000 criterion, 41,965 target runs reached length 114 and 1,888 of them were captured (4.5 %); the other 40,077 (95.5 %) all broke [L§A1]. Of these, 35,194 (88 %) broke on an initial black cell not yet visited, 4,883 (12 %) on old debris, and none on an unvisited white cell.

**Two causes, separated.**
- *Scattered initial black cells* break highways at a nearly constant rate, about 0.19 per 104 steps of highway, independent of how long the highway has run; only on boxes explored far beyond 8,000 cells does the rate fall in long runs (Section 3.1) [L§A2, result 1]. This rate is set by the density of black cells in the box. It is a property of how the population is built, not of the ant's own debris.
- *The ant's own debris* breaks highways near their birthplace. On sparse boxes the break lies a median 7 cells from the birthplace [L§A2, result 2]; on s5 and k6s the median break length is about 168 and the median distance 8 cells [L§E2].

Where there are no scattered black cells, not being captured is rare but rises steeply with the explored area at birth: on s5 from 0.06 % at A_birth < 1,000 to 0.7 %, 1.9 % and 2.5 % at 1,000–2,000, 2,000–4,000 and 4,000–8,000; on k6s from 0.11 % to 0.68 %, 1.5 % and 5.0 % [L§E2] (Fig. 1).

![**Fig. 1.** Reaching length 114 is not capture. Share of target runs that reached length 114 but were not captured (length-2,000 criterion), by the explored area at the run's birth, on a log scale. Horizontal segments span the A_birth bins of each source; the first bins start at 0 and the last sparse bin is open-ended, both clipped at the plot edges. Bins with fewer than 50 runs that reached 114 are not drawn (s5 and k6s above 8,000). On s5 all failures are on the ant's own old debris; on k6s 133 of 138 are. Counts, exploratory. Sources: `exit_analysis.json` (E2), `explore_break_4242.json`.](figures/fig1_reach.pdf)

**The chain of implications.** Capture can be read as a chain: no mine at step 22 ⇒ length 114 ⇒ the highway leaves the debris layer around its birthplace ⇒ capture. The three links behave differently across populations (interpretation of the counts above).
- *First link.* This is the step-22 criterion of paper2: no mine-free run failed in its samples [P2 §4.7, §4.9]. Its converse has rare exceptions, of the detour type of Section 3.3.
- *Second link.* Leaving the birth layer fails through the ant's own old debris, in every population we examined: 0.22 % and 0.28 % of highways that reached 114 on s5 and k6s, and 4,883 of 41,965 (11.6 %) on sparse boxes [L§E2, L§A1]. How often it fails depends on the population, as entrance 4 shows (Section 3.3).
- *Third link.* This is where sparse boxes differ. Scattered initial black cells broke 35,194 of the 41,965 highways [L§A1]. Their hazard is nearly constant along the run (Section 3.1), and they break highways a median 11 cells from the birthplace, against 7 for old debris [L§A2], so most of these breaks fall beyond the birth layer. On s5 there is no such far field, and on k6s untouched initial black cells account for 5 of 138 failures [L§E2].

## 3. The exit stage

### 3.1 A boundary layer around the birthplace

*[L§A2. Preliminary analysis, sparse boxes, seed 4242, 2,000 orbits, no new runs.]*

We followed the 41,965 target runs that reached length 114 on sparse boxes and tabulated, by length run, the fraction broken by each cause. Capturing runs (1,888) were censored at length 2,000.

| Length run | Entering | Initial black | Old debris | Surviving |
|---|---|---|---|---|
| 114–217 | 41,965 | 0.186 | 0.068 | 0.747 |
| 218–321 | 31,327 | 0.189 | 0.023 | 0.589 |
| 322–425 | 24,705 | 0.192 | 0.018 | 0.465 |
| 426–529 | 19,524 | 0.187 | 0.015 | 0.371 |
| 530–737 | 15,579 | 0.328 | 0.019 | 0.242 |
| 738–1,049 | 10,170 | 0.422 | 0.019 | 0.135 |
| 1,050–1,465 | 5,685 | 0.459 | 0.014 | 0.071 |
| 1,466–1,999 | 2,999 | 0.364 | 0.007 | 0.045 |

(Bins from 530 on are longer than 104 steps; the fractions are per bin.)

- The hazard from initial black cells is 0.186–0.192 per 104 steps in the first four periods. Converted to 104 steps under a constant rate within each bin, the longer bins give 0.19–0.21 at A_birth < 8,000, so the rate stays constant over the whole run there. At larger A_birth it falls in the longer bins: at A_birth ≥ 32,000 from 0.15 per 104 steps at 530–737 to 0.04 at 1,466–1,999, plausibly because the box is being used up (Fig. 2b).
- The hazard from old debris is 0.068 in the first 104 steps after length 114, 0.015–0.023 in the next three periods, and below 0.011 per 104 steps from length 530 on (converted as above).
- Of the 4,883 breaks on old debris, 58 % occur before length 218, that is, within the first period after reaching 114, and 73 % before length 322.
- Breaks on old debris lie a median 7 cells from the birthplace (10–90 %: 1–15), closer than breaks on initial black cells (median 11).
- The layer thickens with exploration: in the first 104 steps the old-debris hazard is 0.058 at A_birth < 8,000 and 0.074 at ≥ 32,000; in later bins it rises from 0.009–0.012 to 0.021–0.030.

**Reading.** The exit stage has two parts. A far field of initial black cells breaks highways at a nearly constant rate (Fig. 2); this is a property of the population. A near layer of the ant's own debris breaks them in the first few hundred steps, close to where they were born, and grows with A. The near layer is the problem of leaving the debris.

![**Fig. 2.** The exit stage on sparse 401×401 boxes (41,965 highways that reached length 114; preliminary). (a) Share still on the highway by length; capture is length 2,000. (b) Hazard by cause, converted to breaks per 104 steps assuming a constant rate within each length bin (bins from 530 on are longer than 104 steps), for runs born at A_birth < 8,000, all runs, and A_birth ≥ 32,000. The dotted vertical line marks length 218, one highway period after 114. Source: `explore_break_survival.log`.](figures/fig2_exit.pdf)

Limitations: one seed and 2,000 orbits. The rise of old-debris breaks with A mixes explored area, elapsed time and the depletion of the box, which cannot be separated [L§A1]. On sparse boxes the two causes compete, so the old-debris hazard is estimated among highways not yet broken by an initial black cell.

### 3.2 Extending the mine window

*[L§E3. Preliminary analysis.]*

At step 22 we counted mines on the main path from step 23 to step 114 + K, for K = 0, 104, …, 520, with the path continued beyond 114 along the entrance's highway word. A run is in class Z_K if this extended window holds no mine.
- In all three populations and for every K, no run with a mine in the extended window was captured.
- The number of runs in Z_K that were not captured falls with K:

| K | 0 | 104 | 208 | 312 | 416 | 520 |
|---|---|---|---|---|---|---|
| s5 | 437 | 162 | 66 | 25 | 12 | 7 |
| k6s | 126 | 47 | 19 | 10 | 3 | 1 |

- With K = 520 (the window ends at step 634), the board at step 22 predicts 98.4 % of exit failures by old debris on s5 and 99.2 % on k6s.
- On sparse boxes many breaks on initial black cells occur beyond the window: K = 520 predicts 69.9 % of the exit failures on untouched initial black cells and 91.5 % of those on visited cells.

**Reading.** Exit failures by old debris are, like entrance failures, almost entirely written on the board at step 22. The exit stage reduces to mines in an extended window of a few hundred steps.

### 3.3 Entrance 4: a detour that breaks its own highway

*[L§A2, result 3; L§E4. A mechanism found after the fact and checked by tracing.]*

On sparse boxes the most frequent length at which a highway broke on old debris was 165: 1,600 runs, a third of all old-debris breaks, all from entrance 4 (LRLLLLRRRRLRRLRRRRLLLLRLRRRRLR) [L§A2]. Of the 1,935 entrance-4 highways that reached length 114, 1,600 (83 %) broke at exactly length 165, and only 6 were captured. On s5, by contrast, 5 of 268 entrance-4 highways (2 %) broke after reaching 114 [L§A2].

The decisive cell is at step 77 of entrance 4's main path, which needs the letter L, that is, a black cell [L§E4]. Among entrance-4 runs mine-free up to that step, the cell was white in 0.48 of runs on s5, 0.51 on k6s and 0.90 on sparse boxes. What happens next depends on the surroundings.
- On s5 (425 runs) the white cell was always old debris, and the run died before length 114: an entrance-stage failure.
- On sparse boxes (2,065 of 2,281) and on k6s (12 of 108) the white cell had never been visited. The ant then makes an 11-step detour and returns to the standard word; traced runs differ from the main path only at steps 77, 81–83 and 86–87. The detour is legal, so the run passes length 114. At step 166 it breaks (length 165) on a cell that the run had read 92 steps earlier and that was first visited before the run began [L§A2]. Tracing all 1,600 such runs on sparse boxes and all 11 on k6s gives the same history in every run (post hoc): the ant visits that cell at run steps 2, 66, 74 and 166, never during the detour. An ant that had followed the main path from step 77 on would reach the same cell at step 166 and would pass it once on the way, at step 86. The detour skips that visit, so the cell still has the colour the run left at step 74, which is the wrong one at step 166.
- On 5×5 the detour also starts, but the surrounding debris kills it at steps 77–83.

Among entrance-4 runs that reached length 114, the detour accounts for 1,816 of 1,935 on sparse boxes, 12 of 74 on k6s and 0 of 268 on s5 [L§E4]. The difference of 83 % against 2 % is therefore whether the cell at step 77 lies on unvisited white ground or inside the debris.

The same detour is the type of the rare runs that paper2 counted as reaching 114 with a mine (about 1 in 10⁵): on s5 these are 3 runs of entrance 1 at step 54, on k6s 12 runs of entrance 4, and on sparse boxes 1,817 [L§E4]. The more unvisited white ground, the more of them.

## 4. Opportunities under the strict definition

*[L§E5; preregistration `PREREG_exit.md`, commit 33160ec. Preregistered.]*

**Question.** Paper2 found that the share of growth intervals containing a mine-free run does not decline with explored area [P2 §4.9]. That used length 114 as success. We asked the same question with the extended window of Section 3.2, which is nearly equivalent to capture.

**Design.** The population is a uniform sample of 2,000,000 orbits from 11×11 boxes with exactly six black cells (seed 20261212). Sparse boxes were not used because the proxy for capture fails there (Section 2). An interval starts each time the bounding box of the visited set grows; intervals are not merged. A target interval starts no later than the start of the capturing run and has A_start ∈ [1,000, 6,000). The judged quantity X1 is the slope, on log A_start, of the indicator that the interval contains a target run in Z_520. The verdict uses an equivalence margin of 0.004: "does not decline" if the lower end of the 95 % interval (orbit bootstrap) lies above −0.004.

**Validity.** All conditions held: every orbit was captured, no capturing run broke later, and no record overflowed. The judged set contains 9,161,484 intervals from 390,329 orbits.

**Verdict.** X1 = +0.0138, 95 % interval [+0.0134, +0.0141]. **Does not decline.**

**Wording condition I1, not met.** The preregistration required, for calling X1 a chance of *capture*, that Z_520 runs fail to be captured at a rate below 10⁻³ and that no run outside Z_520 be captured.
- The first part held: 93 of 1,992,498 Z_520 runs were not captured (4.7×10⁻⁵).
- The second failed: 9 runs outside Z_520 were captured, 8 of entrance 10 and 1 of entrance 8. Their first mine was the first cell of the main path (step 23; step 26 for entrance 8), with 8–13 mines in all. Reading the mine took them off the main path, and they reached capture along another legal path from step 23, a fork of the same kind as the detour of Section 3.3 (post hoc, `exit_e5_nzcap`).

As preregistered, we therefore report X1 as the chance of a mine-free extended window per interval, not as the chance of capture. In this sample the two quantities differ by 102 runs (93 + 9), out of about 2×10⁶ runs.

**Reported, not judged.**
- The slope is +0.0138 to +0.0145 for K = 0 to 416, all above zero.
- The indicator that an interval contains at least one target run, regardless of mines, has slope +0.042.
- The share of intervals with a Z_K run is 0.0265 at K = 520 and 0.0269 at K = 0: extending the window removes little.

**Sensitivity (post hoc, not preregistered).** Under the preregistered cut, in 153,065 orbits (39 % of the 390,329 with intervals) the bounding box grew before the capturing run read step 22, so the interval carrying the capture mark was dropped. Including those intervals, the slope at K = 520 is +0.0143 [+0.0139, +0.0146] and the share of intervals 0.042; for K = 0 to 416 the slopes are +0.0143 to +0.0150. Recomputed with the preregistered cut, the values matched the main run in every chunk.

**Reading.** A Z_520 run is almost always captured, so an interval with y_520 = 1 is in practice the last interval of its orbit, and X1 measures a marker of the capture hazard per interval. Over 1,000–6,000 explored cells this chance does not fall with A. Exit failures do rise with A (Section 2), but not enough to break the per-interval lower bound in this range. In this sample and range the gap between this chance and capture is 93 Z_520 runs that were not captured and 9 runs outside Z_520 that were; Section 5.3 shows that the remainder outside the window grows towards the tail.

## 5. The tail of the transient distribution

### 5.1 The longest transient (case study, n = 1)

*[L§Q1–Q5; recorder `dissect.py`. Post-hoc observation of a single orbit; hypothesis-generating only.]*

The longest transient of the census of 11×11 boxes with six black cells has T = 312,897 (rank 1477290965). Because it is the maximum of about 3.8×10⁹ configurations, the fact that attempts kept failing is almost fixed by selection; the information is in *how* they failed.

- **Attempts kept coming.** There were 69 target runs: 66 failed before length 114, 3 reached 114, and 1 of these was captured [L§Q1]. Per 1,000 new cells there were 4.42 target runs, against 2.91 for the blank board and 2.38 for the median-T configuration (rates resting on 4 and 1 target runs), and 2.70–2.98 on the 5×5 sample at A 1,000–6,000. The attempts came, and broke each time.
- **They broke by the known mechanism** [L§Q2, L§Q5]. The failed runs carried a median of 6 mines (range 1–19); no mine-free run failed, and all three mine-free runs reached 114. In all 66 failures the letter read at the first mine differed from the main path. Of the killing cells, 86 % were old debris (read before rel = −60), against 80.4 % for early failures of good entrances on 5×5 [L§Q5, citing the working notes behind P2 §4.7]. The six initial black cells never killed a run (0 / 66).
- **The orbit drifted to worse attempts** [L§Q2]. By the time of step 22, the C share of failed runs fell from 0.85 (0–100k steps) to 0.63 (100k–200k) and 0.40 (after 200k), and the inward share rose from 0.15 to 0.45 in the last period, with the median number of mines rising to 10.
- **Two highways broke at the exit** [L§Q3 supplement]. Two of the three runs that reached 114 were mine-free, in C and outward, and ran as highways for 687 and 167 steps before breaking on old debris first visited 17,240 and 86,448 steps earlier. Per target run this is 2 of 69 (2.9 %) against 0.08 % on the 5×5 population.
- **A quiet stretch.** From step 163,785 to 190,265 (26,480 steps) there was no target run [L§Q2]; in the window 170k–180k the ant gained only 30 new cells while walking widely inside its old debris [L§Q4].

### 5.2 The tail as a population

*[L§E6. Exploratory counts; complete sets of long orbits.]*

To test the case study on populations, we measured every 5×5 configuration with T ≥ 77,000 (6,760 orbits, compared with s5) and every 11×11 six-cell configuration with T ≥ 2¹⁷ (27,938 orbits, compared with k6s). The second set required a rerun of the k = 6 census that writes out the ranks of long orbits; it matched the original census in total count, histogram, maximum (312,897) and its rank (Section 8). Long orbits are selected for not being captured, so we compare only the failed attempts.

| A_birth | Failed runs per 1,000 new cells (long / k6s) | Exit failures among failures | Median mines | C share |
|---|---|---|---|---|
| 0–1,000 | 2.2 / 2.8 | 0.06 % / 0.06 % | 6 / 4 | 0.87 / 0.92 |
| 1,000–2,000 | 2.6 / 3.5 | 0.48 % / 0.30 % | 8 / 5 | 0.76 / 0.84 |
| 2,000–4,000 | 2.9 / 3.6 | 1.01 % / 0.62 % | 8 / 6 | 0.69 / 0.78 |
| 4,000–8,000 | 3.3 / 3.9 | 1.52 % / 1.38 % | 9 / 8 | 0.61 / 0.68 |

The 5×5 comparison has the same shape [L§E6].
- Attempts in the tail carry more mines (a median of 1–3 more) and have a lower C share (5–10 points lower).
- Per new cell there are 10–30 % fewer attempts on 5×5 (the gap shrinks with A) and about 20 % fewer on k = 6.
- The share of exit failures is 1.5–2.1 times that of s5 on 5×5 and 1.0–1.6 times that of k6s on k = 6, but in both it is only about 1 % of all failed attempts. Over all long k = 6 orbits, 38,169 of 853,653 target runs reached 114 and 10,388 failed at the exit (1.2 % per target run).
- The explored area at capture follows the same relation to T as in the typical orbits: 0.97 times the s5 fit (log A = 0.29 + 0.748 log T) and 0.96 times the k6s fit (log A = 0.31 + 0.746 log T). Long orbits spread at the usual speed; they just last longer.

The case study counted per new cell no fewer attempts than its controls [L§Q1]; on populations the tail has 10–30 % fewer [L§E6]. The counts differ in definition (the case study includes the capturing run and compares with single orbits), and we take the population value. Both agree that tail attempts carry more mines and have lower C share.

**What this does not show.** Because long orbits are selected on not being captured, the comparison describes the composition of failed attempts only. We cannot decompose why T is tens of times longer into differences in the success rate per attempt. "The same mechanism" means a similar composition. The bins are coarse and orbit weights are not equalised; the high-A bins of s5 contain only the few orbits not yet captured there.

### 5.3 The remainder outside the window

*[L§E6, post-hoc check.]*

Among Z_520 target runs before capture, the share not captured (including proxy captures that later broke) is below 0.1 % in every bin below 8,000 explored cells: on s5 0 / 163,951, 1 / 27,231, 5 / 7,639 and 0 / 540 for A_birth 0–1,000, 1,000–2,000, 2,000–4,000 and 4,000–8,000; on k6s 0 / 39,677, 0 / 7,884, 1 / 2,109 and 0 / 134. Above 8,000 explored cells there are almost no such runs (s5: 1 of 6). The counts are small but point upwards with A, so independence of A is not established.

In the long orbits the remainder is visible. On k = 6, 1,195 Z_520 runs in 1,159 orbits (4.1 %) were not captured; on 5×5, 125 runs in 124 orbits (1.8 %); on k6s one run in 50,001 orbits. All broke on old debris at length 680–1,300 (median about 800), just beyond the window, which ends at step 634; entrances 1, 5, 11 and 6 dominate. Since these orbits are selected, the percentages are not the population remainder. But about 2–4 % of tail orbits contain an attempt whose window was clear and which broke on debris just outside it.

## 6. Debris colour statistics

*[F3§1, F3§2 exploratory; F3§3 preregistered (`PREREG_color_confirm.md`, commit 4adec08; addendum 1, commit 24b17c1).]*

**Data.** Measurements 1 and 2 use all 200,000 configurations of the exploratory 5×5 sample (seed 11): 582,944 run boards, taken right after a target run reads step 22, and 200,000 boards at capture. Measurement 3 and the closures of F3§2 reuse the records of the first 50,000 configurations (145,199 runs) [P2 §4.7; F3§1]. *Debris* is the set of visited cells outside the initial 5×5 box. Intervals are orbit-bootstrap 95 % intervals (200 replicates). Success is reaching length 114, as in paper2.

### 6.1 Colour is visit parity

On every board, every visited cell and every box cell satisfies colour = initial colour XOR parity of visits, with no violation [F3§1]. The black fraction outside the box therefore equals the fraction of cells visited an odd number of times; this was matched board by board on 582,806 of 582,944 run boards and 199,972 of 200,000 capture boards, the rest being explained by the top bin of the visit histogram. Colour statistics of the debris are visit-parity statistics.

### 6.2 Measurement 1: why roughly half black (exploratory)

The black fraction on run boards is 0.5278 pooled and 0.5484 as a per-board mean. A zero-truncated Poisson distribution with the observed mean number of visits predicts 0.5082; the per-board mean exceeds it by +0.040 (+0.0401 to +0.0404). Capture boards give 0.5297 pooled and a per-board excess of +0.041 over 0.5081 [F3§1].

| Age since first visit (steps) | Share of cells | Black | Mean visits | Zero-truncated Poisson | Difference |
|---|---|---|---|---|---|
| 0–100 | 0.024 | 0.788 | 2.05 | 0.603 | +0.185 |
| 100–300 | 0.049 | 0.621 | 2.86 | 0.543 | +0.078 |
| 300–1,000 | 0.138 | 0.552 | 3.72 | 0.519 | +0.033 |
| 1,000–3,000 | 0.243 | 0.522 | 5.18 | 0.506 | +0.016 |
| 3,000– | 0.545 | 0.504 | 9.27 | 0.500 | +0.004 |

The excess of black sits in young debris and fades with age. In every bin, though, black exceeds the Poisson prediction: revisits tend to stop after an odd number. Post hoc, a higher black fraction goes with more success (+1.83 per unit fraction, +1.77 adjusted for log A; one within-entrance standard deviation, 0.014, corresponds to about +0.025 in success), but whether it absorbs the decline of success with log A depends on the setting, and the sign reverses among C runs [F3§1].

### 6.3 Measurement 2: board-wide correlations are small (exploratory)

Pooled over the run boards, colour correlations between debris cells, after removing the black fraction of each age bin, are small at every displacement (|r| ≤ 0.05) [F3§1]; capture boards show the same pattern (Fig. 3a). The largest is between adjacent cells written in the same pass (last visits at most 200 steps apart): +0.047 at (1,0) and +0.046 at (0,1). The original expectation of a same-pass correlation along the diagonal was not met: at (2,2) the same-pass correlation is −0.021 and the different-pass one +0.015.

Restricted to the cells a run will read, the picture changes (post hoc, point estimates). For pairs at lag 1 on the main path, which are board neighbours, with both cells visited, the colour φ is +0.130 for the same pass and −0.009 for different passes (Fig. 3b), about three times the board-wide value [F3§1]. The mine correlation at lag 1 (+0.33) is still much larger: most of it is carried by whether cells were visited at all, not by their colours.

### 6.4 Measurement 3 and closures on the path (exploratory)

The closure ratio is the observed probability of a mine-free run divided by its prediction [P2 §4.7]. Position-wise marginals give 5.78 (5.63–5.95). A first-order Markov chain along the order of the main path gives 2.59 (2.55–2.63), with entrance-wise values from 1.31 to 3,549 [F3§1]. Pairs far apart in step number but close on the board, where the path folds, carry strong correlations, so a chain in path order is not enough.

Choosing pairs by board distance instead [F3§2B]:

| Closure (given each run's pattern of visited and unvisited cells) | Ratio | 95 % interval | Range over entrances |
|---|---|---|---|
| Position and visited/age (M1, paper2) | 2.25 | 2.22–2.27 | 0.78–49 |
| Independent given visited pattern (V0) | 2.92 | 2.87–2.95 | 0.81–39 |
| Tree on one board neighbour (T1) | 1.37 | 1.36–1.38 | 0.47–6.1 |
| T1 split by same pass (TP1) | 1.31 | 1.31–1.32 | 0.42–5.1 |

Each outside read is conditioned on one parent: the nearest earlier outside read on the path within board distance 1, most recent on ties. The designed pair-product closures diverged because triangles of mutually adjacent cells counted the same correlation several times; the tree form was added after seeing that, and was tested by split-half estimation (T1 1.36 and 1.37, TP1 1.31 and 1.32) [F3§2B]. The colour of one board neighbour takes the ratio from 2.92 to 1.37; distinguishing the same pass takes it to 1.31.

### 6.5 What carries the link to success (exploratory)

We split the board black fraction f into a composition term f_comp, fixed by the age composition of the debris, and an excess term f_exc = f − f_comp, the excess of black within age bins [F3§2A]. Within entrances the standard deviations are 0.0142 (f), 0.0044 (f_comp) and 0.0143 (f_exc). The correlation with log A is −0.75 for f_comp and +0.004 for f_exc. Regressing success on both, f_exc keeps a coefficient of +0.019 to +0.027 per standard deviation in every setting, while f_comp falls to +0.001 among C runs and turns negative (−0.015) once local density is included. The link between black fraction and success is carried by the excess within age bins, which does not drift with A. It is therefore not a carrier of the drift of success with A that paper2 measured; it carries part of the variation of success that does not depend on A.

### 6.6 Confirmation on a new sample (preregistered)

*[F3§3.]*

We preregistered the two positive findings of F3§1–§2: H1, the same-pass correlation of board-adjacent pairs on the path, and H2, the tree closure TP1. The sample is 200,000 5×5 configurations drawn with seed 20261240, excluding all families of earlier samples, including the exploratory one (4,215,923 candidates; 15,712,859 families excluded) [F3§3].

**A first run was invalid.** Two orbits hit the recorder's cap of 40 runs, which violated the validity condition. As the rules required, no verdict was issued. An addendum, committed before the second run, raised only the cap to 80, and the same sample was measured again. Runs of orbits that had not hit the cap matched exactly; the two capped orbits had 44 and 46 runs, of which the first 40 matched.

**Validity of the second run.** No orbit reached the cap of 80 (at most 46 runs per orbit); P(success | no mine) = 1.0 and P(success | mine) = 0.00002; no inconsistency in position reconstruction. The analysis covers 581,351 target runs (14,852 whose letter at step 22 left the main path were excluded) in 198,549 families.

**Verdicts** (family bootstrap, 200 replicates).

| Quantity | Confirmation | Exploratory | Rule | Verdict |
|---|---|---|---|---|
| φ_same (same pass, lag 1, both visited) | +0.128 (+0.125 to +0.132) | +0.130 | lower end > 0.05 | |
| φ_diff (different passes) | −0.015 (−0.020 to −0.010) | −0.009 | | |
| Δφ = φ_same − φ_diff | +0.143 (+0.137 to +0.151) | +0.138 | lower end > 0.05 | **H1 supported** |
| TP1 | 1.318 (1.315 to 1.322) | 1.315 | upper end < 2.0 | **H2 supported** |
| T1 (secondary) | 1.370 (1.366 to 1.374) | 1.368 | upper end < 2.0 | supported |

**Reported, not judged.** The order of closures is TP1 1.32 < T1 1.37 < Markov in path order 2.57 < V0 2.90 < position marginals 5.71 (5.61–5.79), as expected. Split-half estimates are 1.317 and 1.320 for TP1, 1.367 and 1.372 for T1. Entrance by entrance, TP1 is 0.41 (0.39–0.43) for entrance 9, where one cell decides the run, and 5.25, 5.08 and 4.38 for entrances 2, 3 and 13, as expected; the others lie between 1.07 and 2.44. The invalid first run gave nearly the same values (φ_same +0.128, TP1 1.318).

![**Fig. 3.** Colour correlations of the debris on the 5×5 sample. (a) Residual correlation of all pairs of visited cells at board offset Δ, split by whether the two cells were last written in the same pass, on run boards (filled) and capture boards (open), with 95 % intervals (mostly smaller than the markers); exploratory (F3§1). (b) φ of board-adjacent cells at lag 1 on the main path, same pass and different passes: exploratory sample (open diamonds) and the preregistered confirmation on a new sample (filled, 95 % interval). The two panels share the vertical scale. Sources: `p3_color_m2_analysis.log`, `p3_checks.log`, `p3cc80_results.json`.](figures/fig3_colour.pdf)

**Limits.** The measurement is observational. The closure tables are estimated on the judged sample itself. H2 holds given each run's pattern of visited and unvisited cells, which is supplied from outside; the statistics of that pattern are not closed. The sample is 5×5 boxes, and we did not test by ranges of A.

## 7. Synthesis

**The same conclusion from two sides.** On the exit side, breaks by the ant's own debris sit in a layer a few cells around the birthplace (Section 3.1) and are almost all written as mines on the extended path at step 22 (Section 3.2). On the colour side, board-wide correlations are small (Section 6.3), while board-adjacent cells on the path keep a same-pass correlation that was confirmed on a new sample (Section 6.6), and the closure of the mine-free probability improves in two steps. Position-wise marginals miss by a factor 5.7. Supplying each run's pattern of visited and unvisited cells brings this to 2.9 (V0), and conditioning each cell on the colour of one board neighbour brings it to 1.32 (TP1). Choosing the pairs in path order instead gives 2.57. In both, what decides capture is a quantity relative to the highway's path.

**An exception.** The excess of black within age bins (Section 6.5) is a single-point, board-wide statistic, yet it goes with success independently of A (exploratory). Path-relative quantities are therefore not shown to exhaust what matters.

**What a debris state H_t must contain.** We do not claim to have found H_t. The results revise its specification.
1. *Geometry before colour.* The pattern of visited and unvisited cells on the path comes first: most of the mine correlation is a correlation of visitedness (Section 6.3). This pattern was supplied from outside in all our closures and is not yet closed as a statistic.
2. *Colours of board-adjacent pairs,* separated by whether they were written in the same pass (Section 6.6).
3. *A path-relative definition,* with a window that extends beyond step 114; K = 520 predicted 98–99 % of exit failures by old debris on s5 and k6s, but the minimal window has not been determined (Sections 3.2, 4).

Mechanisms specific to an entrance and to a few cells stay outside any statistical closure: entrance 9, decided by one cell; entrance 4 at step 77; and entrances 2, 3 and 13, where the closure is off by a factor 4–5 for reasons not yet identified.

**Open problems.**
- *The remainder outside the window.* Mine-free extended windows almost always lead to capture, but the remainder points upwards with A, and in the tail it reaches a few percent of orbits (Section 5.3). Whether it stays small and independent of A is not established.
- *A lower bound ε on the per-interval chance.* Section 4 shows no decline over 1,000–6,000 explored cells; a positive lower bound beyond that range is not shown, and our range cannot separate a slow decline from a floor.
- *Arrival.* That attempts keep arriving at a rate bounded below remains unproved. This is the open core left by paper2. We treat the arrival side in a separate paper.
- *The statistics of the visited pattern itself* (item 1 above), and the share of unvisited white ground at entrance 4's step 77 as A grows.

## 8. Methods and data availability

**Preregistrations.**
- E5, the per-interval chance under the extended window: `PREREG_exit.md`, commit 33160ec, committed with its code before the judged run.
- Colour confirmation: `PREREG_color_confirm.md`, commit 4adec08; addendum 1 (recorder cap 40 → 80), commit 24b17c1, committed before the second run.

**Code checks.**
- The exit recorder reproduced earlier records of paper2 on overlapping samples and the census T on all orbits of s5 and k6s [L§E1; `PREREG_exit.md`].
- Interrupt-and-resume tests matched uninterrupted runs for the E5 recorder [`PREREG_exit.md`] and for the colour recorders [F3§1, F3§3].
- *Census rerun.* To collect the long k = 6 orbits we reran the k = 6 census writing out ranks with T ≥ 2¹⁷ (5.8 hours, with an interrupt-and-resume test). It matched the original census exactly in total, histogram, maximum 312,897 and its rank. The set contains 27,938 orbits (27 of them at T ≥ 2¹⁸), and nine orbits recomputed on the CPU, the longest included, matched in T [L§E6].

**Code and data.** Recorders and analyses: `exit_rec.py`, `exit_run.py`, `exit_analysis.py`, `exit_e5.py`, `exit_e5_sens.py`, `exit_e5_nzcap.py`, `exit_e4.py`, `exit_e4_trace.py`, `exit_e4_d4.py`, `exit_e6.py`, `exit_e6_extra.py`, `census_long.py`, `explore_break.py`, `explore_break_survival.py`, `dissect.py`, `dissect_analysis.py`, `p3_color_rec.py`, `p3_color_m1.py`, `p3_color_m2.py`, `p3_checks.py`, `p3_closure2.py`, `p3_blackdecomp.py`, `p3_closure3.py`, `p3_cc.py`, `p3_cc80.py`, `p3_rec80.py`; figures: `figures.py`. Seeds: 4242 (sparse boxes), 20261212 (E5), 11 (exploratory colour sample), 20261240 (colour confirmation). Code: https://github.com/To-marigi/langtons-ant-highway, folder `paper3/`. Preregistrations, working notes, result files and `numbers_to_sources.md`: supplementary material of this record. Raw per-run records are not included; they are regenerated by the recorders above.

## References

- C. G. Langton, Studying artificial life with cellular automata, *Physica D* 22(1–3) (1986) 120–149, doi:10.1016/0167-2789(86)90237-X.
- K. Osaki (2026a), Langton's ant: exhaustive census to six black cells, periodic-highway exclusion to period 52, and independent verification of recent finite computations, v1.0.0, doi:10.5281/zenodo.25009120.
- K. Osaki (2026b), Transients of Langton's ant as renewal of chaotic exploration, v1.0.0, preprint, doi:10.5281/zenodo.25093213.
