# Gaps before the highway: a bound for one black cell and the limits of episode-based targets in Langton's ant

*Kenichi Osaki (ORCID 0009-0003-9256-7089)*

*Version 1.0.0, 2026-12-14.*

*Sources. Bracketed keys such as [B1], [F1] or [R5'] name the working notes and result reports in the supplementary material; Appendix B lists them, and most are in Japanese. Every claim carries one grade: **[proved]**, **[reduction]** (an implication between statements, proved), **[open target]**, or **[measured]**. Code and preregistrations are listed in Appendix A.*

## Abstract

Before Langton's ant is captured by its highway, its orbit is a sequence of *arrivals*, legal runs reaching length 22, separated by *gaps*. We count a gap by the cells first visited while the current run is shorter than 22. We study the statement **T2**: there is a function F such that every gap of every finite configuration with B initial black cells has at most F(B) new cells. T2 would settle the arrival side of the highway question: by unboundedness, an orbit that obeys it is either captured or has infinitely many arrivals.

What we prove:
- **One black cell.** For B = 1 every gap has at most 159 new cells, and 159 is attained. Capture for one black was first proved by Ke; the gap bound is new.
- **Linear bounds need c ≥ 10.** No bound of the form N₀ + c·K holds with c < 10, where K is the number of initial blacks read. A bound per fragment between black reads does not exist at all. The witnesses are explicit infinite families: a line, a line under the ant, and a dashed line.
- **Lower bounds on F.** F\* is non-decreasing, and F\*(B) ≥ max(159, 10B + 13).
- **A chain of reductions.** A highway persistence lemma holds for every B. It cuts every orbit into *episodes* and reduces T2 to bounds on single episodes.

Episode bounds are not the right target. In a three-black family of imfinn, one episode grows without bound in its number of illegal windows and in its spread, assuming imfinn's theorem. So the strongest of our sufficient conditions, *Target X* (a bound on the spread of an episode), fails for B = 3, and so does the bound on illegal windows per episode. In the same family the largest gap stayed at 67 in every case we measured (j ≤ 48).

What we measured:
- stress tests with B fixed and the spacing, the distance or the ant's own highway growing;
- a preregistered search for growing episodes, in which no tested family grew (the growing family above lies outside it);
- the full 5 × 5 box, whose largest gap is 272.

None of these is evidence for T2.

Open: T2 for B ≥ 2, and which quantity, finer than an episode, governs the gaps.

## 1. Introduction

Langton's ant [L] moves on the square grid. On a white cell it turns right, on a black cell it turns left; it then flips the colour of the cell and steps forward. From the all-white plane it wanders for about 10⁴ steps and then builds the *highway*, a period-104 motion that drifts diagonally by two cells per period. The *highway conjecture* says that this happens from every finite initial colouring. It is open. It is known for one initial black cell (Ke [Ke1]) and for at most two (imfinn [Im2]), for several infinite families ([Ks] and the works it cites), and for every colouring with at most six blacks in an 11 × 11 box with the ant at its centre [N1].

Our earlier papers measured what happens before capture. Paper 2 [P2] found that capture is rate-limited by how often the chaotic phase produces long legal runs. Paper 3 [P3] separated reaching the highway (a legal run of length 114) from *capture*, and left open why attempts keep arriving. This paper takes up that arrival side and asks for a quantitative form of it that a proof could aim at.

**The statement.** Let a *gap* be the stretch of an orbit between two arrivals, counted by its *new cells*: the cells visited for the first time while the current run is shorter than 22 (Section 2).

> **T2** [open target]. There is a function F such that, for every finite initial configuration with B black cells, every gap has at most F(B) new cells.

**Why T2 is enough for arrivals.** Suppose an orbit is never captured and receives no arrival after some time. The orbit is unbounded (Bunimovich–Troubetzkoy [BT]; see Gajardo–Lutfalla–Rao [GLR] §2), so it visits infinitely many distinct cells. Every run of a non-captured orbit is finite, so after the last arrival no run reaches 22. Every later first visit is therefore counted in the last gap, which then has infinitely many new cells. This contradicts T2 for that configuration. The argument uses only that the gaps of one fixed configuration are bounded. T2 states this bound in a quantitative form, as a function of B alone, and that is the form a proof can aim at.

T2 does not include capture. With unboundedness, T2 for one configuration says this: either the orbit is captured, or it has infinitely many arrivals; in both cases every gap has at most F(B) new cells. The one-black theorem below proves capture as well. That comes from its method (an escape certificate), not from what T2 requires.

T2 is false only if there is a family with **B fixed** whose gaps grow without bound. A family whose gaps grow with B, at any rate, only raises the lower bound on F.

**From a linear bound to T2.** Our first target was linear: gap ≤ N₀ + c·K, with K the number of initial blacks read so far (T1). Section 4 shows why we left it. Explicit infinite families force c ≥ 10, and a bound per fragment between black reads does not exist at all. T1 stays a conjecture with c ≥ 10 proved; its ceiling is open. T2 asks only for some function of B.

**Results.**
- [proved] Theorems 4.1–4.3: the fragment bound fails, and T1 needs c ≥ 5 and then c ≥ 10 (Section 4).
- [proved] F\* is non-decreasing, and F\*(B) ≥ max(159, 10B + 13) (Section 5).
- [proved; witnesses found by measurement] F\*(B) ≥ 168 for B ≥ 3 and F\*(B) ≥ 272 for B ≥ 9.
- [proved] Theorem 6.1: for one black cell, every gap has at most 159 new cells, attained at q = (−4, −8) (Section 6).
- [proved] Lemma 7.1, highway persistence, for every B. [reduction] T2 follows from a bound on the illegal windows, the new cells or the spread of single episodes (Section 7).
- [reduction, assuming imfinn's theorem] For B = 3 the bounds on the spread and on the illegal windows of an episode fail (Section 8). [measured] For j ≤ 48 the new cells of an episode grow too, and the gaps of the family stay at 67.
- [open target] T2 for B ≥ 2. Which quantity governs the gaps (Section 9).

**Organisation.** Section 2 fixes the conventions. Section 3 places the work among the recent proofs. Section 4 proves Theorems 4.1–4.3. Section 5 gives stress tests and lower bounds on F. Section 6 proves the one-black theorem. Section 7 introduces episodes and the reductions. Section 8 shows that episode bounds fail for B = 3. Section 9 lists what remains open and what is not claimed.

## 2. Setting

**Rule and coordinates.**
- The ant starts at the origin facing north.
- At each step t = 0, 1, 2, … it reads the colour of its cell, turns (right on white, left on black), flips the cell and moves one cell forward.
- We write cells as (x, y) with x increasing to the east and **y increasing to the south**, so north is (0, −1). The family of imfinn in Section 8 is the one exception; there we use imfinn's coordinates (north positive), as stated there.
- An initial configuration is a finite set of black cells; B is its size. The plane is otherwise white.

**Windows and runs** (as in [P2] §4.3).
- The *window* at step t ≥ 9 is the sequence of the ten reads at steps t − 9, …, t.
- A window is *legal* if it occurs in the turn word of the standard highway. The legal windows form the set ℒ₁₀ of Ke [Ke2], which has 84 members.
- V is the number of illegal windows of an orbit (or of a part of it).
- lastv is the step of the latest illegal window, with lastv = 8 at the start. The *run* at a legal window is t − lastv.
- An *arrival* is a step at which the run reaches 22. The threshold 22 is the step at which, in [P2] §4.7, the fate of a run with a good entrance is fixed. It is lower than the length 114 used in [P3].
- *Capture* means that from some step on the run never ends.

**Gaps.**
- A *new cell* is a cell visited for the first time in the orbit. A gap counts the new cells visited while the run is below 22.
- The stretch from step 0 to the first arrival counts as a gap. A gap that never ends counts too: at every step, the number of new cells counted so far is bounded.
- K is the number of initial blacks read so far. k is the number read for the first time inside a given gap.

**Grades.**
- **[proved]**: a proof is given or cited from our notes. Several proofs include a finite check by computer, and we say so.
- **[reduction]**: a proved implication between statements, neither of which is claimed.
- **[open target]**: a statement we aim at and do not claim.
- **[measured]**: a computation on finitely many orbits. It is never used as evidence for T2.

**Confirmed capture in the measurements** [R5']. The stress tests run each orbit on a 4,096 × 4,096 board until the board edge (1,848 cells from the origin) or 4 × 10⁷ steps. An orbit counts as *captured (confirmed)* at the edge if three things hold:
- (a) the run is at least 2,000;
- (b) the displacement over the last 104 steps is (±2, ±2) = 2s;
- (c) every initial black not yet read lies in {q : s·(q − p) ≤ −64}, behind the ant's position p.

The one-black theorem does not use this rule. It uses an escape certificate (Section 6).

## 3. Related work

Except [BT] and [GLR], the works in this section are preprints or repositories and are unrefereed. We have not audited any of the Lean developments.

- **Ke, one black cell** [Ke1]. Every one-black configuration, at any position and heading, reaches the period-104 highway. The proof is in Lean 4, with three finite reports evaluated by `native_decide`. The first version on Zenodo is dated 2026-08-24; we cite version 0.2.2 (2026-10-31). Section 6 proves capture again by an independent method and adds the exact gap bound.
- **Ke, factors and defects** [Ke2]. Ke introduces the set ℒ₁₀ and the rigidity of streams whose windows are all legal.
- **Ke, memory and remote feedback** [Ke3]. The family X_n used in Section 5, with 532 illegal windows for every n (§9.4).
- **imfinn** [Im2, Im104, Im3]. Three results, each with its date and the trust it rests on:
  - *Two black cells* [Im2], first published 2026-10-05. Every start with at most two black cells, anywhere and at any heading, eventually repeats every 104 steps with diagonal drift. The identification with the standard highway was added on 2026-12-03. The finite parts use native computation in Lean. So capture is known for B = 2; a uniform gap bound F(2) is not part of that statement.
  - *Least translating period 104* [Im104], 2026-11-29. Every finite seed that eventually translates has period at least 104. The check uses only Lean's kernel and the three standard axioms. This paper does not use a period bound.
  - *A long detour from three black cells* [Im3], 2026-12-09. This is the family of Section 8. Its finite parts use native computation.
- **Kersh** [Ks]. Capture for solid bars up to four cells thick with the ant on the bar, by a periodic crawl and a certificate. The method is close to the translation lemma of Section 4. The line of Theorem 4.2 has the ant on the bar, so its capture may fall within Kersh's range. What Theorem 4.2 adds is the gap count. Kersh does not treat an ant that starts outside the pattern (Theorems 4.1 and 4.3).
- **Jillhewar** [J]. A criterion for periodic highways from finite support, and exclusion of short periods.
- **Gajardo, Lutfalla and Rao** [GLR], **Bunimovich and Troubetzkoy** [BT]. Unboundedness of every orbit from a finite configuration, used in Section 1.
- **Our earlier work.** The census of [N1]; the measurements of [P2] and [P3]. The paper on capture theorems for infinite families of lines and dashed lines is separate and is not used here.

**Correction to [N1].** Section 2.2 of [N1] says that its contribution is k = 2 to 6, which Ke's one-black proof does not address. That sentence overlooked imfinn's two-black theorem [Im2]. [Im2] was first published on 2026-10-05, before [N1] (2026-12-09), and covers every start with at most two black cells, at any position and heading. The k = 2 row of [N1] covers the ant at the centre of the 11 × 11 box facing north. Like the k = 1 row, it is therefore an independent, certificate-based check of a finite subcase of a known result, not a new theorem. The new theorems of [N1] are the rows k = 3 to 6. The same oversight affects the exclusion of periods ≤ 52 in [N1] (its C2). imfinn's theorem that the least translating period is 104 [Im104] was published on 2026-11-29, before [N1], and it implies C2. [N1] states C2 conditionally on [J, Theorem 3.1], without citing [Im104]. The computation behind C2 is an independent check and is unchanged. The counts and certificates of [N1] are unchanged.

## 4. Linear bounds need c ≥ 10: Theorems 4.1–4.3

This section proves three theorems about explicit infinite families. Each gives a gap that grows linearly in the length of the family. Together they show that no bound "gap ≤ N₀ + c·K" holds with c < 10, and that a bound on the fragments between black reads does not exist. The proofs share two lemmas and a finite check at a base case. Full details are in [F1].

### 4.1 Two lemmas

The *state* at step t consists of:
- the board colours;
- the set of visited cells;
- the set of initial blacks not yet read;
- the ant's position and heading;
- the current window;
- the run, with all values ≥ 22 identified.

The *state of a cell* is its colour, whether it has been visited, and whether it is an unread initial black. Whether a step adds a new cell, and whether it reads an initial black, depends only on the state of the cell read and on the run.

> **Translation lemma** [proved]. Let a < b = a + P. Let p be the ant's displacement over [a, b), R the set of cells visited in [a, b), and Φ = (R + p) ∖ R. Assume:
> 1. for every z ∈ R, the state of z + p at time b equals the state of z at time a;
> 2. for every f ∈ Φ and every i ≥ 1, f + i·p ∉ R; and for j = 1, …, J, the state of f + j·p at time a equals the state of f at time a;
> 3. the heading, the window and the run at time b equal those at time a.
>
> Then for n = 0, 1, …, J, the orbit on [a + nP, a + (n+1)P) is the orbit on [a, b) translated by n·p. The reads, the new-cell tests, the initial-black tests and the arrivals all agree.

*Proof sketch.* Induction on n. Let H_n say: for every z ∈ R + n·p, the state of z + p at a + (n+1)P equals the state of z at a + nP.
- From H_{n−1} (or assumption 1 when n = 0) and assumption 3, period n reads the same colours as period 0. The ant reads one cell per step, so this follows by induction on the step.
- For H_{n+1}, take y = r + (n+1)p with r ∈ R. If r + p ∈ R, the final value of y + p is the translate of the change of r + (n+1)p in period n. If f = r + p ∈ Φ, the cells f + (n+1)p and f + (n+2)p are written in no earlier period, by assumption 2. Both still hold their state at time a, and these states are equal by assumption 2.
- Illegal windows recur at the same place in every period, so the run agrees at period boundaries. ∎

> **Insertion lemma** [proved]. Cut the plane below row Y and insert two rows: σf(x, y) = f(x, y) for y ≤ Y and f(x, y − 2) for y > Y, applied to every component of a cell's state. Let E be a configuration and E′ = σ(E). Suppose the orbit of E satisfies three conditions:
> - (a) it enters a band Bd of rows around Y only during periodic stages of the translation lemma;
> - (b) at the start of each such stage the state on Bd is periodic under Δ = (0, 2);
> - (c) assumptions 1 and 3 of the translation lemma hold for one period inside Bd.
>
> Then the orbit of E′ is the orbit of E with one more period inserted in each stage. Corresponding states are related by σ.

*Proof sketch.*
- Outside the band the ant reads one cell at a time. Cells at or above Y are unchanged by σ, and cells below are shifted by Δ, so the reads agree.
- Inside a stage the band is Δ-periodic, and σ only lengthens it by two rows. So the translation lemma applies with one more period (J increases by 1).
- The band of E′ is σ of the band of E, which is again Δ-periodic. So (a)–(c) hold for E′ and the induction continues. ∎

### 4.2 The three theorems

Each theorem is proved by induction on m with the insertion lemma, from a base case m₀ = 40 checked by computer. Smaller m are checked directly. The finite checks are listed in Appendix A.

> **Theorem 4.1 (no fragment bound)** [proved, with a finite check]. Let C_m be the vertical line of blacks (2, y), y = −1, …, m − 2. For every even m ≥ 14, the orbit of C_m has a gap with **k = 0** and exactly **4m + 6** new cells.

- *Corollary.* A gap with k = 0 is itself a single fragment between black reads, and its length is unbounded. So a bound on fragments, and the original form "gap ≤ N₀ + c·k" with k counted inside the gap, are both false.
- *Mechanism.* The ant first reads all m blacks while descending the line. It then climbs slowly back along the strip of debris it wrote, stepping on 6 new cells every two rows. The run never reaches 22 on the way. The long gap is paid for by blacks read *before* it, which suggests counting K, all blacks read so far.
- *Proof outline.*
  - Six periodic stages follow a prefix of 135 steps that is the same for all m: D1 (P = 4, +Δ), U1 (4, −Δ), D2 (4, +Δ), U2 (20, −Δ), D3 (4, +Δ) and U3 (4, −Δ).
  - The turns between stages take 3, 395, 13, 145 and 3 steps, independent of m. Each stage gains one period when m grows by 2.
  - The gap starts inside U2 and ends at an arrival inside the last turn. Both lie outside the band.
  - An inserted period adds 6 + 2 + 0 = 8 new cells, no arrival and no black read, so gap(m + 2) = gap(m) + 8. At m₀ = 40 the gap is 166 = 4·40 + 6.
  - Even m from 14 to 38 were computed directly.
- *Scope.* Odd m appear to follow 3m − 10 from m = 17; this is not proved.

> **Theorem 4.2 (c ≥ 5)** [proved, with a finite check]. Let C′_m be the vertical line (0, y), y = −1, …, m − 2, so the ant starts on the line. For every even m ≥ 6, the orbit of C′_m has a gap that starts at t = 76 and has exactly **5m + 3** new cells. All m blacks are read before it ends (K = m), and k = m − 4.

- *Corollary.* "Gap ≤ N₀ + c·K" needs c ≥ 5, since gap − c·K = (5 − c)m + 3.
- *Proof outline.*
  - Three stages follow a prefix of 83 steps: D1 (P = 4, +Δ), U1 (4, −Δ) and D2 (20, +Δ).
  - One inserted period of each stage adds 4 + 0 + 6 = 10 new cells and 2 + 0 + 0 = 2 black reads.
  - At m₀ = 40 the gap is 203 = 5·40 + 3, with k = 36 and K = 40.
  - Even m from 6 to 38 were computed directly. Odd m are not treated; at m = 65 and 67 this gap did not occur.

> **Theorem 4.3 (c ≥ 10)** [proved, with a finite check]. Let D_m be the vertical dashed line (−1, 2 + 2i), i = 0, …, m − 1. For every m ≥ 1, the first gap of D_m (from t = 0 to the first arrival) has exactly **10m + 13** new cells, and k = K = m.

- *Corollary.* "Gap ≤ N₀ + c·K" needs c ≥ 10.
- *Mechanism.* Right after the start the ant enters a stage of period 24 that moves two rows down per period. Each period eats one black of the dashed line and steps on 10 new cells. The run reaches only 19, so there is no arrival while the dashed line lasts.
- *Proof outline.*
  - A prefix shorter than 25 steps is followed by one stage D (P = 24, +Δ) with m − 2 periods.
  - Inserting two rows adds one black and one period, so gap(m + 1) = gap(m) + 10. At m₀ = 40 the gap is 413 = 10·40 + 13.
  - m from 1 to 39 were computed directly.

**What remains of T1** [measured]. The largest slope seen in the preregistered family search [T1c5] was 12. It came from horizontal dashed lines, with a k = 0 gap, and is not proved. T1 is therefore a conjecture with c ≥ 10 proved and its ceiling open. We do not use it below.

*Limits.* The translation and insertion lemmas are proved on paper; they are not formalised. The finite checks are post hoc, not preregistered. They are checks inside a proof, not statistical judgements.

## 5. Stress tests with B fixed, and lower bounds on F

[measured] The following are stress tests, not evidence for T2: a heavy tail could hide beyond any range we can reach. They record which resources did **not** turn into gaps.

- **Diameter** [R5']. Three families with B fixed and the spacing W growing: Ke's family X_n (71 even n from 20 to 160), highway collisions (HW, 2,250 orbits) and scattered blacks (SC, 700 orbits). All 3,021 orbits ended in confirmed capture. Gaps did not grow with W. For X_n, every n gives V = 532, the last illegal window exactly 782 steps after e (Ke's count), and the same gaps (maximum 25, total 380). The lifetime of Ke's family grows with n, but its gaps do not.
- **The ant's own highway** [R6]. One to three blacks were placed in a 12 × 12 window j periods ahead on the highway: all 497,784 configurations at j = 64 and j = 128. The largest gap after the collision was the same at both j: 100, 149 and 168 for b = 1, 2, 3. The distance the ant travels back after the collision grows with j, but the return is a new highway built beside the old band. That is a legal motion and produces no gap.
[measured] A separate record, not a family with B fixed: all 2²⁵ colourings of the 5 × 5 box (Q0) were run to the board edge [RR]. All 33,554,432 orbits ended in confirmed capture. The largest gap was 272, reached by configuration 25,694,668, which has B = 9 blacks, all of them read (K = 9).

**Lower bounds on F.** Let F\*(B) be the supremum of the gaps over all configurations with B blacks. The smallest F that T2 allows is F\*.
- [proved] *F\* is non-decreasing.* Suppose a configuration with B blacks has a gap of at least g new cells by step t. Add one black cell farther than t from the origin. The orbit up to step t is unchanged, so the new configuration, with B + 1 blacks, also has a gap of at least g.
- [proved] F\*(B) ≥ 10B + 13 for every B ≥ 1. For the vertical dashed line D_m (m blacks), the first gap is exactly 10m + 13 (Theorem 4.3).
- [proved] F\*(1) = 159 (Theorem 6.1 below). Hence F\*(B) ≥ 159 for every B ≥ 1.
- [proved; witnesses found by measurement] F\*(B) ≥ 168 for B ≥ 3 [R6, b = 3], and F\*(B) ≥ 272 for B ≥ 9 (the Q0 maximum above).
- With these, F\*(B) ≥ max(159, 10B + 13) for B ≥ 1, raised to 168 for B ≥ 3 and to 272 for B ≥ 9. For B = 2, the largest gap after a collision in the R6 window was 149, below the 159 that monotonicity already gives.

## 6. One black cell: F(1) = 159

> **Theorem 6.1** [proved; B1]. Let the initial configuration have exactly one black cell, anywhere in the plane. Then the orbit is captured: from some step on, the run never ends. Every gap has at most 159 new cells, and 159 is attained at q = (−4, −8). Hence F\*(1) = 159.

Capture for a single black cell was first proved by Ke, by a Lean formalisation [Ke1]. What is new here is the quantitative bound: the largest gap is exactly 159, attained at q = (−4, −8). The proof below is independent of Ke's.

**Outline of the proof.** The full proof is in [B1]. The finite verification was preregistered (`PREREG_T2B1.md`). The proof notes were checked line by line on 2026-12-13; the record is [B1] §10.

*Escape certificate (Lemma E).* Let step t be phase-matched to the highway word. Suppose no black cell of the forward band B(t), the union of the highway footprint translated forward by every whole number of periods, went unvisited during the last 116 steps. Then the ant follows the highway forever, and no new gap opens after t. The constant 116 is the longest revisit interval M₀ of the pure highway. The code checks the condition only at period heads, and every run stops at the first success.

*Three cases for the position q of the black cell.* The blank orbit, with no black at all, passes the certificate at step 10,136.
- **P1.** The ant never reads q. Then the orbit is the blank orbit, and its largest gap is 61.
- **P2.** The ant first reads q before T₀ = 23,352. There are 4,209 such cells. Each orbit was run until it passed the certificate. All 4,209 passed, and the largest gap among them is 159.
- **P3.** The ant first reads q at or after T₀. Then q = h + j·v, where v = (−2, 2) is the highway's drift per period, h is one of the 22 cells the blank orbit first visits in [T₀, T₀ + 104), and j ≥ 0.

*Reduction of P3 to 22 base orbits (Lemmas P and T).* Write a(c) = −x + y for the coordinate along the drift. On cells with a(c) ≥ a* = 22, the blank orbit is exactly periodic: visits, colours and final colours repeat under c ↦ c + v with a time shift of 104. The proof derives this from the certificate of the blank orbit; it is not only observed. This gives the form q = h + j·v of P3, with τ(h + j·v) = τ(h) + 104j. Lemma T (locality) says that two orbits whose states agree on every cell they will read keep corresponding. Their visit times then differ by a fixed shift, and so do their runs, gaps and V.
- *21 of the 22 cells* (Proposition F). Let X be the orbit with its black at h. Every cell X reads from τ(h) to its certificate has a ≥ a*, and so does its certificate band. Before τ, every orbit in P3 equals the blank orbit. From τ(h) + 104j to its certificate, the orbit with its black at h + j·v is X translated by j·v. It has the same gaps, and its certificate holds too.
- *The 22nd cell h2* (Lemma C, Proposition R). After the event at the far end, X returns towards the origin on a reverse highway (drift −v). There it deviates on the origin's debris, and it leaves on a highway orthogonal to v. For the black at h2 + j·v, the far end is translated by j·v, and the return leg is longer by j periods each way. The proof shows that the extended return stays phase-matched: case by case on the coordinate a of each read, using the persistence lemma below and a coverage check. It then shows that the ant reaches the origin side in the same state as X on the half-plane {a < 473}, with a time shift of 208j and no translation. From there the two orbits coincide up to the certificate.

So the finite computation is needed only for the 22 base orbits (j = 0). The largest gap in P3 is 100.

*Computational dependencies.* The finite facts are listed one by one in [B1 §8]: the blank orbit's periodicity, a* and m(T₀), the per-h constants, and the 4,232 certificates. Afterwards, every orbit was run on to the board edge with 0 deviations, and j ∈ {3, 50, 800} was compared step by step (66/66 match).

The method does not extend to general B. It enumerates the cells first read before T₀ and uses the fact that a single black has only one way to meet the highway. With two or more blacks, the ant meets the second black after it has already altered the board around the first, and these combinations are not finitely many in any obvious way.

## 7. Highway persistence and episodes

The pieces of the B = 1 proof that do hold for every B are these [IS].

Let w be the period-104 turn word of the highway, and M₀ = 116. Step t is *phase-matched* with phase φ if the turns of steps t − 116, …, t − 1 equal w[φ − 116 .. φ − 1] (indices modulo 104).

> **Lemma 7.1 (highway persistence)** [proved, with a finite check]. Suppose step t is phase-matched with phase φ. Then the turn at step t differs from w[φ] if and only if the cell read at step t is black and was not visited in steps t − 116, …, t − 1.

The proof is a short argument plus a finite check of the pure highway: period 104, M₀ = 116, no transient reads, fresh cells white, the colour rule inside the window, and the 84 windows of w equal ℒ₁₀. It holds for every finite configuration, with no bound on B.

A *deviation* is a phase-matched step whose turn differs from w[φ]. An *episode* runs from step 0, or from a deviation, to the next phase-matched step. By Lemma 7.1, every episode except the first is triggered in one of two ways:
- the first read of an initial black cell, which happens at most B times;
- a read of *debris*, a cell blackened more than 116 steps earlier, usually by the ant itself.

Between episodes the ant moves as a highway.

> **Proposition 7.2** [proved]. Phase-matched steps have run ≥ 107, so they carry no illegal window and no new cell. Every gap lies inside a single episode. If V_e is the number of illegal windows in episode e, the new cells counted in e number at most 22·V_e, or 22·V_e + 31 for the first episode.

> **Theorem 7.3 (sufficient condition)** [reduction]. Suppose there is a function H with V_e ≤ H(B) for every episode e of every finite configuration with B black cells. Then T2 holds with F(B) = 22·H(B) + 31.

Theorem 7.3 is a component, not a bridge. Without Lemma 7.1 one gets the same bound per gap, in terms of the number of illegal windows between the two arrivals that enclose the gap. Lemma 7.1 adds four things:
- a proof that the motion between episodes is a highway;
- the classification of what triggers an episode;
- the fact that at most B episodes are triggered by initial blacks;
- the fact that parameters such as spacing, position or j enter the gaps only through what happens inside an episode.

The last of these explains the observations of Section 5. Lengthening the distance between episodes only lengthens the highway travel.

**The spread of an episode.** Let A_e be the number of distinct cells visited during episode e, the *spread* of e. Let N_e be the number of those cells visited for the first time in the whole orbit. Then N_e ≤ A_e.

> **Proposition 7.4** [reduction]. Every gap has at most N_e new cells, where e is the episode containing it. Hence a bound N_e ≤ H(B), and in particular a bound A_e ≤ H(B), gives T2 with F(B) = H(B).

*Proof.* By Proposition 7.2 the gap lies inside e, and its new cells are cells first visited during e. ∎

> **Lemma 7.5 (finite spread forces an end)** [proved]. If an episode visits only the cells of a set S with |S| = A, it lasts at most 4A·2^A steps. In particular V_e ≤ 4A_e·2^(A_e), and an episode that never ends has infinite spread.

*Proof.* While the episode lasts, the ant reads only cells of S, and the cells outside S neither change nor matter. The state (position in S, direction, colours on S) takes at most 4A·2^A values. If the episode lasted longer, a state would repeat at two steps s < s′ of the episode. The dynamics are deterministic, so the orbit would then repeat with period s′ − s and stay in S forever. That contradicts unboundedness. ∎

> **Corollary 7.6 (order of the sufficient conditions)** [reduction]. Consider three hypotheses, each for every episode of every configuration with B blacks:
> - (S) A_e ≤ H(B);
> - (V) V_e ≤ H′(B);
> - (N) N_e ≤ H″(B).
>
> Then (S) implies (V), with H′ = 4H·2^H, and (S) implies (N). Each of (V) and (N) implies T2, by Theorem 7.3 and Proposition 7.4. We do not know whether (V) and (N) are comparable. So (S) is the strongest of the three, and (V) and (N) are the weaker targets. For B = 3, (S) and (V) fail if imfinn's theorem [Im3] holds, and (N) fails in the measured range (Question Q1 in Section 8).

The bound of Lemma 7.5 is exponential and is used only for its logic. A family with B fixed and V_e unbounded must have A_e unbounded too, growing at least like log₂ V_e. So no family can have large V_e and small spread.

## 8. Episode bounds are not the right target

The sufficient conditions of Section 7 bound whole episodes, while T2 bounds only the stretches between arrivals. This section first shows that the converses are not automatic. It then shows that for B = 3 the episode bounds fail while T2 survives.

The converses of Theorem 7.3 and Proposition 7.4 do not follow from the definitions. A gap counts only cells visited **for the first time**. An episode in which the ant wanders through cells it has already visited can carry many illegal windows and add few new cells. T2 bounds the new cells of each gap, that is, of each stretch of run < 22, and one episode may contain several gaps separated by arrivals. A bound H limits all the illegal windows of an episode, which may be far more than its new cells. [measured] The data show the gap between the two. Over 1,282 orbits, the ratio of new cells in an episode to 22·V_e was at most 0.066 [IS]. The bound of Theorem 7.3 is coarse in practice.

Restating T2 as a bound on "new cells per stretch of run < 22" gives a true equivalence, but it is only T2 written again. We do not count it as a reduction.

**Question Q1.** Is there a family with B fixed whose episodes grow without bound while its gaps stay bounded? Growth can be measured by V_e, A_e or N_e; by Lemma 7.5, V_e unbounded forces A_e unbounded. Such a family would show that the corresponding hypothesis of Corollary 7.6 is strictly stronger than T2. For B = 3 there is a family whose episodes grow without bound, imfinn's three-black family [Im3]. Its gaps stay at 67 as far as we have measured.

*imfinn's three-black family.* Translate the three cells (−399, −372), (−600, −579) and (−200, −217) by (−20j, −20j), j ≥ 0. Coordinates are those of [Im3]: east and north are positive, and the ant starts at the origin facing north. imfinn proves the following for every j. Let a = 167,037 + 4,160j and L = 22,603 + 2,752j. The reads on [a, a + L) are j + 8 copies of one primitive 2,752-letter block, followed by 587 letters. Each block moves the ant by (−20, −20). Exactly 1,324(j + 8) of the windows that start inside the blocks are illegal. Afterwards the orbit follows the highway.
- [measured] We ran the family for j = 0, 4, 8, 16, 32 and 48 with the conventions of this section [IF]. The check was not preregistered. Every orbit ended in confirmed capture.
  - The wave [a, a + L) lies inside a single episode.
  - That episode grows exactly linearly at all six values: V_e = 17,864 + 1,324j, A_e = 9,685 + 797j and N_e = 3,672 + 341j.
  - The largest gap is 67 at every j. Inside the wave the run reaches 22 seventeen times per block, so arrivals cut the episode into short gaps.
  - A separate recount, by the start time of each window, was run at j = 0, 1 and 4 [IF]. There our count of illegal windows agrees with imfinn's 1,324(j + 8).
- [reduction, assuming the theorem of Im3] V_e and A_e are unbounded over the family.
  - The reads in the wave are copies of one block, so the longest legal run inside the wave does not depend on j. It is 36 (a finite check), below the 107 that a phase-matched step needs (Proposition 7.2).
  - So no episode boundary falls inside the wave, and V_e ≥ 1,324(j + 8). By Lemma 7.5, A_e is unbounded too.
  - We do not derive the growth of N_e, or a bound on the gaps for every j, from imfinn's statement. Both rest on the measured range only.

Hence Target X, stated at the end of this section, fails for B = 3, and so does hypothesis (V). This holds if imfinn's theorem holds; the measurement above supports it for j ≤ 48. T2 itself is not touched: the gaps of this family did not grow. [measured] The families we had tested before did not show this growth. In Ke's X_n, the per-episode values are 50, 53, 57, 53, 57 and 262 for every n tested (20, 40, 80, 160). The 81 route-6 pairs gave the same per-episode V at j = 128 and 256 [IS]. In 3 of the 11 HW configurations of route 5', the per-episode V differed between j = 32 and j = 256 (for example 15,874 and 18,545). We ran these three at every j from 16 to 512 in steps of 16 [TS]. The largest per-episode A_e, N_e and V_e and the largest gap changed only between j = 16 and 32 and between j = 32 and 48. From j = 48 to 512 all four were constant. These three are not candidates for Question Q1.

**Target X** [closed for B = 3 by a counterexample, under imfinn's theorem]. For every B there is H(B) such that every episode of every configuration with B blacks has spread A_e ≤ H(B). Target X would imply T2 (Proposition 7.4), and it would imply that every episode ends (Lemma 7.5). It was the route by which this section hoped to reach T2. For B = 3 it fails, together with hypothesis (V), if imfinn's theorem holds (Question Q1 above). [measured] For j ≤ 48 the failure is seen directly. [proved] For B = 1, Target X holds. By the proof of Section 6, every episode of every one-black orbit is a translate or an exact copy of an episode of one of finitely many computed orbits: the blank orbit, the 4,209 orbits of P2 and the 22 base orbits of P3. So the spreads are bounded. [measured] The largest spread is A(1) = 8,286, reached by the start episode of q = (7, −7) [EP]. [reduction] By Propositions F and R of [B1], this is the maximum over all one-black configurations, not only over the computed orbits.

## 9. What remains open

T2 for general B now rests on what happens inside a single episode. Episodes triggered by the first read of an initial black are partly settled. [proved] Suppose the trigger is *clean*: the phase-matched leg before it lasted at least 1,959 steps, and the square of Chebyshev radius 45 around the trigger holds no other initial black and no cell visited before that leg. Then the episode is a rotated translate of one of the 22 trigger episodes of the B = 1 proof [TX §2.1]. The numbers 45 and 1,959 come from the tally [EP]. Two kinds of episode remain open.

1. **The first episode.** This is the transient from B blacks itself, the object of the highway conjecture. T2 does not ask the episode to end. It asks only that every stretch of run < 22 inside it add at most F(B) new cells. Even so, we see no route to this that does not pass through understanding the transient. For one black, capture was first proved by Ke [Ke1]; Theorem 6.1 proves it independently and settles the gap bound as well, through the finite enumeration of Section 6. [measured] Lower bounds for the largest V of a first episode: 4,542 for B = 0 (the blank transient) and 130,112 for B = 11 in Q0 [IS].
2. **Debris episodes, and initial-black episodes whose trigger is not clean.** The highway reads a cell that the ant itself blackened long before. The ant can write as much debris as it likes. T2 for these episodes therefore needs a statement of this kind: the gap the ant produces along debris it wrote is bounded by the number of initial blacks used in writing it [D §1.4]. The dashed and straight lines of [F1] show that debris bands do produce gaps proportional to their length. In those families, however, the band's length is fixed by the initial blacks. An initial-black episode whose trigger is not clean mixes with old debris in the same way, so we count it here. [measured] For B = 1, all 131 debris episodes began at a blob of earlier debris, none at a crossing of a band: 125 at the debris of the start transient, 5 at the debris of an initial-black episode, and 1 at the debris of an earlier debris episode [TX §3.1].

[measured] In the samples, episodes are few: at most 6 per orbit, at most 3 of them triggered by debris [IS]. Whether the number of episodes is bounded by a function of B is also open.

**The form a counterexample must take** [reduction]. Suppose T2 fails for some B. Then there is a family of configurations with B blacks whose gaps grow without bound. Each such gap lies inside one episode (Proposition 7.2), and its new cells are first visits made while the run is below 22. So along the family there are episodes that keep spreading at low run, with N_e and A_e unbounded. By Lemma 7.5, no single episode can continue for ever inside a bounded region. Any episode that never ends must therefore spread without bound.

[open target] The candidate mechanism is *self-ageing*. A deviation from a phase-matched highway needs a black cell not visited in the last 116 steps (Lemma 7.1). Such cells come from only two sources: the B initial blacks, and the debris of earlier steps. In a long episode, cells the ant blackened early on age past 116 steps and can act as triggers later in the same episode. This is the gap common to every route we have tried. It is a description of where a counterexample would have to live, not a result.

[measured] A preregistered search looked for families in which episodes grow with B fixed [TS]. It used four families: the HW collisions of route 5' (450 configurations, j = 64 to 512), Ke's X_n (n = 40 to 320), the route-6 reflectors with at most 2 blacks in the window (10,440 configurations, j = 64 to 512), and a self-ageing family. The self-ageing family was the 2,000 route-6 reflectors with up to 3 blacks that read the most cells of their own highway band inside an episode. In all four families, the largest A_e, N_e, V_e and gap did not grow with the parameter. Self-ageing reads themselves are ordinary. The blank transient alone has 1,461 reads of black cells last visited earlier in the same episode and not in the last 116 steps. But in no family tested did these reads take a form that grows. Debris episodes triggered by a cell of the ant's own band do occur for B ≤ 3: 160 such triggers among the saved episode tables, counting a configuration once per stage. For B = 1 there were none [TX §3.1]. This was so only in the families tested. In imfinn's three-black family (Section 8, Question Q1), the parameter is a distance, and episodes grow linearly with it.

**What stays open** [open target].
- **T2 itself.** It is untouched by imfinn's family. For B = 2, capture is known [Im2], but a uniform bound F(2) is not.
- **Which quantity governs the gaps.** In imfinn's family the episode grows without bound, but arrivals keep occurring inside it, and every gap stays short. A bound on the size of an episode is therefore too strong a target for B ≥ 3. Any target that implies T2 must look at the stretches between consecutive arrivals, not at whole episodes. We have no candidate statement that is weaker than (N), stronger than T2, and not merely T2 rewritten (Section 8). Finding one is the question with which we close.

*Not claimed:*
- T2 for any B ≥ 2;
- that F is linear;
- that any of (S), (V), (N) is necessary for T2;
- that the gaps of imfinn's family stay at 67 for every j;
- that (N) fails for B = 3 beyond the measured range;
- the failure of Target X for B = 3 independently of imfinn's theorem, which we have not audited.

## Appendix A. Finite checks

All checks are post hoc, except where a preregistration is named.

**Theorems 4.1–4.3** (`f1_proof.py`; base m₀ = 40) [F1 §4, §8, §9]. Each check has five parts:
- F0, the stage structure over a range of m;
- F1, the assumptions of the translation lemma on the period that crosses row Y, including no arrival inside the period;
- F2, the prefix and the turns lie outside the band;
- F3, the band is Δ-periodic at the start of each stage, with 0 violations;
- F4, the composition of the gap at m₀.

| Theorem | Range of F0 | Y | Band rows | Largest run inside a period | Gap at m₀ |
|---|---|---|---|---|---|
| 4.1 | even m = 20–120 | 24 | 17–32 | 13 (U2) | t = 760–1,430; 166 new cells; k = 0 |
| 4.2 | even m = 20–120 | 24 | 7–33 | 13 (D2) | t = 76–663; 203 new cells; k = 36; K = 40 |
| 4.3 | m = 20–120 | 40 | 6–73 | 19 | t = 0–983; 413 new cells; k = K = 40 |

**Theorem 6.1** [B1 §8]. The finite facts used by the proof are:
- the periodicity of the blank orbit, the constant a* = 22 and m(T₀);
- the constants for each of the 22 base cells h;
- the 4,232 certificates: the blank orbit, 4,209 for P2 and 22 for P3.

The finite verification was preregistered (`PREREG_T2B1.md`, committed as 322191a before the run). The proof notes were checked line by line on 2026-12-13 ([B1] §10).

**Lemma 7.1** [IS]. A finite check of the pure highway:
- period 104 and M₀ = 116;
- no transient reads;
- fresh cells are white;
- the colour rule inside the window;
- the 84 windows of w equal ℒ₁₀.

**Measurements** (preregistrations in brackets):
- route 5′ [R5'] (`PREREG_T2search2.md`);
- route 6 [R6] (`PREREG_T2reflect.md`);
- rerun of the earlier maxima, including Q0 [RR] (`PREREG_rerun_stop.md`);
- episode tables [IS] (`PREREG_island.md`);
- (b2) [TS] (`PREREG_T2spread.md`);
- the tally of one-black episodes [EP] (not preregistered);
- imfinn's family [IF] (not preregistered).

**Code and data.** All code is in `paper4/` of https://github.com/To-marigi/langtons-ant-highway. It is run from the repository root (Python 3 with NumPy and Numba; the hour-scale runs use the PowerShell launchers, which checkpoint and resume).
- Theorems 4.1–4.3 and the family searches: `f1_proof.py`, `fragsearch.py`, `t1search.py`, `ratio_trace.py`, `witness_trace.py`, `run_anneal.ps1`, `run_t1anneal.ps1`.
- Theorem 6.1 and the one-black tallies: `b1check.py`, `b1episodes.py`, `b1debris.py`.
- Lemma 7.1 and episodes: `island_lemma.py`, `island_track.py`.
- Stress tests and reruns: `t2search.py`, `t2reflect.py`, `rerun_stop.py`, `run_t2reflect.ps1`, `run_rerun.ps1`.
- (b2): `t2spread.py`, `t2spread_tally.py`, `run_t2spread.ps1`.
- imfinn's family: `imfinn_wave_gap.py`, `imfinn_wave_ep.py`, `imfinn_wave_check2.py`.
- Shared modules from earlier work: `fate_confirm.py` (the table ℒ₁₀, repository root), and `avoid_bigA.py` and `budget_run.py` (copied into `paper4/`).

The preregistrations are `PREREG_fragsearch.md`, `PREREG_T1search.md`, `PREREG_T1c5.md`, `PREREG_T2B1.md`, `PREREG_T2search.md` (its stop rule ended the orbits before the distant blacks, so the run is not used; `RESULT_T2search.md`; repeated as `PREREG_T2search2.md`), `PREREG_T2reflect.md`, `PREREG_rerun_stop.md`, `PREREG_island.md` and `PREREG_T2spread.md`. Each was committed to version control before its judged run, except where its result report discloses otherwise. They are in the supplementary material together with the result reports and the summary result files.

## Appendix B. Sources and references

**Internal sources** (in the supplementary material and in `paper4/` of the code repository):
- [B1] `b1-proof-notes.md`, `RESULT_T2B1.md`
- [F1] `f1-proof-notes.md`
- [T1c5] `RESULT_T1c5.md`
- [IS] `island-lemma-notes.md`, `RESULT_island.md`
- [R5'] `RESULT_T2search2.md`
- [R6] `RESULT_T2reflect.md`
- [RR] `RESULT_rerun_stop.md`
- [D] `fragment-bound-proof-line-design.md`
- [EP] `b1-episode-spread-20261213.md`
- [TX] `targetX-notes.md`
- [TS] `RESULT_T2spread.md`
- [IF] `imfinn-check-20261213.md`

**References** (all unrefereed unless a venue is given):
- [BT] L. Bunimovich, S. Troubetzkoy, Recurrence properties of Lorentz lattice gas cellular automata, *J. Stat. Phys.* 67 (1992) 289–302.
- [GLR] A. Gajardo, V. Lutfalla, M. Rao, Ants on the highway, *Natural Computing* 24 (2025) 497–509; arXiv:2409.10124 (2024).
- [Im2] imfinn, Every Langton's ant start with at most two black cells reaches a translating period-104 highway, https://github.com/imfinn/langton-two-black (first published 2026-10-05).
- [Im104] imfinn, The least translating period of Langton's ant, same repository, `shortest_highway/`, release shortest-highway-v0.1.0 (2026-11-29).
- [Im3] imfinn, A long detour from three black cells, same repository, `positive_speed/WAVE.md` (commit d886683, 2026-12-09).
- [J] A. Jillhewar, Finite-Support Periodic Highways of Langton's Ant: Necessary Conditions, Transverse Exclusions, and Exact Search, preprint (2026-08-17), https://atharva12456.github.io/langtons-ant-highway/paper.pdf. First posted on Research Square, 2026-07-30, doi:10.21203/rs.3.rs-10516269/v1. Theorem numbers refer to the 2026-08-17 version.
- [Ke1] H. Ke, Every One-Black-Cell Langton Ant Reaches the Period-104 Highway: A Lean-Checked Proof, v0.2.2 (2026-10-31; first version 2026-08-24), doi:10.5281/zenodo.23844645.
- [Ke2] H. Ke, Local Factor Rigidity and Mass–Defect Bounds for Langton's Ant, v0.1.1 (2026), doi:10.5281/zenodo.23675965.
- [Ke3] H. Ke, Finite-Memory Prediction and Remote Feedback in Langton's Ant, v0.1.1 (2026-10-26), doi:10.5281/zenodo.23675969; v0.2.1, retitled Memory and Spatial Constraints on Eventual Translation in Langton's Ant (2026-10-31), doi:10.5281/zenodo.23844677.
- [Ks] J. Kersh, Langton's ant on a solid bar: every bar at most four cells thick leads to the highway, v1.0 (2026-10-25), https://github.com/joshkersh2000-wq/Solid-bars-langtons-ant.
- [L] C. G. Langton, Studying artificial life with cellular automata, *Physica D* 22(1–3) (1986) 120–149, doi:10.1016/0167-2789(86)90237-X.
- [N1] K. Osaki, Langton's ant: exhaustive census to six black cells, periodic-highway exclusion to period 52, and independent verification of recent finite computations, v1.0.0 (2026-12-09), doi:10.5281/zenodo.25009120.
- [P2] K. Osaki, Transients of Langton's ant as renewal of chaotic exploration, v1.0.0 (2026-12-11), preprint, doi:10.5281/zenodo.25093213.
- [P3] K. Osaki, Capture is not arrival: the exit stage and debris statistics of Langton's ant, v1.0.0 (2026-12-13), preprint, doi:10.5281/zenodo.25131742.
