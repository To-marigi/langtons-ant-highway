# Gaps that do not grow with the number of black cells: a skeleton procedure for Langton's ant with separated black cells

*Kenichi Osaki (ORCID 0009-0003-9256-7089)*

*Version 1.0.0, 2026-12-21.*

*Sources. Bracketed keys such as [LB] name working notes in the supplementary material (in Japanese); keys such as [B1] or [TX] name notes in the supplementary material of [P4]. Appendix C lists them. Every claim carries one grade: **[proved]** (several proofs include a finite check by computer, and we say so), **[measured]** (a computation that is not part of a proof), or **[open target]**. Code is listed in Appendix B.*

## Abstract

Before Langton's ant is captured by its highway, its orbit is a sequence of arrivals, legal runs reaching length 22, separated by gaps; a gap is counted by its new cells. Paper 4 [P4] asked for a bound F(B) on every gap of every configuration with B black cells (T2), proved F(1) = 159, and left T2 open for B ≥ 2. This paper does not attack T2. It asks instead for configurations of every size whose gaps do not grow with B, described by a condition that can be checked from the initial configuration alone.

What we prove:
- **A skeleton procedure.** From the positions of B black cells far from the origin, a finite procedure builds a *skeleton*: the blank highway meets blacks one at a time (some blacks may never be met), and each meeting is looked up in a table of 22 local events computed once. The procedure never runs the ant. It either passes or fails.
- **Theorem 5.1 (tracking).** If a configuration passes, the ant follows the skeleton. Each meeting is a rotated translate of a table event, the ant is captured, and the largest gap is max(61, the largest table gap used). The table gaps are at most 100, so the bound does not depend on B.
- **Lemma 6.3 (window lemma).** For a family built by repeating a fixed pattern of meetings, the verdict of the procedure for B blacks is decided by finitely many checks, uniformly in B.
- **Theorem 7.1 (examples).** For every B ≥ 1 there are configurations of B black cells whose largest gap is exactly 100, and others whose largest gap is exactly 61, the value of the blank orbit.

What we measured: in chains of up to 200 blacks, the real orbit matched the skeleton in every case; adding stray blacks to passing chains produced no mismatch among 614 passing configurations. One of the checks of the procedure, (c\*), has never been decisive in our tests.

Not claimed: T2, any value of F(B) for B ≥ 2, and configurations with a cluster of blacks near the ant's start.

## 1. Introduction

Langton's ant [L] moves on the square grid. On a white cell it turns right, on a black cell it turns left; it then flips the colour of the cell and steps forward. From the all-white plane it wanders for about 10⁴ steps and then builds the *highway*, a period-104 motion that drifts diagonally by two cells per period. The *highway conjecture* says that this happens from every finite initial colouring. It is open. It is known for one initial black cell (Ke [Ke1]), for at most two (imfinn [Im2]), and for several infinite families ([Ks], [P5] and the works they cite).

Paper 4 [P4] studied the stretch before capture. An *arrival* is a step at which the legal run reaches 22; a *gap* is the stretch between arrivals, counted by the cells first visited while the run is below 22. Paper 4 proposed:

> **T2** [open target; P4]. There is a function F such that every gap of every finite configuration with B black cells has at most F(B) new cells.

T2 would settle the arrival side of the highway question. Paper 4 proved it for B = 1, with F(1) = 159, and showed that bounds on whole episodes, its strongest sufficient conditions, fail for B = 3, assuming a theorem of imfinn [Im3].

**This paper.** We do not prove T2. We ask a narrower question with a definite answer: are there configurations of every size B whose gaps do not grow with B, and can such configurations be recognised from the initial positions alone? The answer is yes for configurations of *separated* black cells. The blank orbit builds its highway; the highway meets the first black far from the origin, produces a short local event, leaves on a new highway, meets the next black, and so on. We call such a configuration a *chain*.

The difficulty is to state the condition without circularity. A condition such as "the orbit never reads old debris" is a statement about the orbit, and a theorem "if nothing bad happens, nothing bad happens" would be empty. Our condition is a finite procedure whose only input is the initial configuration. It uses one finite table, computed once, and plane geometry. The theorem is a *tracking* statement: if the procedure passes, the real orbit follows the coarse motion the procedure predicts.

**Results.**
- [proved, with a finite table] The local table: 22 events Λ(h), one for each cell at which a highway can first read a fresh black, each with its read set R\*(h), required leg length L\*(h), largest gap g(h) ≤ 100 and exit (Section 3).
- [proved] Theorem 5.1: a configuration of far blacks that passes the skeleton procedure is captured, its orbit follows the skeleton, and its largest gap is max(61, max g(h_n)) (Section 5).
- [proved, with finite checks] Lemma 6.3, the window lemma: for periodic chains, the procedure's verdict for all B follows from checks up to a small B (Section 6).
- [proved, with finite checks] Theorem 7.1: for every B ≥ 1, chains with largest gap exactly 100 and chains with largest gap exactly 61 (Section 7).
- [measured] The real orbits of random and periodic chains, up to 200 blacks, match the skeleton (Section 8).

**What this is not.** Theorem 5.1 gives an upper bound for the configurations that pass, not for all configurations with B blacks; it says nothing about F(B). The configurations that pass are those whose blacks are met one at a time by a clean highway. Configurations whose highways cross old debris, or whose blacks sit near the origin, fail the procedure and are not treated (Section 9).

**Organisation.** Section 2 recalls the tools of [P4]. Section 3 describes the table, Section 4 the procedure, Section 5 proves the tracking theorem, Section 6 the window lemma, Section 7 the examples. Section 8 summarises the measurements and Section 9 lists what is open and not claimed.

## 2. Setting and tools from paper 4

**Conventions** (as in [P4] §2).
- The ant starts at the origin facing north. Cells are (x, y) with x increasing to the east and **y increasing to the south**, so north is (0, −1).
- A configuration is a finite set of black cells; B is its size.
- The *window* at step t ≥ 9 is the sequence of the ten reads at steps t − 9, …, t. It is *legal* if it belongs to the set ℒ₁₀ of 84 windows of the highway's turn word (Ke [Ke2]). The *run* is the number of steps since the latest illegal window. An *arrival* is a step at which the run reaches 22.
- A *new cell* is a cell visited for the first time in the orbit. A *gap* counts the new cells visited while the run is below 22. The stretch from step 0 to the first arrival is a gap.
- R denotes the rotation (x, y) ↦ (−y, x), a quarter turn to the right in these coordinates.

**The blank orbit.** With no black cell, the ant passes the escape certificate (Lemma E below) at step 10,136; its phase-matched leg starts at step 10,092. Its largest gap is 61. We write V₀ for the set of 1,409 cells it visits before step 10,136. Its highway drifts by v = (−2, 2) per period of 104 steps. The *footprint* F is the set of 44 cells it visits in one period, taken relative to the position at the head of the period.

**Tools.** All of the following are proved in [P4] or in its supplementary notes, and we use them as stated there.
- *Lemma 7.1 of [P4] (highway persistence).* Let step t be phase-matched with phase φ: the turns of steps t − 116, …, t − 1 equal those of the highway word at phases φ − 116, …, φ − 1. Then the turn at step t differs from the highway's if and only if the cell read at step t is black and was not visited in steps t − 116, …, t − 1.
- *M₀ = 116.* The pure highway revisits a cell at intervals of at most 116 steps, and each cell's visits form one unbroken sequence ([P4] §6).
- *Lemma E (escape certificate)* [B1 §2]. Let step t be phase-matched. The *forward band* of the ant at t is the union of the footprint translated forward by every whole number of periods. If no cell of the forward band is black and unvisited in the last 116 steps, the ant follows the highway forever, and no new gap opens after t (Corollary E).
- *Lemma T (locality)* [B1 §4]. Two orbits whose states agree, up to a rigid motion and a time shift, on every cell either will read during an interval keep corresponding on that interval: in positions, turns, runs and gaps.
- *Clean triggers (Propositions I and I′)* [TX §2, §2.1; P4 §9]. If a phase-matched highway first reads a fresh black at one of the 22 positions h of a period, after a leg of at least 1,959 steps, and the square of Chebyshev radius 45 around it holds nothing else, the following episode is a rotated translate of one of the 22 trigger episodes of the B = 1 proof.

This paper extends the last tool. Proposition I′ describes one trigger in isolation. A chain needs a version that also delivers the state after the event, so that the next leg can be certified. That is Proposition 5.3.

## 3. The local table

**The 22 positions.** In every period, the highway first visits exactly 22 cells; every cell of the forward band is first visited exactly once. Let H be these 22 cells, taken relative to the head of the period, with their time offsets Δ_h inside the period (Appendix A). If a phase-matched highway reads a fresh black while still in phase, the black lies at one of these positions in some period k ≥ 0. The cells h correspond one to one to the 22 base cells of the B = 1 proof [P4 §6].

**The local event Λ(h).** For each h we computed one event on a *local board* [LB §2]:
- Put a single black at the cell q that the blank orbit first visits at the position h, in the period whose head is at step 23,344 (h0–h15) or 23,448 (h16–h21). Call τ(h) the step at which it is read (Appendix A).
- Start from the blank orbit's board at step τ(h), and erase every cell first visited before τ(h) − 4,000 (LKEEP = 4,000): it becomes white and unvisited.
- Run the ant from step τ(h) until it passes the escape certificate (Lemma E) on this local board.

From each event we record, relative to q:
- R\*(h), the set of cells read from τ(h) to the certificate;
- L\*(h), the length of leg that must have been phase-matched before τ(h) so that every cell of R\*(h) that the leg visits is covered by it;
- g(h), the largest gap of the event;
- the exit: the position, direction and phase at the certificate, and the turn s_h ∈ {0, 1, 2, 3} (in quarter turns to the right) between the entering and the leaving highway;
- the duration of the event, from τ(h) to the certificate.

**Facts of the table** [proved, by a finite computation; `lineB_table.py`].
- All 22 events pass the certificate on the local board. No cell of R\*(h) is an erased cell.
- For 21 of the 22 positions the event coincides, from τ(h) to the certificate, with the corresponding base orbit of the B = 1 proof. For h2 the base orbit of [P4] later reads the debris of the blank transient near the origin; on the local board this does not happen, the event passes the certificate at step 74,566, and its largest gap is 66 instead of 100.
- g(h) ≤ 100, with equality only at h1. The other values are listed in Appendix A.
- L\*(h) ranges from 166 (h5) to 1,959 (h10). The largest Chebyshev radius of R\*(h) is 45. These agree with the constants of Proposition I′.
- min_h (τ(h) − L\*(h)) = 21,463 (at h10), which exceeds 10,136: every leg needed by the table lies in the periodic part of the blank orbit.
- Exits: 9 positions leave in the entering direction, 7 turn right, 5 turn left, and h2 reverses.
- At each certificate the run is at least 121 and no gap is in progress.

## 4. The skeleton procedure

The input is a finite set X of black cells. In this paper the cluster near the origin is empty (C = ∅); every black is a *far black*. The procedure keeps a *ray* (the pose of a phase-matched highway: position p of a period head, rotation r ∈ {0, 1, 2, 3} relative to the blank highway, head time t, and the step at which the leg started), a set Vis of cells regarded as visited, and an exempt set Loc.

**K0.** No black lies in V₀. Start with the blank ray: its head at step 10,136, its leg started at step 10,092, Vis = Loc = V₀.

**K1 (next trigger).** For each unused black b, decide whether b lies in the forward band of the current ray at a new-read position: b = p + Rʳ(h) + k·Rʳ(v) for some h ∈ H and k ≥ 0. Such a representation is unique. Its *trigger time* is t + 104k + Δ_h. If no unused black qualifies, go to K3. Otherwise let q be the one with the least trigger time, with its h and k.

**K2 (clean meeting).** Check three conditions.
- **(a\*) Leg length.** Trigger time minus leg start is at least L\*(h).
- **(b\*) Clear square.** Place R\*(h), rotated by r, at q. It contains no other black of X. Moreover, after removing the cells that the current leg reads before the period in which q is read, it contains no cell of Vis.
- **(c\*) Clear path.** The cells the current leg reads up to the end of the period in which q is read contain no cell of Vis ∖ Loc and no unused black other than q.

If any condition fails, the procedure stops with *fail*. Otherwise record the event (h, k, r) and update:
- Vis gains the placed R\*(h) and the cells of the current leg;
- the new ray starts at the rotated exit of Λ(h) placed at q, with rotation r + s_h, head time (trigger time + duration of Λ(h)), and leg start equal to its head time;
- Loc becomes the placed R\*(h) together with the cells of the leg first read in the last 4,000 steps before the trigger (the same rule as the local board of Section 3).

Then return to K1.

**K3 (last ray).** The forward band of the last ray contains no cell of Vis ∖ Loc and no unused black. If so, the procedure *passes*.

Each round uses one black, so the procedure stops after at most B rounds. It uses the table, intersections of finite sets with bands, and arithmetic on trigger times. It never runs the ant.

**Conservative choices.** The procedure is deliberately cautious, and each choice only makes it fail more often:
- The leg is taken to start at the previous certificate, although the real leg may be longer (except on the blank ray, where 10,092 is exact).
- In (b\*), the cells read in the period of q before q itself are checked rather than removed.
- In (c\*), the whole footprint of the period of q is checked, a little more than the leg reads before q.
- Vis contains all leg cells, not only those that are black and stale.

**What the procedure leaves out.** It fails whenever a ray meets old debris, whenever two rays cross, and whenever a black lies in V₀. These are the cases Section 9 lists as open.

## 5. The tracking theorem

> **Theorem 5.1** [proved; the table and the procedure are finite computations]. Let X be a configuration of B far black cells (C = ∅) that passes the skeleton procedure, with K ≤ B events (h_0, k_0, r_0), …, (h_{K−1}, k_{K−1}, r_{K−1}) at the blacks q_0, …, q_{K−1}, in the order found. Then:
> - the ant reads q_0, …, q_{K−1} in this order, each at its predicted trigger time, and never reads the other B − K blacks of X;
> - from each trigger to the next certificate, the orbit is the corresponding rotated translate of Λ(h_n), with the same gaps;
> - after the last certificate the ant follows the highway forever;
> - the largest gap is exactly max(61, g(h_0), …, g(h_{K−1})) ≤ 100.

The bound does not depend on B. We prove the theorem from three lemmas.

> **Lemma 5.2 (a band head)** [proved]. Let step t be phase-matched. Suppose that no cell the pure highway reads in steps t, …, t₁ − 1 is black and unvisited in the 116 steps before it is read. Then the ant stays phase-matched up to step t₁, and its positions in steps t, …, t₁ − 1 are those of the pure highway. If the cell read at t₁ is black and was never visited, step t₁ is the first deviation.

*Proof.* The induction of Lemma E, restricted to steps before t₁, uses only the condition on the cell read at each step. The last sentence is Lemma 7.1 of [P4]. ∎

> **Proposition 5.3 (clean trigger with exit)** [proved]. Let Y be an orbit, g a rigid motion (rotation and translation) of the plane, and Δ a time shift. Let τ be the trigger time of Λ(h), t_c its certificate, and τ_Y = τ + Δ. Assume:
> 1. From step s to τ_Y − 1, Y is phase-matched, and its positions and directions are those of the pure highway, extended backwards periodically from the leg of Λ(h) before τ, mapped by g.
> 2. τ_Y − s ≥ L\*(h).
> 3. Every cell c ∈ R\*(h), other than q, whose image g(c) was not read by Y in steps s, …, τ_Y − 1, is white and unvisited in Y at step τ_Y; and g(q) is black and unvisited.
>
> Then from τ_Y to τ_Y + (t_c − τ), the orbit Y is the image under g of Λ(h) from τ to t_c, with the same sequence of gaps. At step τ_Y + (t_c − τ), the states of Y on g(R\*(h)) and on the image of the recent leg cells (those first visited by Λ(h) in [τ − 4,000, τ) and lying in Y's leg) equal those of Λ(h).

*Proof.* We compare the states at τ_Y and τ, cell by cell over c ∈ R\*(h).
- *(A) Y's leg read g(c).* On a phase-matched leg nothing deviates, so each read of g(c) found the colour the highway's turn requires, and so the colour after the last read agrees. The pure highway reads c as well, at corresponding times: by the definition of L\*, the first visit of c in Λ(h) is at or after τ − L\*. By M₀ = 116, the visits of a cell on the pure highway form one unbroken sequence, so there is no earlier visit. By assumption 2, Y's leg contains the last L\* steps. Because min_h (τ(h) − L\*(h)) = 21,463 > 10,136, this comparison takes place inside the periodic part of the blank orbit, which is why the pure highway (assumption 1) may be used instead of Λ(h) itself, however long Y's leg is. So colours, visited flags and the time since the last visit agree.
- *(B) Y's leg did not read g(c).* Then Λ(h) has not visited c before τ either; otherwise the argument of (A) would make Y's leg read it. Erased cells of the local board count as white and unvisited. By assumption 3, g(c) is white and unvisited in Y. The cell q is black and unvisited in both.
- *Direction, recent turns, run and gap in progress.* Both orbits have been phase-matched for at least L\*(h) ≥ 166 steps. Every phase-matched window is legal, so the runs are long enough and no gap is in progress.

Lemma T with σ = g, the region R\*(h) and the interval [τ, t_c) then gives the correspondence of positions, turns, states on R\*(h) and gaps, because every cell Λ(h) reads in that interval lies in R\*(h) by definition. Recent leg cells outside R\*(h) are not read in [τ, t_c), so they keep the agreeing states of step τ. ∎

> **Lemma 5.4 (exemption)** [proved]. In the situation of Proposition 5.3, at step t_Y = τ_Y + (t_c − τ), every cell c of Y's forward band satisfies the condition of Lemma E, except possibly cells of Vis ∖ Loc and initial blacks not yet read; here Loc is the image of R\*(h) and of the recent leg cells.

*Proof.* We use the invariant of the proof of Theorem 5.1: every cell Y has visited lies in Vis. Λ(h) passes the certificate at t_c, and Y's band is the image of Λ(h)'s band. A cell of Loc has the same state as in Λ(h) (Proposition 5.3), so it satisfies the condition. A cell outside Vis was never visited by Y, so it is white unless it is an initial black. The remaining cells are those of Vis ∖ Loc. ∎

For the blank ray the same argument holds with the blank orbit in place of Λ(h) and Loc = V₀: up to step 10,136 the orbit of X equals the blank orbit, since no black lies in V₀.

*Proof of Theorem 5.1.* Induction over the events. The hypothesis at stage n is: at step t_n (the previous certificate; 10,136 for n = 0), Y is at the pose of ray n, every cell Y has visited so far lies in Vis, no black of X other than q_0, …, q_{n−1} has been read, and Y satisfies the condition of Lemma E on the forward band up to the next trigger, apart from the cells excluded in Lemma 5.4.
- *Leg.* By (c\*), the band up to the next trigger holds no cell of Vis ∖ Loc and no unused black other than q_n, and the trigger rule makes q_n the first black read. By Lemma 5.2, Y is the pure highway until it reads q_n, at the predicted time. The cell q_n is unvisited: the trigger time is its first-read time on the band, so it is not in the footprints of earlier periods of this leg, and by (b\*) it is not in Vis.
- *Event.* Assumption 1 of Proposition 5.3 follows from the leg, with s = t_n (s = 10,092 for n = 0). Assumption 2 is (a\*). Assumption 3 is (b\*): the placed R\*(h) holds no other black, and its part not read by the leg meets no cell of Vis, so that part is white and unvisited. So the event is the image of Λ(h_n), with the same gaps. It reads only cells of the placed R\*(h), so it reads no other black; the cells it visits are added to Vis.
- *Next stage.* Lemma 5.4, with (c\*) for the next leg, gives the hypothesis at stage n + 1. The leg's cells were added to Vis as well.
- *End.* After the last event, K3 and Lemma 5.4 give the full condition of Lemma E, so the ant follows the highway forever and no gap opens. The band holds no unused black (K3), so the B − K unused blacks are never read.
- *Gaps.* Up to step 10,136 the gaps are those of the blank orbit, with largest 61. On the legs the run is at least 22, so no new cell is counted. Inside the events the gaps are those of Λ(h_n). Each value is attained. ∎

## 6. The window lemma

Theorem 5.1 is a statement about one configuration at a time. To obtain infinitely many configurations we need the procedure's verdict for every B. For periodic chains it is decided by finitely many checks.

**Periodic chains.** Fix a pattern (h_0, k_0), …, (h_{p−1}, k_{p−1}) and repeat it: h_n = h_{n mod p}, k_n = k_{n mod p}. Define rays by a recursion, without running the procedure:
- ray 0 = (p_0, r_0, t_0) = (the position of the blank certificate, 0, 10,136);
- q_n = p_n + R^{r_n}(h_n) + k_n R^{r_n}(v), with trigger time T_n = t_n + 104k_n + Δ_{h_n};
- ray n + 1 = (q_n + R^{r_n}(exit of h_n), r_n + s_{h_n}, T_n + duration of Λ(h_n)).

Let X_m = {q_0, …, q_{m−1}}, a configuration with B = m blacks. Let O_n be the *object* of stage n: the placed R\*(h_n), the cells of the leg up to the period of q_n, and q_n. Every cell that (b\*) and (c\*) look at in stage n lies in O_n.

> **Lemma 6.1 (translation)** [proved]. Suppose the turns of one pattern add up to 0 modulo 4. Let D = p_p − p_0 and T = t_p − t_0. Then for every n ≥ 0: p_{n+p} = p_n + D, r_{n+p} = r_n, t_{n+p} = t_n + T, q_{n+p} = q_n + D and O_{n+p} = O_n + D; for n ≥ 1 the exempt set of stage n + p is that of stage n translated by D.

*Proof.* By induction on n. For n = 0 it is the definition and r_p = r_0. If r_{n+p} = r_n, one step of the recursion adds the same rotated quantities to both rays, so the differences stay D and T. Objects and exempt sets are built from (p_n, r_n, t_n, h_n, k_n) by rules that commute with translations and time shifts. The exempt set of stage 0 is V₀, which is special. ∎

Let u(c) = ⟨c, D⟩, lo_n = min u(O_n), hi_n = max u(O_n), and let blo_n be the least value of u on the forward band of ray n, that is, u(p_n) + min over f ∈ F of u(R^{r_n} f). For the trigger times put A_n = max_h u(R^{r_n} h) and
tlow(n, j) = t_n + 104·(u(q_j) − u(p_n) − A_n) / ⟨R^{r_n} v, D⟩ + min_h Δ_h.

**Finite hypotheses.**
- (F1) The turns of the pattern add up to 0 modulo 4, and |D|² > 0.
- (F2) ⟨R^{r_n} v, D⟩ > 0 for n ∈ [0, p): every ray moves forward in u.
- (F3) hi_j < lo_{j+d} for j ∈ [0, p) and d ∈ [w, w + p).
- (F4) hi_j < blo_{j+d} for j ∈ [0, p) and d ∈ [w_b, w_b + p).
- (F5) tlow(n, n + d) > T_n for n ∈ [0, p) and d ∈ [w_t, w_t + p). The check is done in integers: 104·(u(q_j) − u(p_n) − A_n) > (T_n − t_n − min Δ)·⟨R^{r_n} v, D⟩.
- (F6) max u(V₀) < lo_n for n ∈ [n₀, n₀ + p), and max u(V₀) < blo_n for n ∈ [n_{0b}, n_{0b} + p).

> **Lemma 6.2 (separation)** [proved]. Under (F1)–(F6):
> - (S1) for all j ≥ 0 and d ≥ w, hi_j < lo_{j+d}; so O_j and O_{j+d} are disjoint;
> - (S2) for all j ≥ 0 and d ≥ w_b, the band of ray j + d does not meet O_j;
> - (S3) for all n ≥ 0 and d ≥ w_t, if q_{n+d} lies in the band of ray n, its trigger time on that ray exceeds T_n;
> - (S4) O_n does not meet V₀ for n ≥ n₀, and the band of ray n does not meet V₀ for n ≥ n_{0b}.

*Proof.* By Lemma 6.1, lo, hi and blo all increase by |D|² when the index increases by p.
- (S1): write j = j₀ + ap with j₀ ∈ [0, p) and d = d₀ + bp with d₀ ∈ [w, w + p), b ≥ 0. Then hi_j = hi_{j₀} + a|D|² < lo_{j₀+d₀} + a|D|² ≤ lo_{j+d}, by (F3) and |D|² > 0.
- (S2): a band cell is p_n + R^{r_n} f + k R^{r_n} v with k ≥ 0, and its u is at least blo_n by (F2). Then argue as for (S1) with (F4).
- (S3): if q_{n+d} = p_n + R^{r_n} h + k R^{r_n} v, then k ≥ (u(q_{n+d}) − u(p_n) − A_n)/⟨R^{r_n} v, D⟩, so its trigger time is at least tlow(n, n + d). Shifting both indices by p leaves tlow(n, j) − T_n unchanged (Lemma 6.1), and increasing d by p increases u(q_{n+d}) by |D|², hence increases tlow (F2). Reduce to (F5) as for (S1).
- (S4): lo_{n+ap} ≥ lo_n and blo_{n+ap} ≥ blo_n. ∎

Let W = max(w, w_t), N\* = max(1, n₀, n_{0b}, w − 1, w_b − 1) and M\* = N\* + p + W.

> **Lemma 6.3 (window lemma)** [proved]. Suppose a periodic chain satisfies (F1)–(F6), and that for m = 1, …, M\* the configuration X_m passes the procedure and uses its blacks in the order q_0, q_1, …. Then the same holds for every m ≥ 1.

*Proof.* Strong induction on m > M\*. Suppose stages 0, …, n − 1 of the procedure on X_m have passed, taking q_0, …, q_{n−1}. Then the state at stage n is the one of the recursion: ray n, Vis ⊂ V₀ ∪ O_0 ∪ … ∪ O_{n−1}, the exempt set of stage n, and the unused blacks q_n, …, q_{m−1}. The verdict of stage n depends on m only through the later blacks.

*Locality.* The verdict of stage n depends only on ray n, (h_n, k_n), its exempt set, the objects O_j with n − w < j < n, the blacks q_j with n < j < min(m, n + W), and V₀ when n < n₀. Indeed, more distant objects and blacks are separated by (S1), V₀ by (S4), and blacks q_j with j ≥ n + w_t cannot be the first trigger by (S3). Likewise K3 depends only on the last ray, its exempt set, the objects O_j with m − w_b < j < m, and V₀ when m < n_{0b}, by (S2) and (S4).

*Early stages, n < N\* + p.* Then n + W − 1 < M\* < m, so the later blacks that matter are present both in X_m and in X_{M\*}. The verdict equals that of stage n in X_{M\*}, which passes.

*Late stages, n ≥ N\* + p.* Let n′ = n − p ≥ N\*. The data of stage n in X_m are those of stage n′ in X_{m−p}, translated by D and shifted by T (Lemma 6.1):
- the earlier objects have indices j ≥ n − w + 1, and j − p ≥ 0 because n′ ≥ w − 1;
- the exempt sets correspond because n′ ≥ 1;
- the legs start at t_n and t_{n′};
- V₀ plays no role because n′ ≥ n₀;
- the later blacks correspond under the shift by p.

Intersections, comparisons of times and comparisons of lengths are invariant under translation and time shift. By the induction hypothesis, stage n′ of X_{m−p} passes and takes q_{n′}; so stage n of X_m passes and takes q_n. K3 for X_m reduces to K3 for X_{m−p} in the same way, since m − p ≥ N\*. ∎

## 7. Examples for every B

We checked (F1)–(F6) and the hypothesis of Lemma 6.3 for four periodic chains (`lineB_window_check.py`).

| Pattern | p | D | ⟨R^{r_n} v, D⟩ | w | w_b | w_t | n₀ = n_{0b} | M\* | largest gap |
|---|---|---|---|---|---|---|---|---|---|
| h1 at k = 20, then h15 at k = 20 | 2 | (−101, −7) | 188, 216 | 2 | 2 | 1 | 1 | 5 | 100 |
| h4 at k = 10 | 1 | (−24, 24) | 96 | 2 | 2 | 1 | 1 | 4 | 61 |
| h5 at k = 10 | 1 | (−24, 24) | 96 | 2 | 2 | 1 | 1 | 4 | 61 |
| h0 at k = 25 | 1 | (−78, 62) | 280 | 2 | 2 | 1 | 1 | 4 | 61 |

In every case X_m passes and uses its blacks in order for m = 1, …, M\* + p. The h1 chain alternates h1, which turns right, with h15, which turns left, so that its rays do not close up.

> **Theorem 7.1** [proved, with finite checks]. For every B ≥ 1:
> 1. the configuration X_B of the h1 chain (B far black cells) is captured, and its largest gap is exactly 100;
> 2. the configurations X_B of the h4, h5 and h0 chains are captured, and their largest gap is exactly 61, the value of the blank orbit.

*Proof.* By Lemma 6.3, X_B passes the procedure for every B. Theorem 5.1 then gives capture and the largest gap max(61, g(h_n)). For the h1 chain, g(h1) = 100 and g(h15) = 17, and the event at q_0 is a copy of Λ(h1), so the value 100 is attained for every B ≥ 1. For the other chains g(h4) = g(h5) = 12 and g(h0) = 39, so the largest gap is 61; it is attained in the blank transient before step 10,136, which the far blacks do not disturb. ∎

So the number of black cells can grow without bound while the largest gap stays fixed, at the table's maximum or at the blank value.

## 8. Measurements

The theorems do not depend on this section. It reports how far the procedure reaches, and checks the skeleton against the real orbit [measured; details in Appendix B].
- **Random and periodic chains.** Chains with 10 to 40 blacks, built at random one black at a time (19 runs), and the four periodic chains of Section 7 up to 200 blacks (the h5 chain to 60), all passed. In every case four things matched between the skeleton and the real orbit: the step of each first read, the pose at each certificate, the absence of illegal windows after the last certificate (checked for 30,000 steps), and the largest gap (100 for the h1 chain, 61 for the other periodic chains).
- **Stray blacks.** Adding 1 to 3 extra blacks to passing chains gave 1,599 configurations, of which 614 passed. All 614 were run, with 0 mismatches. In 191 of them the extra blacks were never read, by the skeleton or by the real orbit.
- **(c\*) has never decided a verdict.** Every failing configuration we met failed at another check (K0, (b\*), (a\*) or K3). So (c\*) is part of the procedure and of the proof, but we have no example where it changes the verdict.
- **A test of the window lemma.** On 196 mechanically chosen periodic patterns, the 138 that met the hypotheses of Lemma 6.3 all passed for every m up to 40, as the lemma predicts. This was a test of the lemma, not a search for families.

Appendix B gives the breakdown.

## 9. What is not claimed, and what remains

*Not claimed:*
- T2, or any value or bound of F(B) for B ≥ 2. Theorem 5.1 bounds the gaps of passing configurations only.
- Anything about configurations with a cluster of blacks near the origin (C ≠ ∅). The procedure has a stage for such a cluster (run the cluster alone to its certificate, then require the far blacks to lie outside what it visited), but its proof, a version of Theorem 5.1 starting from the cluster's certificate instead of the blank one, is not written.
- That the procedure is necessary. Configurations that fail may well have small gaps.

*Open:*
- **Crossings and old debris.** The procedure fails when a ray meets the band of an earlier ray, or old debris. Treating such meetings would need a table of band crossings. We expect, without evidence beyond [P4] §9, that this is also where self-ageing, the mechanism named there for a possible counterexample to T2, would have to be faced.
- **Relaxing (b\*).** The leg cells in Vis could be replaced by the cells that are black and stale, which the periodic structure of the legs makes computable.
- **B = 2.** With C = ∅, the procedure treats only two far blacks met in turn by the blank highway. imfinn's two-black theorem [Im2] covers all two-black starts. The correspondence with its families in which the highway meets a second black would go through the version with a one-black cluster, which we have not proved.

**A different kind of example.** In imfinn's three-black family [Im3], B is fixed and the episode grows without bound with the distance j, while the gaps stay at 67 [P4 §8]. For that family we have since proved that the largest gap is 67 for every j, and that every interval, a maximal stretch of steps at which the run is below 22 (one for each gap), reads at most 865 distinct cells [LA]. These are statements about one family with B = 3 and use a different method (locality across two diagonal cuts and an induction over j). They will be issued as a separate note and are not part of this paper.

## Appendix A. The table

Positions h are relative to the head of the period (blank highway, rotation 0); Δ_h is the time offset inside the period; τ is the trigger time on the blank orbit; s is the turn of the exit in quarter turns to the right; "length" is the number of steps from the trigger to the certificate; ρ is the Chebyshev radius of R\*(h).

| h | position | Δ_h | τ(h) | L\*(h) | g(h) | s | length | ρ | |R\*(h)| |
|---|---|---|---|---|---|---|---|---|---|
| h0 | (2, 1) | 15 | 23,359 | 518 | 39 | 0 | 8,513 | 36 | 1,281 |
| h1 | (2, 2) | 16 | 23,360 | 1,065 | 100 | 1 | 15,739 | 34 | 1,841 |
| h2 | (1, 2) | 17 | 23,361 | 1,378 | 66 | 2 | 51,205 | 45 | 4,377 |
| h3 | (2, 0) | 20 | 23,364 | 549 | 42 | 0 | 3,720 | 19 | 685 |
| h4 | (3, 1) | 34 | 23,378 | 242 | 12 | 0 | 206 | 8 | 78 |
| h5 | (−1, −3) | 62 | 23,406 | 166 | 12 | 0 | 166 | 7 | 59 |
| h6 | (−2, −3) | 63 | 23,407 | 176 | 14 | 0 | 369 | 11 | 107 |
| h7 | (−2, −4) | 64 | 23,408 | 801 | 26 | 3 | 3,809 | 27 | 741 |
| h8 | (−2, −2) | 76 | 23,420 | 180 | 14 | 0 | 472 | 10 | 122 |
| h9 | (−3, −2) | 77 | 23,421 | 1,412 | 48 | 0 | 6,469 | 33 | 1,191 |
| h10 | (−3, −3) | 78 | 23,422 | 1,959 | 37 | 1 | 12,643 | 45 | 2,088 |
| h11 | (−1, −2) | 81 | 23,425 | 420 | 46 | 1 | 8,382 | 34 | 1,182 |
| h12 | (−2, −1) | 87 | 23,431 | 928 | 48 | 1 | 5,852 | 30 | 1,098 |
| h13 | (−1, 1) | 94 | 23,438 | 936 | 57 | 3 | 2,059 | 25 | 516 |
| h14 | (−2, 1) | 95 | 23,439 | 416 | 15 | 3 | 736 | 14 | 215 |
| h15 | (−2, 0) | 96 | 23,440 | 417 | 17 | 3 | 779 | 14 | 226 |
| h16 | (0, 0) | 0 | 23,448 | 1,465 | 38 | 1 | 6,531 | 36 | 1,224 |
| h17 | (−1, 0) | 1 | 23,449 | 946 | 36 | 1 | 7,564 | 25 | 1,108 |
| h18 | (−1, −1) | 2 | 23,450 | 220 | 19 | 3 | 725 | 11 | 187 |
| h19 | (1, 0) | 5 | 23,453 | 1,158 | 33 | 0 | 2,461 | 26 | 570 |
| h20 | (1, 1) | 6 | 23,454 | 1,471 | 56 | 0 | 32,556 | 41 | 3,366 |
| h21 | (0, 1) | 7 | 23,455 | 1,472 | 60 | 1 | 7,422 | 33 | 1,232 |

The blank orbit: certificate at step 10,136, leg start 10,092, |V₀| = 1,409, |F| = 44, v = (−2, 2), largest gap 61.

## Appendix B. Finite checks, measurements and code

**Finite checks used by the proofs.**
- The table (Section 3): `lineB_table.py`, output `out_lineB/table.json` and `out_lineB/table_cells.npz`. For each h it checks the certificate on the local board and that R\*(h) contains no erased cell, and records the quantities of Appendix A.
- The procedure (Section 4): `skeleton()` in `lineB_chain.py`. Its input is the list of black cells only.
- The window checks (Sections 6–7): `lineB_window_check.py`, output `out_lineB/window_check.json`. It defines the chain by the recursion of Section 6, checks (F1)–(F6), computes M\*, and runs the procedure for m = 1, …, M\* + p. As a cross-check, not used in the proof, it confirms the translations of Lemma 6.1 for n < 8p + 12. A separate one-off comparison confirmed that the black cells of the recursion equal those of the periodic chains of Section 8.

**Measurements** (not preregistered):
- *Random chains.* h and the leg length k (in periods) were drawn at random, and a placement was kept when the procedure passed. k ∈ [45, 70] with m = 10, 20, 40, three runs each; k ∈ [0, 70] with m = 20, four runs; k ∈ [0, 25] with m = 15, six runs (every leg shorter than LKEEP). Rejected placements failed mostly at (a\*), then K3, rarely (b\*).
- *Stray blacks.* 40 passing chains with 3 to 8 blacks; 1 to 3 extra blacks placed in five ways: inside and at the edge of a placed read set, on and beside a leg, on and beside the last band, on and beside V₀, and uniformly in the chain's bounding box. Of 1,599 configurations, 614 passed (423 with the extra blacks taken in as triggers, 191 with them never read) and 985 failed: K0 510, (b\*) 314, (a\*) 138, K3 23, (c\*) 0.
- *Window-lemma test.* Period 1: the 9 positions with no turn, k ∈ {0, 5, 10, 25, 45, 70}; period 2: the pairs whose turns add up to 0 modulo 4, k ∈ {10, 45}. 196 patterns; 194 satisfied (F1)–(F6); 138 passed for m ≤ M\* + p; all 138 passed for m = 1, …, 40.

Scripts:
- random and periodic chains: `lineB_chain.py`;
- stray blacks: `lineB_bystander.py`;
- the earlier window measurement: `lineB_window.py` [LB §11.3];
- the test of the window lemma: `lineB_window_refute.py`.

**Code and data.** All code is in `paper6/` of https://github.com/To-marigi/langtons-ant-highway, run from the repository root (Python 3 with NumPy and Numba). It imports `b1check.py` and `island_lemma.py` (in `paper4/`, published with [P4]) and `fate_confirm.py` (the table ℒ₁₀, repository root). The result files `out_lineB/` are in `paper6/out_lineB/` of the code repository and in the supplementary material. They include `episodes.npz`, a copy of the output of `paper4/b1episodes.py` [P4], which `lineB_table.py` reads to compare the events with the base orbits of the B = 1 proof. The scripts were written in `paper4/` of the working copy; for publication four lines were changed: the result folder in `lineB_chain.py` and in `lineB_table.py`, and the place of `episodes.npz` in `lineB_table.py`, now point to `paper6/out_lineB/` (one line each), and `lineB_window_refute.py` puts `paper6/` instead of `paper4/` on the import path (one line).

## Appendix C. Sources and references

**Internal sources** (supplementary material):
- [LB] `lineB-conditions-20261215.md`: the table (§2), the procedure (§3), measurements (§9), the window lemma (§11, §13) and the proof of Theorem 5.1 (§12). The proofs of §12 and §13 were audited on 2026-12-15 and 2026-12-17. In the supplementary material.
- [LA] `lineA-imfinn-induct-20261215.md`, `lineA-imfinn-interval-20261215.md`: the largest gap 67 and the interval spread 865 of imfinn's family. In the supplementary material.
- From the supplementary material of [P4]: [B1] `b1-proof-notes.md`; [TX] `targetX-notes.md`.

**References** (all unrefereed unless a venue is given):
- [Im2] imfinn, Every Langton's ant start with at most two black cells reaches a translating period-104 highway, https://github.com/imfinn/langton-two-black (first published 2026-10-05).
- [Im3] imfinn, A long detour from three black cells, same repository, `positive_speed/WAVE.md` (commit d886683, 2026-12-09).
- [Ke1] H. Ke, Every One-Black-Cell Langton Ant Reaches the Period-104 Highway: A Lean-Checked Proof, v0.2.2 (2026-10-31; first version 2026-08-24), doi:10.5281/zenodo.23844645.
- [Ke2] H. Ke, Local Factor Rigidity and Mass–Defect Bounds for Langton's Ant, v0.1.1 (2026), doi:10.5281/zenodo.23675965.
- [Ks] J. Kersh, Langton's ant on a solid bar: every bar at most four cells thick leads to the highway, v1.0 (2026-10-25), https://github.com/joshkersh2000-wq/Solid-bars-langtons-ant.
- [L] C. G. Langton, Studying artificial life with cellular automata, *Physica D* 22(1–3) (1986) 120–149, doi:10.1016/0167-2789(86)90237-X.
- [P4] K. Osaki, Gaps before the highway: a bound for one black cell and the limits of episode-based targets in Langton's ant, v1.0.0 (2026-12-14), preprint, doi:10.5281/zenodo.25191878.
- [P5] K. Osaki, Capture of Langton's ant by a vertical line of black cells, for every column and every length, v1.0.0 (2026-12-15), preprint, doi:10.5281/zenodo.25234111.
