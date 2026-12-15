# Capture of Langton's ant by a vertical line of black cells, for every column and every length

*Kenichi Osaki (ORCID 0009-0003-9256-7089)*

*Version 1.0.0, 2026-12-15.*

*Sources. Bracketed keys [LC] and [LF] name working notes in the supplementary material, and [F1] a note in the supplementary material of [P4]; Appendix C lists them, and they are in Japanese. Every claim carries one grade: **[proved]**, **[measured]** (a computation that is not part of a proof), or **[outlook]** (Section 10 only). Code and result files are listed in Section 8.*

## Abstract

Let L(d, m) be the configuration with black cells (d, y), y = −1, 0, …, m − 2: a vertical line of m cells in column d, whose north end is at row −1. The ant starts at the origin facing north, and the rest of the plane is white. We prove that for every integer d and every m ≥ 1 the ant is captured: from some step on, it follows a period-104 highway forever.

Parts of this were known. One black cell is covered by Ke's theorem and two by imfinn's. For d = 0 and m ≥ 2 the ant starts on the line, which Kersh's theorem on solid segments covers. The cases not covered by these results are d ≠ 0 and m ≥ 3, where the ant starts off the line; Kersh lists that case as not covered.

The proof has two sides.

- **Near side, d ≥ −27.** For each d from −27 to 40 and each parity of m, a computer check builds an induction on m from a base m0 (Theorem 3.1). For d ≥ 30 the ant never reads the line (Lemma 3.2).
- **Far side, d ≤ −28.** The blank orbit reaches column d already on its highway. Its state at that moment is the same for every d of one parity, up to translation. A half-plane reduction turns the rest of the orbit into a two-parameter family Q(a, b), where a and b are the lengths of the line above and below the row first hit. A two-band insertion lemma covers all large a and b from four finite bases. The line is never read when b ≤ −1. Finitely many columns and one-parameter edge families close the rest.

The lemmas are proved by hand, the finite checks are done by computer, and nothing is formally verified.

## 1. Introduction

Langton's ant [L] moves on the square grid. On a white cell it turns right, on a black cell it turns left; it then flips the colour of the cell and steps forward. From the all-white plane it wanders for about 10⁴ steps and then builds the *highway*, a period-104 motion that drifts diagonally by two cells per period. The *highway conjecture* says that the ant reaches a highway from every finite initial colouring. It is open.

Proofs of capture exist for a few infinite classes:

- one initial black cell, at any position and heading (Ke [Ke1]);
- at most two black cells (imfinn [Im2]);
- solid bars up to four cells thick with the ant on the bar (Kersh [Ks]);
- families built for the purpose, with affine onset times, by Ke, as reported in [Ks] §1 from records of Ke that are not public.

This paper treats the vertical line of every length in every column, with the ant at a fixed position and heading, outside or on the line.

> **Theorem 1.1** [proved, with finite checks by computer]. For an integer d and m ≥ 1, let L(d, m) be the configuration whose black cells are (d, y), y = −1, 0, …, m − 2, with the ant at the origin facing north. For every integer d and every m ≥ 1, the orbit of L(d, m) is captured: from some step on, it follows a period-104 highway that moves by (±2, ±2) per period, and never leaves it.

Three further facts come out of the proof:

- If d ≤ −28 and m ≤ −d − 27, the ant never reads the line and its orbit is the blank orbit (Lemma 6.1).
- For d ≥ 30 the same holds for every m (Lemma 3.2).
- For −27 ≤ d ≤ 40, the step at which the highway starts is affine in m along each parity class of m above a base m0 (Theorem 3.1).

**What was known.** Parts of Theorem 1.1 are covered by earlier results (all unrefereed, and not audited by us):

- for m = 1, L(d, 1) has one black cell [Ke1];
- for m = 2 it has two [Im2];
- for d = 0 and m ≥ 2 the ant starts on the line, which Kersh's Theorem 1 covers for every cell of the segment and every heading [Ks].

The cases not covered by these results are d ≠ 0 and m ≥ 3, where the ant starts off the line. Kersh's statements all place the ant on the pattern, and §7 of [Ks] lists "the ant off the pattern" first among the cases "Not covered" [Ks].

**Relation to paper 4.** L(2, m) and L(0, m) are the configurations of Theorems 4.1 and 4.2 of [P4]. There we counted the new cells of one gap before the highway, for even m. Here we prove capture for every m. The translation and insertion lemmas of [P4] §4.1 are the main tools of this paper too.

**Method.** A *certificate* is one period of the orbit that satisfies the hypotheses of a translation lemma with infinitely many repetitions (Corollary 2.4). It proves that the highway, once found, never breaks. Each family of configurations is handled by induction on a length: inserting two rows into a periodic band of the orbit lengthens the line by two cells and the orbit by one period in each stage that crosses the band. A computer checks the hypotheses of the induction at one base configuration per class, and the induction carries them to all lengths.

**Organisation.**
- Section 2 fixes the conventions and states the certificate criterion.
- Section 3 proves the near side d ≥ −27.
- Sections 4–7 prove the far side d ≤ −28:
  - Section 4: the reduction to Q(a, b);
  - Section 5: the two-band induction;
  - Section 6: the unread line;
  - Section 7: the edges, the finite columns and the coverage.
- Section 8 lists the code and the checks outside the proofs.
- Section 9 states the limits.
- Section 10 is an outlook.

## 2. Setup and the certificate criterion

**Rule and coordinates.**
- The ant starts at the origin facing north. At each step t = 0, 1, 2, … it reads the colour of its cell, turns (right on white, left on black), flips the cell and moves one cell forward.
- Cells are (x, y) with x increasing to the east and **y increasing to the south**, so north is (0, −1).
- L(d, m) has black cells (d, y), y = −1, …, m − 2, in column d. Its north end is at row −1 for every m.

**Windows, runs and capture** (as in [P4] §2).
- The *window* at step t ≥ 9 is the sequence of the ten turns at steps t − 9, …, t.
- A window is *legal* if it occurs in the turn word of the standard highway. The legal windows form a set of 84 words [Ke2].
- The *run* at step t is the number of steps since the latest illegal window.
- *Capture* means that from some step on the run never ends.

**State.** The state at step t consists of:
- the board colours;
- the set of visited cells;
- the set of initial blacks not yet read;
- the ant's position and heading;
- the current window;
- the run.

The *state of a cell* is its colour, whether it has been visited, and whether it is an unread initial black.

**Translation and insertion lemmas.**
- Lemma 2.1, the translation lemma [proved; [P4] §4.1, [F1] §2]. Let a < b = a + P, let p be the displacement over [a, b), R the set of cells visited in [a, b), and Φ = (R + p) ∖ R. Assume:
  1. for every z ∈ R, the state of z + p at time b equals the state of z at time a;
  2. for every f ∈ Φ and every i ≥ 1, f + i·p ∉ R; and for j = 1, …, J, the state of f + j·p at time a equals the state of f at time a;
  3. the heading, the window and the run phase at time b equal those at time a.

  Then for n = 0, 1, …, J, the orbit on [a + nP, a + (n + 1)P) is the orbit on [a, b) translated by n·p.
- Lemma 2.2, the insertion lemma [proved; [P4] §4.1, [F1] §3]. Let σ cut the plane below a row Y and insert two rows: σf(x, y) = f(x, y) for y ≤ Y and f(x, y − 2) for y > Y, applied to every component of a cell's state. Suppose the orbit of a configuration E:
  - (a) enters a band of rows around Y only during periodic stages of Lemma 2.1;
  - (b) has, at the start of each such stage, a state on the band that is periodic under Δ = (0, 2);
  - (c) satisfies assumptions 1 and 3 of Lemma 2.1 for one period inside the band.

  Then the orbit of σ(E) is the orbit of E with one more period inserted in each stage, and corresponding states are related by σ.

The proofs are in [P4] §4.1 and, in full, in [F1] §2–3.

> **Lemma 2.3** (J = ∞) [proved]. If assumptions 1 and 3 of Lemma 2.1 hold, and assumption 2 holds for every j ≥ 1, then for every n ≥ 0 the orbit on [a + nP, a + (n + 1)P) is the orbit on [a, b) translated by n·p.

*Proof.* The proof of Lemma 2.1 is an induction on n. Let H_n say: for every z ∈ R + n·p, the state of z + p at time a + (n + 1)P equals the state of z at time a + nP.
- H_n implies that period n is the translate of period 0. The ant reads one cell per step, and the colours it reads are fixed by H_{n−1} (by assumption 1 when n = 0) and by the writes earlier in the same period.
- To prove H_{n+1}, write y ∈ R + (n + 1)·p as y = r + (n + 1)·p with r ∈ R.
  - If r + p ∈ R, the final state of y + p is the translate of the change of r + (n + 1)·p in period n.
  - If f = r + p ∈ Φ, the cells f + (n + 1)·p and f + (n + 2)·p are written in no earlier period, since otherwise f + i·p ∈ R for some i ≥ 1. They keep their states at time a, which are equal by assumption 2 with j = n + 1 and j = n + 2.

The step from n to n + 1 uses assumption 2 only for j ≤ n + 2. With every j available, the induction runs for every n. ∎

> **Corollary 2.4** (highway certificate) [proved]. Suppose a period [a, a + 104) satisfies the hypotheses of Lemma 2.3 with p = (±2, ±2), and every window in the period is legal. Then every window after time a is legal, and the run never ends: the orbit is captured.

*Proof.* By Lemma 2.3 the turns from time a on repeat with period 104. By assumption 3, the window at time a + 104 equals the window at time a. Together these give that, for every t ≥ a + 104, the window at t equals the window at t − 104. So every window from time a on is one of the windows at times a, …, a + 103, and all of these are legal. ∎

**Checking assumption 2 for every j.** At time a, the visited cells and the initial blacks form a finite set K. Let s = p/2. A cell z with s·z larger than the maximum of s·w over w ∈ K ∪ R is unvisited, white and not an initial black. So each ray f + j·p (f ∈ Φ) needs to be checked only until it passes that maximum. Every certificate in this paper is checked this way.

**The blank orbit** [proved, by computation from the empty configuration; [LF] §0, §7]:
- Its highway run starts at t0 = 9985.
- The 104 steps from a\* = 10083 = t0 + 98 form a certificate, with p = (−2, 2): each period moves the ant two cells west and two cells south.
- Up to time a\* + 104, the cells visited have x between −21 and 29, and rows between −22 and 22. Before a\* the ant's x is at least −19.

## 3. The near side (d ≥ −27)

> **Theorem 3.1** [proved, with finite checks by computer; [LC] §0–4]. For each d = −27, …, 40 and each parity of m (136 classes), L(d, m) is captured for every m ≥ 1 of that parity. Above a base m0 of the class, the step t0(m) at which the highway starts satisfies t0(m + 2) − t0(m) = P_cross. Its start position moves by (0, 0) or (0, 2), and its direction is the same for every m.

The proof is by a checker, `line_capture_proof.py`, that builds the induction class by class.

- **Insertion classes** (102 classes). The checker finds the smallest base m0 ≥ 8 of the class for which items A–F below hold. Lemma 2.2 then carries the base to every m ≥ m0 of the class.
- **Tail classes** (34 classes). There are no stages: m → m + 2 only adds two cells at the south end of the line, which the orbit never reads before its certificate and which no certificate ray meets. Then t0 does not depend on m above m0.
- **Small m.** Every m below the base, and up to m0 + 20, is checked directly by a certificate.

**What the checker checks for an insertion class** [LC] §2:
- **A, stages.** Maximal stretches of the orbit in which, after P steps, the position moves by (0, ±2) with the same heading (P ≤ 120, at least three periods).
- **B, the band** (Lemma 2.2 (a)). Every step outside the stages, up to the end of the certificate period, reads rows outside a band of at least 12 rows inside the line, at least 3 rows from the band's edges. Every stage either reads no row of the band or crosses it.
- **C** (Lemma 2.2 (c)). For each crossing stage, one period across the middle row Y of the band satisfies assumptions 1 and 3 of Lemma 2.1, and its forward rays avoid R.
- **D** (Lemma 2.2 (b)). At the start of each stage, the band is Δ-periodic on the whole x range of the orbit.
- **E, the certificate.** Corollary 2.4 holds for a period k periods after the start of the run (k = 10, 20, 40), at one of the 104 phases.
- **F, transfer to all m.** Every cell the certificate uses lies on one side of the band. Every ray from Φ avoids the band and the far side of the band, checked with the monotonicity of the ray's x along the direction of travel. The far side moves away from the certificate as m grows, so the check at m0 holds for all m ≥ m0.

A legal run of 2,000 steps is used only to look for the certificate. In some classes a highway forms, later meets the line and breaks (d = −20, 17, 20 for some m; the same happens at d = −36 and −35, among the finite columns of Section 7). When E fails on a run, the checker retries on the next run, up to four times. E is sound, so an apparent run cannot pass by mistake.

*Proof of Theorem 3.1.*
- For m below m0 the direct certificates apply.
- For an insertion class and m ≥ m0: if L(d, m) has properties A–D, Lemma 2.2 gives the orbit of L(d, m + 2) as that of L(d, m) with one period inserted in each crossing stage. The motion outside the stages and the non-crossing stages stay outside the band, unchanged under σ. Properties A–D pass to L(d, m + 2).
- The certificate period lies outside the stages, and its cells lie on one side of the band. The state on that side is unchanged by σ, or shifted as a whole by Δ. By F, no ray meets a visited cell or an unread black of the far side for any m. Beyond the ray's cut-off every cell is unvisited and white. So the same certificate holds for L(d, m + 2) at the corresponding time.
- For a tail class, the orbit and the certificate do not depend on m above m0. ∎

The table of the 136 classes is in Appendix A. The bases m0 lie between 8 and 119.

> **Lemma 3.2** (d ≥ 30) [proved, with a finite check; [LC] §2]. For every d ≥ 30 and every m ≥ 1, the ant never reads the line, and the orbit of L(d, m) is the blank orbit; it is captured.

*Proof.* Take the blank orbit, its run start t0 = 9985 at (−15, −8), and its certificate period [a\*, a\* + 104) of Section 2, with drift (−2, 2). Up to the end of that period, the ant's x is at most 29. The certificate's cells (R, R + p, Φ) have x at most −16, and Φ has x at most −19. For d ≥ 30, the orbit therefore meets no cell of the line up to that time, and agrees with the blank orbit. The rays move towards smaller x, so they meet no cell with x ≥ 30. Corollary 2.4 applies. ∎

> **Corollary 3.3** [proved]. L(d, m) is captured for every d ≥ −27 and every m ≥ 1.

It follows from Theorem 3.1 for −27 ≤ d ≤ 29 and Lemma 3.2 for d ≥ 30. For d = 30, …, 40 both apply.

## 4. Reduction for the far side

For d ≤ −28 the blank orbit reaches column d only after it is already on its highway. This section reduces the rest of the orbit to a configuration that does not depend on d.

**Definitions** [LF] §0.
- t_hit(d) is the first step at which the blank orbit visits column d, and (d, h(d)) is the cell it visits then.
- Before t_hit(d) no cell of the line is read, since the line lies in column d. So up to t_hit(d), the orbit of L(d, m) is the blank orbit, whatever m is.
- a = h(d) + 1 is the number of cells of the line above the row h(d), and b = m − 1 − h(d) is the number in that row and below. The line occupies rows h(d) − a to h(d) + b − 1, that is, −1 to m − 2.
- By Lemma 6.1 below, h(d) = −d − 27 for d ≤ −22. So a = −d − 26 and b = m + d + 26.
- H_X(d) is the half-plane x ≤ d + X, for a fixed X ≥ 0.

> **Lemma 4.1** (uniformity at the hit) [proved, with a finite check; [LF] §1]. Assume (U1): d + X ≤ −22. Then H_X(d) contains no cell visited by the blank orbit up to time a\* + 104. If d and d − 2 both satisfy (U1), then:
> - (U-a) t_hit(d − 2) = t_hit(d) + 104, and the hit cell moves by p = (−2, 2). In particular h(d − 2) = h(d) + 2.
> - (U-b) For every w ∈ H_X(d), the colour and visited flag of w + p at time t_hit(d − 2) are those of w at time t_hit(d).
> - (U-c) The heading and the window at t_hit are the same for d − 2 and d, and there is no illegal window in the previous 99 steps in either case.

*Proof.*
- Let T_w be the set of times at which the blank orbit visits w ∈ H_X(d). By (U1), T_w ⊂ [a\* + 104, ∞), and the same holds for w + p ∈ H_X(d − 2).
- For t ≥ a\* + 104, pos(t) = pos(t − 104) + p with t − 104 ≥ a\*. So w + p is visited exactly at the times T_w + 104, and conversely.
- A colour is the parity of the number of visits, so (U-b) holds.
- Column d − 2 lies in H_X(d − 2), since X ≥ 0. Its first visit is therefore 104 steps after the first visit of column d, at the translated cell. This is (U-a).
- (U-c) follows from the period 104 of heading and window for t ≥ a\*, and from the absence of illegal windows after t0. ∎

So one computation at a base column D records, for every d ≤ D of the same parity that satisfies (U1):
- the trail F: the contents of H_X(d) at t_hit(d), relative to the hit cell;
- the ant's state s: its heading on arrival at the hit cell, the window of the previous ten turns, and no illegal window in the last 99 steps.

> **Lemma 4.2** (rows outside the half-plane) [proved; [LF] §1]. Let Y_out(d) be the largest relative row (row minus h(d)) of a cell outside H_X(d) that the blank orbit visits before t_hit(d). If D satisfies (U1), then for every d ≤ D of the same parity, Y_out(d) ≤ Ŷ(D) := max(Y_out(D), 22 − h(D)).

*Proof.* Let w lie outside H_X(d − 2) and be visited at a time t < t_hit(d − 2).
- If t ≥ a\* + 104, then w − p is visited at t − 104 ∈ [a\*, t_hit(d)). It lies outside H_X(d), and its relative row equals that of w, since h(d − 2) = h(d) + 2. So that relative row is at most Y_out(d).
- If t < a\* + 104, the row of w is at most 22. So its relative row is at most 22 − h(d − 2) < 22 − h(D).

So Y_out(d − 2) ≤ max(Y_out(d), 22 − h(D)), and induction from d = D gives the claim. ∎

**The reduced configuration** [LF] §2. Q_X(a, b) places the hit cell at the origin and contains:
- the line: black, unread cells (0, r), r = −a, …, b − 1;
- the trail F, with its colours and visited flags;
- every other cell white and unvisited;
- the ant at the origin in state s, *before* it reads the origin.

> **Lemma 4.3** (half-plane reduction) [proved; [LF] §2]. Let L(d, m) satisfy:
> - (T1) d satisfies (U1) and d ≤ D, where Ŷ(D) has been computed. The sign of b is not restricted.
> - (T2) The orbit of Q_X(a, b) stays in x ≤ X from time 0 to the end T_Q of a certificate period.
> - (T3) That period [τ, τ + 104) is a certificate of Q_X(a, b) (Corollary 2.4), with Φ in x ≤ X.
> - (T4) The forward rays f + j·p′ (f ∈ Φ, j ≥ 1, p′ the drift of the certificate) meet no non-white cell of L(d, m) outside H_X. This holds in either of two cases:
>   - (T4-a) the x component of p′ is −2, so rays from Φ ⊂ H_X stay in H_X;
>   - (T4-b) the y component of p′ is +2 and every row of Φ, relative to the hit cell, exceeds Ŷ(D). By Lemma 4.2 the non-white cells outside H_X have relative rows at most Ŷ(D), and these rays only go to larger rows.
>
> Then from time t_hit on, the orbit of L(d, m) is the orbit of Q_X(a, b), translated by (d, h(d)) and shifted in time by t_hit, up to T_Q. L(d, m) is captured.

The drift p′ = (2, −2) (north-east) is not covered by this lemma, since its rays head towards the trail and the debris.

*Proof.*
- At time t_hit, the state of L(d, m) on H_X(d) equals the translate of Q_X(a, b). Before t_hit the orbit is the blank orbit and reads no cell of the line. Lemma 4.1 then fixes the contents of H_X(d).
- The ant reads only its own cell. Two configurations that agree on H_X, one of which has an orbit inside H_X, have the same orbit and keep agreeing on H_X (induction on time). By (T2) this holds up to T_Q.
- The certificate looks at finitely many cells. R lies in the orbit, so in H_X. R + p′ is the next period of the orbit, also in H_X. Φ lies in H_X by (T3). So these cells have the same states in L and in Q.
- The rays see the same states as in Q while they are in H_X. Outside H_X they meet no non-white cell of L, by (T4). So Corollary 2.4 holds for L too. ∎

**Families and constants** [proved, by computation; [LF] §3, §7]. The checker `line_farleft_q.py` computes the premises from the blank orbit.

| family | parity of d | X | (U1) holds for | trail F | rows of F (relative) | Ŷ(D) or Y_out(D) |
|---|---|---|---|---|---|---|
| E | even | 17 | d ≤ −40 | 177 cells | −18 to 5 | Ŷ(−40) = 9 |
| O | odd | 17 | d ≤ −39 | 169 cells | −18 to 4 | Ŷ(−39) = 10 |
| O′ | odd | 55 | d ≤ −77 | 587 cells | −56 to 4 | Y_out(−77) = −28 |

- The ant's state s, as stored by the checker: heading code 3 in all three families; window code 969 for E and 485 for O and O′.
- [measured] An independent naive simulation, written separately from the checker, confirmed the conclusions of Lemma 4.1 for every odd and even d from −39 to −151 (X = 17) and from −77 to −151 (X = 55). It found no failure [LF] §7.
- X must exceed how far right the orbit of Q goes back. X = 17 suffices except for odd d with b = 2, 4, 6, 8, 12, 14, 20, which need X = 55 (Section 7).

## 5. The two-band induction

Lemma 4.3 handles one pair (a, b) at a time. To cover all large a and b at once, we insert rows in two bands: one in the part of the line above the trail (a grows), one below it (b grows).

**Setting** [LF] §8.
- Take a base Q0 = Q_X(a0, b0) and two bands of rows:
  - U = rows u0..u1, with −a0 < u0 and u1 < (top row of F), so U lies above the trail;
  - W = rows w0..w1, with max(bottom row of F, 0) < w0 and w1 < b0 − 1.

  So the trail and the origin lie strictly between the bands.
- The map ι_{i,j} moves the rows above a row Y_U of U up by 2i, and the rows below a row Y_W of W down by 2j. It fills the new rows with the band's period Δ = (0, 2).
- ι_{i,j} maps Q(a0, b0) to Q(a0 + 2i, b0 + 2j). The trail and the origin do not move.

> **Lemma 5.1** (insertion in two bands) [proved; [LF] §8]. Suppose that on the orbit of Q0, up to the end of its certificate period:
> - (I²-1) the hypotheses of Lemma 2.2 hold for the band U, and every stage either crosses U or reads no row of U;
> - (I²-2) the same holds for W;
> - (I²-3) stages crossing U read no row of W, and stages crossing W read no row of U;
> - (I²-4) the certificate core (R, R + p′, Φ) lies in one of the three regions: above U, between the bands, or below W;
> - (I²-5) the forward rays meet no part outside the core's region (the bands' contents and the far sides), checked for each band as in item F of Section 3.
>
> Then for all i, j ≥ 0, the orbit of Q(a0 + 2i, b0 + 2j) up to its certificate period is the orbit of Q0 with i periods inserted in each stage crossing U and j periods in each stage crossing W. The certificate is carried by ι_{i,j}. Conditions (T2) and (T3) of Lemma 4.3 hold for all (i, j) if they hold for Q0.

*Proof.*
1. **j insertions in W.** By (I²-2), Lemma 2.2 applies j times to the band W. The orbit of Q(a0, b0 + 2j) is that of Q0 with each W-crossing stage lengthened by j periods. Corresponding states are related by ι_{0,j}.
2. **The hypotheses for U still hold in Q(a0, b0 + 2j).** Every step of the new orbit is either the image of a step of Q0, or a step of an inserted period of a W-crossing stage.
   - Images of steps of Q0: rows above Y_W are not moved by ι_{0,j}. Rows below Y_W move down by 2j, but they lie below W and so outside U. So the steps outside the stages read no row of U, and every stage crosses U or reads none of its rows, as in Q0.
   - Inserted periods: each is a period of a W-crossing stage shifted by a multiple of (0, ±2). By (I²-3) that stage reads no row of U, so the inserted period reads none either.
   - Stages crossing U read no row of W (I²-3), so ι_{0,j} does not change their shape or period. Hypothesis (c) of Lemma 2.2, with the forward rays, depends only on finitely many cells inside such a stage, and holds as in Q0.
   - Hypothesis (b): the rows of U are not moved by ι_{0,j}, so the contents of U at corresponding times are those of Q0.
3. **i insertions in U.** By step 2, Lemma 2.2 applies i times to the band U. The orbit of Q(a0 + 2i, b0 + 2j) is the previous one with each U-crossing stage lengthened by i periods.
4. **The certificate.** The certificate period of Q0 is mapped by ι_{i,j} to a period of Q(a0 + 2i, b0 + 2j).
   - By (I²-4) the core lies in one region and is translated as a whole. Assumptions 1 and 3 of Lemma 2.1, the legality of the windows, and the fact that Φ is unvisited and white are preserved, because corresponding cells have the same states.
   - The rays see the same cells as in Q0 where they move with the core (checked in Q0, by (T3)). Where they move relative to the core (the bands' contents and the far sides), they meet nothing by (I²-5). The inserted rows are copies of band rows, so the x ranges of the band rows and of the far rows do not change, and the x of a ray is monotone along it.
5. **(T2) and (T3).** An inserted period is a period shifted in y, so the x range of the orbit does not change, and (T2) holds. (T3) holds by step 4, and the x values of Φ do not change. ∎

**How (T4) carries over.**
- (T4-a) depends on the x values of Φ, which do not change.
- (T4-b) depends on the rows of Φ:
  - if the core lies between the bands, the rows of Φ do not change;
  - if it lies below W, they only grow;
  - if it lies above U and p′ = (2, 2), large i can bring the rows of Φ down to Ŷ(D) or below. Lemma 5.1 does not cover this case.

So a base passes only if (T4-a) holds or the core is not above U.

> **Proposition 5.2** (the four bases) [proved, with finite checks by computer; [LF] §9]. With X = 17, the hypotheses of Lemma 5.1, (T1)–(T4) and the transfer of (T4) hold at the following bases.

| family | parity of b | base (a0, b0) | covers | P_U | P_W | core | certificate drift |
|---|---|---|---|---|---|---|---|
| E | even | (40, 32) | even d ≤ −66, even b ≥ 32 | 56 | 64 | between the bands | (−2, 2) |
| E | odd | (40, 33) | even d ≤ −66, odd b ≥ 33 | 56 | 56 | between the bands | (−2, 2) |
| O | odd | (49, 31) | odd d ≤ −75, odd b ≥ 31 | 28 | 24 | above U | (−2, 2), T4-a |
| O | even | (45, 44) | odd d ≤ −71, even b ≥ 44 | 132 | 136 | above U | (−2, −2), T4-a |

- Here a = −d − 26, so a0 = 40, 49, 45 correspond to d = −66, −75, −71. m = a + b.
- P_U and P_W are the sums of the periods of the stages crossing U and W. They predict t0(a0 + 2i, b0 + 2j) = t0(a0, b0) + i·P_U + j·P_W.
- The case Lemma 5.1 leaves out, a core above U with drift (2, 2), occurs neither at these four bases nor in the edge families of Section 7.
- Each base is the smallest found by a search that first raises b0 and then lowers a0. With the same checks, E at (40, 30) fails because W is too narrow, and O at a0 = 41 fails because no band U can be placed: the rows read outside the stages reach almost to the top of the line.

**What the checker checks at a base** (`line_farleft_q.py base2`):
- the base corresponds to a column of the family (a0 at least the base column's a, with even difference);
- Lemma 4.3 at the base;
- the stages, and the bands U and W: rows at distance at least 3 from every row read outside the stages, width at least 12;
- for each band: the classification of stages, C and D;
- (I²-3), (I²-4), and (I²-5) for each band;
- the transfer of (T4).

## 6. The unread line (b ≤ −1)

> **Lemma 6.1** [proved, with a finite check; [LF] §10]. If d ≤ −28 and b ≤ −1 (that is, m ≤ −d − 27), the orbit of L(d, m) is the blank orbit forever. The line is never read, and the ant is captured by the highway that starts at t0 = 9985. Conversely, if b ≥ 0 the line is read. For every d ≤ −22, the first row of column d visited by the blank orbit is h(d) = −d − 27.

**Finite checks** (`line_farleft_q.py never_read`):
- (N1) In the blank orbit, the period from a\* = 10083 satisfies Corollary 2.4, rays included.
- (N2) Every position in that period has x ≥ −21, and every position before a\* has x ≥ −19.
- (N3) For the positions (x, y) of that period, split by the parity of x, the minimum of x + y is −28 for both parities.
- (N4) For each parity, at a position s\* of the period that minimises s + 52·x(s), x(s\*) + y(s\*) = −27. The value does not depend on the parity, and it is the same at every minimising position.

*Proof.*
- By (N1), pos(t + 104) = pos(t) + (−2, 2) for t ≥ a\*. So every position after a\* is pos(s) + k·(−2, 2) with s ∈ [a\*, a\* + 104) and k ≥ 0.
- For d ≤ −22, (N2) shows that column d is not visited before a\*, and that every position of the period has x > d.
- So column d is visited when x(s) − 2k = d, at row y(s) + 2k = (x(s) + y(s)) − d. By (N3), the top row visited in column d is −28 − d.
- The line occupies rows −1 to m − 2 of column d. For d ≤ −28 we have −28 − d ≥ 0. So the line is never read exactly when m − 2 < −28 − d, that is, m ≤ −d − 27.
- *Converse.* If m ≥ −d − 26 (b ≥ 0), the top row −28 − d satisfies −1 ≤ −28 − d ≤ m − 2 and lies in the line. The orbit agrees with the blank orbit until the line is first read. So the ant reads the line at the latest when it visits (d, −28 − d).
- While the line is unread, the ant reads the same colours as in the blank orbit (induction on time). So if it is never read, the orbit is the blank orbit forever.
- *The first row.* Column d is visited at the times s + 104·(x(s) − d)/2 = (s + 52·x(s)) − 52·d. The first visit comes from a minimiser s\* of s + 52·x(s). By (N4) its row is x(s\*) + y(s\*) − d = −27 − d.
- Since h(d) = −d − 27, m ≤ −d − 27 is the same as b = m − 1 − h(d) ≤ −1. ∎

[measured] As a check outside the proof, a direct simulation gave:
- h(d) = −d − 27 for d = −22 to −200;
- top row h(d) − 1 for d = −22 to −149.

In the scan records for d ≤ −28 (6,064 orbits, of which 558 have b ≤ −1), whether the line is read agrees with b ≥ 0 in every case.

## 7. Edges, finite d, and coverage

Lemma 5.1 covers a ≥ a0 and b ≥ b0. Three regions remain:
- a < a0, that is, finitely many columns d;
- b < b0 with a ≥ a0;
- b ≤ −1, which Lemma 6.1 covers.

**Finite d.**

> **Proposition 7.1** [proved, with finite checks by computer; [LF] §11]. For the following 86 classes (column d, parity of m), L(d, m) is captured for every m ≥ 1 of the class:
> - even d = −28, …, −64, both parities of m;
> - odd d = −29, …, −73 with m even (b odd);
> - odd d = −29, …, −77 with m odd (b even).

*Proof.* Each class is proved by the checker of Section 3, unchanged (`line_capture_proof.prove_class`), with the proof of Theorem 3.1. All 86 classes are insertion classes. Their bases m0 lie between 46 and 129. ∎

The table is in Appendix B.

**Edges b < b0.** For b < b0 we use Lemma 5.1 with the upper band U only. This is a one-parameter family in a for each fixed b, with base a0(b). The checks are those of Section 5 without the terms for W. Pairs from the lowest a of the range up to a0(b) − 2 are checked one by one with Lemma 4.3.

> **Proposition 7.2** [proved, with finite checks by computer; [LF] §11]. For each row of the table, Q(a, b) satisfies Lemma 4.3 for every a ≥ a0(b) of the class (and for the single pairs listed), so the corresponding L(d, m) are captured.

| family | b | X | a0(b) | pairs checked one by one with Lemma 4.3 |
|---|---|---|---|---|
| even d | 0 to 31 (all) | 17 | 40 for all | none |
| odd d, b odd | 1 to 29 | 17 | 49 for all | none |
| odd d, b even | 0, 10, 16, 18, 22 to 42 | 17 | 45 for all | none |
| odd d, b even | 2, 4, 6, 8, 12, 14, 20 | 55 | 107, 87, 99, 79, 83, 81, 85 | 132 pairs with a = 51 to a0(b) − 2; 131 pass |

- By (U1), the X = 55 families can be used only for a ≥ 51 (d ≤ −77).
- The pair that fails, (a, b) = (51, 2), has a north-east certificate, outside (T4). It is covered as finite d (d = −77, m odd).
- So are odd d with b even and a = 45, 47, 49 (d = −71, −73, −75). This is why the finite range for odd d with m odd extends to −77.
- In the families whose core lies above U, every certificate drifts west (T4-a). Where the core lies below U, the drift (2, 2) is also carried, by (T4-b), since the rows of Φ do not change.

**Coverage.**

> **Proposition 7.3** [proved, with a finite check; [LF] §11]. Every (d, m) with d ≤ −28 and m ≥ 1 is covered by one of: Lemma 6.1 (b ≤ −1), Proposition 7.1, Proposition 5.2, the edge families of Proposition 7.2, or a single pair of Proposition 7.2.

*Proof.*
- The script `line_farleft_cover.py` assigns a source to every (d, m) with −1000 ≤ d ≤ −28 and 1 ≤ m < −d + 400, in this order: Lemma 6.1, finite d, two-band base, edge family, single pair. It found no pair without a source.
- The 888,349 pairs split as:
  - Lemma 6.1: 473,851;
  - finite d: 18,318;
  - two bands: 364,117;
  - edge families: 31,938;
  - single pairs: 125. Of the 131 single pairs that pass, 6 lie at d = −77 and are counted under finite d.
- *Beyond the window.* Write a = −d − 26 and b = m + d + 26. The window reaches a = 974 and b = 425. The source of a pair depends on (d, m) only through the following:
  - the sign of b;
  - for the finite columns, d and the parity of m;
  - otherwise, the parities, and whether a and b exceed thresholds. These thresholds are the bases a0 and b0 of Proposition 5.2, with b0 ≤ 44, and the a0(b) and single pairs of Proposition 7.2, all at a ≤ 107. The script asserts these bounds.
- Every proof involved extends without limit in a, and the two-band bases also in b. So:
  - a pair with a > 974 has the source of the pair with the same b and the same parities at a = 974 or 973;
  - a pair with b > 425 has either a two-band base (a ≥ a0) or a finite column. In the second case its source is fixed by d and the parity of m, which the window already checks. ∎

**Proof of Theorem 1.1.**
- d ≥ −27: Corollary 3.3 (Section 3).
- d ≤ −28 and b ≤ −1: Lemma 6.1 (Section 6).
- d ≤ −28 and b ≥ 0: Proposition 7.3, using Lemma 4.3 (Section 4), Lemma 5.1 and Proposition 5.2 (Section 5), and Propositions 7.1 and 7.2.

Sections 3, 5, 6 and 7, with the reduction of Section 4, cover every d and every m ≥ 1. ∎

## 8. Reproducibility

**Code** (in `paper5/` of https://github.com/To-marigi/langtons-ant-highway; Python 3 with NumPy and Numba). The scripts are run from the repository root with two environment variables: `FRAGSEARCH_OUT=paper5/out_fragsearch`, which points the shared output folder of `fragsearch.py` at the result files of this paper, and `PYTHONPATH=paper4`, since `line_farleft_cover.py` stood beside `fragsearch.py` in `paper4/` of the working copy and, in `paper5/`, finds it only through the path. The scripts themselves are unchanged from the runs; with these settings they reproduce the results on a fresh copy of the repository.
- `line_capture_proof.py`: the checker of Section 3.
  - `all <classes>`: the classes, resumable;
  - `far_right`: Lemma 3.2. It checks the certificate period 10 periods after t0 (from step 11,025), where the bounds of the proof read −34 and −37; the proof uses the period from a\*, where they are −16 and −19. Either period proves the lemma.
  - It is also called by the far-side scripts. It also contains a mode for a dashed line, which this paper does not use.
- `line_farleft_q.py`: the far side.
  - `setup E|O X`: the premises of Lemma 4.1;
  - `one` and `batch`: Lemma 4.3 for single pairs;
  - `base2`: Lemma 5.1 at a base;
  - `search2`: the base search;
  - `edges`: Proposition 7.2;
  - `never_read`: Lemma 6.1.
- `line_farleft_finite.py <worker> <n_workers>`: Proposition 7.1, with detached workers that append one line per class and resume after a kill. The kill-and-resume behaviour was tested on small classes.
- `line_farleft_cover.py`: Proposition 7.3. `sample` runs the cross-check below.
- Shared: `fragsearch.py` (output folder; in `paper4/`) and `fate_confirm.py` (the 84 legal windows; at the repository root), as published with [P4]. No other script is imported.
- `out_fragsearch/farleft_desk/`: the desk scans and the naive simulation of [LF] §4, §7 and §10 (`dline_scan.py`, `strip_check.py`, `strip_reduce.py`, `verify_farleft.py`), with their records, and `q_compare.py`, a desk comparison of the single-pair records of `line_farleft_q.py` with the scan records. In each of the first four scripts, the one line that fixed the repository root as a local path was made relative for publication; `q_compare.py` is unchanged.

**Result files** (in `paper5/out_fragsearch/` of the code repository and in the supplementary material):
- `line_capture_proof*.jsonl` (Section 3);
- `base2_*.json` (Proposition 5.2);
- `line_farleft_q_*_edges_*.jsonl` (Proposition 7.2);
- `line_farleft_finite*_w*.jsonl` (Proposition 7.1);
- the sample files `line_farleft_sample_*`.

**Checks outside the proofs** [measured]. These support the proofs but are not part of them.
- *Predictions.*
  - Near side: for each class, t0(m0 + 2k) = t0(m0) + k·P_cross was checked against direct certificates at k = 1, 30, 100. It held in all 136 classes and all 86 finite classes.
  - Far side: at the four bases, t0(a0 + 2i, b0 + 2j) = t0 + i·P_U + j·P_W was checked directly at (i, j) = (1, 0), (0, 1), (1, 1), (3, 2), (2, 5), (10, 10). All 24 matched.
- *The true line.* At the four bases and at (i, j) = (1, 2), (3, 1), the certificate of the true L(d, m) (`line_capture_proof.certificate`) was compared with the capture time and direction given by Q(a, b). All 12 matched.
- *A sample of 421 pairs.* The true line L(d, m) was checked with a direct certificate on 421 pairs:
  - the edge bases a0(b), a0(b) + 2 and a0(b) + 10;
  - the two-band bases and pairs beyond them;
  - random pairs with d = −28 to −300 and b = −3 to 120;
  - 21 of the single pairs.

  All 421 were captured. By source: edge families 223, two bands 121, finite d 52, Lemma 6.1 4, single pairs 21.
- *Scans.* A separate naive scan on the near side (d = −40 to 40, m = 1 to 120) measured how t0 grows with m. It agreed with P_cross in 134 of the 136 classes. In the other two (d = 17 with m even, d = 20 with m odd), the scan's t0 was the start of an apparent run that later broke, and the checker's value is the true start. For the far side, Lemma 6.1 was compared with the scan records (Section 6).

## 9. Limitations

- The lemmas (2.1–2.3, 4.1–4.3, 5.1, 6.1) are proved by hand and are not formally verified.
- The finite checks rely on one implementation. No independent implementation was compared, except the naive simulation used for the premises of Lemma 4.1 and the scans, which share the simulation conventions.
- The near-side checker was corrected six times while it was written. All 136 classes were rerun with the final version [LC] §5.
- The checks were done after the fact; nothing was preregistered. They are proofs with finite checks, not statistical judgements.
- Only the ant at the origin facing north, with the line's north end at row −1, is treated. Other headings, other vertical offsets of the line, and horizontal lines are not.
- Ke's "rails" and "producer" [Ks] §1, §8 are cited from Ke's private records, and their configurations are not public. We have not been able to compare them with the line.

## 10. Outlook

[outlook] We record, without claim, what this proof suggests for other shapes.

The proof uses three tools that do not depend on the line:
- induction from a finite base by inserting rows into periodic bands (Lemmas 2.2 and 5.1), which covers an infinite family with one computation per class;
- locality: cells far away are never read (Lemma 6.1), and after the hit the orbit is fixed by a half-plane (Lemma 4.3);
- the highway certificate (Corollary 2.4) as a common test of capture.

Candidates where these tools might be tried again include dashed lines (not treated here), several parallel lines, strips of several lines, and the outlines of rectangles. Each grows with a parameter, as the line grows with m. For solid rectangles with the ant on them, Kersh [Ks] already covers sides of up to four cells. A candidate for us would be the ant starting outside such a pattern, or a frame rather than a solid rectangle. We do not claim that any of these yields to the same method.

The uniformity of Lemma 4.1 rests on a special way of meeting the line. The ant is already on the blank highway, in the same state up to translation, when it first reaches column d. A general configuration offers no such alignment: the direction and the state at the meeting vary. To reach general configurations, or questions such as the gap bound T2 of [P4], other tools would be needed, perhaps invariants that do not depend on shape. This paper is not such a bridge.

## Appendix A. The 136 near-side classes

The columns: d; parity of m; type of the class (ins.: insertion; tail); base m0; the band (rows); stages (of which crossing); P_cross; the move of the highway's start position when m grows by 2; the highway's drift per period (y grows southwards); the side of the band on which the certificate lies; the range of m with direct certificates. From [LC] §3.

| d | m | type | m0 | band | stages (crossing) | P_cross | shift | drift | side | direct m |
|---|---|---|---|---|---|---|---|---|---|---|
| -27 | even | ins. | 92 | 71–83 | 11 (10) | 88 | (0,0) | (2,2) | above | 2–112 |
| -27 | odd | ins. | 71 | 40–52 | 10 (10) | 72 | (0,0) | (-2,2) | above | 1–91 |
| -26 | even | ins. | 46 | 26–39 | 8 (8) | 64 | (0,0) | (-2,-2) | above | 2–66 |
| -26 | odd | ins. | 47 | 26–39 | 6 (6) | 56 | (0,0) | (-2,-2) | above | 1–67 |
| -25 | even | ins. | 54 | 33–45 | 8 (8) | 64 | (0,0) | (-2,2) | above | 2–74 |
| -25 | odd | ins. | 57 | 26–38 | 11 (8) | 112 | (0,0) | (-2,-2) | above | 1–77 |
| -24 | even | ins. | 46 | 26–38 | 12 (12) | 96 | (0,0) | (-2,2) | above | 2–66 |
| -24 | odd | ins. | 75 | 26–39 | 11 (11) | 108 | (0,2) | (-2,-2) | below | 1–95 |
| -23 | even | ins. | 50 | 26–38 | 19 (19) | 156 | (0,2) | (2,2) | below | 2–70 |
| -23 | odd | ins. | 59 | 30–43 | 8 (8) | 64 | (0,0) | (-2,2) | above | 1–79 |
| -22 | even | ins. | 82 | 61–73 | 17 (16) | 128 | (0,0) | (-2,-2) | above | 2–102 |
| -22 | odd | ins. | 47 | 26–38 | 8 (8) | 64 | (0,0) | (2,-2) | above | 1–67 |
| -21 | even | tail | 8 | – | – | 0 | (0,0) | (-2,-2) | – | 2–28 |
| -21 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,-2) | – | 1–29 |
| -20 | even | ins. | 84 | 26–52 | 9 (9) | 84 | (0,2) | (2,-2) | below | 2–104 |
| -20 | odd | ins. | 53 | 26–39 | 9 (9) | 116 | (0,2) | (-2,2) | below | 1–73 |
| -19 | even | ins. | 46 | 26–38 | 11 (6) | 56 | (0,0) | (2,-2) | above | 2–66 |
| -19 | odd | ins. | 49 | 26–38 | 6 (6) | 56 | (0,0) | (-2,-2) | above | 1–69 |
| -18 | even | ins. | 70 | 49–62 | 10 (10) | 72 | (0,0) | (2,2) | above | 2–90 |
| -18 | odd | ins. | 71 | 49–61 | 14 (14) | 120 | (0,0) | (2,2) | above | 1–91 |
| -17 | even | ins. | 76 | 54–67 | 15 (10) | 88 | (0,0) | (2,-2) | above | 2–96 |
| -17 | odd | ins. | 47 | 26–39 | 2 (2) | 8 | (0,0) | (-2,2) | above | 1–67 |
| -16 | even | ins. | 80 | 59–72 | 13 (12) | 96 | (0,0) | (-2,-2) | above | 2–100 |
| -16 | odd | ins. | 47 | 26–38 | 2 (2) | 24 | (0,0) | (-2,2) | above | 1–67 |
| -15 | even | ins. | 48 | 26–39 | 2 (2) | 24 | (0,0) | (-2,2) | above | 2–68 |
| -15 | odd | ins. | 85 | 29–41 | 17 (17) | 148 | (0,2) | (2,-2) | below | 1–105 |
| -14 | even | ins. | 80 | 45–58 | 14 (14) | 88 | (0,0) | (-2,2) | above | 2–100 |
| -14 | odd | ins. | 45 | 23–36 | 2 (2) | 24 | (0,0) | (-2,2) | above | 1–65 |
| -13 | even | ins. | 90 | 69–81 | 31 (14) | 120 | (0,0) | (2,2) | above | 2–110 |
| -13 | odd | ins. | 99 | 28–40 | 19 (13) | 148 | (0,2) | (2,-2) | below | 1–119 |
| -12 | even | ins. | 54 | 33–46 | 6 (6) | 40 | (0,0) | (-2,2) | above | 2–74 |
| -12 | odd | ins. | 47 | 26–38 | 6 (6) | 56 | (0,0) | (2,-2) | above | 1–67 |
| -11 | even | ins. | 50 | 28–41 | 5 (2) | 24 | (0,0) | (-2,-2) | above | 2–70 |
| -11 | odd | ins. | 87 | 52–65 | 15 (14) | 88 | (0,0) | (2,-2) | above | 1–107 |
| -10 | even | ins. | 48 | 26–38 | 13 (9) | 84 | (0,2) | (2,2) | below | 2–68 |
| -10 | odd | ins. | 47 | 26–38 | 6 (4) | 32 | (0,0) | (-2,-2) | above | 1–67 |
| -9 | even | tail | 10 | – | – | 0 | (0,0) | (-2,-2) | – | 2–30 |
| -9 | odd | tail | 11 | – | – | 0 | (0,0) | (-2,-2) | – | 1–31 |
| -8 | even | ins. | 56 | 35–47 | 15 (9) | 84 | (0,2) | (2,2) | below | 2–76 |
| -8 | odd | ins. | 97 | 76–88 | 26 (18) | 152 | (0,0) | (2,2) | above | 1–117 |
| -7 | even | ins. | 48 | 23–36 | 8 (8) | 80 | (0,0) | (-2,-2) | above | 2–68 |
| -7 | odd | ins. | 59 | 35–47 | 8 (8) | 96 | (0,0) | (2,2) | above | 1–79 |
| -6 | even | ins. | 62 | 17–30 | 7 (7) | 60 | (0,2) | (2,-2) | below | 2–82 |
| -6 | odd | ins. | 57 | 36–48 | 2 (2) | 24 | (0,0) | (-2,2) | above | 1–77 |
| -5 | even | ins. | 58 | 34–47 | 4 (4) | 64 | (0,0) | (2,2) | above | 2–78 |
| -5 | odd | ins. | 47 | 22–35 | 6 (6) | 56 | (0,0) | (2,-2) | above | 1–67 |
| -4 | even | ins. | 110 | 53–66 | 18 (17) | 148 | (0,2) | (2,-2) | below | 2–130 |
| -4 | odd | ins. | 65 | 16–29 | 7 (7) | 76 | (0,2) | (-2,-2) | below | 1–85 |
| -3 | even | ins. | 34 | 12–25 | 6 (6) | 56 | (0,0) | (2,-2) | above | 2–54 |
| -3 | odd | ins. | 55 | 32–44 | 4 (4) | 48 | (0,0) | (-2,2) | above | 1–75 |
| -2 | even | ins. | 58 | 37–49 | 8 (8) | 64 | (0,0) | (-2,2) | above | 2–78 |
| -2 | odd | ins. | 41 | 17–29 | 8 (8) | 96 | (0,0) | (2,-2) | above | 1–61 |
| -1 | even | ins. | 72 | 22–35 | 30 (23) | 236 | (0,2) | (2,2) | below | 2–92 |
| -1 | odd | ins. | 37 | 14–27 | 12 (9) | 84 | (0,2) | (2,2) | below | 1–57 |
| 0 | even | ins. | 72 | 41–53 | 11 (8) | 112 | (0,0) | (-2,2) | above | 2–92 |
| 0 | odd | ins. | 53 | 33–45 | 6 (6) | 56 | (0,0) | (-2,2) | above | 1–73 |
| 1 | even | ins. | 68 | 19–32 | 11 (11) | 108 | (0,2) | (-2,-2) | below | 2–88 |
| 1 | odd | ins. | 59 | 37–50 | 22 (14) | 104 | (0,0) | (-2,-2) | above | 1–79 |
| 2 | even | ins. | 86 | 40–52 | 36 (33) | 260 | (0,2) | (2,-2) | below | 2–106 |
| 2 | odd | ins. | 63 | 43–55 | 6 (6) | 56 | (0,0) | (-2,2) | above | 1–83 |
| 3 | even | ins. | 64 | 41–54 | 10 (6) | 72 | (0,0) | (-2,2) | above | 2–84 |
| 3 | odd | ins. | 63 | 40–52 | 16 (10) | 88 | (0,0) | (2,-2) | above | 1–83 |
| 4 | even | ins. | 56 | 37–49 | 2 (2) | 8 | (0,0) | (-2,2) | above | 2–76 |
| 4 | odd | ins. | 71 | 42–54 | 20 (20) | 192 | (0,0) | (-2,2) | above | 1–91 |
| 5 | even | ins. | 54 | 34–46 | 6 (6) | 56 | (0,0) | (-2,2) | above | 2–74 |
| 5 | odd | ins. | 57 | 34–46 | 4 (4) | 48 | (0,0) | (-2,2) | above | 1–77 |
| 6 | even | ins. | 106 | 61–74 | 25 (18) | 168 | (0,0) | (2,2) | above | 2–126 |
| 6 | odd | ins. | 43 | 19–32 | 6 (6) | 72 | (0,0) | (2,-2) | above | 1–63 |
| 7 | even | ins. | 46 | 24–36 | 12 (12) | 112 | (0,0) | (2,-2) | above | 2–66 |
| 7 | odd | ins. | 35 | 13–26 | 8 (8) | 64 | (0,0) | (2,-2) | above | 1–55 |
| 8 | even | ins. | 64 | 33–45 | 15 (14) | 120 | (0,0) | (-2,-2) | above | 2–84 |
| 8 | odd | ins. | 39 | 12–24 | 14 (14) | 120 | (0,0) | (-2,-2) | above | 1–59 |
| 9 | even | tail | 8 | – | – | 0 | (0,0) | (-2,-2) | – | 2–28 |
| 9 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,-2) | – | 1–29 |
| 10 | even | ins. | 56 | 35–48 | 10 (6) | 40 | (0,0) | (-2,-2) | above | 2–76 |
| 10 | odd | ins. | 43 | 22–34 | 16 (10) | 88 | (0,0) | (2,-2) | above | 1–63 |
| 11 | even | ins. | 32 | 11–24 | 4 (4) | 32 | (0,0) | (-2,-2) | above | 2–52 |
| 11 | odd | ins. | 31 | 11–24 | 2 (2) | 8 | (0,0) | (-2,-2) | above | 1–51 |
| 12 | even | ins. | 66 | 21–34 | 7 (7) | 60 | (0,2) | (2,-2) | below | 2–86 |
| 12 | odd | ins. | 37 | 17–29 | 6 (6) | 56 | (0,0) | (2,-2) | above | 1–57 |
| 13 | even | ins. | 68 | 44–56 | 6 (6) | 72 | (0,0) | (-2,2) | above | 2–88 |
| 13 | odd | ins. | 53 | 32–44 | 8 (8) | 64 | (0,0) | (-2,2) | above | 1–73 |
| 14 | even | tail | 8 | – | – | 0 | (0,0) | (2,-2) | – | 2–28 |
| 14 | odd | tail | 9 | – | – | 0 | (0,0) | (2,-2) | – | 1–29 |
| 15 | even | ins. | 38 | 17–30 | 2 (2) | 24 | (0,0) | (2,-2) | above | 2–58 |
| 15 | odd | ins. | 37 | 17–30 | 2 (2) | 8 | (0,0) | (2,-2) | above | 1–57 |
| 16 | even | ins. | 70 | 51–63 | 2 (2) | 8 | (0,0) | (-2,2) | above | 2–90 |
| 16 | odd | ins. | 71 | 51–63 | 4 (4) | 32 | (0,0) | (-2,2) | above | 1–91 |
| 17 | even | ins. | 96 | 76–88 | 36 (20) | 160 | (0,0) | (-2,2) | above | 2–116 |
| 17 | odd | ins. | 35 | 16–28 | 2 (2) | 8 | (0,0) | (-2,-2) | above | 1–55 |
| 18 | even | ins. | 62 | 14–26 | 3 (3) | 28 | (0,2) | (2,-2) | below | 2–82 |
| 18 | odd | ins. | 67 | 40–53 | 9 (6) | 72 | (0,0) | (2,-2) | above | 1–87 |
| 19 | even | ins. | 42 | 21–34 | 8 (8) | 64 | (0,0) | (2,-2) | above | 2–62 |
| 19 | odd | ins. | 97 | 41–53 | 21 (21) | 212 | (0,2) | (-2,-2) | below | 1–117 |
| 20 | even | ins. | 72 | 33–45 | 14 (14) | 104 | (0,0) | (-2,-2) | above | 2–92 |
| 20 | odd | ins. | 119 | 65–83 | 13 (7) | 76 | (0,2) | (-2,-2) | below | 1–139 |
| 21 | even | ins. | 34 | 13–26 | 4 (4) | 32 | (0,0) | (-2,-2) | above | 2–54 |
| 21 | odd | ins. | 41 | 21–34 | 2 (2) | 8 | (0,0) | (-2,-2) | above | 1–61 |
| 22 | even | ins. | 70 | 22–34 | 4 (3) | 28 | (0,2) | (2,-2) | below | 2–90 |
| 22 | odd | ins. | 43 | 20–33 | 3 (2) | 40 | (0,0) | (2,-2) | above | 1–63 |
| 23 | even | ins. | 52 | 27–39 | 12 (10) | 120 | (0,0) | (-2,2) | above | 2–72 |
| 23 | odd | ins. | 69 | 21–33 | 3 (3) | 28 | (0,2) | (2,-2) | below | 1–89 |
| 24 | even | ins. | 42 | 21–33 | 5 (4) | 32 | (0,0) | (-2,-2) | above | 2–62 |
| 24 | odd | ins. | 41 | 21–33 | 5 (4) | 32 | (0,0) | (-2,-2) | above | 1–61 |
| 25 | even | tail | 16 | – | – | 0 | (0,0) | (-2,2) | – | 2–36 |
| 25 | odd | tail | 17 | – | – | 0 | (0,0) | (-2,2) | – | 1–37 |
| 26 | even | ins. | 58 | 37–49 | 6 (6) | 40 | (0,0) | (-2,2) | above | 2–78 |
| 26 | odd | ins. | 47 | 26–39 | 4 (4) | 32 | (0,0) | (-2,2) | above | 1–67 |
| 27 | even | ins. | 56 | 33–46 | 9 (6) | 72 | (0,0) | (2,-2) | above | 2–76 |
| 27 | odd | ins. | 43 | 23–36 | 6 (2) | 8 | (0,0) | (-2,-2) | above | 1–63 |
| 28 | even | tail | 22 | – | – | 0 | (0,0) | (-2,2) | – | 2–42 |
| 28 | odd | tail | 21 | – | – | 0 | (0,0) | (-2,2) | – | 1–41 |
| 29 | even | ins. | 48 | 28–40 | 6 (4) | 32 | (0,0) | (-2,2) | above | 2–68 |
| 29 | odd | ins. | 71 | 39–51 | 34 (10) | 120 | (0,0) | (-2,-2) | above | 1–91 |
| 30 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 30 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 31 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 31 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 32 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 32 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 33 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 33 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 34 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 34 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 35 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 35 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 36 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 36 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 37 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 37 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 38 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 38 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 39 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 39 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |
| 40 | even | tail | 8 | – | – | 0 | (0,0) | (-2,2) | – | 2–28 |
| 40 | odd | tail | 9 | – | – | 0 | (0,0) | (-2,2) | – | 1–29 |

## Appendix B. The 86 finite classes of the far side

Every class passed with the checker of Section 3 as an insertion class, and every prediction test matched. From [LF] §11.

| d | m | m0 | P_cross | | d | m | m0 | P_cross |
|---|---|---|---|---|---|---|---|---|
| -28 | even | 46 | 72 | | -49 | odd | 67 | 136 |
| -28 | odd | 47 | 64 | | -50 | even | 70 | 64 |
| -29 | even | 84 | 64 | | -50 | odd | 71 | 56 |
| -29 | odd | 51 | 96 | | -51 | even | 58 | 24 |
| -30 | even | 46 | 64 | | -51 | odd | 69 | 136 |
| -30 | odd | 47 | 56 | | -52 | even | 72 | 64 |
| -31 | even | 48 | 56 | | -52 | odd | 73 | 56 |
| -31 | odd | 63 | 144 | | -53 | even | 60 | 24 |
| -32 | even | 52 | 64 | | -53 | odd | 71 | 136 |
| -32 | odd | 49 | 112 | | -54 | even | 74 | 64 |
| -33 | even | 48 | 32 | | -54 | odd | 75 | 56 |
| -33 | odd | 55 | 104 | | -55 | even | 62 | 24 |
| -34 | even | 54 | 64 | | -55 | odd | 73 | 136 |
| -34 | odd | 55 | 56 | | -56 | even | 76 | 64 |
| -35 | even | 52 | 24 | | -56 | odd | 77 | 56 |
| -35 | odd | 129 | 148 | | -57 | even | 64 | 24 |
| -36 | even | 58 | 104 | | -57 | odd | 75 | 136 |
| -36 | odd | 91 | 192 | | -58 | even | 78 | 64 |
| -37 | even | 54 | 24 | | -58 | odd | 79 | 56 |
| -37 | odd | 59 | 128 | | -59 | even | 66 | 24 |
| -38 | even | 58 | 64 | | -59 | odd | 77 | 136 |
| -38 | odd | 59 | 56 | | -60 | even | 80 | 64 |
| -39 | even | 54 | 24 | | -60 | odd | 81 | 56 |
| -39 | odd | 59 | 128 | | -61 | even | 68 | 24 |
| -40 | even | 60 | 64 | | -61 | odd | 79 | 136 |
| -40 | odd | 61 | 56 | | -62 | even | 82 | 64 |
| -41 | even | 54 | 24 | | -62 | odd | 83 | 56 |
| -41 | odd | 69 | 136 | | -63 | even | 70 | 24 |
| -42 | even | 62 | 64 | | -63 | odd | 81 | 136 |
| -42 | odd | 63 | 56 | | -64 | even | 84 | 64 |
| -43 | even | 54 | 24 | | -64 | odd | 85 | 56 |
| -43 | odd | 115 | 148 | | -65 | even | 72 | 24 |
| -44 | even | 64 | 64 | | -65 | odd | 83 | 136 |
| -44 | odd | 65 | 56 | | -67 | even | 74 | 24 |
| -45 | even | 54 | 24 | | -67 | odd | 85 | 136 |
| -45 | odd | 71 | 136 | | -69 | even | 76 | 24 |
| -46 | even | 66 | 64 | | -69 | odd | 87 | 136 |
| -46 | odd | 67 | 56 | | -71 | even | 78 | 24 |
| -47 | even | 54 | 24 | | -71 | odd | 89 | 136 |
| -47 | odd | 77 | 144 | | -73 | even | 80 | 24 |
| -48 | even | 68 | 64 | | -73 | odd | 91 | 136 |
| -48 | odd | 69 | 56 | | -75 | odd | 93 | 136 |
| -49 | even | 56 | 24 | | -77 | odd | 95 | 136 |

## Appendix C. Sources and references

**Internal sources** (working notes, in Japanese):
- [LC] `line-capture-notes.md`: Theorem 3.1 and Lemma 3.2 (in the supplementary material).
- [LF] `line-farleft-notes.md`: Lemmas 4.1–4.3, 5.1, 6.1 and Section 7 (in the supplementary material).
- [LC] and [LF] cite a note on a dashed line, `dash-capture-notes.md`, which is not included. The tools taken from it, Lemma 2.3 and Corollary 2.4, are stated and proved in Section 2.
- [F1] `f1-proof-notes.md`: the translation and insertion lemmas, in the supplementary material of [P4].

**References** (all unrefereed unless a venue is given):
- [Im2] imfinn, Every Langton's ant start with at most two black cells reaches a translating period-104 highway, https://github.com/imfinn/langton-two-black (first published 2026-10-05).
- [Ke1] H. Ke, Every One-Black-Cell Langton Ant Reaches the Period-104 Highway: A Lean-Checked Proof, v0.2.2 (2026-10-31; first version 2026-08-24), doi:10.5281/zenodo.23844645.
- [Ke2] H. Ke, Local Factor Rigidity and Mass–Defect Bounds for Langton's Ant, v0.1.1 (2026), doi:10.5281/zenodo.23675965.
- [Ks] J. Kersh, Langton's ant on a solid bar: every bar at most four cells thick leads to the highway, v1.0 (2026-10-25, commit cd877c7), https://github.com/joshkersh2000-wq/Solid-bars-langtons-ant.
- [L] C. G. Langton, Studying artificial life with cellular automata, *Physica D* 22(1–3) (1986) 120–149, doi:10.1016/0167-2789(86)90237-X.
- [P4] K. Osaki, Gaps before the highway: a bound for one black cell and the limits of episode-based targets in Langton's ant, v1.0.0 (2026-12-14), preprint, doi:10.5281/zenodo.25191878.
