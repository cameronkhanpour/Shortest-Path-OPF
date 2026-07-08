# Paper handoff notes — context beyond `draft.tex`

Audience: an agent helping format/polish `draft.tex` ("Geometric Analysis of
Optimal Power Flow Nonconvexity"). Everything below is context the draft
doesn't carry itself. Do not change technical claims without checking here.

## Compilation dependencies NOT in this repo
- `refs.bib` and `defs-math.tex` are referenced (`\bibliography{refs}`,
  `\input{defs-math}`) but live outside the repo. The draft **cites one key
  that must be added to refs.bib**: `vehtari_rank_2021` — full BibTeX is in a
  comment right next to its citation (Convergence Diagnostics subsection).
- All other citation keys (`turizo_discrete_2025`, `molzahn_computing_2017`,
  `belisle_hit-and-run_1993`, `smith_efficient_1984`, etc.) predate this work
  and are assumed present in the external refs.bib.

## Where every number in the draft comes from
- `results/convexity_batch_results.csv` — one row per (case, settings, kernel).
  Columns include C_within/C_total, C2_total/C2_within, p_connected,
  max_rhat, min_ess_bulk, statuses, timing. The "scan" column records the
  kernel: `uniform`/`two_scale` (scan kernel), `relax`, `relax-adapt`.
- Table I rows: dongchan/case14/case30/case57 from the 2026-07-05 batch
  (scan kernel); case73 from the `relax` row with burn=400000/thin=6000
  (R-hat 1.08, ESS 52 — the ‡ footnote); case118 from the `two_scale` row
  with burn=35000/thin=400 (the † footnote).
- The C2 progression cited for case118 (0.999 → 0.954 → 0.92) uses the three
  case118 rows in chronological order (deeper exploration each time).
- Validation subsection numbers (grid ground truth diff 0.017; energy p=0.48;
  KS ≤ 0.08) come from `run_dongchan_validation()` / `run_uniformity_validation()`
  in `convexity_validation.jl`; runs from 2026-07-05, reproducible with the
  default seeds.
- `results/convexity_metric_results.txt` holds the historical (May 2026)
  single-chain results and the July change log.

## Claims with precise wording — do not "simplify" these
1. **case118 remains uncertified.** Its values are "geometric probes of the
   explored region", NOT certified uniform expectations. The draft says this
   in the † footnote and discussion; keep that hedging intact.
2. **Detour costs on case57/118**: "a few times 10^-4 in relative terms on
   average" — derived from 4-digit rounding of C_within; do not sharpen to
   "less than 10^-4".
3. **The indentation-depth formula** δ/L ≈ sqrt((1-ρ)(1-r)/2) is a
   *single-indentation heuristic*, explicitly flagged as such; keep "model"
   language.
4. **Resolution caveat**: every metric statement holds "at scan resolution
   h = 0.02 p.u."; both kernels are coordinate-dependent (control space =
   per-bus summed active power, squared PV-bus voltages, slack voltage).
5. **Relax kernel targets uniform on S ∩ R** (R is an estimated outer
   polytope) — keep this caveat where it appears.
6. **Stay-on-reject is load-bearing** in the relax kernel description
   (re-proposing until acceptance would bias the chain). Don't reword into
   "retry until accepted".

## Known artifact (so nobody "fixes" the table from the CSV)
CSV rows for relax-kernel runs show `n_components` ≈ 56–63 and
`p_same_component` ≈ 0.45. That is evidence sparsity, not geometry: the relax
kernel provides no per-step connectivity ledger, so component merging relies
only on the ~150–200 evaluated pairs, which cannot connect 200–240 samples.
The meaningful connectivity numbers for those rows are `p_connected = 1.0`
and `n_no_path = 0`. Table I correctly reports 1 component per case.

## Structural TODOs in the draft (writing, not formatting)
- Empty/placeholder sections: Literature Review, Conclusions, Future Work.
- Intro still contains scaffolding: "Test citation \cite{...}" sentence,
  first-person notes ("I will also show..."), and a commented-out old title.
- Acknowledgments says "National Research Organization" (placeholder).
- Author block has names but no affiliations/thanks.
- The displayed equation in the Disconnected Feasible Sets subsection
  (C(S) = P_conn · E[...] with the P_conn definition on one line) may
  overflow a two-column IEEE layout — candidate for splitting.
- Cross-references: new labels added are `subsec:disconnected`,
  `subsec:diagnostics`, `subsec:relaxkernel`, `subsec:interpretation`,
  `rem:precond`, `sec:numerical`, `tab:results`,
  `eq:disconnected_decomposition`. Some older text refers to results by
  hard-coded numbers ("Proposition 3(iii)", "Theorem 1", "Algorithm 2") —
  verify numbering survives any restructuring.
- The Interpretation subsection references "the concentration bound on
  ε-nonconvex pairs" — that's the Markov corollary after Theorem 1; consider
  giving it a \label and \ref.

## What exists in the repo but is intentionally NOT in the paper
- Engineering details of the scan kernel (max_tries, boundary_tol, warm-state
  bisection fix, two-scale internals) — summarized only at the level the
  paper needs.
- The full kernel-comparison experiment (scan vs relax at matched probe
  budgets on case14) — only its headline numbers are quoted.
- The adaptive-preconditioner failure on case118 is in the paper only as one
  sentence (proposal contraction); round-by-round numbers are in
  `logs/`-style output and the memory of the sessions:
  accept 0.152→0.140→0.114, mean step 0.0086→0.0077→0.0055, final R-hat 2.75.
- nmwc (Narimani–Molzahn–Wu–Crow) disconnected benchmark recovery notes:
  bettergrids.org serving is dead; `nmwc3cyclic.m` is recoverable via the
  Wayback Machine; nmwc14/24/57/118 are reconstructible from Appendix II of
  arXiv:1804.04248. Recorded in `results/convexity_metric_results.txt`.
  These are the natural "classification should flip" experiments named in
  the paper's closing sentences.
- GitHub issues #1 and #2 of this repo carry the full engineering narrative
  (updated 2026-07-06).

## Figures available if wanted
- `Plots/` has dongchan feasible-space and shortest-path figures
  (PNG + PDF). `plot_feasible_space` accepts `chain_ids` for per-chain
  coloring (a good candidate figure for the multi-chain/mixing discussion).
  No figure is currently referenced by the draft.

## Suggested venue framing (from prior discussion)
Target: power venue (IEEE TPS / PSCC). The SIAM-oriented generalization
(certified semi-algebraic line oracle, relaxation-kernel mixing theory,
beyond-OPF experiments) is planned as a separate follow-up paper — avoid
promising it in this manuscript beyond the existing future-work sentences.
