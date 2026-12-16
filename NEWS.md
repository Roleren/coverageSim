# coverageSim (development version)

* **Default switch (2026-12-16): `seq_bias = "AUTO"` is now the unified dwell model v2** (Håkon 2026-12-11: the
  R1-R10 single-site table is retired as default). `"AUTO"` resolves to `load_dwell_terms()`: the shipped human
  consensus `inst/extdata/dwell_terms_homo_sapiens_v2_20261211.csv.gz` (full model: aa + syn per offset -10..+5, all 9
  pair blocks, PPP / tunnel motifs, start / stop states incl. `#-1`, ramps; 1,019 elong + 64 init_inhib libraries) with
  its spread table `dwell_terms_spread_homo_sapiens_v2_20261211.csv.gz` (study / library draws; 5,410 libraries, 607
  studies). Mouse: `options(coverageSim.dwell_terms = list(organism = "mus_musculus"))` loads
  `dwell_terms_mus_musculus_v2_20261214.csv.gz` (813 + 28 libraries) and its spread (4,734 libraries, 404 studies).
  Builder: `analysis/R/build_dwell_terms_snapshots.R`. The v1 (lean) human snapshot is removed.
  - Old -> new: `"AUTO"` = `load_seq_bias(type = "aa_codon")` -> dwell_terms v2 human + spread;
    `options(coverageSim.dwell_terms)` NULL = off -> NULL = on (FALSE = off: `"AUTO"` is the retired table again, for
    reproducing earlier runs); `load_dwell_terms(spread = NULL)` -> `spread = "auto"` (the spread table that belongs to
    the table; `FALSE` / `NULL` = consensus only, `TRUE` = required).
  - Presets: realistic, noisy and the multistudy sketch switch the S12 `codon_dwell_options(global, study_dwell)`
    layers off (the model and its spread carry them; tissue groups and peaky libraries stay); clean uses the
    consensus profile without study / library draws (`coverageSim.dwell_terms = list(spread = FALSE)`, merged into a
    user setting). Preset descriptions name the model.
  - Behaviour change: simulated coverage changes for every run that used `"AUTO"` (codon weights now with -10..+5
    context, pairs, motifs, start / stop states; no sharpening or codon smoothing; `codon_bias_options(start_ratio,
    stop_ratio, pp_stall, pro_run)` ignored with a message; per-library deviations from the spread table). Same seed,
    different numbers; the validation numbers in `docs/PRESETS.md` were measured before the switch.
  - Review carina-claude 2026-12-16: (A) peaky power (noisy) no longer acts on the library's own start / stop / ramp
    draws (it did on the spread-table deviations, only the consensus states were kept out), so start / stop peaks
    follow the model's state rows in every preset; the realistic / noisy start-stop levels are one study draw of the spread table (docs/PRESETS.md,
    real reference numbers). (B) preset descriptions and the PRESETS.md table describe the dwell model path (codon
    weights from the model; of `codon_bias_preset()` only pauses, residual field and zero mask act).

* Unified dwell model as an opt-in codon-weight source (draft, branch feature/unified-dwell-terms, 2026-12-11; plan
  claude-megafst unified_dwell_plan_20261211/PLAN.md sections 1.1 and 2, decisions D-a..D-g approved by Håkon).
  Default behaviour is unchanged: `seq_bias = "AUTO"` still resolves to `load_seq_bias(type = "aa_codon")` unless
  `options(coverageSim.dwell_terms = ...)` is set (TRUE = shipped snapshot, a path, or a list of
  `load_dwell_terms()` arguments plus `seed` / `study_scale` / `library_scale`); `seq_bias = "dwell_terms"` or a
  `load_dwell_terms()` object select the path explicitly. New `load_dwell_terms()` reads an ORFik `dwell_terms` table
  (fst or csv.gz, README header, model_version check, scope, stratum: elongation rows always from `elong` (CHX +
  no drug), state rows from `elong` or `init_inhib`); `dwell_eta()` is a vendored copy of ORFik's reference
  composition `dwell_terms_eta()` (aa + syn per offset -10..+5, pair cells x amplitudes, PPP / tunnel motifs,
  start / stop states and ramps; lean and full pair blocks alike; identical to ORFik 1.29.34 on the v1 human
  consensus, tested). On this path the codon weight of a position is exp(eta) of the decoding-site ribosome (P site,
  or A site when `site_reference = "a_site"`), no `###`/`%%%`/`&&&` tokens, sharpening and codon smoothing are off
  (D-a), `codon_bias_options(start_ratio, stop_ratio, pp_stall, pro_run)` are ignored with a message (D-b), and the
  S12 `codon_dwell_options(global, study_dwell)` layers are refused (double counting); tissue groups and peaky
  libraries stay. Study / library variation: `dwell_terms_draw_library()` from a `dwell_terms_spread()` table
  (`sd_study`, `sd_library`, `amp_sd_*`). Provenance in `<out_dir>/dwell_terms_used.tsv`. Shipped snapshot
  `inst/extdata/dwell_terms_homo_sapiens_v1_20261211.csv.gz` (human consensus v1, lean model: aa + syn, 6 named Pro
  cells, PPP / tunnel motifs, states + ramps; consensus rows only, no tech rows). Comparison with the S12 atlas layer:
  `analysis/R/compare_dwell_terms_vs_codon_dwell.R` (v1 vs `codon_dwell_human.csv` atlas_consensus: r 0.92-0.98 at
  offsets -4..+3, 0.24-0.45 at +4 / +5, 0.77 at -5 / -6; 0.88 pooled).
- Review 2026-12-11 (carina-claude): presets realistic / noisy built with `options(coverageSim.dwell_terms)` set switch
  the S12 global / study layers off (tissue groups and peaky libraries stay); peaky_power on the dwell_terms path acts on
  the elongation part only (start / stop states and ramps divided out and multiplied back, `peaky_weights()`); a
  message when no spread table is given (every library then gets the consensus profile); the `&+1` state has no
  position on the A-site path (documented in `dwell_eta()`); one default (1) for `dwell_a_shift` lookups.

* New opt-in `plant_overlap_orf()` (2026-12-12, explainability truth check S22): adds a translated out-of-frame ORF that
  overlaps the CDS (uoORF from the leader or intORF, CDS frame +1/+2) to a per-nucleotide weight vector: b x local host
  density per ORF codon, with the host frame profile placed in the ORF frame. Nothing calls it by default.

* uORF reads only for genes with a uORF (Carina, Håkon, 2026-12-10): `simCountTablesRegions(genes_with_uorf)` (default
  NULL = former behaviour, identical draws). When given, the uORF proportion is the library-wide uORF share: genes
  without a uORF get no uORF reads, genes with a uORF a correspondingly higher share, so every region keeps its set
  library-wide share. `run_simulation_preset()` passes the genes with a uORF of its genome. Before, genes without a
  uORF still drew uORF reads, which `simNGScoverage()` then left out: the 5'UTR (leader + uORF) of "realistic" was
  3.5 % instead of the set 4.5 % (human median 4.3 %); now 4.5 %. Preset outputs with a fixed seed change.

* `realistic_heterogeneous_multistudy`: read-end protocol per study (2026-12-10, Håkon w144). Each study
  (`colData(count_table)$study`) draws its library method and nuclease from the mix behind the shipped end-bias
  tables (new `protocol_mix_observed()`: circularization 0.50, dual ligation 0.28, template switching 0.11, RiboLace
  0.11; RNase I 0.79, MNase / RNase S7 / T1 / T1 + S7 0.05 each, from the tables' study counts, human and mouse) via the
  new `fragment_geometry$protocol_mix`, instead of circularization + RNase I for every study; the drawn protocol is
  recorded in `<sample>_geometry_source.tsv`. Check (12 studies x 1 library, 300 genes, same seeds): between-library
  sd of the first / last read base 0.07 -> 0.43 x the real sd (240 bank libraries), energy distance to the real
  libraries 0.44 -> 0.24, median shares unchanged (both ~0.09 off), runtime unchanged (557 vs 540 s).
  `simulation_preset(protocol_mix = FALSE)` restores the former preset; "realistic" is unchanged.

* Geometry banks rebuilt (2026-12-10, Håkon w144): `rfp_geometry_bank()` and `rfp_geometry_bank(wide = TRUE)` keep
  those of their libraries that still pass the filters (493 of 497; wide 881 of 909), with their current P-site shifts, and a length whose shift is >= 2 nt from the
  library's modal shift is moved by whole codons to the frame-equivalent shift nearest the mode. A shift one codon off
  is invisible in the frame counts but puts that length's start / stop peaks 3 nt from the other lengths: the realistic
  preset's library (bank library SRR24474729) had 31 nt reads at shift -14 next to -11 for 25-30 nt (now -13 / -12),
  the 3 nt jump of 31 nt reads in the overview deck's start / stop heatmaps. 3,318 of 53,530 library x length shifts
  were moved; library x length modal offsets >= 2 nt from their library's modal offset fell from 281 of 4,136 to 35 of 4,129. Outputs of every preset
  that uses the bank (realistic, multistudy, noisy) change with a fixed seed.

* Codon-level default codon table (2026-12-10, Håkon w144): `seq_bias = "AUTO"` now resolves to
  `load_seq_bias(type = "aa_codon")`: amino-acid effect x codon-within-amino-acid deviation (each codon's weight is
  its amino acid's weight from the "AA" table times exp(its log weight in the "codon" table minus the mean log weight
  of its synonymous codons); markers keep their "AA" weights). The amino-acid level is exactly the former default;
  synonymous codons now differ. Outputs with the default `seq_bias` change; `seq_bias = load_seq_bias(shift = ...)`
  reproduces the former amino-acid table.

* Presets: the `region_dmn_concentration` entries were removed (no effect: it only acts with `sampling = "DMN"` in
  `simCountTablesRegions()`, which no preset sets; output identical). The argument of `simCountTablesRegions()` is
  unchanged.

* Codon dwell model on in the presets (Carina, 2026-12-09): `simulation_preset(codon_dwell = TRUE)` (default) sets
  `options(coverageSim.codon_dwell = codon_dwell_preset("human"))` in "realistic" and
  "realistic_heterogeneous_multistudy"; "noisy" the same with every library peaky (power 1.6, variance ratio 2.5,
  via the new `codon_dwell_options(peaky_default)`); "clean" has none. Preset outputs with a fixed seed change
  (coverage-matched RUST sd realistic 0.036 -> 0.066, real 0.05-0.08); `codon_dwell = FALSE` reproduces the former
  presets exactly.

* Explicit start / stop peaks (`codon_bias_options(start_ratio, stop_ratio)`) now sit on the decoding codon of the
  initiating / terminating ribosome: with an A-site weight vector (`site_reference = "a_site"`, all presets) the
  start peak moves from the start codon to codon 2 (start-peak offset now equals the stop-peak offset, as in real
  libraries); with a P-site vector the stop peak moves to the last sense codon. Outputs that set `start_ratio`
  (all presets) or `stop_ratio` with a P-site vector change. The table's own start-codon dip stays on codon 1.

* `simulation_preset(uorf_counts = "realistic")` (opt-in; default "preset" unchanged): every preset uses the
  realistic genome (human uORF counts, cap 5), so presets differ only in noise and artefacts.

* Read-end biases are on in the presets (Carina, 2026-12-09): `simulation_preset(end_bias = TRUE)` (default) adds
  `method_end_bias("circularization", nuclease = "RNase I")` to "realistic" and "realistic_heterogeneous_multistudy",
  and the same at 1.5x strength with the non-templated 5' T (`added_base`) to "noisy"; "clean" has none.
  `end_bias = FALSE` reproduces the former presets. Preset outputs with a fixed seed change accordingly.
  The non-templated 5' base now works together with multimapping artefacts (was an error): secondary partners have
  the same read length and SEQ carries the molecule's own read. End-bias simulations are much faster (~1.5x the
  runtime without end bias instead of 9-19x): candidates cut only the end k-mers, not the whole fragment; same reads.

* `uoorf_cds_factor` now also scales the reinitiation after the CDS: the CDS initiation and the amount of
  ribosomes that reinitiate after it (`reinit_after_cds`, relevant for dORFs) both use the repressed value (still
  skipped for `scan_coupling = 0`). The scanning flux handed on to later starts is unchanged (the ribosomes the factor
  removes are treated as lost). Only genes with a uoORF and a feature after the CDS change: at the default
  `reinit_after_cds = 0.05` by at most about 4% (median 3%) on the affected outputs, more when `reinit_after_cds` is
  raised (up to ~30% at 0.5). Results are unchanged for `uoorf_cds_factor = 1`.

* Multimapping artefacts are built vectorised (Carina, 2026-12-04; noisy preset ~3.6 h -> ~3.5 min per library). The
  random stream changed: with a fixed seed the secondary alignments get other, equally valid partners, and because
  contaminants are drawn after the secondaries from the same stream, the contaminant draws change too. Primary reads,
  PCR duplicates and spikes are unchanged. Same rules and distribution as before.

* `rdg_parameters(reinit_d0 = )` (opt-in, default NULL = the hard step, results
  unchanged): graded ternary-complex re-acquisition after a uORF. Reinitiating
  ribosomes load gradually while they scan, so the share reaching a start d nt past
  the stop is `1 - exp(-(d - reinit_distance) / reinit_d0)`; unloaded ones scan past
  starts without initiating. Motivation: in the genome-wide human translon panel
  (691 single-uORF genes) CDS density relative to uORF reads rises +0.33 log2 per
  doubling of the uORF-to-CDS distance (se 0.12), a graded rise the step cannot
  give. Caveat: confounded with leader length (not separable from cap distance +
  uORF length + distance), weaker with the classifier P (+0.18), correlational; it
  supports the shape, not a value, so `reinit_d0` is not fitted. A condition that
  changes `reinit_d0` counts as ISR-type for `translon_exempt = "auto"`.

* `rdg_parameters(translon_exempt = "auto")`: genes that keep the start-codon table for
  their leader translons although `p_init_translon` is set. "auto" (default): when a
  condition changes `reinit_distance` (ISR-type scenario), genes with the
  delayed-reinitiation layout (a translated uORF followed by a uoORF over the CDS start:
  ATF4 / ATF5 / PPP1R15A-like) are exempt, so the ATF4-like CDS gain under ISR stays
  3.7x (1.1x without the exemption); genes with only a uORF keep the fitted 0.3.
  Without such a scenario no gene is exempt and results are unchanged. Also NULL, transcript ids or a function; `simRDGflow()` records
  the exempt genes in `metadata(result)$rdg_translon_exempt`.

* "noisy" preset on the geometry bank (Carina, 2026-12-02): `simulation_preset("noisy")` now draws read geometry from
  `rfp_geometry_bank()` like "realistic" (one real library per simulated study) and widens each drawn library:
  +-1 nt offset jitter (20% to each neighbouring offset) and 8% extra 20-24 nt reads at the library's most likely
  offset (`fragment_geometry$geometry_bank$widen`, `widen_geometry()`, `noisy_geometry_widen()`). The former
  geometry (legacy SRR12651187 table with a flat offset spread) is opt-in:
  `simulation_preset("noisy", noisy_geometry = "legacy_SRR12651187")`. docs/PRESETS.md.

* Read geometry bank (Håkon 2026-12-02): `rfp_geometry_bank()` holds the per-library read-length shares and
  A-site offsets (frame leakage as offsets -1/+1) of 497 public human Ribo-seq libraries from 266 studies (CDS
  reads after each library's own P-site shift, from the stored collection frame table;
  `analysis/geometry_bank/build_geometry_bank.R`). `realistic_rfp_settings()` now uses it by default and the
  "realistic" and "realistic_heterogeneous_multistudy" presets give every simulated library the geometry of one
  real library (`geometry_unit = "study"`: one real study per simulated study, `colData$study`; or "library"),
  recorded in `<sample>_geometry_source.tsv`. "clean" collapses the bank median to one offset per length; "noisy"
  keeps the spread of the legacy geometry. The single-library SRR12651187 geometry stays available as
  `realistic_rfp_settings(geometry = "legacy_SRR12651187")`: its length shares came from all reads, including
  rRNA fragments, hence its bimodal 26 / 31 nt profile (CDS reads of that library peak at 29 nt).
  `simNGScoverage(fragment_geometry = list(geometry_bank = ...))` accepts any such bank.
* `learn_fragment_geometry(length_share = "cds")` takes length shares from CDS reads instead of all BAM reads
  (default "bam" unchanged).

* Preset `realistic_v3` renamed to `realistic_heterogeneous_multistudy` (adds gene-level frame variation and a
  study / library codon profile; matters mostly for designs with several studies, conditions or replicates).
  `simulation_preset("realistic_v3")` still works as a deprecated alias and warns.

* Opt-in layers (default off, output unchanged): `study_profile_options()` (hierarchical consensus -> study ->
  library codon profile, per-codon library noise), `frame_variation_options()` (gene-level frame-share variation),
  `mappability_options()` (k-mer uniqueness mask of P sites, C++ `kmer_occurrences_cpp()`, or an external track),
  with truth tables per layer, and the preset sketch `simulation_preset("realistic_heterogeneous_multistudy")` (not the default).
* `simulate_raw_reads()`: raw FASTQ with a per-read truth table from footprints
  (drawn from sequences, given as a table, or a coverageSim library as genomic
  ranges). Adds 5' / 3' UMIs and fixed barcodes, untemplated bases, poly(A) tail,
  linker and adapter, cuts to the read length, with Illumina-like qualities and
  errors, adapter dimers, contaminants and a second organism; optional read 2.
  `raw_read_protocol()` has presets (Ingolia 2012, McGlincy & Ingolia 2017,
  NEXTflex and TruSeq small RNA, TruSeq, SMARTer, OTTR, poly(A)/CATS, RiboLace; `raw_read_protocols()` lists all 13 current presets plus custom)
  and custom layouts; `raw_read_trim_settings()` gives the trimming that undoes
  one. Example: analysis/workflows/simulate_raw_reads_example.R.
* `simulate_raw_reads()` streams footprint sampling and writes FASTQ and truth
  chunks from C++. Seeded files change relative to the former simulator.
  Within this implementation, a fixed seed and chunk size reproduce the
  decompressed files across compression worker counts.
* `simulation_preset()` / `run_simulation_preset()`: clean / realistic / noisy
  difficulty presets, plus `codon_bias_preset("clean")` and `"noisy"`; validation
  in docs/PRESETS.md. `rdg_parameters(scan_coupling = 1)`: 0 decouples uORF
  initiation from the CDS. Defaults unchanged.
* `learn_end_bias()`: `soft_clips = "drop"` (default) / `"trim"` and
  `added_base = NULL / "auto" / A / C / G / T` correct for the non-templated 5'
  base; `flank = TRUE` (default FALSE) also learns the nuclease cut site, the
  base just outside each read end, as `five_prime_flank_bias` /
  `three_prime_flank_bias`.
* `fragment_geometry`: the cut-site tables `five_prime_flank_bias` /
  `three_prime_flank_bias` (same names as the learner output, multiplied with the
  terminal `five_prime_bias` / `three_prime_bias` chemistry weights) and
  `added_base = list(base, rate)` (rate 0 = off). Both opt-in; defaults unchanged.
  `method_end_bias(method, nuclease, added_base)` gives default chemistry and
  cut-site tables per library method and nuclease. This is the one cut-site API: the experimental `five_prime_bias$flank` field
  (a terminal k-mer spanning the cut, never on master) was dropped and is
  rejected with a pointer to the flank tables.
* `technical_artifacts`: linear multimapper eligibility, skipped when unused;
  faster fragment allocation (outputs unchanged).

* `rdg_parameters()`: new defaults for the uORF -> CDS coupling (a deliberate realism
  change; every `simRDGflow()` result changes). Fitted on 62 human marker genes with
  Ribo-seq-detected uORFs (clean-CDS usage, 5-fold cross-validation by gene, held-out
  RMSE on the logit scale 1.67 with the old defaults):
  - `p_init_translon = 0.3`: one initiation probability for the leader translons
    instead of the codon table (RMSE 1.00); `translon_classes` (default uORF,
    uoORF, NTE: the leader classes of the fit) sets which classes; dORF, doORF and
    intORF keep the codon table.
  - `uoorf_cds_factor = 0.8`: extra CDS repression per overlapping uoORF (RMSE 0.93
    together with `p_init_translon = 0.3`; 2000 gene bootstraps: gain positive in
    100%, 0.3 chosen in 61%, 0.6-0.9 for the factor in 91%).
  - `translon_gene_sd` (opt-in, default 0): per-gene log-normal factor on the
    translons' initiation, drawn once per `simRDGflow()` call; 0.5 matches the real
    spread of clean-CDS usage. It changes the random stream, so it stays off.
  Impact (500 genes, `architecture = "all"`, same seeds): CDS share of translated
  reads 0.44 -> 0.73 (per-gene median 0.30 -> 0.73; 349 of 500 genes change by
  > 0.1); uORF read share 0.167 -> 0.045, uoORF 0.251 -> 0.134. With leader
  translons at 0.3 the ATF4-like response to a longer `reinit_distance` is much
  weaker (CDS gain under ISR 3.7x -> 1.1x in the test gene). The old behaviour:
  `rdg_parameters(p_init_translon = NULL, uoorf_cds_factor = 1)`.
  `uoorf_cds_factor` is skipped when `scan_coupling = 0` (decoupled features do
  not suppress the CDS, as documented).
  `simulation_preset()` does not call `simRDGflow()` and is unchanged.

* New opt-in faster fragment draw: `options(coverageSim.fragment_draw = "two_stage")`
  (default `"joint"`, unchanged). Reads are drawn first over positions, then over
  fragment lengths and offsets. The distribution and the per-region read budgets
  are the same as with the default draw, but for a given seed the simulated reads
  are **not bit-identical** to the default draw. It applies to joint draws without
  end-bias or codon-bias tables; otherwise the default draw runs.
  When to use it: for deep or large simulations where speed matters (fragment
  step about 10x faster with `realistic_rfp_settings()`). Keep the default when
  outputs must match earlier runs exactly. With an end-bias or codon-bias table
  there is no speed-up (the default draw runs, and the end bias still works).
