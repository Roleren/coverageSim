# Difficulty presets: clean, realistic, noisy

`simulation_preset("clean" | "realistic" | "noisy")` returns one documented parameter set over every simulator layer;
`run_simulation_preset()` runs genome -> gene counts -> region counts -> reads with it (options are set only for the call).
The codon layer is also available alone as `codon_bias_preset("clean")` / `codon_bias_preset("noisy")` next to
`codon_bias_preset("human_v2")`. Purpose (Carina, 2026-11-23): test ORF callers and metrics at known difficulty levels.

## Parameter sets

| Layer | clean (easier than real) | realistic (calibrated human) | noisy (harder than real) |
| --- | --- | --- | --- |
| Genome | human lengths, uORF count per gene drawn from the human distribution, cap 1 | human lengths, uORF count per gene from the human distribution (0.59 none), cap 5 | human lengths, flatter count distribution (human^0.7), cap 5 |
| Gene dispersion `dispMeanRel` | 1/x + 0.001 | 4/x + 0.01 | 8/x + 0.4 |
| RFP regions leader / CDS / trailer / uORF | 0.006 / 0.98 / 0.006 / 0.008 | 0.025 / 0.938 / 0.017 / 0.02 (B1) | 0.09 / 0.75 / 0.13 / 0.03 |
| Codon weights (`seq_bias = "AUTO"`, since 2026-12-16) | unified dwell model v2 consensus (no study / library draws) | unified dwell model v2 + study and library draws from its spread table | as realistic (same draws for the same study / library names) |
| Codon layer (`codon_bias_preset()`; on the dwell model path only pauses, residual field and zero mask act: contrast, smoothing, start / stop ratios and Pro-Pro / Pro-run layers off) | `"clean"`: pause_sd 0.375, field variances / 2, gene sd 0.31 (half of human_v2) | `"human_v2"`: pause_sd 0.75, residual field | `"noisy"`: pause_sd 1.0, zero mask 0.3, field variances x2 (50% shared, gene sd 0.8), wider smear, footprint GC bias |
| 3'UTR layer | human, plateau_prob 0.0225 (half) | `utr3_preset("human")` | human, plateau_prob 0.12 |
| DMN `dmn_alpha_scale` | 30 | 6 | 1.5 |
| RNase kernel (RFP) | 0.05, 0, 0, **10**, 0, 0, 0.05 (frame-keeping) | default 0.5, 2, 1, **10**, 2, 1, 0.5 | 1, 3, 2, **10**, 3, 2, 1 |
| Fragment geometry | human ultraperiodic track (`ultraperiodic_rfp_geometry()`: 155 libraries / 31 studies, frame 0 0.91, 28-29 nt 96%, 21 nt 3%), no frame bias | `realistic_rfp_settings()`: geometry from `rfp_geometry_bank()`, one real study per simulated study, each simulated library one library of that study | as realistic (`rfp_geometry_bank()`, one real study per simulated study, each simulated library one library of that study), widened per library: +-1 nt offset jitter (20% of each offset's reads to each neighbour), 8% extra 20-24 nt reads at the library's most likely offset (+-1), no frame bias (see below; legacy table opt-in) |
| Codon dwell (`codon_dwell`) | none | dwell model path: S12 global / study layers off (the dwell model and its spread carry them), tissue groups / peaky only when marked in colData; retired path: `codon_dwell_preset("human")` (H1 context offsets, study and library deviations) | as realistic, every library peaky (power 1.6, variance ratio 2.5; on the dwell model path on the elongation part only, not on the start / stop states) |
| Read-end biases (`end_bias`) | none | `method_end_bias("circularization", "RNase I")` (multistudy: one protocol per study from `protocol_mix_observed()`) | the same at 1.5x strength + non-templated 5' T (10% of reads) |
| Technical artefacts (BAM output) | 5% multimapped molecules, 2% PCR duplicates | 12% multimapped (1 secondary) + 3% contaminant molecules (2 rRNA + 1 paralog source), 10% PCR duplicates | 35% multimapped (2 secondaries) + 6% contaminant molecules (3 rRNA + 2 paralog sources), 20% PCR duplicates, 4 spike sites in 34% of libraries (300-3000 copies) |

Region shares are drawn multinomially per gene in every preset (`simCountTablesRegions(sampling = "MN")`).

Codon layer base table (since 2026-12-16): `simNGScoverage(seq_bias = "AUTO")` resolves to the unified dwell model
v2 (`load_dwell_terms()`: shipped human consensus `v2_20261211` with its spread table; mouse `v2_20261214` with
`options(coverageSim.dwell_terms = list(organism = "mus_musculus"))`): amino acid + codon per offset -10..+5, pair
cells, PPP / tunnel motifs, start / stop states and ramps, with study / library draws from the spread table in
realistic and noisy and the consensus profile only in clean. On this path the S12 global / study layers of the codon
dwell model are off (tissue groups and peaky libraries stay), `codon_bias_options(start_ratio, stop_ratio, pp_stall,
pro_run)` are ignored (the state rows, Pro-Pro cells and PPP motif carry them), and sharpening / codon smoothing are
off.

Start / stop peaks on the dwell model path come from the model's state rows (`#`, `#+1`, `#-1`, `&-1`, `&`, `&+1`,
ramps), not from `start_ratio` / `stop_ratio`: clean uses the consensus, realistic and noisy add one study draw
(sd_study, e.g. 0.83 for `#:ATG`, 0.89-1.03 for `&:<stop>`) and one library draw (sd_library 0.37 / 0.35-0.46) per
state row from the spread table; noisy's peaky power is kept off these draws (fixed 2026-12-16, review carina-claude
point A). The draws are deterministic per seed, study and library name, so one simulated study is one draw, not the
median: with the default names (`study1`, `RFP_WT_1`) the start draw is below and the TAG stop draw above the
consensus (start / stop peak, Carina's metric, same genome, 1M P-sites: clean 8.4 / 5.0, realistic 2.2 / 7.3, noisy
1.1 / 3.4; noisy was 1.5 / 6.0 while the power still acted on the draws). Noisy's power still acts on the start / stop
codons' own elongation context, as on every codon, so its peaks sit a little lower relative to the interior
(P-site weights of library 1: start 1.29 -> 0.71, stop 5.8 -> 3.9 at power 1.6). Real libraries with frame 0 < 0.45:
start 0.6 / 2.3 / 9.1, stop 0.5 / 1.4 / 4.8.
Real human libraries (metaprofile collection tables, same metric, CHX / no drug / frozen, frame 0 0.55-0.70,
n = 1277): start p10 / median / p90 2.1 / 5.2 / 12.9, stop 0.7 / 2.4 / 7.4, stop > start in 26%; between-study sd of
log start peak 0.91 (spread table 0.83 + 0.37 library). For a typical library use several studies or other study
names; for fixed peaks give a spread table without state rows (`load_dwell_terms(spread = )`).

Before 2026-12-16 (now `options(coverageSim.dwell_terms = FALSE)`) "AUTO" resolved to
`load_seq_bias(type = "aa_codon")`, a codon-level table (61 sense codons, the stop codons and the start / start + 1 /
stop - 1 markers): each codon's weight is its amino acid's weight from the amino-acid table times its deviation from
the synonymous codons in the codon table (log weight minus the mean log weight of its synonymous codons). The
amino-acid level (geometric mean of the synonymous codons, e.g. the acidic D / E A-site effect) is that of the
amino-acid table. The codon dwell model (`codon_dwell_preset("human")`) adds its context
offsets on top, as before.

## Start / stop codon peaks (2026-12-04)

Retired path (`options(coverageSim.dwell_terms = FALSE)`; ignored on the dwell model path, see above):
`codon_bias_options(start_ratio, stop_ratio)` sets the in-frame read excess at the start codon and at the stop codon
relative to a typical codon. Preset defaults: human_v2 / realistic 8 / 8, clean 6 / 6, noisy 3 / 3 (noisy is
deliberately blurred). Source: in-frame start and stop ratios measured on the real Carina v2 libraries (claude-megafst
`coveragesim_peaks_20261203/REPORT.md`, `peaks.R`; table `carina_v2_ratios.csv`). NULL keeps the weight of the
`seq_bias` table (the previous behaviour). Test: `tests/testthat/test_start_stop_peaks.R`.

## Clean preset since 2026-12-03

"clean" is now built like "noisy", in the opposite direction: the codon layer is human_v2 turned down
(`codon_bias_preset("clean")`, half strength), so clean / realistic / noisy are one model family differing only in
strength. Its read geometry is learned from the human ultraperiodic merged track (`ultraperiodic_rfp_geometry()`,
`analysis/geometry_bank/build_ultraperiodic_geometry.R`) with a frame-keeping narrow RNase kernel; the 3'UTR layer is
on at half the human plateau rate. Measured (1000 genes, 2 seeds x 2 replicates, metric code below): frame 0
0.908-0.909 (former clean 0.917-0.919), CDS share 0.977-0.982 (0.979-0.981), codon count excess CV^2 0.14-0.20
(0.014-0.026; realistic 0.32, real p10 0.80), modal length 28 (29), 3% 21 nt reads (0).

Codon table check: a per-codon dwell table learned from the ultraperiodic track correlates with the shipped human
table (`load_seq_bias(type = "codon")`, median of R1-R10) at log-r 0.79 (P site) and 0.69 (A site); the ten
reference libraries agree pairwise at a median log-r of 0.25. Below the ~0.8 bar, so clean keeps human_v2 and the
track is used for geometry only. Former clean: `simulation_preset("clean", clean_model = "legacy")` (identical object,
`codon_bias_preset("clean_legacy")`). The validation table below was measured with the former clean.

## Frame spread between studies (opt-in, 2026-12-03)

`simulation_preset("realistic" | "realistic_heterogeneous_multistudy", frame_spread = TRUE)`: frame 0 of every
simulated library follows its real bank library (wide bank, frame 0 >= 0.4; no frame bias; frame-keeping RNase
kernel). Realistic over 10 draws: 0.41-0.74 (default settings, 8 draws: 0.51-0.62, compressed toward 0.6). Details and
numbers: `docs/REALISTIC_RFP.md`, "Frame spread between studies".

## Noisy read geometry (2026-12-02)

`simulation_preset("noisy")` draws read geometry like "realistic": the geometry bank assigns every simulated library
the read-length shares and A-site offsets of one real human library (`geometry_unit = "study"`: one real study per
simulated study, deterministic from the names, recorded in `<sample>_geometry_source.tsv`). Each drawn library is
then widened (`fragment_geometry$geometry_bank$widen`, `noisy_geometry_widen()`, applied by `widen_geometry()`):

- **+-1 nt offset jitter**, `offset_jitter = 0.2`: 20% of every length / offset cell moves to offset - 1 and 20% to
  offset + 1 (60% stay); the length shares of the real library are kept. Offsets never leave `[0, length)`.
- **Extra short reads**, `short_share = 0.08`, `short_lengths = 20:24`: 8% of all reads, evenly over 20-24 nt, at the
  library's most likely offset with the same +-1 jitter (short footprints keep the 5' end of the full footprint).
  Real human libraries have a median 6% of reads < 25 nt; the bank itself covers 25-36 nt.
- No frame bias table; the wider RNase kernel stays.

The parameters are conservative on purpose: a real library already carries its own frame leakage, so the jitter is
on top of real variation instead of replacing it with a flat spread.

**Legacy option**: `simulation_preset("noisy", noisy_geometry = "legacy_SRR12651187")` gives the geometry "noisy" used
before 2026-12-02 (identical object): the single-library SRR12651187 table with offsets +-1 nt, off-peak offsets
lifted to >= 0.6 x the best (`spread_offset_geometry()`), 12% 20-24 nt reads at offsets 8-12. Its length shares
include rRNA fragments, hence a bimodal 26 / 31 nt profile; the validation numbers below were measured with it.

## Validation against real libraries

One metric code for real and simulated data (`open_workspace/claude-megafst/coverageSim_presets/scripts/metrics_lib.R`):
unit = P-sites on one canonical transcript per gene (ORFik `filterTranscripts(30, 150, 30, longestPerGene = TRUE)`;
the simulated genome has one transcript per gene), P-site offset per read length = the offset in 9-17 nt that maximises
the CDS frame-0 share (the same rule for real and simulated reads), depth = every library thinned to 5e5 mRNA P-sites.
Real: one replicate pair from each of 40 human studies (80 libraries, >= 2e6 unique P-sites, not flagged by the re-trim
audit) and 25 yeast libraries, unique mappers (all mappers for the multimapper share), plus the ultraperiodic merged
tracks. Simulated: 1,000 genes, 2 replicates per preset.

Results (re-measured 2026-12-16 by carina-claude on ab4f77f, dwell model v2 default; same method as the 2026-12-10
table on master 0707329 plus the uORF-reads commit, seed 1, 2 libraries per preset, replicate dispersion from these two read-level
libraries). Value (percentile among the 80 human libraries):

| Metric | human p10 / median / p90 | clean | realistic | noisy |
| --- | --- | --- | --- | --- |
| frame-0 share | 0.46 / 0.57 / 0.80 (ultraperiodic 0.95) | 0.91 (100) | 0.63 (62) | 0.41 (2) |
| genes with frame 0 dominant | 0.83 / 0.99 / 1.00 | 1.00 (99) | 1.00 (99) | 0.79 (9) |
| CDS share | 0.85 / 0.93 / 0.95 | 0.96 (100) | 0.94 (74) | 0.76 (1) |
| 5'UTR share | 0.029 / 0.050 / 0.10 | 0.033 (20) | 0.041 (36) | 0.11 (92) |
| 3'UTR share | 0.015 / 0.018 / 0.040 | 0.006 (0) | 0.018 (46) | 0.13 (96) |
| replicate gene dispersion | -0.001 / 0.0004 / 0.019 | 0.0003 (48) | 0.0072 (72) | 0.18 (100) |
| modal length | 28 / 30 / 32 | 28 | 28 | 28 |
| reads < 25 nt | 0.003 / 0.060 / 0.18 | 0.034 (34) | 0 (0) | 0.080 (62) |
| multimapped share of mRNA reads | 0.19 / 0.27 / 0.33 | 0.09 (0) | 0.24 (24) | 0.59 (100) |
| codon count excess CV^2 | 0.80 / 2.08 / 8.7 | 0.32 (0) | 1.58 (36) | 8.2 (88) |
| max/mean codon count (median gene) | 9.9 / 16.0 / 39 | 6.2 (0) | 14.5 (41) | 36 (86) |

"realistic" lies inside the human range for frame 0, region shares, multimapping, replicate dispersion and the
codon-level heterogeneity (excess CV^2, max/mean codon count; the codon dwell model). "clean" matches the
ultraperiodic reference for frame 0 and is above every real library for CDS share; it stays smoother than real data at
single codons on purpose. "noisy" is at or beyond the edge of the real range for frame 0, frame-0 genes, CDS / UTR
shares, multimapping and dispersion, and at the upper edge for codon-level heterogeneity. Gaps: the modal read length
of every preset (28 nt) is at the 5th percentile of real libraries (median 30 nt); "realistic" has no reads < 25 nt.
The 2026-12-10 values (before the dwell v2 switch) next to these are in
`open_workspace/carina-claude/dwell_v2_review_20261216/validation/validation_6abd532_vs_ab4f77f.csv`.
The 2026-11-23 table (before the geometry bank, end bias, codon dwell model and the uORF-reads change) is in
`open_workspace/claude-megafst/coverageSim_changes/presets_and_limitations.md`.

## Sketch: `realistic_heterogeneous_multistudy` (not the default)

`simulation_preset("realistic_heterogeneous_multistudy")` = "realistic" plus two opt-in layers (2026-11-30; Håkon has not decided on a
default change, so "realistic" is unchanged): `study_profile_options("gamma", alpha = 1.3, corr_length = 5,
library_alpha = 8)` (hierarchical consensus -> study -> library codon profile), `frame_variation_options(sd = 0.15)`
(gene-level frame share; 0.08 with `frame_spread = TRUE`). The mappability layer is not in the preset (review 2026-12-02: on a random simulated genome
it masks ~0 sites but still builds the k-mer index); add `mappability_options("track", ...)` with a real-genome track.
Not covered: RUST at the P/A sites stays flat (the study / library factors are per codon position, not per codon
identity), and the -5 end-bias peak of real libraries is not produced by these layers. Values from claude-megafst `dmn_vs_poisson_20261130/REFLECTION.md` (study alpha 1.2-1.5 per codon,
correlation ~5 codons, library alpha 4-10) and backclaude t64 / t69 (gene frame sd 0.06-0.15).

Read-end protocol per study: each study draws its library method and nuclease from `protocol_mix_observed()` (the study counts behind the shipped
end-bias tables, human + mouse: circularization 0.50, dual ligation 0.28, template switching 0.11, RiboLace 0.11; RNase
I 0.79, four other nucleases 0.05 each) and gets their `method_end_bias()` tables (`fragment_geometry$protocol_mix`).
Compared with circularization + RNase I for all (12 studies x 1 library, 300 genes, same genome, counts and seeds;
real = pipeline terminal-base table of 240 geometry-bank libraries; claude-megafst `cs_w144_20261210/REPORT.md`):

| metric (first and last read base shares) | circularization + RNase I | per-study mix | real |
| --- | --- | --- | --- |
| between-library sd / real sd (median of 8 bases) | 0.07 | 0.43 | 1 |
| energy distance of the per-library vectors to real | 0.44 | 0.24 | 0 |
| mean abs. difference of the median shares | 0.097 | 0.093 | 0 |
| simNGScoverage time, 12 libraries | 557 s | 540 s | |

The median shares are off in both (e.g. 5' A 0.44 vs 0.21 real; real reads include rRNA and trimming effects), so the
level of the end tables is a separate question. `simulation_preset(..., protocol_mix = FALSE)`: circularization + RNase I for all.

Small-scale check with the DMN analysis metrics (250 genes, human lengths, 2 studies x 2 replicates, 3.5 P-sites
per codon, one seed; `open_workspace/claude-megafst/hierprofile_20261130/VALIDATION.md`):

| metric | realistic (human_v2) | realistic_heterogeneous_multistudy | real |
| --- | --- | --- | --- |
| replicate beta-binomial rho, 1 / 5 / 30 codons | 0.043 / 0.025 / 0.008 | 0.046 / 0.031 / 0.011 | 0.060 / 0.028 / 0.006 |
| cross-study rho (codon) | 0.039 | 0.23 | 0.25-0.30 |
| zero codons at 1-3 / 3-10 / 10-30 reads per codon | 0.27 / 0.047 / 0.027 | 0.38 / 0.15 / 0.071 | 0.42 / 0.23 / 0.099 |
| gene-level shared frame sd (t64 metric) | 0.013 | 0.085 | 0.06-0.15 |

Per-nucleotide Dirichlet vs library factor (review 2026-12-02: does `library_alpha` double-count replicate noise with
`dmn_alpha_scale`?). Same setup, deep, `dmn_alpha_scale` 6 (v3) / 12 / 24: replicate rho at 1 codon 0.046 / 0.043 /
0.039, at 5 codons 0.031 / 0.030 / 0.028, at 30 codons 0.011 / 0.010 / 0.008 (real 0.060 / 0.028 / 0.006); zero
codons at 10-30 reads per codon 0.071 / 0.065 / 0.053 (real 0.099). Less per-nucleotide noise fixes the pooled excess
only partly and moves the 1-codon rho and the zeros away from real data, so `realistic_heterogeneous_multistudy` keeps 6. The pooled excess
is more likely codon-shared noise that real libraries lack at 30 codons; revisit with the study-specific alpha.

Remaining gap: zeros at >= 10 reads per codon. In real data 27-48% of those are non-unique P-site 28-mers, which a
random simulated genome does not have (0 masked positions here); use `mappability_options("track", ...)` with a
real-genome track, or a genome with paralogs, to add them. Frame sd 0.08 gave only 0.046 after fragment geometry,
hence 0.15. The first sketch (library alpha 6, library correlation 1 codon) overshot replicate rho (0.082).

## Yeast

The shipped codon, RNase and end-bias tables are human (`*_human.csv`, `realistic_rfp_geometry_SRR12651187.rds`), and
`human_tx_lengths()` / B1 shares are human. A yeast preset needs: yeast transcript lengths (Ensembl yeast has almost
no UTR annotation; use TIF-seq / CAGE UTRs), yeast region shares (real median here: CDS 0.96, 5'UTR 0.019, 3'UTR 0.011),
a yeast codon dwell table (the codon dwell atlas has species fits in `codon_dwell/atlas_<species>/`), a learned yeast
geometry (`learn_fragment_geometry()` on one yeast library, e.g. the ultraperiodic set, modal length 28) and a
multimapper rate (median 0.49 of mRNA reads here, much higher than human because of duplicated ribosomal-protein genes).
The real yeast distribution is measured with the same code (figure), so a yeast preset can be validated the same way.

## Artefacts and uORF counts since 2026-12-03 (Håkon approved 20:10 UTC)

**uORF counts per gene.** `simGenome(uorf_count_probs = )` draws each gene's uORF count from a distribution and caps
it with `max_uorfs` (without it, `max_uorfs` was in practice the exact count per gene, because human leaders nearly
always have room). `human_uorf_count_probs()`: share of 6000 random Ensembl 108 transcripts with a 5'UTR and CDS that
have 0, 1, 2, 3, 4, 5+ uATG-uORFs (ATG in the leader with an in-frame stop before CDS position 300; overlapping uORFs
count): 0.591, 0.190, 0.082, 0.047, 0.025, 0.065 (mean 1.17). These are annotated uATG-uORFs, not translated ones.
clean: cap 1; realistic: cap 5; noisy: human^0.7 (flatter), cap 5.

**PCR duplicates.** `duplication_rate` clean 0.02, realistic 0.10, noisy 0.20. NOT measured: stored products
cannot give a UMI-collapsed vs raw rate (the pipeline trims UMIs and collapses afterwards, raw reads are deleted for
online studies, and fastp's duplication rate in the stored reports is 0.85 for libraries with and without detected
UMIs, i.e. it counts identical footprints, not PCR copies). Provisional, to be replaced by a rate learned from
libraries with raw UMI reads.

**Multimapping.** Flat share of molecules also placed at another alignment (`multimapping_rate`: clean 0.05,
realistic 0.12, noisy 0.35) plus contaminant / paralog sources (`contaminant_sources`, `paralog_sources`,
`contaminant_fraction`; see `simNGScoverage(technical_artifacts=)`): virtual sources whose reads map to 2-6 target genes
at fixed positions and make spikes there; `_multimap_truth.tsv` per library lists source_seq, source_pos,
target_gene, target_pos, n_reads, type, and its n_reads sum equals the contaminant records. The share, number of
targets, hot sites and decay are parameters with provisional defaults (total multimapped molecules realistic 15%,
as before), not yet fitted to per-gene contaminant spike data. Explicit `technical_artifacts` fields passed to
`run_simulation_preset()` override the preset field by field.
