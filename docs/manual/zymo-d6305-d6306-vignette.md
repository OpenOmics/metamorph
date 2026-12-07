# Vignette: ZymoBIOMICS Microbial Community DNA Standard (D6305/D6306)

!!! note "Status"
    The results come from a completed metamorph `--workflow combined` run on two samples (`in3634_1` = D6305, `in3634_2` = D6306). See the [caveats](#6-caveats) for limits on interpreting these results.

## 1. About

[ZymoBIOMICS® Microbial Community **DNA** Standard](https://www.zymoresearch.com/products/zymobiomics-microbial-community-standard) supplies purified genomic DNA from a defined community of 8 bacteria and 2 yeasts. D6305 (200 ng) and D6306 (2,000 ng) contain the same mixture at two input masses. The [vendor datasheet](https://files.zymoresearch.com/datasheets/ds1706_zymobiomics_microbial_community_standards_data_sheet.pdf) tabulates the composition for the matching cellular standard and shows the same mix for the DNA format. By DNA mass, the target is 12% per bacterium and 2% per yeast.

Using purified DNA removes sample extraction as a variable. The results reflect downstream steps such as library preparation, sequencing, and classification.

## 2. Vendor ground truth

The table expresses the vendor's expected composition as genome-copy percentages and renormalizes the 8 target bacteria to sum to 100% for comparison with the abundance estimates.

| Species | Genome Copy % (target, renormalized across 8 bacteria) |
| --- | ---: |
| *Lactobacillus fermentum* | 21.84 |
| *Staphylococcus aureus* | 15.37 |
| *Enterococcus faecalis* | 14.76 |
| *Listeria monocytogenes* | 14.05 |
| *Bacillus subtilis* | 10.41 |
| *Salmonella enterica* | 8.80 |
| *Escherichia coli* | 8.59 |
| *Pseudomonas aeruginosa* | 6.17 |

## 3. Data used in this run

| | `in3634_1` | `in3634_2` |
| --- | --- | --- |
| Product | D6305 | D6306 |
| DNA input mass | 200 ng | 2,000 ng |
| Raw read pairs | 5,356,541 | 5,928,215 |
| Sequencer | MiniSeq (run date 2023-01-23, per the submitter's rawdata-links manifest) | same |
| `--host-genome` used | No | No |

Zymo supplied the D6305 and D6306 samples. A third-party core facility sequenced them, according to the submitted rawdata-links manifest. The metamorph `combined` run omitted `--host-genome`, so yeast reads remained available for classification.

The table summarizes per-sample QC from metamorph's `qc_summary.tsv`.

| Metric | `in3634_1` (D6305) | `in3634_2` (D6306) |
| --- | ---: | ---: |
| Post-trim read pairs | 5,348,510 (99.85%) | 5,919,733 (99.86%) |
| Post-hg38-dehost read pairs | 5,343,788 (99.91% of post-trim) | 5,914,209 (99.91% of post-trim) |
| hg38 host alignment | 0.0883% | 0.0933% |
| Classifier input fragments | 5,343,788 | 5,914,209 |
| Classified (Centrifuger) | 96.02% | 96.18% |
| — bacterial | 92.44% | 92.60% |
| — eukaryotic (yeast + noise) | 2.30% | 2.31% |
| Unclassified | 3.97% | 3.81% |
| QC flags raised | none | none |

## 4. Methodology

Both estimates use the same naming rules. GTDB placeholder suffixes are collapsed, and GTDB names for *B. subtilis*/*spizizenii* and *L. fermentum*/*Limosilactobacillus* are mapped to the standard's species labels.

- **Read-based**: Centrifuger's per-sample species-level abundance (`centrifuger_dna/<sample>_centrifuger_quantification_report.tsv`).
- **Assembly-based**: this run's **own** `--workflow combined` output, built entirely from metaWRAP — `metawrap_binning`/`metawrap_bin_refine` (assembly, binning, bin refinement), `metawrap_bin_refine/dRep/dereplicated_genomes/` (the dereplicated genome set), `metawrap_kmer/GTDBTK_classify_wf/gtdbtk.bac120.summary.tsv` (genome identity), and `mags/<sample>/DNA/<sample>.refstats` (each sample's reads mapped back against that set). Coverage is normalized by dividing recruited bases by genome size. Two bins metaWRAP's own QC rejected were hand-rescued — see Section 5.1 for exactly why, and why one is reported as its own species while the other is reported as a *combined, unseparated* pair rather than either individual species.

!!! note "The assembly-based estimate covers all 8 bacteria, but 2 of them only as one combined category"
    With only 2 samples, this run's own metaWRAP/dRep dereplication recovered genomes for just 5 of the 8 target bacteria outright (`metawrap_bin_refine/dRep/dRep.SMALL_BINSET_WARNING` is present in the output). *E. faecalis* was added by hand as its own species after confirming its rejected bin was real, uncontaminated sequence that only failed on completeness (Section 5.1). *E. coli* and *Salmonella enterica* were **also** added by hand, but as a single combined category — their only candidate bin is a genuine two-organism mixture that cannot be split into two per-species numbers (Section 5.1) — compared against the *sum* of both organisms' individual vendor targets, not either one's target alone. The result is 7 categories (6 individual species + 1 combined pair) that together cover the full 8-bacteria target basis with no artificial exclusion — in the figure (Section 5), the combined category is drawn as alternating stripes of *E. coli*'s and *Salmonella*'s own colors, never as a solid fill, so it's never mistaken for either species individually or for a true zero.

**n = 1 per product** (D6305 and D6306 are two different input masses of the same standard, not replicates of each other) — no standard deviation or significance test is computed anywhere on this page; both samples' values are reported individually.

## 5. Results

**Read-based** (Centrifuger, all 8 bacteria):

| Species | Target % | D6305 read-based % | fold | D6306 read-based % | fold |
| --- | ---: | ---: | ---: | ---: | ---: |
| *Lactobacillus fermentum* | 21.84 | 29.04 | 1.33× | 29.74 | 1.36× |
| *Staphylococcus aureus* | 15.37 | 15.23 | 0.99× | 14.90 | 0.97× |
| *Enterococcus faecalis* | 14.76 | 10.01 | 0.68× | 9.72 | 0.66× |
| *Listeria monocytogenes* | 14.05 | 18.25 | 1.30× | 18.01 | 1.28× |
| *Bacillus subtilis* | 10.41 | 14.62 | **1.40×** | 14.64 | **1.41×** |
| *Salmonella enterica* | 8.80 | 6.06 | 0.69× | 6.04 | 0.69× |
| *Escherichia coli* | 8.59 | 2.23 | **0.26×** | 2.17 | **0.25×** |
| *Pseudomonas aeruginosa* | 6.17 | 4.57 | 0.74× | 4.78 | 0.77× |

**Assembly-based** (this run's own metaWRAP/dRep/GTDB-Tk output — target renormalized across the full 8-bacteria basis, same as the read-based table above, since the combined category below accounts for the remaining 2 species' mass):

| Species / category | Target % | D6305 assembly-based % | fold | D6306 assembly-based % | fold |
| --- | ---: | ---: | ---: | ---: | ---: |
| *Lactobacillus fermentum* | 21.84 | 21.71 | 0.99× | 22.16 | 1.01× |
| *Enterococcus faecalis* | 14.76 | 20.29 | **1.37×** | 20.05 | **1.36×** |
| *Staphylococcus aureus* | 15.37 | 17.80 | 1.16× | 17.39 | 1.13× |
| *Listeria monocytogenes* | 14.05 | 16.72 | 1.19× | 16.51 | 1.17× |
| *E. coli* + *S. enterica* (combined, not separable) | 17.39 | 8.35 | **0.48×** | 8.51 | **0.49×** |
| *Bacillus subtilis* | 10.41 | 10.44 | 1.00× | 10.42 | 1.00× |
| *Pseudomonas aeruginosa* | 6.17 | 4.69 | 0.76× | 4.96 | 0.80× |

See Section 5.1 for exactly how *E. faecalis* was recovered as its own species, and why *E. coli*/*S. enterica* are reported together instead.

![D6305/D6306 composition, read-based and assembly-based, vs. target](../assets/img/zymo_d6305_d6306_composition.png)

The striped segment in the assembly-based bars above (alternating *E. coli*'s and *Salmonella*'s own colors) is a real measurement — metamorph recovered their combined genomic mass — but it is **not** a per-species number for either organism; it's compared against the sum of both organisms' individual targets, never against either one alone.

The yeast percentages are shown separately from the bacterial totals.

| | D6305 read-based | D6306 read-based |
| --- | ---: | ---: |
| *Saccharomyces cerevisiae* | 0.4408% | 0.4325% |
| *Cryptococcus neoformans* | 0.0000% | 0.0000% |

### 5.1 Why *E. coli*/*Salmonella* only have a number together, and why *E. faecalis* has its own

metaWRAP's `bin_refinement` step keeps a bin only if it clears completeness ≥50% and contamination ≤5%. Checking the bins it *rejected* (`metawrap_binning/<sample>/{metabat2,maxbin2}_bins.stats`, before refinement) shows two different failure modes, not one:

- **A genuine two-organism chimera for *E. coli*/*Salmonella enterica*.** MetaBAT2 placed both into a single bin per sample, flagged by CheckM's own lineage call as `Enterobacteriaceae` (the family both belong to) at 91–99% completeness but **86–98% contamination**. Mapping that bin against the vendor's reference genomes with Mash confirms it's a real mixture, not noise from an unrelated organism — it sits almost exactly equidistant between the *E. coli* and *Salmonella* references (distance 0.0194 vs. 0.0199). MaxBin2 did better, mostly separating them into an *E. coli*-dominant bin (0.0186 vs. 0.0706 to the two references) and a *Salmonella*-dominant bin (0.0150 vs. 0.0525) — but each still carried 10.6% and 37.3% contamination respectively, both well past the 5% ceiling. Every candidate bin for either organism, from either binner, fails refinement — there is no single-organism bin for dRep to ever see, and no honest way to split a chimeric bin's coverage between two species without inventing a per-contig classification step metaWRAP/metamorph never performs. **What is honest to report**: the chimeric bin's *total* coverage, since it genuinely represents both organisms' combined genomic mass — just not divisible between them. The best candidate (`in3634_2_bin.9`, 99.27% complete, 9.12 Mb — close to the sum of the two real genomes, ~4.9 + 4.8 Mb, consistent with holding near-complete copies of both) was added by hand to the mapping index as **one combined category**, reported against the *sum* of both organisms' vendor targets.
- **A real but incomplete genome for *E. faecalis*.** A bin in each sample (`in3634_1_bin.2`, `in3634_2_bin.8`) is **zero contamination** and, per Mash, clearly real *E. faecalis* sequence (distance 0.034, far closer than any other reference genome) — it failed refinement only on completeness (35–41% of expected marker genes, below the 50% floor). Since there's no mixing problem here, this bin was added by hand as its own species, compared against its own individual target.

Both rescued bins were added to the same combined 7-genome mapping index (the 5 real dRep winners + these 2) and both samples' reads were remapped against it with the exact same `bbsplit.sh` invocation and parameters metamorph's own `bbtools_index_map` rule uses (`minid=0.90`, `sortscafs=f`, `nzo=f`) — the assembly-based table above includes the result.

The Mash heatmap compares the genomic similarity of the 10 reference genomes in the standard.

![Pairwise Mash distance heatmap, 10 ZymoBIOMICS reference genomes](../assets/img/zymo_mash_heatmap.png)

*E. coli* and *Salmonella enterica* have the smallest Mash distance in the heatmap (0.16, compared with 0.20 for the next-closest bacterial pair). Their genomic similarity helps explain why they were recovered as a single mixed bin.

!!! note "Both rescues are hand-built additions, not something `metamorph run` itself produces"
    Section 7's claim that this page uses no external tools refers to *parameters and binaries* (same `bbsplit.sh`, same flags as metamorph's own rule) — but the decision to add bins metaWRAP's own QC rejected, and remap reads against them, is an analysis-script judgment call made for this page, not pipeline behavior. A real `metamorph run` on this data would stop at 5 recovered genomes, exactly as `dRep`/GTDB-Tk's output already shows. The combined *E. coli*/*Salmonella* category in particular is **not** a claim that metamorph detected and distinguished both organisms — it's the opposite: a documented, honest statement that it couldn't, with the one number it legitimately could produce (their total) reported instead of silence or a wrong split.

### Agreement between the two estimates

- ***Bacillus subtilis*.** The read-based estimate was 1.40–1.41× the vendor target. The assembly-based estimate was 1.00× in both samples.
- **Combined *E. coli* and *Salmonella enterica*.** The read-based estimates were below the individual targets (0.25–0.26× and 0.69×). The assembly-based estimate was 0.48–0.49× the combined target.
- ***Enterococcus faecalis*.** The read-based estimate was below target (0.66–0.68×), and the rescued assembly-based estimate was above target (1.36–1.37×). Coverage estimates from an incomplete bin may skew high because assembly can preferentially capture higher-coverage regions first (Section 5.1).
- ***Lactobacillus fermentum*.** The read-based estimate was above target (1.33–1.36×). The assembly-based estimate was close to target (0.99–1.01×).
- ***Staphylococcus aureus* and *Listeria monocytogenes*.** Both methods estimated abundances above target, at 1.13–1.16× for *S. aureus* and 1.17–1.30× for *L. monocytogenes*.
- ***Pseudomonas aeruginosa*.** Both methods estimated abundances below target (0.69–0.81×).

These comparisons are descriptive because there is one sample per input mass.

## 6. Caveats

- **No replication.** Each input mass has one sample, so the analysis reports descriptive results without a significance test.
- **Yeast screening.** The run omitted `--host-genome`. Read-based classification detected *S. cerevisiae* at about 0.43% and reported 0.0000% for *C. neoformans* in both samples.
- **The in-run assembly-based estimate covers all 8 bacteria, but 2 of those 8 (*E. coli*, *Salmonella*) only as one combined, unseparated category, and both additions beyond the pipeline's own 5 are hand-rescued bins, not pipeline output.** metaWRAP/dRep/GTDB-Tk recovered 5 genomes outright (`SMALL_BINSET_WARNING`, Section 4); *E. faecalis* and the *E. coli*/*Salmonella* chimera were both added by hand after confirming via Mash what each rejected bin actually was (Section 5.1) — a judgment call made for this page, not something `metamorph run` itself would do. The combined bin supplies a single abundance estimate for the pair.
- **D6305 vs. D6306 look like the same measured composition.** Every species' read-based % is within about half a percentage point between the two masses, and the two samples' assembly-based numbers (for the 5 recovered species) agree just as closely — consistent with both being the same purified-DNA mixture, just more or less of it. The vendor's own datasheet suggests input mass mainly affects downstream PCR chimera formation and GC bias in library prep, not composition at the DNA level directly; nothing in this run's results contradicts that, but this run never varied PCR cycle count to test it directly.

## 7. Reproducing this page

To reproduce this analysis with the vendor's D6305 and D6306 samples, use [`metamorph run --workflow combined`](../usage/run.md) and omit `--host-genome`. The original samples are internal. The read-based numbers and the 5 pipeline-native assembly-based genomes come directly out of that invocation's `metagenome_results/`. The other 2 categories (*E. faecalis*, and the combined *E. coli*/*Salmonella* pair — Section 5.1) each required one additional manual `bbsplit.sh` run (same binary/parameters as metamorph's own `bbtools_index_map` rule) against a hand-built 7-genome reference set — not something `metamorph run` produces on its own.

The analysis and plotting scripts, saved summaries, and remapping inputs are in the [Zymo module of metamorph-vignettes](https://github.com/OpenOmics/metamorph-vignettes/tree/main/zymo). Its README lists the inputs and commands for regenerating the results and figures.
