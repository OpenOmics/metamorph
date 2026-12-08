# ZymoBIOMICS DNA Standard (D6305)

By [Gary Zhang](https://github.com/GaryZhangYue), [Skyler Kuhn](https://github.com/skchronicles), and [Ryan Routsong](https://github.com/rroutsong)

D6305 contains **eight bacteria and two yeasts**. All three read classifiers called all eight bacteria and *Saccharomyces cerevisiae*. Only Kraken 2 also called *Cryptococcus neoformans* at species rank. The assembly analysis assessed the eight bacteria and recovered **five** as refined metagenome-assembled genomes (MAGs). This comparison uses one library, `in3634_1`, from the December 7, 2026 metamorph run (commit `94443f4`). <sup><a href="#ref-1" aria-label="Reference 1">1</a></sup>

## Expected and observed species shares

![Three radial plots compare the D6305 read classifiers and refined MAGs with their genome-copy, DNA-mass and recovered-species targets.](../assets/img/zymo_d6305_radial.png)

**Figure 1.** Each spoke represents a species. The dashed line traces the expected species shares for each comparison. Colored points show observed shares on the same 0–35% scale, increasing outward and upward. In the genome-copy panel, the gap at *C. neoformans* marks its absence from the Centrifuger index. MetaPhlAn’s point at the origin marks an indexed species with no call. The MAG panel shows all five bins that passed refinement, each from a different expected bacterium.

MetaPhlAn tracked the genome-copy target more closely than Centrifuger for *E. coli* (8.12% and 2.22%, respectively, against 8.51%). In the DNA-mass comparison, Kraken assigned 22.82% to *L. fermentum* against a 12.00% target.

## D6305 composition

![D6305 read profiles for eight bacteria and two yeasts, and five refined bacterial MAGs, compared with their theoretical targets.](../assets/img/zymo_d6305_d6306_composition.png)

**Figure 2.** Dark outlines mark theoretical targets. Kraken 2 and MetaPhlAn cover all ten organisms. Centrifuger covers nine and lacks *C. neoformans*. ND means a species was indexed but received no species-level call. The yeast columns give the percentages in the read-based bars. Compare Centrifuger and MetaPhlAn with the **genome-copy target**, and Kraken 2 with the **DNA-mass target**. The assembly panel covers bacteria only. The **MAGs passing the default threshold (50%/5%)** bar includes every final bin with at least 50% CheckM completeness and at most 5% contamination. Each share is the bin’s unambiguously mapped bases divided by its length, normalized across all passing bins. **Recovered target** rescales the vendor’s genome-copy proportions over the same five. All bars sum to 100% within their comparison. <sup><a href="#ref-2" aria-label="Reference 2">2</a></sup>

### Read-based results

Centrifuger classified 5,131,310 of 5,343,788 input fragments (96.02%). The ten target species accounted for 93.51% of its reported abundance and more than 99.99% of the MetaPhlAn 4 marker profile (January 2026 database). Kraken 2 classified 99.43% of input fragments. Its ten target species clades accounted for 2,473,315 fragments (46.28% of input), the denominator for its plotted bar. We grouped *B. spizizenii* with the vendor’s *B. subtilis* and *Limosilactobacillus fermentum* with *L. fermentum*.

Kraken 2 assigned **89,188** fragments to *S. cerevisiae* and **102,534** to *C. neoformans*, including their descendants. These represent **1.67% and 1.92% of all input fragments**, respectively. Centrifuger assigned fragments to the genus *Cryptococcus*. Its index lacks a *C. neoformans* reference, so those assignments cannot establish a species-level call.

| Species | Centrifuger (%) | MetaPhlAn 4 (%) | Genome-copy target (%) | Kraken 2 (%) | DNA-mass target (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| *Pseudomonas aeruginosa* | 4.55 | 4.55 | 6.11 | 6.81 | 12.00 |
| *Escherichia coli* | 2.22 | 8.12 | 8.51 | 2.75 | 12.00 |
| *Salmonella enterica* | 6.03 | 8.49 | 8.71 | 7.42 | 12.00 |
| *Lactobacillus fermentum* | 28.90 | 19.39 | 21.63 | 22.82 | 12.00 |
| *Enterococcus faecalis* | 9.96 | 16.25 | 14.62 | 20.84 | 12.00 |
| *Staphylococcus aureus* | 15.16 | 18.24 | 15.22 | 7.34 | 12.00 |
| *Listeria monocytogenes* | 18.17 | 13.93 | 13.92 | 2.86 | 12.00 |
| *Bacillus subtilis* | 14.55 | 10.54 | 10.32 | 21.40 | 12.00 |
| *Saccharomyces cerevisiae* | 0.47 | 0.49 | 0.57 | 3.61 | 2.00 |
| *Cryptococcus neoformans* | <sup><a href="#read-index-absent" aria-label="Footnote: absent from index">†</a></sup> | <sup><a href="#read-no-call" aria-label="Footnote: not detected">‡</a></sup> | 0.37 | 4.15 | 2.00 |

<span id="read-index-absent">†</span> Absent from index. The Centrifuger index lacks a reference for *C. neoformans*.<br>
<span id="read-no-call">‡</span> ND (not detected). MetaPhlAn includes *C. neoformans* in its catalogue but reported no species-level call for this sample.

Together, *E. coli* and *S. enterica* accounted for **8.24%** by Centrifuger and **16.61%** by MetaPhlAn 4, against a **17.23%** genome-copy target. Kraken 2 assigned them 10.17% of target-clade fragments against a combined 24.00% DNA-mass target.

## Assembly-based results

GTDB-Tk classifies bacterial and archaeal genomes. The eight bacteria are the only D6305 members within that scope, so the MAG and bin-refinement plots exclude both yeasts. All five passing MAGs belonged to expected bacteria, one each for *P. aeruginosa*, *L. fermentum*, *S. aureus*, *L. monocytogenes* and *B. subtilis*. The run summary, refined bin FASTAs and CheckM records all report five MAGs. We verified their identities using the GTDB-Tk classifications of their dRep cluster representatives. To keep the estimate specific to this sample, we remapped its reads to its own five refined bins with BBSplit. The MAG bar uses unambiguously mapped bases divided by bin length. **There is no MAG abundance estimate for *E. coli*, *S. enterica* or *E. faecalis*.** Together they account for 32.15% of the bacterial genome-copy target.

![Centrifuger calls for the three missing species alongside the completeness and contamination of their candidate bins.](../assets/img/zymo_d6305_d6306_refinement.png)

**Figure 3.** Seven MetaBAT2 or MaxBin2 candidates had one of the three missing bacteria as their nearest vendor reference by Mash. Hollow symbols show their CheckM estimates. All seven fell outside the passing region (at least 50% completeness and at most 5% contamination). The two clean *E. faecalis* candidates overlap at 35.2% completeness.

| Closest reference | Why the candidates failed |
| --- | --- |
| *E. coli* | MaxBin2 bin 6 was 71.94% complete with **12.64% contamination**. |
| *S. enterica* | MaxBin2 bin 7 was 75.47% complete with **23.43% contamination**. MetaBAT2 bin 9 was almost equally close to *Salmonella* and *E. coli* and had **86.05% contamination**, consistent with a mixed bin. |
| *E. faecalis* | Two clean bins were only **35.20% complete**. Two others reached 60.34% completeness but had **22.41% and 25.86% contamination**. |

## Reference genome similarity

![Pairwise Mash distances among the ten vendor reference genomes. E. coli and Salmonella are the closest pair.](../assets/img/zymo_mash_heatmap.png)

**Figure 4.** *E. coli* and *S. enterica* are the closest pair in the vendor reference panel (Mash distance **0.1642**). The mixed D6305 candidate was much closer to both genomes, at **0.0202** and **0.0189**, respectively. Its CheckM contamination estimate explains its rejection. <sup><a href="#ref-3" aria-label="Reference 3">3</a></sup>

## Recreating the analysis

Download both FASTQs for `in3634_1` and list their local paths under the `DNA` header in a metamorph samplesheet. Run `metamorph run --workflow combined --samplesheet samplesheet.tsv --output output` with the database versions documented for this run. From the analysis module’s `zymo/` directory, run `bash profile_d6305.sh` with the resulting `metagenome_results/` directory, vendor v3 genomes, PlusPF database and job scratch directory. To redraw the figures directly from the bundled tables, run `Rscript build_d6305_radial.R` for Figure 1, `python build_d6305_figures.py` for Figures 2 and 3, and `python build_mash_heatmap.py mash_grid_results.tsv` for Figure 4. <sup><a href="#ref-4" aria-label="Reference 4">4</a></sup>

## Database coverage for this run

| Method and database | Coverage of the D6305 standard |
| --- | --- |
| **Kraken 2** · PlusPF, `k2_pluspf_20241228` | **10/10** species have indexed minimizers in their species clades. The fungal library includes *S. cerevisiae* S288C (tax ID 4932 at species rank) and *C. neoformans* JEC21 (species tax ID 5207). Both species were called. <sup><a href="#ref-5" aria-label="Reference 5">5</a></sup> |
| **MetaPhlAn 4** · `mpa_vJan26_CHOCOPhlAnSGB_202605` | **10/10** species are represented in the marker catalogue. The profile reports *S. cerevisiae* under `EUK4932`, a group that also lists other *Saccharomyces* labels. *C. neoformans* has its own entry (`EUK5207`) and received no call in D6305. <sup><a href="#ref-6" aria-label="Reference 6">6</a></sup> |
| **Centrifuger** · `cfr_gtdb_r226+refseq_hvfc` | **9/10** species are represented in the indexed genome list (`centrifuger-inspect --summary`). It includes all eight bacterial targets and *S. cerevisiae* S288C. Its *Cryptococcus* references are *C. bacillisporus*, *C. decagattii* and *C. depauperatus*. <sup><a href="#ref-7" aria-label="Reference 7">7</a></sup> |
| **GTDB-Tk** · v2.3.2, GTDB R207 | The database classifies bacteria and archaea. For this standard, eight bacterial species were eligible for the MAG comparison and five yielded passing MAGs. Yeasts are outside its taxonomic scope. <sup><a href="#ref-8" aria-label="Reference 8">8</a></sup> |

## References

1. <span id="ref-1"></span>**Sequencing data.** Zymo EpiQuest project `in3634`, sample `in3634_1` (`Sample1`), MiniSeq run dated January 23, 2023 (`miniseq1.230123` in the submitter’s raw-data manifest). Both files match the analysis inputs by byte count and S3 multipart checksum. The vendor FASTQs contain 5,356,541 raw read pairs. Their Illumina headers identify instrument `MN00152`, run `372`, and flow cell `000H5F57L`. [Read 1 (FASTQ.gz)](https://epiquest.s3.us-east-1.amazonaws.com/epiquest_in3634/K5E47BKPEBDRMDWGFJKYPZTRVHN3FWGP/rawdata/miniseq1.230123/in3634_1_R1.fastq.gz) · [Read 2 (FASTQ.gz)](https://epiquest.s3.us-east-1.amazonaws.com/epiquest_in3634/K5E47BKPEBDRMDWGFJKYPZTRVHN3FWGP/rawdata/miniseq1.230123/in3634_1_R2.fastq.gz)
2. <span id="ref-2"></span>**D6305 DNA standard.** Table 1 gives the DNA-mass and genome-copy proportions used for the theoretical targets. [Product page](https://www.zymoresearch.com/products/zymobiomics-microbial-community-dna-standard) · [D6305 manual, Table 1](https://files.zymoresearch.com/protocols/_d6305_d6306_zymobiomics_microbial_community_dna_standard.pdf#page=4)
3. <span id="ref-3"></span>[Vendor reference genomes](https://zymo-files.s3.amazonaws.com/BioPool/ZymoBIOMICS.STD.refseq.v3.zip)
4. <span id="ref-4"></span>[Analysis scripts, database versions and full commands](https://github.com/OpenOmics/metamorph-vignettes/tree/main/zymo)
5. <span id="ref-5"></span>**Kraken 2.** [Index inspection report](https://genome-idx.s3.amazonaws.com/kraken/pluspf_20241228/inspect.txt) · [Sequence library manifest](https://genome-idx.s3.amazonaws.com/kraken/pluspf_20241228/library_report.tsv)
6. <span id="ref-6"></span>**MetaPhlAn 4.** [Species catalogue](https://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/mpa_vJan26_CHOCOPhlAnSGB_202605_species.txt.bz2)
7. <span id="ref-7"></span>**Centrifuger.** [Prebuilt index catalogue](https://github.com/mourisl/centrifuger/blob/master/centrifuger-download)
8. <span id="ref-8"></span>**GTDB-Tk.** [GTDB-Tk documentation](https://ecogenomics.github.io/GTDBTk/)
9. <span id="ref-9"></span>**Related log-distribution standards.** The D6311 product page and manual describe DNA Standard II. The data sheet covers the cellular and DNA versions of Standard II. [D6311 product page](https://www.zymoresearch.com/products/zymobiomics-microbial-community-dna-standard-ii-log-distribution) · [D6311 manual](https://files.zymoresearch.com/protocols/_d6311_zymobiomics_microbial_community_dna_standard_ii_%28log_distribution%29.pdf) · [Standard II data sheet](https://files.zymoresearch.com/datasheets/ds1701_zymobiomics_microbial_community_standard_ii_data_sheet.pdf)
