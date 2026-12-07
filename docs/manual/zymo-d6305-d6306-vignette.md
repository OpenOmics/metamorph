# ZymoBIOMICS DNA Standard (D6305/D6306)

Centrifuger detected **all eight expected bacteria in both samples**. The assembly workflow recovered quality-filtered metagenome-assembled genomes (MAGs) for **five of eight**. Reads and assembled sequence supported *Escherichia coli*, *Salmonella enterica*, and *Enterococcus faecalis*, but none yielded a bin that passed refinement. Together they represent **32.15%** of the expected bacterial genome copies.

## Run and samples

D6305 and D6306 are two catalog sizes of the same purified-DNA community. The `combined` run completed on December 7, 2026 with metamorph `0.1.0-beta` (commit `52902e0`). The vendor’s two yeast genomes were used for host screening. With one sample per catalog size, the results describe this run. [Zymo DNA Standard manual, Table 1](https://files.zymoresearch.com/protocols/_d6305_d6306_zymobiomics_microbial_community_dna_standard.pdf#page=4)

| Run metric | D6305 (`in3634_1`) | D6306 (`in3634_2`) |
| --- | ---: | ---: |
| Raw read pairs | 5,356,541 | 5,928,215 |
| Read pairs after trimming | 5,348,510 | 5,919,733 |
| Read pairs after yeast screening | 5,142,504 | 5,691,785 |
| Share of trimmed read pairs removed by screening | 3.85% | 3.85% |
| Fragments classified by Centrifuger | 4,994,234 (97.12%) | 5,536,170 (97.27%) |

Classification percentages use the fragments entering Centrifuger as the denominator.

## Composition compared with the vendor target

![Genome-copy composition for the vendor target and both samples. The assembly panel identifies E. coli, S. enterica and E. faecalis as missing from the recovered MAG set.](../assets/img/zymo_d6305_d6306_composition.png)

**Figure 1.** The upper panel compares both samples with the eight-species bacterial target. The lower panel rescales both the measurements and the target over the five species with passing MAGs. This shows abundance agreement **among recovered species**. The other three have no assembly-based abundance estimate.

### Read-based results

Centrifuger estimates abundance from classified reads and genome length. We grouped species-label suffixes and matched *B. spizizenii* and *Limosilactobacillus fermentum* to the vendor’s *B. subtilis* and *L. fermentum* labels. The eight target species accounted for 93.49% and 93.60% of the reported abundance before rescaling them to 100%. [Centrifuger quantification](https://github.com/mourisl/centrifuger#quantification-taxonomic-profiling)

| Species | Vendor target (%) | D6305 (%) | D6306 (%) |
| --- | ---: | ---: | ---: |
| *Pseudomonas aeruginosa* | 6.17 | 4.57 | 4.78 |
| *Escherichia coli* | 8.59 | 2.23 | 2.17 |
| *Salmonella enterica* | 8.80 | 6.06 | 6.04 |
| *Lactobacillus fermentum* | 21.84 | 29.04 | 29.74 |
| *Enterococcus faecalis* | 14.76 | 10.01 | 9.72 |
| *Staphylococcus aureus* | 15.37 | 15.23 | 14.90 |
| *Listeria monocytogenes* | 14.05 | 18.25 | 18.01 |
| *Bacillus subtilis* | 10.41 | 14.62 | 14.64 |

All eight had uniquely classified reads. The two samples agreed within 0.70 percentage points per species, although both underestimated *E. coli* and *S. enterica*. Even pooled, the pair accounted for **8.28%** and **8.20%** against a **17.39%** target.

### Assembly-based results

After bin refinement and dRep dereplication, GTDB-Tk assigned six MAGs to five target species. Two MAGs were *Listeria*. We used the more complete one (99.45% versus 54.09%) and estimated each species’ coverage from unambiguously mapped bases divided by assembled length. Ambiguous read mappings between the *Listeria* bins may contribute to its low estimate.

| Species | Vendor target (%) | D6305 (%) | D6306 (%) |
| --- | ---: | ---: | ---: |
| *Pseudomonas aeruginosa* | 9.09 | 7.48 | 7.89 |
| *Lactobacillus fermentum* | 32.19 | 34.57 | 35.18 |
| *Staphylococcus aureus* | 22.65 | 28.43 | 27.67 |
| *Listeria monocytogenes* | 20.72 | 12.86 | 12.67 |
| *Bacillus subtilis* | 15.35 | 16.66 | 16.59 |

### Why three species dropped out at refinement

Centrifuger can identify a species from individual reads. Assembly-based recovery also requires grouping assembled contigs into a sufficiently complete, clean genome bin. MetaWRAP used CheckM estimates with a **50% minimum completeness** and a **5% maximum contamination**. Duplicated single-copy marker genes raise the contamination estimate because they suggest a bin contains sequence from multiple genomes.

![Both samples have read-based calls for E. coli, S. enterica, and E. faecalis. All 14 corresponding candidate bins lie outside the passing region.](../assets/img/zymo_d6305_d6306_refinement.png)

**Figure 2.** Colored bars show read-based abundance for the three species missing from the final MAG set. Each hollow marker is a candidate assembly bin, with its shape indicating the nearest vendor reference by Mash distance. Seven candidates per sample matched these species. All fell outside the shaded passing region. The two high-contamination bins labeled “Near-tie” had Mash distances to *E. coli* and *S. enterica* within 0.002 of one another.

We compared 38 saved MetaBAT2 and MaxBin2 candidates with the ten vendor genomes using Mash. The table gives representative failed candidates and their **CheckM completeness / contamination**. Bin numbers are local to each sample and binner.

| Closest vendor reference | D6305 candidate | D6306 candidate | Failed criterion |
| --- | --- | --- | --- |
| *E. coli* | MaxBin2 bin 6 · 71.94% / **14.37%** | MaxBin2 bin 6 · 62.66% / **7.76%** | Excess contamination |
| *S. enterica* | MaxBin2 bin 7 · 73.74% / **23.43%** | MaxBin2 bin 7 · 90.96% / **37.82%** | Excess contamination |
| *E. faecalis* | MetaBAT2 bin 5 · **37.93%** / 0% | MetaBAT2 bin 1 · **43.10%** / 0% | Insufficient completeness |

For *E. coli* and *Salmonella*, MaxBin2 produced candidates closest to each species, but even the cleaner candidates exceeded 5% contamination. MetaBAT2 grouped sequence matching both references into a single candidate in each sample. Those bins had **86.05%** and **97.71%** estimated contamination, consistent with mixed bins. For *E. faecalis*, multiple low-contamination bins matched the reference, but each was incomplete. In each sample a more complete MaxBin2 candidate reached **60.34%** completeness but also **25.86%** contamination. Manually including these candidates would describe a different analysis from the pipeline’s five-species result.

## Reference genome similarity

![Mash distance matrix for the ten vendor reference genomes, with the E. coli and Salmonella pair outlined.](../assets/img/zymo_mash_heatmap.png)

**Figure 3.** *E. coli* and *S. enterica* were the closest reference pair (Mash distance **0.1642**, next closest **0.2038**). The heatmap gives context for the mixed bins. The candidate-level comparisons and CheckM results above identify the actual refinement failures. Both samples share this reference panel. [Vendor v3 reference genomes](https://zymo-files.s3.amazonaws.com/BioPool/ZymoBIOMICS.STD.refseq.v3.zip)

## Reproducing the comparisons

The Zymo module includes the composition scripts, figure inputs, and `zymo_d6305_d6306_candidate_qc.tsv`. The candidate table joins each binner’s `named_*_bins.stats` with the two closest vendor references by Mash distance (Mash 2.3, k = 21, sketch size 500,000). [Zymo analysis module](https://github.com/OpenOmics/metamorph-vignettes/tree/main/zymo) · [metamorph run options](../usage/run.md)
