
This folder contains the script used to infer the parent-of-origin on the example data of the 1,000 Genome Projects.

It **will** cover all the steps from the data download and QC, to the parent-of-origin inference and association testing.

**Note that this is still under developments.**

## Steps, in order

1. `step0_download_genotype`: example data, and chrX with men coded as diploid.
2. `step1_surrogate_parents`: relatedness (`step0_compute_relatedness.sh`), parents, siblings and groups of more distant relatives (`step1_cluster_relatives.sh`), the unrelated panel (`step2_get_100_unrelated.sh`), then the side step before phasing (`step3_assign_sides.sh`, added in this fork).
3. `step2_interchromosomal_phasing`: THORIN maps IBD with the relative groups and builds the scaffold; SHAPEIT5 phases with it.
4. `step3_parental_side_determination`: chrX, sibling crossovers and mtDNA tell which parent each phased haplotype came from, and are combined.
5. `step4_impute_haplotypes` and `step5_encode_parental_haplotypes`.

## Side step before phasing

THORIN's scaffold takes one relative group per parent, so G1 and G2 are taken to be on opposite sides. Two groups that are not related to each other can still be on the same side, for example the mother's maternal and paternal relatives, and a target with three or more groups keeps only its closest relative.

`step1_surrogate_parents/step3_assign_sides.sh` puts every group on a parental side before phasing, from the IBD overlap between groups, chrX in men and, when there are calls, mtDNA. It merges the groups on each side, so the scaffold gets at most two groups, each holding all the relatives on one side. It then writes the merged groups as `data/Relatives.group` (and the male-target and benchmark files), so steps 3 and 4 run unchanged; the files from the clustering are kept in `data/before_sides/`. It needs this fork's THORIN build (`make` or `build_conda.sh`): `bin/thorin_v1.3_static` has no `--ibd-groups` option.


