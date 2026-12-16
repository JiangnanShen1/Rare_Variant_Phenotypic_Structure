# Rare Variant Phenotypic Structure

## Requirements

```r
install.packages(c(
  "data.table", "vegan", "ggplot2",
  "SKAT", "ontologyIndex",
  "ontologySimilarity", "CorBin"
))
```

## Tutorial

Clone the repository:

```bash
git clone https://github.com/JiangnanShen1/Rare_Variant_Phenotypic_Structure.git
cd Rare_Variant_Phenotypic_Structure
```

The example uses three files in `data/`.

- **Carrier file** (`carrier.tsv`) lists diagnoses for rare variant carriers.
- **Reference file** (`phenotype_long.tsv`) lists diagnoses for the full cohort.
- **Phenotype list** (`selected_phenotypes.tsv`) lists one phenotype code per line without a header.

The carrier and reference files are tab-delimited and follow the format shown below.

```text
sample_id	phenotype
sample_001	I10
sample_001	N180
sample_002	I10
```

Run the example with four neighbors per phenotype and 1,000 bootstrap replicates.

```bash
Rscript network/run_network.R \
  --carrier=data/carrier.tsv \
  --phenotype=data/phenotype_long.tsv \
  --selected=data/selected_phenotypes.tsv \
  --k=4 --mu=0.4 --iterations=1000 \
  --output=example.tsv
```

The five phenotypes yield 10 pairs. The first two rows of the output are shown below.

| pheno1 | pheno2 | weight_carrier | weight_reference | delta_weight | p_edge |
| ------ | ------ | -------------: | ---------------: | -----------: | -----: |
| N180   | N184   |         0.1033 |           0.0247 |       0.0786 | 0.2428 |
| I10    | N184   |         0.0853 |           0.0182 |       0.0671 | 0.2777 |
