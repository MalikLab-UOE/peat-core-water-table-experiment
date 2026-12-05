# Peat Core Experiment

Data and analysis code for a peat-core experiment investigating how ecosystem
health, peat depth and water-table dynamics shape microbial and viral communities.
The metagenomic dataset comprises 90 samples from 15 cores, spanning natural,
restored and damaged peatlands, two depths and three sampling stages.

## Repository organization

- **Data/** — original project inputs and the final per-vMAG provirus classification table.
- **Scripts/** — R analysis and plotting code, with an entry point for each figure.
- **Notebooks/** — figure-oriented R Markdown notebooks.
- **Plots/** — confirmed figures and their retained embedded assets.
- **docs/** — figure captions.
- **Tables/** — reserved for results generated when the scripts are run.

No previously generated intermediate datasets, HTML reports or validation files
are supplied as analysis inputs. Original file names and project subdirectories
are preserved under `Data/`; shared inputs are stored only once. The provirus
workspace is replaced by a compact final classification table, as described below.

## Figures

| Figure | Analysis | Notebook | Code |
|---|---|---|---|
| [1](Plots/Figure_1/Figure_1.png) | Environmental responses | [Rmd](Notebooks/Figure_1.Rmd) | [R](Scripts/Figure_1.R) |
| [2](Plots/Figure_2/Figure_2.png) | Community diversity and taxonomy | [Rmd](Notebooks/Figure_2.Rmd) | [R](Scripts/Figure_2.R) |
| [3](Plots/Figure_3/Figure_3.png) | Community and host-phylum VMR | [Rmd](Notebooks/Figure_3.Rmd) | [R](Scripts/Figure_3.R) |
| [4](Plots/Figure_4/Figure_4.png) | Provirus-associated abundance and oxygen | [Rmd](Notebooks/Figure_4.Rmd) | [R](Scripts/Figure_4.R) |
| [5](Plots/Figure_5/Figure_5.png) | Auxiliary viral genes and metabolic depth patterns | [Rmd](Notebooks/Figure_5.Rmd) | [R](Scripts/Figure_5.R) |
| [S1](Plots/Supplementary_Figure_1/Supplementary_Figure_1.png) | Original DESeq2 abundance groups | [Rmd](Notebooks/Supplementary_Figure_1.Rmd) | [R](Scripts/Supplementary_Figure_1.R) |
| [S2](Plots/Supplementary_Figure_2/Supplementary_Figure_2.png) | Microbial–viral coupling | [Rmd](Notebooks/Supplementary_Figure_2.Rmd) | [R](Scripts/Supplementary_Figure_2.R) |
| [S3](Plots/Supplementary_Figure_3/Supplementary_Figure_3.png) | Viral components and VMR changes | [Rmd](Notebooks/Supplementary_Figure_3.Rmd) | [R](Scripts/Supplementary_Figure_3.R) |
| [S4](Plots/Supplementary_Figure_4/Supplementary_Figure_4.png) | Protein-cluster overlap | [Rmd](Notebooks/Supplementary_Figure_4.Rmd) | [R](Scripts/Supplementary_Figure_4.R) |
| [S5](Plots/Supplementary_Figure_5/Supplementary_Figure_5.png) | Co-occurrence networks | [Rmd](Notebooks/Supplementary_Figure_5.Rmd) | [R](Scripts/Supplementary_Figure_5.R) |
| [S6](Plots/Supplementary_Figure_6/Supplementary_Figure_6.png) | Functional variation and depth contrasts | [Rmd](Notebooks/Supplementary_Figure_6.Rmd) | [R](Scripts/Supplementary_Figure_6.R) |
| [S7](Plots/Supplementary_Figure_7/Supplementary_Figure_7.png) | Baseline hydrology and moss cover | [Rmd](Notebooks/Supplementary_Figure_7.Rmd) | [R](Scripts/Supplementary_Figure_7.R) |

## Running the analyses

Open `peat-core-experiment.Rproj`, or run commands from the repository root.

```sh
Rscript Scripts/install_dependencies.R
Rscript Scripts/Figure_5.R
```

To run another figure, use its entry point in the table above. Generated results
go to `Tables/Recomputed/` and plots to `Plots/Recomputed/`, both ignored by Git.
They do not overwrite the confirmed figures. The scripts reconstruct analyses
and plot components; manually assembled slide layouts and experimental-design
schematics are retained in `Plots/`, not recreated programmatically.

```r
rmarkdown::render("Notebooks/Figure_5.Rmd")
```

R 4.4+ is recommended. The retained `renv.lock` records the earlier project
environment; a fresh cross-platform restoration has not been tested.
HTML notebook rendering also requires Pandoc (included with RStudio).

## Inputs and analysis scope

`Data/` contains the original sample metadata, read totals, per-sample CoverM
tables, environmental measurements, taxonomy and host predictions, protein
clusters, predicted proteins and CheckAMG annotations. These are downstream
analysis inputs, **not raw sequencing reads or BAM files**. The original
`hvlinks/.RData` supplies the existing host-link objects; other workspace objects
are not used.

`Data/provirus/vMAG_provirus_classification.tsv` contains two columns, `vMAG`
and `Status`, covering all 6,479 vMAGs: 163 `provirus` and 6,316 `non-provirus`.
These labels retain the original project's `provirus_vmags_seqname_clean`
classification, extracted from its `provirus/.RData`; no new prediction was run.
Only the final table is included in this repository, not the provirus workspace.

Main analyses use Trimmed Mean coverage. Figure 2's updated DESeq2 selection uses
read counts; Supplementary Figure 1 deliberately retains its earlier
coverage-scaled DESeq2 workflow. These selections are not interchangeable.
Provirus association is an operational classification, not proof that all other
viruses are strictly lytic. Figure 5 distinguishes gene fractions per predicted
CDS from weighted AMGs per 1,000 vMAGs.

Organization follows [UKPeatlandMicrobes](https://github.com/MalikLab-UOE/UKPeatlandMicrobes).
