# Manuscript figures and tables

Code and output of everything that combines several analyses.

```
shared/
├── scripts/
│   ├── setup.R               names, colours, font and plot functions of every figure script
│   ├── figures/              multi-panel figures: make_figures.R runs the others
│   ├── tables/               tables from TSV to Word
│   └── supplementary_data/   Supplementary Data S1 to S9
├── environment.yml           conda environment of all figures and tables
├── fonts/                    PP Mori (not in git, see below)
├── figures/                  output: Figures 1 to 3 (not in git)
│   ├── panels/               panels made only for these figures
│   └── not_in_manuscript/    other versions and extra figures
└── tables/                   output: Tables 1 and 2 in Word, all tables as TSV (not in git)
```

Run all commands from the repository root, in this environment:

```bash
conda env create -f shared/environment.yml   # once
conda activate porites-sp-indo-ms
```

## Figures

Run the figure commands in the README of each analysis, then:

```bash
Rscript shared/scripts/figures/make_figures.R
```

## Tables

```bash
# TSV
Rscript genome-assembly-annotation/plots/scripts/tables.R data/results_v1.2/release_curation/Porites_sp_v1.2 shared/tables
Rscript introgression/plots/scripts/tests_table.R introgression/results/Porites_sp_v1_2_nf shared/tables

# Word
Rscript shared/scripts/tables/tables_docx.R shared/tables shared/tables/Table_{1,2}_*.tsv
Rscript shared/scripts/tables/tables_docx.R supplementary/tables shared/tables/Table_S*.tsv
```

## Supplementary files

Written to [supplementary/](../supplementary/README.md), together with the Word tables above.

```bash
# Data S1 to S9
python shared/scripts/supplementary_data/supplementary_data.py data/GenomeMaker supplementary/data

# figures, made with the commands in the README of each analysis
cp genome-assembly-annotation/plots/supplement/genomescope.png supplementary/figures/Figure_S1_genome_size.png
cp genome-assembly-annotation/plots/mitogenome/mitogenome.png  supplementary/figures/Figure_S2_mitogenome.png
cp introgression/plots/mitogenome/mitogenome.png               supplementary/figures/Figure_S3_mitogenome_tree.png
```

## Font

The figures use PP Mori by [Pangram Pangram](https://pangrampangram.com/products/mori). Its
[licence](https://pangrampangram.com/pages/eula) does not allow sharing the files, so get them from the foundry and put
Regular, RegularItalic, SemiBold and SemiBoldItalic in `shared/fonts/PP_Mori/`. Without them the scripts use
[Arimo](https://fonts.google.com/specimen/Arimo).
