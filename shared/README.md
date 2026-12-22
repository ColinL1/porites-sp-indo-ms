# Shared figure code

| | |
| --- | --- |
| `scripts/setup.R` | names, colours, font and plot functions used by every figure script |
| `scripts/make_composites.R` | builds the multi-panel figures |
| `envs/` | conda environments; each script names its environment in the header |

## Multi-panel figures

Run the figure commands in the README of each analysis, then from the repository root:

```bash
Rscript shared/scripts/make_composites.R
```

## Font

The figures use PP Mori by [Pangram Pangram](https://pangrampangram.com/products/mori). Its
[licence](https://pangrampangram.com/pages/eula) does not allow sharing the files, so get them from the foundry and put
Regular, RegularItalic, SemiBold and SemiBoldItalic in `shared/fonts/PP_Mori/`. Without them the scripts use
[Arimo](https://fonts.google.com/specimen/Arimo).
