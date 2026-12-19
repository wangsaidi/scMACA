# Final figure layouts

Rebuilding the figures requires ten source files from the full local package. Those files are not part of the public repository. From the repository root, run the following in a separate environment.

```sh
python -m pip install -r paper/final_layout/requirements.txt
python paper/final_layout/build.py --out results/final_layout
```

The tested environment used Python 3.14.4, PyMuPDF 1.27.2.2, Pillow 12.2.0 and NumPy 2.4.4 on Windows. The renderer uses PyMuPDF's low-level PDF device. Use the pinned versions for the exact checks.

- `main_figures/` contains vector PDFs and 600 dpi PNGs for Figures 2–6. The manuscript carries their legends.
- `supplementary_figures/scMACA_Supplementary_Figures.pdf` contains all seven supplementary plates with their captions.
- `metadata/` records the panel translations, notes moved to the legends and verification results.

This step uses the fixed pre-layout PDFs and four matching 600 dpi rasters in `release_assets/final_layout/`. Figure 3 is rendered directly from its PDF after removing the grey divider that touched a query marker. The other changes reposition existing artwork, extend separators through new gaps and move explanatory notes into the legends. No analysis or fitting is repeated. Figure 1 is maintained separately in Visio.

The build checks all ten inputs against `reference.json`. It verifies the SHA-256 digest of each final PNG, the rendered RGB pixels of all twelve PDF pages at 300 dpi and the complete supplementary PDF. It also checks supplementary glyphs and drawing positions. The main PDFs may have different internal document IDs even when their pages render identically.

For the plots and measurements underlying the frozen plates, see [main figures](../main_figures/), [supplementary figures](../supplementary_figures/) and [tables and source data](../tables/). See the [panel index](../../FIGURE_CODE.md) for individual plotting functions.

## Reading the panels

Figure 2b shows six maps on the same display axes. It scores neighbourhoods in each workflow's own space and compares the two PCA baselines separately. The two simulations in Figure 2c have different cell counts and endpoints. The Figure 3a matrices use shared query types and all opposite-assay reference types. The rank axes in Figure 4b and Supplementary Figure 3d run from RNA to ATAC horizontally and from ATAC to RNA vertically. Figure 5d retains the same donor weights under both reference rules. Figure 6a uses one colour scale centred on zero for both signs.

## Supplementary captions

The caption step keeps the existing 9 pt embedded Arial text and 11.7 pt leading. It balances interword spacing and starts each final line at the left margin. It preserves the bold title and panel letters. The code checks each word and font weight, measures both margins and compares the panel region with the approved layout at 300 dpi. The verification record is in metadata/supplement/verification.json under the output directory. The input supplement in release_assets is the unmodified source for the layout process.
