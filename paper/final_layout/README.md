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

In Figure 2a, expression labels and genotype calls describe the same experiment. The mixture groups highlighted on the right both match N0 in the pure 293T library. Figure 2b uses common display axes but scores neighbours in each method's own space. Input PCs and uncorrected global PCA are separate baselines. In Figure 2c, the six maps use the same simulator positions. The distance correlations use fitted coordinates and batch-free expected expression. The opposing-shift comparison uses Harmony as the zero reference.

The Figure 3a matrices use shared query types and all opposite-assay reference types. Figure 3 uses global PCs for display and each method's own coordinates for retrieval. The protein plots in Figure 3b use the unrestricted reference sets. Figure 3c scales both axes by the same within-DC median for each method.

In Figure 4, each method selects neighbours in its own space for display on shared input PCs. Figure 4b and Supplementary Figure 3d use RNA query ranks on the horizontal axis and ATAC query ranks on the vertical axis. The main grids show raw counts in bins that widen after rank 15. Recall curves and reciprocal recall weight donors equally. The supplementary grids show donor-weighted percentages.

In Figure 5b, the diagonal in the bias plot indicates equal errors in the two culture means. Figure 5c counts queries for which all 30 neighbours come from the query culture. Figure 5d retains the same donor weights under both reference rules.

Figure 6a uses one colour scale centred on zero for both signs. Panels a and b compare Harmony fits. Panel b plots the two seeds for cells that changed quadrant within the inset. Figure 6c keeps the archived scMACA coordinates fixed and varies the distance calculation. Set overlap counts shared neighbours regardless of rank. The grids count neighbours sharing the query label before and after rescoring.

## Supplementary captions

The caption step keeps the existing 9 pt embedded Arial text and 11.7 pt leading. It balances interword spacing and starts each final line at the left margin. It preserves the bold title and panel letters. The code checks each word and font weight, measures both margins and compares the panel region with the approved layout at 300 dpi. The verification record is in metadata/supplement/verification.json under the output directory. The input supplement in release_assets is the unmodified source for the layout process.

## Supplementary reading notes

- S1c lets each matching rule determine its batch order. S2b uses 50 uncorrected global PCs for the centring and Harmony controls, and fixes batch order for the matching contrast.
- S3c plots occupied bins with at least three nuclei. S3d uses all eligible nuclei and weights donors equally. S4a and S4b follow the donor order in Figure 5a. S4d shows changes in both the paired error and the gap under reassignment.
- S5a and S5b encode reference error minus matched RNA error. S5c compares selection rules for 30-neighbour transfer and the training mean.
- S6b and S6c use rule B and retain the original ten-iteration cap for Harmony. In S6c only the first two source fields require multiplication by 1,000. S6d subtracts the fixed RNA error. S7c removes a donor from scoring as recipient alone or in either role. These diagnostics do not modify fitted scMACA coordinates.
