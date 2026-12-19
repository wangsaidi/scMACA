# Python drawing code by figure and panel

For the final publication files, run `python reproduce.py --only final-layout --out results/publication` with the [approved display inputs](paper/final_layout/README.md). The panel functions listed below recreate the underlying plots before final positioning and caption transfers.

Main Figure 1 is a Visio schematic and is outside this Python collection. Supplementary Figure S1 is included. The links below locate the source of each of the 42 lettered panels.

Run the following command from the complete local analysis package after installation. The study inputs and figure legends are stored separately from the code.

```shell
python reproduce.py --only main supplement --out results/figures
```

Add `--word` for English Word documents with editable legends. The [main figure builder](paper/main_figures/build.py) and [supplementary figure builder](paper/supplementary_figures/build.py) handle page assembly and export.

## Main figures

For Figures 3 and 4, [blood_marrow_layout.py](paper/main_figures/blood_marrow_layout.py) sets the final legend and axis lettering after the individual panels are drawn. Use [build.py](paper/main_figures/build.py) with `--figure 3` or `--figure 4` and an output directory to reproduce the complete plate.

| Panel | Content | Python implementation |
|---|---|---|
| 2a | Cell-line input PCs, matched metatypes and genotype evidence | [panel_a.py · `build`](paper/main_figures/figure2/panel_a.py#L24) · [locator.py · `draw`](paper/main_figures/figure2/locator.py#L25) |
| 2b | Genotype concordance for 293T and Jurkat with separate input-PC and global PCA baselines | [panel_b.py · `draw`](paper/main_figures/figure2/panel_b.py#L75) |
| 2c | Neighbour distances within simulated cell states | [panel_c.py · `draw`](paper/main_figures/figure2/panel_c.py#L18) |
| 3a | Cross-assay neighbours in blood | [panels_ab.py · `panel_a`](paper/main_figures/figure3/panels_ab.py#L53) · [locators.py · `blood`](paper/main_figures/figure3/locators.py#L24) |
| 3b | Measured and predicted CD19/CD20 in B cells | [panels_ab.py · `panel_b`](paper/main_figures/figure3/panels_ab.py#L126) · [protein.py · `draw`](paper/main_figures/figure3/protein.py#L37) |
| 3c | Dendritic-cell positions and separation | [panel_dc.py · `draw`](paper/main_figures/figure3/panel_dc.py#L83) · [locators.py · `dendritic`](paper/main_figures/figure3/locators.py#L57) |
| 4a | B-lineage neighbours in paired marrow | [panel_a.py · `draw`](paper/main_figures/figure4/panel_a.py#L225) |
| 4b | Within-donor paired ranks (RNA to ATAC on x, ATAC to RNA on y) | [panel_b.py · `render`](paper/main_figures/figure4/panel_b.py#L277) · [strip.py · `butterfly`](paper/main_figures/figure4/strip.py#L24) |
| 5a | Measured CD25 in matched donor cultures | [panels_ab.py · `draw_a`](paper/main_figures/figure5/panels_ab.py#L36) |
| 5b | CD25 induction under RNA preprocessing choices | [panels_ab.py · `draw_b`](paper/main_figures/figure5/panels_ab.py#L88) |
| 5c | Individual T-cell queries and their reference neighbours | [panel_c.py · `draw_c`](paper/main_figures/figure5/panel_c.py#L64) |
| 5d | Donor induction error by workflow and reference pool | [panel_d.py · `draw_d`](paper/main_figures/figure5/panel_d.py#L13) |
| 6a | Human Immune mixing contrasts and a symmetric scale for dendritic-cell shifts | [panel_a.py · `draw_a`](paper/main_figures/figure6/panel_a.py#L13) |
| 6b | Paired mixing contrasts for the same 129 plasma cells | [panel_b.py · `draw_b`](paper/main_figures/figure6/panel_b.py#L12) |
| 6c | Neighbour identities when rescoring archived scMACA coordinates | [panel_c.py · `draw_c`](paper/main_figures/figure6/panel_c.py#L26) |

The three PC locators in Figures 2a, 3a and 3c can also be rendered on their own with [redraw_locators.py](paper/main_figures/redraw_locators.py).

## Supplementary figures

Each file contains the drawing routine for the entire supplementary figure. The panel links jump to the line placing its titled panel in the figure.

| Figure | Python file | Panels |
|---|---|---|
| S1 | [s01.py](paper/supplementary_figures/plates/s01.py) | [a](paper/supplementary_figures/plates/s01.py#L43) · [b](paper/supplementary_figures/plates/s01.py#L44) · [c](paper/supplementary_figures/plates/s01.py#L115) · [d](paper/supplementary_figures/plates/s01.py#L155) |
| S2 | [s02.py](paper/supplementary_figures/plates/s02.py) | [a](paper/supplementary_figures/plates/s02.py#L50) · [b](paper/supplementary_figures/plates/s02.py#L85) · [c](paper/supplementary_figures/plates/s02.py#L102) · [d](paper/supplementary_figures/plates/s02.py#L136) |
| S3 | [s03.py](paper/supplementary_figures/plates/s03.py) | [a](paper/supplementary_figures/plates/s03.py#L62) · [b](paper/supplementary_figures/plates/s03.py#L106) · [c](paper/supplementary_figures/plates/s03.py#L129) · [d](paper/supplementary_figures/plates/s03.py#L152) |
| S4 | [s04.py](paper/supplementary_figures/plates/s04.py) | [a](paper/supplementary_figures/plates/s04.py#L49) · [b](paper/supplementary_figures/plates/s04.py#L50) · [c](paper/supplementary_figures/plates/s04.py#L80) · [d](paper/supplementary_figures/plates/s04.py#L81) · [e](paper/supplementary_figures/plates/s04.py#L133) |
| S5 | [s05.py](paper/supplementary_figures/plates/s05.py) | [a](paper/supplementary_figures/plates/s05.py#L44) · [b](paper/supplementary_figures/plates/s05.py#L76) · [c](paper/supplementary_figures/plates/s05.py#L119) |
| S6 | [s06.py](paper/supplementary_figures/plates/s06.py) | [a](paper/supplementary_figures/plates/s06.py#L44) · [b](paper/supplementary_figures/plates/s06.py#L95) · [c](paper/supplementary_figures/plates/s06.py#L116) · [d](paper/supplementary_figures/plates/s06.py#L117) |
| S7 | [s07.py](paper/supplementary_figures/plates/s07.py) | [a](paper/supplementary_figures/plates/s07.py#L41) · [b](paper/supplementary_figures/plates/s07.py#L65) · [c](paper/supplementary_figures/plates/s07.py#L111) |

The supplementary plotting inputs and panel inventory are in the local analysis package.
