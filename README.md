# Zebrafish visual motor response (VMR) | Six real larvae per group

Run the analyses for Figure 7 and Supplementary Figure 4 on a small subset of **real tracking data**. Each group includes two larvae from each of three plates. This example tests the code. The full dataset is private, and the subset cannot reproduce the study estimates or establish treatment effects.

## Quick start

1. Choose **Code → Download ZIP** and extract the entire folder.
2. If needed, install the packages once in the R console.

   ```r
   install.packages(c("openxlsx", "Hotelling", "corpcor"))
   ```

3. Open [run_example.R](run_example.R) in RStudio and click **Source**, or run `Rscript run_example.R` from the extracted folder.
4. Look for **PASS - sample analysis completed**. Open `example_output/` for the six files below. Each new run creates a numbered folder to preserve earlier results.

Tested with R 4.5.0, openxlsx 4.2.8, Hotelling 1.0-8 and corpcor 1.6.10.

| Output | Figure 7 | Supplementary Figure 4 |
| --- | --- | --- |
| Plots | `Figure7_R.pdf` (A–I) | `VMR_S4_BG_A4.pdf` (a–b) |
| Statistics | `Figure7_results.xlsx` (6 sheets) | `VMR_S4_results.xlsx` (7 sheets) |
| Normalized plotting data | `Figure7_data.csv` | `VMR_S4_data.csv` |

## Sample data

The [larva list](selected_larvae.csv) identifies 84 larvae, of which 72 appear in the plots. We selected larvae with complete tracking throughout the analysis windows. Each drug series has its own vehicle-treated wild-type (WT) and mutant (Mut) controls.

| Series | Groups shown in the plot | Larvae in the file |
| --- | --- | ---: |
| 17-AAG | WT, Mut, Mut + 2 µM 17-AAG | 24 |
| Dihydroartemisinin (DHA) | WT, Mut, Mut + 0.125 µM DHA | 24 |
| Artemisinin (ART) | WT, Mut, Mut + 50 µM ART | 18 |
| Fish water | WT, 19ins, 20ins | 18 |

The 17-AAG and DHA series each include six additional larvae used only for normalization (4 µM 17-AAG and 0.06 µM DHA, respectively).

- **Inputs.** [Figure7.csv](sample_data/Figure7.csv) contains 66 larvae and [VMR_S4.csv](sample_data/VMR_S4.csv) contains 18. Each row records one second before normalization. Together, `series`, `plate` and `well` identify a larva. `group` gives the genotype or treatment.
- **Time and tracking.** `pn` is the one-second bin index. Bins 1740–1799 supply the dark reference. Bins 5340–5460 span −60 to +60 s relative to light-off at bin 5400. `distance_mm` is displacement in millimeters and `well_light` is the measured light intensity. The script excludes bins with less than 0.9 s of valid tracking (`lardur`). ART recordings lack this field and skip this filter.
- **Reference data.** [plotting_subset/](plotting_subset/) contains the same 72 plotted larvae after normalization with the full cohort. The example does not read these files. It refits light, plate and baseline corrections on the sample alone, so the two sets of normalized values can differ.

## Analyses and sample-size limits

The runner uses the functions in the original study scripts [Figure7.R](full_analysis/Figure7.R) and [VMR_S4.R](full_analysis/VMR_S4.R). Keep these files in place and start with `run_example.R`. It adapts the input format, sample-size checks, plot scales and output labels in memory. Running either study script directly requires the full study files.

Both PDFs show response curves and box plots. Figure 7 also shows peak displacement versus time to peak with 95% data ellipses. Both workbooks report group medians with nonparametric 95% confidence intervals, Kruskal–Wallis tests and two-sided Dunn tests with Holm correction for the three comparisons within each series and window.

| Time after light-off | Figure 7 | Supplementary Figure 4 |
| --- | --- | --- |
| 1–3 s and 4–10 s | Window means and Hotelling’s T² | Window means and Hotelling’s T² |
| Late window | 11–20 s, window means and Hotelling’s T² | 11–60 s, window means only |

**Why three profile comparisons are marked NA.** The study’s approximate F test requires fewer than `n1 + n2 − 1` time bins. With six larvae in each group, the limit is ten bins. The 50-bin window in Supplementary Figure 4 exceeds this limit. Its three Hotelling comparisons are unavailable, while all three Dunn comparisons remain in the workbook. NA does not indicate a nonsignificant result.

Benjamini–Hochberg adjustment is applied separately for each group pair across nine drug–window combinations in Figure 7 and the two available windows in Supplementary Figure 4. The full study uses all three windows for Supplementary Figure 4. The example reports 33 Hotelling comparisons, 12 Kruskal–Wallis tests and 36 Dunn comparisons in total.
