# Zebrafish VMR | Five real larvae per group

**Real experimental data, five larvae per group.** This public subset covers Figure 7 and Supplementary Figure 4. The full dataset is not included.

Use [run_example.R](run_example.R) to test the visual motor response (VMR) workflow on a small subset of tracking records. The example covers normalization, response curves, peak measurements and rank tests. Its results cannot reproduce the full study figures or establish treatment effects.

## Quick start

1. Choose **Code → Download ZIP** and extract the entire folder.
2. Open `run_example.R` in RStudio and click **Source**. Alternatively, run `Rscript run_example.R` from the extracted folder.
3. Look for **PASS - sample analysis completed** in the console. The script checks the sample sizes, normalized measurements, time windows and output files.

The example uses standard R packages only and was tested with R 4.5.0. It writes a four-panel plot (`sample_curves.pdf`) and five CSV files to `example_output/`. Repeated runs create numbered folders.

## Sample data

We selected two larvae from the first plate, two from the second and one from the third for each group in each series. Selection required valid tracking throughout the analysis windows. Each drug series has its own controls.

| Series | Groups shown in the plot | Larvae in the file |
| --- | --- | ---: |
| 17-AAG | WT, Mut, Mut + 2 µM 17-AAG | 20 |
| Dihydroartemisinin (DHA) | WT, Mut, Mut + 0.125 µM DHA | 20 |
| Artemisinin (ART) | WT, Mut, Mut + 50 µM ART | 15 |
| Fish water | WT, 19ins, 20ins | 15 |

The 17-AAG and DHA series each include five additional larvae used only for normalization (4 µM 17-AAG and 0.06 µM DHA, respectively).

[Figure7.csv](sample_data/Figure7.csv) contains 55 larvae from the three drug series. [VMR_S4.csv](sample_data/VMR_S4.csv) contains 15 larvae in fish water. Each plotted panel has three groups of five larvae.

- `series`, `plate` and `well` identify a larva. In the drug series, WT and Mut received vehicle. A dose in `group` identifies a treated mutant.
- `pn` is the one-second recording bin. Bins 1740–1799 supply the dark reference. Bins 5340–5460 span −60 to +60 s relative to light-off at bin 5400.
- `distance_mm` records displacement in millimeters. `well_light` records the measured light intensity at that well. The script excludes bins with less than 0.9 s of valid tracking (`lardur`). ART recordings lack this field and skip this filter.

## Two ways to use the data

- [selected_larvae.csv](selected_larvae.csv) lists the 60 larvae from plotted groups and the 10 used only during normalization. These fish were selected for complete tracking during the analysis windows.
- The files in `sample_data/` contain the selected tracking records before normalization. Running the example refits the corrections on these larvae alone, so its output values can differ from the full-cohort analysis.
- [Figure7_data.csv](plotting_subset/Figure7_data.csv) and [VMR_S4_data.csv](plotting_subset/VMR_S4_data.csv) contain the same plotted larvae with their original full-cohort normalized values. These rows were extracted directly from the final plotting tables without refitting. The example leaves them unchanged.

## What the test covers

The script refits light, plate and baseline corrections separately for each series. It calculates response curves, per-larva window means and drug-series peaks. It runs Kruskal–Wallis tests and two-sided Dunn tests with Holm adjustment. The first two windows span 1–3 and 4–10 s. The last window spans 11–20 s for drugs and 11–60 s for fish water. The CSV outputs are `normalized.csv`, `curves.csv`, `window_means.csv`, `rank_tests.csv` and `peaks.csv`.

The original study scripts [Figure7.R](full_analysis/Figure7.R) and [VMR_S4.R](full_analysis/VMR_S4.R) require the full tracking files, plate maps and light measurements. Figure 7 also requires the archived normalized CSV. The two study scripts are included for reference. Run the small-sample example with `run_example.R`. It omits Hotelling’s T² profile tests because the longer windows require more observations.
