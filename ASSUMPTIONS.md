# Assumptions in the metabolomics pipeline

There are 45 assumptions, in the order the data move. Each status is UNCHECKED.

Two names from the code, used below: `q_int` is the corrected p-value on the extra straight-line slope under omeprazole. `q_cat_int` is the corrected p-value on whether the nine time labels form a different pattern under omeprazole than under DMSO.

The code was read in `src/pipeline.py`, `src/make_figures.py`, `notebooks/`, `notes/decisions.md`, `README.md`, `data/README.md`, `docs/data_description.pdf`, and the saved tables those scripts write. Comments were not taken as the rule when the code does something else.

Status stays UNCHECKED until the matching entry in `SOCRATIC_LOG.md` has a verdict.

## Discrepancies

1. **D1 (A04).** The code drops a bacterial injection when its total peak area is below twice the highest blank total (`src/pipeline.py:545-550`). The decision log, the README, and notebook 02 name four files and give three reasons: the total is below every blank, more than 81% of the cells are zero, and the injection correlates with the blanks (`notes/decisions.md:5`, `README.md:15`, `notebooks/02_qc_normalization_and_statistics.ipynb:73`). On this raw table the 2× rule removes those same four files and no others.
2. **D2 (A06).** The decision log and notebook 02 call the queue 5.3 days (`notes/decisions.md:9`, `notebooks/02_qc_normalization_and_statistics.ipynb:74`). From the earliest `run_date` to the latest, the 69 injections span 132.6 hours (5.52 days). The 50 bacterial injections that enter the model span 125.6 hours (5.23 days). The correlations in that same note do match this clock: −0.474 in DMSO and −0.427 in omeprazole.
3. **D3 (A28).** The 114/172 suppression fraction in the decision log is computed from the straight-line model that leaves run hours out (`src/pipeline.py:927-928`, `notes/decisions.md:10`). In the saved table, that unadjusted test has 172 shared features with a negative interaction at q < 0.05. The run-adjusted `q_int` has 186.
4. **D4 (A23).** The decision log says a within-omeprazole Spearman test and an ANOVA (`notes/decisions.md:11`). The code computes the Spearman correlations only (`src/pipeline.py:744-760`). The comment on line 744 names a one-way ANOVA. There is no ANOVA in that block.
5. **D5 (A29).** The comment says the representative ion is an annotated `[M+H]+` within 20% of the top intensity (`src/pipeline.py:884-885`, and again at line 894). The code picks any annotated ion at or above 30% of the larger arm mean, otherwise an `[M+H]+` at or above 50%, otherwise the strongest ion (`src/pipeline.py:890-901`).
6. **D6 (A44).** The comment says the isotope intensity ratio must sit between 2% and 15% (`src/pipeline.py:1352`). The test accepts 2% to 20% (`src/pipeline.py:1362`).
7. **D7 (A35).** The decision log names feature 5664 (Sertindole) as the false library match (`notes/decisions.md:13`). The code also forces feature 2658 into the suspect class before reading the name (`src/pipeline.py:130-131`). In the annotation file, 2658 is AKOS000278822. The saved results label both IDs as suspect library matches.
8. **D8 (A39).** The saved co-abundance network keeps a pair when the absolute Spearman correlation is at least 0.72 and the corrected p-value is below 0.001 (`src/pipeline.py:1286`). The figure draws the core again at 0.78 (`src/make_figures.py:1334`). Feature 9718 (15-HEDE) has degree 47 in the saved network and degree 28 after the 0.78 cut. The caption still says degree 47 (`src/make_figures.py:1366`). The title types the full-network modularity as 0.224 (`src/make_figures.py:1411`).
9. **D9 (A45).** The decision log says the hit zoom-in uses Morgan Tanimoto similarity and co-eluting fragment evidence (`notes/decisions.md:14`). `src/pipeline.py` imports the fingerprint tools and never computes a similarity. The only Tanimoto matrix is eight typed structures in the figure, and 0.55 only turns the number white (`src/make_figures.py:1503-1518`). The fragment masses printed for features 3605 and 2500 are typed labels (`src/make_figures.py:1440-1441`). Neither script looks those masses up in the feature table.
10. **D10 (A42).** The comment calls the heatmap the top 18 features (`src/make_figures.py:835`). The title says top 19 (`src/make_figures.py:896`). The plotted rows are a fixed list of 19 IDs (`src/make_figures.py:837-844`).
11. **D11 (A07).** The model uses the integer in the labels T0–T8 (`src/pipeline.py:533`). The figure calls one step one hour (`src/make_figures.py:424`, `src/make_figures.py:765`, `src/make_figures.py:1363`, `src/make_figures.py:1482`). The README says the course is hourly (`README.md:3`). The data description names nine time points T0–T8 and does not give a spacing or a unit (`docs/data_description.pdf`, Group 2).
12. **D12 (A27).** The decision log says to flag retention time 1.80–2.25 min when interpreting endogenous depletions (`notes/decisions.md:10`). The clean-endogenous set drops every shared feature in that window, whatever the sign of the slope (`src/pipeline.py:947-951`). The saved table has 194 shared features in the window: 155 with a negative treatment coefficient, 31 with a coefficient from 0 up to 2, and 8 with a coefficient of at least 2. Ten of them have a positive run-adjusted interaction at q < 0.05.
13. **D13 (A31).** The README says the enrichment cutoff is q < 0.05 (`README.md:73`). The figure draws that line (`src/make_figures.py:1092`). The pipeline prints a class as significant when q < 0.10 (`src/pipeline.py:1153`).

## Raw data and sample choice

### A01

Assumption: The feature table in this repository is the whole dataset the pipeline will test.

Where: `src/pipeline.py:512-521`; `data/README.md:24`; `docs/data_description.pdf` (Group 2).

Value: 4,525 feature rows and 69 injections in the CSV. The data description says the MZmine table has 6,993 features. The code checks that the peak-area column names match the metadata filenames, and then it continues.

If this is wrong: A metabolite that exists only in the larger table never reaches a filter, a test, or a figure.

Status: UNCHECKED

### A02

Assumption: A treatment sample is an injection whose bacteria field is Yes, and the three medium injections are kept beside the table and left out of every model.

Where: `src/pipeline.py:529-533`, `src/pipeline.py:567-573`, `src/pipeline.py:695-701`.

Value: 54 injections with bacteria = Yes. Three injections with drug = Medium, bacteria = No, all at T0. The model matrix is the bacterial files only.

If this is wrong: A medium-only change is invisible, and a medium injection is never a replicate of DMSO or omeprazole.

Status: UNCHECKED

### A03

Assumption: The contrast of omeprazole against DMSO, inside the bacterial community, is the effect of the drug.

Where: `src/pipeline.py:696`; metadata columns in `data/raw/group2_drugs_metadata.csv` (no omeprazole row with bacteria = No).

Value: Drug values in the file are DMSO (27), Omeprazole (27), Medium (3), Blank (4), QC (4), and Pooled_QC (4).

If this is wrong: Breakdown of the drug in sterile medium is counted as bacterial metabolism.

Status: UNCHECKED

### A04

Assumption: A bacterial injection has failed when the sum of all its peak areas is below twice the highest blank sum, and that injection is removed before filtering and modeling.

Where: `src/pipeline.py:545-550`.

Value: Threshold = 2 × the maximum blank total. On this file the highest blank total is 9.01×10^7, so the line is 1.80×10^8. The rule removes `T4_DMSO_Bac_rep3`, `T4_Omepr_Bac_rep3`, `T5_DMSO_Bac_rep3`, and `T5_Omepr_Bac_rep2` (totals 4.43×10^7 to 4.67×10^7). The next bacterial total is 8.03×10^8. Fifty bacterial injections remain. T4 and T5 then have two replicates per drug.

Discrepancy: D1. The decision log also cites a zero fraction above 81% and a correlation with the blanks. Those two checks are not in the rule. The four removed files do have zero fractions 0.814–0.820, and all four totals sit below the lowest blank (6.38×10^7).

If this is wrong: A real low-signal culture is deleted, or a blank-like injection with a total between the highest blank and twice that blank is kept.

Status: UNCHECKED

### A05

Assumption: Blanks, the QC mix, and the pooled QC injections are not biological replicates, and a feature is allowed to stay in even when it is missing from the pooled QCs or varies a lot there.

Where: `src/pipeline.py:565-573`, `src/pipeline.py:606-613`.

Value: Four blanks (`mzmine_sample_type` = blank), four QC-mix injections (`sample_type` = QC), four pooled QCs. Pooled-QC relative standard deviation is stored on the result table and is not part of `keep_mask`. The decision log agrees that pooled QC is not a hard filter (`notes/decisions.md:6`).

If this is wrong: A noisy or contaminant feature that the pooled QC would have caught stays in the tests.

Status: UNCHECKED

### A06

Assumption: The acquisition clock is hours since the earliest `run_date`, and a straight line in that clock is the queue effect.

Where: `src/pipeline.py:534-537`, `src/pipeline.py:699`.

Value: `run_date` is present for all 69 injections. `ATTRIBUTE_time_run` is empty for the four pooled QC files, and the code does not read it. Hours are later standardised to mean 0 and standard deviation 1 inside the linear model.

Discrepancy: D2.

If this is wrong: Queue drift is assigned to the time labels, or a real incubation effect that happens to follow the queue is removed.

Status: UNCHECKED

### A07

Assumption: Incubation time is the integer inside the sample-type label, and those integers are equally spaced.

Where: `src/pipeline.py:533`, `src/pipeline.py:697`.

Value: T0 becomes 0, T1 becomes 1, and so on through T8. There is no incubation-clock column. The mean of the 50 labels that remain is 3.96.

Discrepancy: D11.

If this is wrong: The fitted slope is not a change per hour, and a gap between two labels is treated as the same size as every other gap.

Status: UNCHECKED

## Blank filtering

### A08

Assumption: A feature is above the blank when its highest drug-by-time mean, on the raw scale, is strictly greater than three times the mean of the four blanks.

Where: `src/pipeline.py:604-608`. The decision log states the same cutoff (`notes/decisions.md:6`).

Value: `max(group mean) > 3 × mean(blank)`. Group means use the bacterial injections that remain after A04. A blank mean of 0 lets any positive group mean pass.

If this is wrong: A contaminant that is only a little higher in the samples than in the blanks is kept, or a real feature that is high in the blanks is dropped.

Status: UNCHECKED

## Replicate filtering

### A09

Assumption: A feature is repeatable when at least one drug-by-time group still has a peak area above zero in two or more injections.

Where: `src/pipeline.py:592-608`. The decision log states the same cutoff (`notes/decisions.md:6`).

Value: A detection is any raw peak area > 0. The required count is 2. After A04, T4 and T5 have only two injections per drug, so both of those injections must be above zero for that group to count.

If this is wrong: A one-replicate spike is kept because some other group also has two tiny peaks, or a real feature seen in only one replicate of every group is dropped.

Status: UNCHECKED

### A10

Assumption: A feature is kept only when it passes both the blank test and the replicate test, and both tests are scored on raw peak areas before any scaling.

Where: `src/pipeline.py:608`, `src/pipeline.py:621`.

Value: The saved run keeps 3,414 of 4,525 features (`data/processed/analysis_summary.json`).

If this is wrong: Scaling would have rescued a feature that the raw tests dropped, or a feature that fails one test still enters the models.

Status: UNCHECKED

## Imputation

### A11

Assumption: An exact zero is a value below detection, and it is replaced, after scaling, by one fifth of the smallest positive value of that feature.

Where: `src/pipeline.py:353-360`, called at `src/pipeline.py:652-654`. The decision log states the same fraction (`notes/decisions.md:8`).

Value: `0.2 × minimum of the positive cells in that table`. One fill is used for every zero of the feature. The model table's minimum is taken on the 50 bacterial columns. If a row had no positive value, the function would fill with 1.0. A feature that passed A09 has positive values, so that fallback is not used for the model table.

If this is wrong: The fold change for a feature that is absent in one drug is set by the factor 0.2, not by a measured peak, and every later slope moves.

Status: UNCHECKED

### A12

Assumption: A cell is imputed only when its value is exactly zero. Every other recorded number is kept as a real measurement.

Where: `src/pipeline.py:359`.

Value: The raw peak-area block has 0 empty cells and 0 negative cells.

If this is wrong: A missing value stored as a very small number, or as an empty cell, stays in the model and is not sent through the one-fifth rule.

Status: UNCHECKED

## Normalisation and log transform

### A13

Assumption: Each sample in the main table is scaled from shared DMSO features, and total peak area is kept only for a side-by-side comparison.

Where: `src/pipeline.py:623-637`, `src/pipeline.py:646-654`. The decision log chooses this normalisation (`notes/decisions.md:7`).

Value: A reference feature must be above zero in at least 80% of the DMSO bacterial injections. The reference spectrum is the median of those features across DMSO. The saved run records 1,902 reference features.

If this is wrong: A real drop that hits most shared features is absorbed into the sample factor and disappears from the tests.

Status: UNCHECKED

### A14

Assumption: A sample's scaling factor is the median of its positive ratios to that DMSO reference. Ratios of zero are left out of the median.

Where: `src/pipeline.py:634-636`.

Value: For each sample, `median(sample / reference)` over reference features where the ratio is > 0. Features seen only under omeprazole are not in the reference.

If this is wrong: A sample that is missing the abundant reference peaks gets its factor from a different set of metabolites, and those metabolites' biology is partly divided out.

Status: UNCHECKED

### A15

Assumption: After the zeros are filled, log base 2 is the scale for both models, the rank correlations, the sample map, and the network of metabolites that move together.

Where: `src/pipeline.py:353-360`, `src/pipeline.py:652`.

Value: `log2` of the filled, scaled peak areas. The side-by-side total-area table is also logged, and it is used for the comparison model, not for `q_int`.

If this is wrong: A straight line on the logged numbers is not a constant fold change per time step, and a change in raw peak area is distorted.

Status: UNCHECKED

## Statistical models

### A16

Assumption: Each feature has its own straight-line model: logged abundance equals an intercept, plus an omeprazole indicator, plus centered time, plus the product of those two, plus standardised run hours.

Where: `src/pipeline.py:695-707`, fit by `src/pipeline.py:363-374`.

Value: Omeprazole is coded 1 and DMSO is coded 0. Time is the label integer minus 3.96. Run hours are standardised on the same 50 rows. The fit is ordinary least squares with one residual variance per feature. Residual degrees of freedom are 50 − 5 = 45.

If this is wrong: The slope mixes the drug, the incubation labels, and the queue, because the columns cannot be separated cleanly.

Status: UNCHECKED

### A17

Assumption: The omeprazole-versus-DMSO coefficient is the gap at the average time label of the 50 samples, which is 3.96, because time is centered before the product is built.

Where: `src/pipeline.py:697-698`, coefficient stored at `src/pipeline.py:835-837`.

Value: Mean time label = 3.96. The figure text calls this coefficient the log2 ratio of omeprazole to DMSO (`src/make_figures.py:727`) and does not say "at time 3.96".

If this is wrong: The treatment coefficient is read as the gap at T0, or as a gap that is constant across all nine labels.

Status: UNCHECKED

### A18

Assumption: `q_int` is the multiple-testing-corrected p-value on the interaction coefficient, and that coefficient is the extra change on the logged scale per step of 1 in the time label.

Where: `src/pipeline.py:841-843`; axis text in `src/make_figures.py:765`.

Value: Correction method `fdr_bh`, applied to the 3,414 interaction p-values alone. The t statistic uses 45 residual degrees of freedom.

Discrepancy: D11, for the hour unit on the axis.

If this is wrong: A feature that rises and then falls can have a small `q_int` slope and still be a real time-by-drug pattern, or a tiny slope on a very precise feature is called a hit.

Status: UNCHECKED

### A19

Assumption: The 50 injections are independent draws, the incubation effect is a straight line, the queue effect is a straight line, and the vertical scatter is the same at every fitted value.

Where: `src/pipeline.py:363-374`.

Value: The p-value is a two-sided t test. There is no shared term for replicate, for culture, or for the fact that the same community is injected nine times. Standard errors are not the robust kind. A variance floor of 1e-30 is used inside the standard-error calculation.

If this is wrong: The p-values are too small because neighbouring time points and the two or three replicates are not independent, or a curved trajectory is summarised by the wrong slope.

Status: UNCHECKED

### A20

Assumption: Standardised run hours are a covariate in the straight-line model and in no other feature-wise test.

Where: In the straight-line model at `src/pipeline.py:703-707`. Absent from the category model at `src/pipeline.py:716-742` and from the within-drug correlations at `src/pipeline.py:744-760`.

Value: One column, `run_z`, in the five-column straight-line design only.

If this is wrong: `q_cat_int` and the within-omeprazole rank correlation still contain the queue, while `q_int` has had a straight-line queue term removed.

Status: UNCHECKED

### A21

Assumption: `q_cat_int` comes from comparing leftover scatter between a model with a separate omeprazole effect at each time label and a model with one omeprazole shift and one time pattern, and run hours are left out of both.

Where: `src/pipeline.py:716-742`, `src/pipeline.py:854-856`.

Value: Time is nine categories. The baseline time category dropped by the dummy coding is T0. The drug dummy keeps Omeprazole and drops DMSO. The interaction numerator degrees of freedom are written as 8, not computed from the matrix. On this file all nine labels are still present, so 8 is the matching count. Residual degrees of freedom are 50 − 18 = 32. The saved run has 1,595 features with `q_cat_int` < 0.05, of which 774 do not also have `q_int` < 0.05 (`results/tables/table02_statistical_results_all.csv`). That 774 count matches the decision log.

If this is wrong: A time label that was missing would make the hardcoded 8 wrong, and a queue effect that is not a straight line in the other model remains inside `q_cat_int`.

Status: UNCHECKED

### A22

Assumption: The category-model tests of treatment and of time ask whether that term helps in a model with no interaction, and they judge the answer against the leftover scatter of the larger model that does have the interaction.

Where: `src/pipeline.py:736-742`.

Value: Treatment numerator is the extra sum of squares of treatment after time, from the no-interaction model, with 1 degree of freedom. Time uses 8 degrees of freedom the same way. The divisor is the residual mean square of the full interaction model.

If this is wrong: A drug effect that is only a change of shape is missed by the treatment q-value, or that q-value looks stronger than the matching no-interaction test because the leftover scatter is the smaller one.

Status: UNCHECKED

### A23

Assumption: The within-drug time check is a rank correlation between the logged values and the time label, separately inside omeprazole and inside DMSO.

Where: `src/pipeline.py:744-760`.

Value: The correlation uses the logged, filled values. A result that cannot be computed is stored as correlation 0 and p-value 1. Run hours are correlated with the values and stored, and they are not partialled out of the time correlation. The omeprazole time p-values are corrected on their own.

Discrepancy: D4.

If this is wrong: A time trend that is really the queue is called a biological trend, and the ANOVA named in the decision log is not there to cross-check it.

Status: UNCHECKED

## Multiple-testing correction

### A24

Assumption: Each list of p-values is corrected on its own, across the 3,414 filtered features, and ions from the same molecule are still separate tests at this step.

Where: `src/pipeline.py:837-862`. Collapse of correlation groups happens later, at `src/pipeline.py:884-903`.

Value: Benjamini–Hochberg, method name `fdr_bh`, once per coefficient: treatment, time, interaction, and run in the straight-line model; the three category-model tests; the two within-drug Spearman tests; and the total-area comparison coefficients. There is no further correction across those lists.

If this is wrong: A feature passes one list because the other lists were not counted, and the number of significant rows over-counts molecules that contribute several ions.

Status: UNCHECKED

### A25

Assumption: For these model terms, a hit is a corrected p-value below 0.05, with no minimum size of slope required at that step.

Where: Printed at `src/pipeline.py:910-917` and drawn at `src/make_figures.py:699`, `src/make_figures.py:739`, `src/make_figures.py:772-794`. The decision log uses q < 0.05 for the model suite (`notes/decisions.md:11`).

Value: 0.05. The treatment volcano also draws guide lines at coefficients −1 and +1 (`src/make_figures.py:700-701`). Those lines do not decide the counts in the bar chart. The plotted −log10(q) is capped by clipping q at 1×10^−45 for treatment and 1×10^−22 for the interaction.

If this is wrong: A slope too small to matter is counted as a hit, or a large slope with q = 0.06 is ignored.

Status: UNCHECKED

## Cutoffs

### A26

Assumption: A feature is shared when it is detected at least five times in DMSO and at least five times in omeprazole, omeprazole-specific when it is detected at least five times in omeprazole and fewer than five times in DMSO, and DMSO-specific when the counts are reversed.

Where: `src/pipeline.py:783-798`.

Value: A detection is a raw peak area > 0, counted on the injections that remain. Each arm has 25 injections, so five detections is 5/25. Anything else is called sparse. The saved table has 2,146 shared features.

If this is wrong: A feature that is mostly imputed in one arm is still called shared, or a real shared feature with only four detections is treated as drug-specific.

Status: UNCHECKED

### A27

Assumption: Every feature with retention time from 1.80 to 2.25 minutes inclusive sits in an ion-suppression window, and the clean-endogenous set drops every shared feature in that window.

Where: `src/pipeline.py:59-60`, `src/pipeline.py:875-878`, `src/pipeline.py:947-951`.

Value: The clean set also drops rows whose origin label is technical carryover or technical contaminant. An unannotated row has an empty origin, so it can remain. The saved summary has 1,915 clean endogenous features.

Discrepancy: D12.

If this is wrong: A real metabolite that elutes in that window is removed from the clean story, including one that goes up, and a depletion outside the window is still treated as biology.

Status: UNCHECKED

### A28

Assumption: The suppression odds ratio counts a shared feature as a negative interaction when the straight-line model without run hours has q < 0.05 and a negative interaction coefficient.

Where: `src/pipeline.py:927-933`; the same columns are drawn in `src/make_figures.py:378-379`.

Value: In the saved table that definition gives 172 shared features, 114 of them inside the window. The run-adjusted `q_int` gives 186 shared features with a negative interaction at q < 0.05.

Discrepancy: D3.

If this is wrong: The quoted fraction mixes queue drift into the depletions, and it is not the same set as the features called by `q_int`.

Status: UNCHECKED

### A29

Assumption: One ion stands for a correlation group: the ion with the larger of the two arm means, unless an annotated ion reaches 30% of that intensity, or failing that an `[M+H]+` ion reaches 50%.

Where: `src/pipeline.py:884-903`.

Value: The score is the maximum of the omeprazole mean and the DMSO mean after scaling. A missing correlation-group id is left as its own entity. The saved run reports 1,814 representative rows. The decision log states the collapse and the count (`notes/decisions.md:12`) and does not state the 30% or 50% rule.

Discrepancy: D5.

If this is wrong: A fragment is chosen as the molecule, or an annotated parent is discarded, and later clusters, rankings, and networks follow that choice. The q-values themselves were already computed on every ion (A24).

Status: UNCHECKED

### A30

Assumption: A kinetic cluster is fit only to representative ions with a treatment coefficient above 1.5, a categorical treatment q-value below 0.01, and either a categorical interaction q-value below 0.01 or an omeprazole time-rank q-value below 0.01, excluding carryover and contaminant labels, and those traces are then split into four groups.

Where: `src/pipeline.py:967-994`.

Value: Four-means clustering, 50 restarts, seed 42, each trace standardised across the nine omeprazole time-point means. Names are assigned from the centroid: end above 0.5 and start below −0.5; else start above 0.3 and end below −0.5; else a peak at position 2 or 3; else the remaining name. The saved table has 215, 204, 103, and 84 rows in those four names (606). Two centroids can receive the same name if both match the same rule. The figure panels look up those exact name strings (`src/make_figures.py:900-905`).

If this is wrong: A curved intermediate below the 1.5 or 0.01 gates never appears, and a renamed or merged cluster disappears from the matching panel.

Status: UNCHECKED

### A31

Assumption: Enrichment is a one-sided Fisher test of whether a chemical class is over-represented in a hit set, and a class is tested only when the background contains at least three annotated features of that class.

Where: `src/pipeline.py:1089-1158`; figure line at `src/make_figures.py:1092`.

Value: The background is annotated features whose origin is not technical carryover. Contaminant labels stay in. The hit rules mix coefficients from the straight-line model with q-values from other tests: omeprazole-enriched is categorical treatment q < 0.05 and straight-line treatment coefficient > 1; time-increasing shared features need time q < 0.05 and time coefficient > 0.15; time-decreasing uses < −0.15; stable medium uses at least 2 medium detections, absolute time coefficient < 0.08, and mean medium scaled area > 100,000. The test asks only for enrichment, not for depletion.

Discrepancy: D13.

If this is wrong: A class that is depleted is invisible, a class of size 2 is never tested, and a feature can enter a hit set by combining a coefficient from one model with a q-value from another.

Status: UNCHECKED

### A32

Assumption: The priority score ranks representative non-carryover features by four fixed weights: the absolute straight-line treatment coefficient, the stronger of the two categorical q-values, the random-forest importance, and the tightness of the replicates.

Where: `src/pipeline.py:1072-1082`.

Value: Weights 0.30, 0.25, 0.25, and 0.20, each on a percent rank. The q term is −log10 of the smaller of `q_cat_trt` and `q_cat_int`, floored at 1×10^−50. The tightness term is 1 / (median within-group log2 standard deviation + 0.1). The top 100 rows are written out.

If this is wrong: The feature you would call the top hit changes when any weight changes, and the score has no separate meaning of its own.

Status: UNCHECKED

### A33

Assumption: A shuffled five-fold split of the 50 injections is a fair test of whether the classifiers would recognise a new sample.

Where: `src/pipeline.py:1001-1060`.

Value: Stratified five-fold split, seed 42. The treatment task predicts omeprazole versus DMSO. The stage task bins labels as T0–T2, T3–T5, and T6–T8 (`pd.cut` edges −1, 2, 5, 9). The forest has 400 trees and considers a square-root subset of features at each split. The treatment logistic model uses `l1_ratio=1.0`, `C=0.5`, and solver `liblinear`. The stage logistic model uses `C=0.5` and solver `lbfgs`. Importances are the mean across the five folds.

If this is wrong: Two replicates of the same culture and time point train the model to recognise the third, and the accuracy is not an accuracy for a new experiment.

Status: UNCHECKED

### A34

Assumption: When a feature has several suggested names, the kept name is the first row after sorting the method name from Z to A and the score from high to low.

Where: `src/pipeline.py:662-664`.

Value: The methods in the file are `spectral_library_annotation` (2,686 rows) and `matchedlipid` (27 rows). Four feature ids have both methods. Feature 2646 keeps the library name 2-Hydroxy-n-methyl-n-phenylpropanamide at score 0.753 and drops the lipid name NAE 8:4 at score 0.79. That feature is in the filtered results.

If this is wrong: The class, the carryover flag, and the displayed name follow the wrong row, and a higher score in the other method never gets a vote.

Status: UNCHECKED

### A35

Assumption: The chemical class is the first name pattern that matches, in the order written in the function, and features 5664 and 2658 are labeled suspect library matches before their names are read.

Where: `src/pipeline.py:121-298`, with the forced ids at `src/pipeline.py:130-131`.

Value: Omeprazole name patterns are tried before carryover patterns, then QC-mix patterns, then contaminant patterns, then a sequence of substring tests, then a few structure patterns when a SMILES string is present. Feature 5664 is named SERTINDOLE in the annotation file. Feature 2658 is named AKOS000278822.

Discrepancy: D7.

If this is wrong: A metabolite is dropped as carryover, or a carryover drug is kept as endogenous, and the enrichment test follows that label.

Status: UNCHECKED

## Network and figure steps

### A36

Assumption: A biotransformation link exists when the gap in measured m/z between two chosen features sits within 0.0045 of one listed mass shift, whether or not the two time traces move together.

Where: `src/pipeline.py:1166-1247`.

Value: The node set is a typed id list, plus up to 45 representative features with treatment coefficient > 2.5, in the shared or omeprazole-specific sets, excluding carryover and contaminant labels, ordered by maximum scaled omeprazole peak. The typed list includes 5664 and 2658, and those two ids are drawn without their library names (`src/pipeline.py:1200-1212`). The correlation that is stored is the Pearson correlation of the nine omeprazole time-point means. It does not decide the edge. The gap is computed from the ion m/z, not from the neutral mass. The saved network has 57 nodes and 82 edges.

If this is wrong: Two unrelated ions whose m/z values differ by a listed shift are drawn as a reaction, including a pair whose traces move in opposite directions, and a pair of different adducts is treated as a change in the molecule.

Status: UNCHECKED

### A37

Assumption: Two endogenous metabolites are linked when their rank correlation across all 50 bacterial injections is at least 0.72 in absolute value and the corrected p-value of that correlation is below 0.001.

Where: `src/pipeline.py:1257-1295`.

Value: The nodes are representative, annotated, shared, outside the suppression window, and labeled endogenous/medium. The correlation uses every kept bacterial injection, both drugs and all time labels together. Corrected p-values are Benjamini–Hochberg on the upper triangle. Isolated nodes are removed before the hub table. The saved core has 91 nodes and 834 edges. Community detection treats the absolute correlation as link strength (`src/pipeline.py:1296-1297`). The saved modularity is 0.224, with 8 modules.

If this is wrong: Two metabolites are called co-regulated because both follow time or both follow the drug, and a real partner below 0.72 is dropped.

Status: UNCHECKED

### A38

Assumption: Betweenness in that network treats the absolute correlation stored on each edge as a distance, so a stronger correlation is a longer step.

Where: `src/pipeline.py:1287-1305`. NetworkX documents that this weight is a distance (`networkx.betweenness_centrality` in the environment used to read the code).

Value: Edge attribute `weight` = absolute rank correlation. The same attribute is strength in the module calculation (A37) and distance here. The saved betweenness of guanine (feature 267) is 0.2846 (`results/tables/table06_network_nodes_and_hubs.csv`).

If this is wrong: A metabolite that sits between strong links looks less central than one that sits between weak links, and the bridge hub changes if the weights are inverted.

Status: UNCHECKED

### A39

Assumption: The co-abundance picture is drawn from a stricter graph than the saved network: an edge is kept in the picture only when the absolute correlation is at least 0.78, and the largest connected piece of that graph is what is shown.

Where: `src/make_figures.py:1327-1411`.

Value: On the saved network, the 0.78 cut leaves 460 edges, and the largest piece has 58 nodes and 442 edges. Feature 9718 has degree 28 in that piece.

Discrepancy: D8.

If this is wrong: The degree and the modularity you quote are the 0.72 network, while the picture has dropped the weaker edges.

Status: UNCHECKED

### A40

Assumption: The sample map standardises every feature across samples, while the row-shuffle test uses logged values after subtracting each feature's mean, and the drug and time shares in that test leave run hours out.

Where: Standardising in `src/make_figures.py:456-463`. Permutation test in `src/pipeline.py:377-501`, called at `src/pipeline.py:952-956`.

Value: Two components, seed 42, for the picture. The test uses 999 permutations, seed 42, and counts the observed statistic in the numerator, so the smallest p-value is 0.001. Run hours are tested as an extra term after treatment × time, not inside those biological terms. In `results/tables/table09_permanova_variance_partitioning.csv`, the extra run-order term is 0.64% of variance (p = 0.081) on all filtered features and 1.09% (p = 0.064) on the clean endogenous set. The marginal run-order term, ignoring treatment and time, is 6.3% (p = 0.018) and 14.4% (p = 0.002) on those two sets. The figure caption that quotes p ≤ 0.022 and conditional R² ≤ 1.1% is typed text (`src/make_figures.py:645`), and it matches the clean-endogenous row.

If this is wrong: A few huge peaks dominate the permutation test and do not dominate the picture, and the time percentage still contains the part of the queue that moves with the time labels.

Status: UNCHECKED

### A41

Assumption: On the volcano plot, a shared feature inside the retention-time window is drawn as suppression when its treatment coefficient is negative, and as an omeprazole product when that coefficient is at least 2.

Where: `src/make_figures.py:669-681`.

Value: Carryover and contaminant labels are drawn in their own category and win over the other rules. A shared in-window feature with a treatment coefficient from 0 up to 2 is drawn as clean shared endogenous. There are 31 such shared in-window features in the saved table (A27).

If this is wrong: A shared metabolite in the window is described as a drug product, or a rising drug-related peak is described as clean background.

Status: UNCHECKED

### A42

Assumption: The time-course heatmap shows 19 chosen feature ids, in an order derived from their kinetic-module name, and it is not a computed top-19 list.

Where: `src/make_figures.py:835-896`.

Value: The ids are 2497, 2685, 2478, 4470, 2719, 4157, 2828, 4709, 3605, 2500, 1677, 2465, 2618, 2480, 2311, 1775, 2368, 2962, and 1553. Each row is standardised before display. The module panel plots at most 50 traces, chosen with seed 42, plus the median of all members (`src/make_figures.py:912-919`). The suptitle types the count 606, which matches the four module sizes in the saved table.

Discrepancy: D10.

If this is wrong: The heatmap is read as the 19 strongest results, and a feature outside the typed list is absent even if it outranks them.

Status: UNCHECKED

### A43

Assumption: An unannotated mass is explained as a protonated molecule within 5 ppm, using only carbon, hydrogen, nitrogen, oxygen, and sulfur inside fixed bounds, and a library formula is stored with a ppm error of 0 except for features 5664 and 2658.

Where: `src/pipeline.py:301-350`, applied at `src/pipeline.py:1371-1381`.

Value: The search subtracts a proton mass of 1.007276467. Sulfur runs from 0 to 2 unless the isotope test below claims sulfur, in which case sulfur runs from 1 to 2. Nitrogen runs from 0 to 6, oxygen from 0 to 7, carbon from 4 up to at most 28. Hydrogen must satisfy the nitrogen rule and a ring-and-double-bond count from 0 to 18. The first hit after sorting by absolute ppm, then by sulfur count, is kept.

If this is wrong: A fragment or a different adduct is given a whole-molecule formula, and a wrong library formula is reported as an exact match.

Status: UNCHECKED

### A44

Assumption: A 34S partner is a feature within 0.015 minutes and 0.004 m/z of the parent plus 1.9958, whose maximum raw omeprazole peak is between 2% and 20% of the parent's maximum, and whose raw omeprazole trace correlates with the parent above 0.70.

Where: `src/pipeline.py:1352-1365`. The figure's sulfur bars use typed partner ids 2479, 1770, and 2369 (`src/make_figures.py:1526-1528`).

Value: The ratio is the maximum of the partner divided by the maximum of the parent, so the two maxima need not be the same injection. The expected sulfur percent used to turn that ratio into a sulfur count is 4.25 (`src/pipeline.py:1363`). In the raw table, 2479, 1770, and 2369 sit 1.995–1.996 m/z from 2480, 1775, and 2368, at a retention-time gap under 0.003 minutes. The chlorine bar for feature 5664 is the typed number 0 (`src/make_figures.py:1529`). A search of the raw table found no other feature within 0.03 minutes and +1.90 to +2.10 m/z of 5664 or of 2658.

Discrepancy: D6.

If this is wrong: A partner that peaks at a different time passes the ratio test, a real isotope at 16% or at 1% is rejected, and the drawn chlorine bar does not come from a measurement in the figure code.

Status: UNCHECKED

### A45

Assumption: The structures, the fragment labels, and the Tanimoto matrix in the hit figure are typed inputs, and the similarity number is not used to keep or drop a feature.

Where: `src/make_figures.py:1435-1518`.

Value: Morgan fingerprints, radius 2, 2048 bits. The white-text cutoff is 0.55 and does not filter. For features 2828, 2962, 2465, and 2480, the typed SMILES and the annotation SMILES are different strings and the same InChI. Features 3605 and 2500 have no SMILES in the chosen annotation row. Their drawn structures and the fragment masses in the axis labels (194.051, 151.099, 180.035, 165.115) are typed.

Discrepancy: D9.

If this is wrong: The figure shows a structure or a fragment the tables do not establish, and removing the similarity panel changes no result table.

Status: UNCHECKED
