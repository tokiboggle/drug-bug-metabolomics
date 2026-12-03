# Socratic log

Answer in your own words. Do one entry at a time. Change an assumption's status in `ASSUMPTIONS.md` only after that entry has a verdict.

Leave the question as it is. Write under the empty fields.

## A01

Assumption: The feature table in this repository is the whole dataset the pipeline will test.

Question: What would a metabolite that is present in the 6,993-row MZmine table, and absent from this 4,525-row file, do to a claim you want to make about "the" omeprazole metabolome?

Follow-up if the answer is thin: Which row-id range in this file shows that it is a subset, and what kind of feature would that subset be most likely to have dropped?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A02

Assumption: A treatment sample is an injection whose bacteria field is Yes, and the three medium injections are kept beside the table and left out of every model.

Question: What would change in `q_int` if the three T0 medium injections were added to the model as their own level?

Follow-up if the answer is thin: Which coefficient would those three rows actually inform, given that they exist only at T0?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A03

Assumption: The contrast of omeprazole against DMSO, inside the bacterial community, is the effect of the drug.

Question: How would you separate bacterial metabolism of omeprazole from chemical breakdown in the medium, using only the samples this model sees?

Follow-up if the answer is thin: What happens to parent omeprazole (feature 2828) along the queue clock, and which part of that pattern can the DMSO arm explain?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A04

Assumption: A bacterial injection has failed when the sum of all its peak areas is below twice the highest blank sum, and that injection is removed before filtering and modeling.

Question: Why is twice the highest blank total the line for a failed injection, rather than "below every blank" or a correlation with the blanks?

Follow-up if the answer is thin: The next kept bacterial total is about 8.0×10^8 and the line is 1.8×10^8. How would you notice a bad injection that landed between those two numbers?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A05

Assumption: Blanks, the QC mix, and the pooled QC injections are not biological replicates, and a feature is allowed to stay in even when it is missing from the pooled QCs or varies a lot there.

Question: What would happen to the omeprazole-specific features if presence in the pooled QC were required?

Follow-up if the answer is thin: The pooled QC was mixed across the whole drug screen. How would you measure, in this file, that an omeprazole-only feature is missing there for that reason?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A06

Assumption: The acquisition clock is hours since the earliest `run_date`, and a straight line in that clock is the queue effect.

Question: Where does the decision log's "5.3 days" come from, and what would a curved queue effect do to the straight-line run coefficient?

Follow-up if the answer is thin: Name the first and last `run_date` you are counting, and say whether blanks and pooled QCs are inside that span.

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A07

Assumption: Incubation time is the integer inside the sample-type label, and those integers are equally spaced.

Question: How do you know that the step from T3 to T4 is the same amount of incubation time as the step from T7 to T8?

Follow-up if the answer is thin: Which column in the metadata would show the incubation clock if the labels were only an order, and what does the slope mean if that column does not exist?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A08

Assumption: A feature is above the blank when its highest drug-by-time mean, on the raw scale, is strictly greater than three times the mean of the four blanks.

Question: Why three times the mean of the blanks, using the highest group mean, rather than the mean of all samples against the highest blank?

Follow-up if the answer is thin: What happens to a feature whose four blank values are 0, and what happens to one that is high in a single time point and near the blank everywhere else?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A09

Assumption: A feature is repeatable when at least one drug-by-time group still has a peak area above zero in two or more injections.

Question: What would happen to a real T4 feature if one of the two remaining T4 injections was zero and no other group had two detections?

Follow-up if the answer is thin: Why is any peak area above zero a detection, and what single noisy spike in a second replicate does that rule let through?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A10

Assumption: A feature is kept only when it passes both the blank test and the replicate test, and both tests are scored on raw peak areas before any scaling.

Question: What feature would scaling have made look real, that these raw tests throw away before scaling happens?

Follow-up if the answer is thin: Walk one feature that is zero in three of four blanks and huge in one sample through both tests, and say which test decides its fate.

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A11

Assumption: An exact zero is a value below detection, and it is replaced, after scaling, by one fifth of the smallest positive value of that feature.

Question: What would the omeprazole-versus-DMSO gap become for a feature that is never detected in DMSO, if you filled the zeros with one half of the minimum instead of one fifth?

Follow-up if the answer is thin: The minimum is taken after scaling, on the columns in that table. How does the fill for the 50-sample model differ from the fill for the table that also contains the medium injections?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A12

Assumption: A cell is imputed only when its value is exactly zero. Every other recorded number is kept as a real measurement.

Question: How would you know if a missing peak had been written as a very small number instead of a zero?

Follow-up if the answer is thin: What does the model do with an empty cell, given that the fill only touches exact zeros?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A13

Assumption: Each sample in the main table is scaled from shared DMSO features, and total peak area is kept only for a side-by-side comparison.

Question: What real biological change would be absorbed into the sample factor because the reference is built from DMSO features that are present in at least 80% of DMSO injections?

Follow-up if the answer is thin: Ufiprazole grows until it is a large share of the total area. Why does that growth move a total-area factor and leave this reference factor almost alone?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A14

Assumption: A sample's scaling factor is the median of its positive ratios to that DMSO reference. Ratios of zero are left out of the median.

Question: What happens to the factor for a sample that is missing the largest reference features and still has ratios on a different subset?

Follow-up if the answer is thin: Why is the median taken only over ratios above zero, and what would one extreme ratio do if the mean were used instead?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A15

Assumption: After the zeros are filled, log base 2 is the scale for both models, the rank correlations, the sample map, and the network of metabolites that move together.

Question: What pattern in the raw peak areas becomes a straight line on this scale, and what pattern becomes a curve?

Follow-up if the answer is thin: Pick a feature that doubles every time step and a feature that adds a fixed peak area every time step. Which one does `q_int` have a chance to describe?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A16

Assumption: Each feature has its own straight-line model: logged abundance equals an intercept, plus an omeprazole indicator, plus centered time, plus the product of those two, plus standardised run hours.

Question: How would you tell, for one feature, that the time labels and the run-hour column are too tangled for the two slopes to be read separately?

Follow-up if the answer is thin: The time-versus-run correlation is about −0.45 in each drug. What does that do to the standard error of the time slope?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A17

Assumption: The omeprazole-versus-DMSO coefficient is the gap at the average time label of the 50 samples, which is 3.96, because time is centered before the product is built.

Question: What does that coefficient say about T0, and about T8, for a feature whose drug gap changes across the time course?

Follow-up if the answer is thin: Why is the mean 3.96 rather than 4, and which labels pulled it there?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A18

Assumption: `q_int` is the multiple-testing-corrected p-value on the interaction coefficient, and that coefficient is the extra change on the logged scale per step of 1 in the time label.

Question: What trajectory has a large biological drug-by-time effect and a small `q_int` slope?

Follow-up if the answer is thin: Feature 4470 is described as peaking at T3 and falling by T8. What would you need to see in its nine means before you trusted `q_int` for it?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A19

Assumption: The 50 injections are independent draws, the incubation effect is a straight line, the queue effect is a straight line, and the vertical scatter is the same at every fitted value.

Question: Which pairs of the 50 injections are the same culture measured again, and what does that do to a p-value that treats every injection as a new draw?

Follow-up if the answer is thin: T4 and T5 have two replicates, and the other labels have three. How does that unequal scatter, if the replicates agree more at some times than others, show up in the single residual variance?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A20

Assumption: Standardised run hours are a covariate in the straight-line model and in no other feature-wise test.

Question: What would you expect `q_cat_int` to do with a feature whose apparent time pattern is actually the queue?

Follow-up if the answer is thin: The within-omeprazole rank correlation with time also ignores run hours. How would you check feature 2828 under that test versus under `q_int`?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A21

Assumption: `q_cat_int` comes from comparing leftover scatter between a model with a separate omeprazole effect at each time label and a model with one omeprazole shift and one time pattern, and run hours are left out of both.

Question: What kind of trajectory is `q_cat_int` able to catch that `q_int` averages away, and what does the test still assume about the nine labels?

Follow-up if the answer is thin: The numerator degrees of freedom are written as 8. What would that number be if one time label had been lost entirely, and where would you recompute it from the design matrix?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A22

Assumption: The category-model tests of treatment and of time ask whether that term helps in a model with no interaction, and they judge the answer against the leftover scatter of the larger model that does have the interaction.

Question: Why is the treatment test taken from the model that forces one drug shift, while its noise is taken from the model that allows the drug effect to change with time?

Follow-up if the answer is thin: Describe a feature that is higher under omeprazole only at T8. Which of `q_cat_trt` and `q_cat_int` should move, and which might stay quiet?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A23

Assumption: The within-drug time check is a rank correlation between the logged values and the time label, separately inside omeprazole and inside DMSO.

Question: Why is a rank correlation with the time label, inside omeprazole alone, evidence of a biological time effect when that label moves with the queue?

Follow-up if the answer is thin: The decision log names an ANOVA here. Where is that ANOVA in the code, and what would it have added if it were fit?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A24

Assumption: Each list of p-values is corrected on its own, across the 3,414 filtered features, and ions from the same molecule are still separate tests at this step.

Question: How many hypotheses did you correct for when you quote both `q_int` and `q_cat_int` for the same feature, and what does a "significant feature count" become after ions of one molecule are merged?

Follow-up if the answer is thin: Ufiprazole's correlation group has several ions. How many times can that one molecule contribute to the count of features with q < 0.05?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A25

Assumption: For these model terms, a hit is a corrected p-value below 0.05, with no minimum size of slope required at that step.

Question: What is the smallest extra slope you would still be willing to call a drug-by-time effect, and where is that floor applied?

Follow-up if the answer is thin: The treatment volcano draws lines at −1 and +1. Do those lines remove any feature from the bar chart of q < 0.05 hits, and if they do not, what are the lines for?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A26

Assumption: A feature is shared when it is detected at least five times in DMSO and at least five times in omeprazole, omeprazole-specific when it is detected at least five times in omeprazole and fewer than five times in DMSO, and DMSO-specific when the counts are reversed.

Question: Why five detections out of 25, rather than a fraction of the injections or a minimum peak area?

Follow-up if the answer is thin: A feature detected four times in DMSO, all at huge peaks, and 20 times in omeprazole: which category does it receive, and which later figure treats that category as drug-derived?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A27

Assumption: Every feature with retention time from 1.80 to 2.25 minutes inclusive sits in an ion-suppression window, and the clean-endogenous set drops every shared feature in that window.

Question: Why should a shared feature that rises inside 1.80–2.25 minutes be removed from the clean endogenous set along with the features that fall?

Follow-up if the answer is thin: The saved table has 194 shared features in the window, and 10 of them have a positive run-adjusted interaction at q < 0.05. What do you want said about those 10?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A28

Assumption: The suppression odds ratio counts a shared feature as a negative interaction when the straight-line model without run hours has q < 0.05 and a negative interaction coefficient.

Question: Why is the 114/172 fraction taken from the model that leaves run hours out, when `q_int` is the interaction you use everywhere else?

Follow-up if the answer is thin: The run-adjusted count of shared negative interactions is 186. What would you recompute before quoting 114/172 in the exam?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A29

Assumption: One ion stands for a correlation group: the ion with the larger of the two arm means, unless an annotated ion reaches 30% of that intensity, or failing that an `[M+H]+` ion reaches 50%.

Question: Why 30% for any annotated ion, and 50% for `[M+H]+`, rather than always keeping the annotated parent or always keeping the tallest peak?

Follow-up if the answer is thin: The comment says 20% and describes a different rule. Which lines does the representative id actually come from, and what does a fragment at 40% of the parent do under those lines?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A30

Assumption: A kinetic cluster is fit only to representative ions with a treatment coefficient above 1.5, a categorical treatment q-value below 0.01, and either a categorical interaction q-value below 0.01 or an omeprazole time-rank q-value below 0.01, excluding carryover and contaminant labels, and those traces are then split into four groups.

Question: What feature is excluded by the 1.5 and 0.01 gates that you would still want in a time-course module, and why four groups rather than a number chosen from the traces?

Follow-up if the answer is thin: Two centroids can be given the same name by the shape rules. What would the four-panel figure show if that happened?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A31

Assumption: Enrichment is a one-sided Fisher test of whether a chemical class is over-represented in a hit set, and a class is tested only when the background contains at least three annotated features of that class.

Question: Why can a class enter the omeprazole-enriched set by pairing a straight-line coefficient with a categorical q-value, and what class-level change is this test unable to see?

Follow-up if the answer is thin: The README and the figure use q < 0.05, and the pipeline print uses q < 0.10. Which cutoff will you defend, and which classes flip between them?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A32

Assumption: The priority score ranks representative non-carryover features by four fixed weights: the absolute straight-line treatment coefficient, the stronger of the two categorical q-values, the random-forest importance, and the tightness of the replicates.

Question: What would the top of the list do if the weight on the treatment coefficient moved from 0.30 to 0.10 and the weight on replicate tightness moved the other way?

Follow-up if the answer is thin: The q term uses the categorical tests, and the size term uses the straight-line coefficient. Why are those two models mixed in one score?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A33

Assumption: A shuffled five-fold split of the 50 injections is a fair test of whether the classifiers would recognise a new sample.

Question: What would you have to hold out before this accuracy described a new experiment, rather than a new injection from the same cultures?

Follow-up if the answer is thin: If two T8 omeprazole replicates are in the training folds and the third is in the test fold, what has the model already seen?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A34

Assumption: When a feature has several suggested names, the kept name is the first row after sorting the method name from Z to A and the score from high to low.

Question: Why should the method name's alphabetical order outrank the match score?

Follow-up if the answer is thin: Feature 2646 keeps a library name at score 0.753 over a lipid name at score 0.79. What class does that choice give it, and what class would the higher score have given it?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A35

Assumption: The chemical class is the first name pattern that matches, in the order written in the function, and features 5664 and 2658 are labeled suspect library matches before their names are read.

Question: How did you decide that feature 2658 is a false library match, given that the decision log only discusses feature 5664?

Follow-up if the answer is thin: A name that matches an omeprazole pattern is classified before the carryover patterns are tried. What compound would be mislabeled if that order were reversed, and what would the enrichment test do with it?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A36

Assumption: A biotransformation link exists when the gap in measured m/z between two chosen features sits within 0.0045 of one listed mass shift, whether or not the two time traces move together.

Question: What would you require of the two time traces before you were willing to call an m/z gap a reaction, and where is that requirement enforced?

Follow-up if the answer is thin: The stored correlation uses nine omeprazole means and does not drop the edge. What does a negative correlation on that edge mean for the arrow you would draw in the exam?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A37

Assumption: Two endogenous metabolites are linked when their rank correlation across all 50 bacterial injections is at least 0.72 in absolute value and the corrected p-value of that correlation is below 0.001.

Question: How would you tell a pair that is truly co-regulated from a pair that both simply rise with time, or both simply shift with the drug, in this correlation?

Follow-up if the answer is thin: What happens to the hub list if you compute the correlation inside DMSO only, or inside one time point only?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A38

Assumption: Betweenness in that network treats the absolute correlation stored on each edge as a distance, so a stronger correlation is a longer step.

Question: What does that distance do to a metabolite that sits on strong links, and how would you recompute betweenness if a strong link should be a short step?

Follow-up if the answer is thin: The same edge weight is treated as strength when the modules are found. How can one number be strength in one calculation and distance in the other, and which hub list would you show?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A39

Assumption: The co-abundance picture is drawn from a stricter graph than the saved network: an edge is kept in the picture only when the absolute correlation is at least 0.78, and the largest connected piece of that graph is what is shown.

Question: Why does the picture use 0.78 when the saved network, the hub table, and the typed modularity use 0.72?

Follow-up if the answer is thin: The caption says 15-HEDE has degree 47. What is that node's degree in the graph that is actually drawn, and which number will you say out loud?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A40

Assumption: The sample map standardises every feature across samples, while the row-shuffle test uses logged values after subtracting each feature's mean, and the drug and time shares in that test leave run hours out.

Question: Why should a few huge peaks be allowed to dominate the variance split when they are not allowed to dominate the picture?

Follow-up if the answer is thin: The extra run-order term is about 1% after treatment and time, and the marginal run-order term is about 14% on the clean set. Which of those two numbers says the time percentage is free of the queue?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A41

Assumption: On the volcano plot, a shared feature inside the retention-time window is drawn as suppression when its treatment coefficient is negative, and as an omeprazole product when that coefficient is at least 2.

Question: What is a shared feature doing in the omeprazole-product colour when its category is still "shared", and what colour should a coefficient between 0 and 2 receive?

Follow-up if the answer is thin: Count how many in-window shared features fall in that 0-to-2 band in the saved table, and say what the legend currently calls them.

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A42

Assumption: The time-course heatmap shows 19 chosen feature ids, in an order derived from their kinetic-module name, and it is not a computed top-19 list.

Question: What rule would replace this typed list if you had to show the 19 features the priority score actually ranks first?

Follow-up if the answer is thin: The comment says 18 and the title says 19. Which features would leave or enter the panel under a real ranking, and which story depends on one of the typed ids staying visible?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A43

Assumption: An unannotated mass is explained as a protonated molecule within 5 ppm, using only carbon, hydrogen, nitrogen, oxygen, and sulfur inside fixed bounds, and a library formula is stored with a ppm error of 0 except for features 5664 and 2658.

Question: What kind of ion gets a confident formula under this search and is not a protonated intact molecule?

Follow-up if the answer is thin: A library formula is stored with ppm error 0 without checking the mass. Which annotated hit would you recompute before trusting that zero?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A44

Assumption: A 34S partner is a feature within 0.015 minutes and 0.004 m/z of the parent plus 1.9958, whose maximum raw omeprazole peak is between 2% and 20% of the parent's maximum, and whose raw omeprazole trace correlates with the parent above 0.70.

Question: Why is the isotope ratio the ratio of two maxima, which may come from different injections, rather than the ratio inside each injection?

Follow-up if the answer is thin: The comment says 2–15% and the test says 2–20%. Which bound does a partner at 18% fall under, and what would a chlorine M+2 at nearly the same mass difference do to a "34S" call?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:

## A45

Assumption: The structures, the fragment labels, and the Tanimoto matrix in the hit figure are typed inputs, and the similarity number is not used to keep or drop a feature.

Question: Which result table would change if the Tanimoto panel were deleted, and where is the fragment evidence for the two methyl-ufiprazole structures calculated?

Follow-up if the answer is thin: Features 3605 and 2500 have no SMILES in the chosen annotation row. What would you need to show, from the feature table, before those two drawn structures are more than a hypothesis?

Tóki's answer:

Verdict (holds / weak / wrong):

Action:

Date:
