# Analysis code: COVID-19 household survey in three Gauteng urban settings

R code behind two papers on a 2021 household survey in Melusi, Atteridgeville and Hillbrow, Gauteng, South Africa.

- `timing/`: sampling period and SARS-CoV-2 seroprevalence
- `behaviour/`: endorsed and observed COVID-19 prevention measures

No participant data are included. The survey data are held by the study team under a consent that does not extend to open deposition; requests go to the corresponding author and need the approval of the research ethics committees. The scripts read the survey files from the working directory under the names used in the code.

In `timing/`, `build_analytic.R` runs first and `setup_timing.R` last. In `behaviour/`, `prepare.R` and `augment_frame.R` run first, then `manuscript_analysis.R` and `supplement_analysis.R`.
