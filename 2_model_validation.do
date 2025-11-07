**THIS PROGRAM DOES THE FOLLOWING:
** - 1) ESTIMATES MODEL DISCRIMINATION IN THE VALIDATION COHORT
** - 2) ESTIMATES MODEL DISCRIMINATION IN SUBGROUPS OF THE ENTIRE COHORT
** - 3) PRODUCES CALIBRATION PLOTS OVERALL AND IN SUBGROUPS


*1 - ESTIMATE MODEL DISCRIMINATION IN THE VALIDATION COHORT
*Load datasets
use .\Data\stset_RRT_development75, clear
append using .\Data\stset_RRT_validation25
*Centre and re-define covariates
summ age_date_2
gen age_c_per10yr = (age_date_2 - r(mean))/10
summ egfr_2
gen egfr_c_per_5units = (egfr_2 - r(mean))/5
summ slope_egfr_per_year
gen slope_c5_per_year = (slope - r(mean))/5
*Stepwise backward elimination via automated variable selection
stepwise, pr(0.100000) lr: stcox egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_c5_per_year f_ACEiARB if analysis_type == "development"
*Estimate C-index in validation cohort (see Newsome 2010 paper for details)
ssc install somersd
predict hr1
generate invhr1=1/hr1
generate censind=1-_d if _st==1
somersd _t invhr1 if _st==1 & analysis_type == "development", cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & analysis_type == "validation", cenind(censind) tdist transf(c)


*2 - ESTIMATE MODEL DISCRIMINATION IN SUBGROUPS OF THE ENTIRE COHORT
*ALL
somersd _t invhr1 if _st==1, cenind(censind) tdist transf(c)
*CKD stage
gen stage2 = "3a" if egfr_2 < 60
replace stage2 = "3b" if egfr_2 < 45
replace stage2 = "4" if egfr_2 < 30
tab stage2
somersd _t invhr1 if _st==1 & stage2 == "3a", cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & stage2 == "3b", cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & stage2 == "4", cenind(censind) tdist transf(c)
*Diabetes
tab f_diabetes
somersd _t invhr1 if _st==1 & f_diabetes == 0, cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & f_diabetes == 1, cenind(censind) tdist transf(c)
*ACR data status
tab pt_ACR_within_12_3months
somersd _t invhr1 if _st==1 & pt_ACR_within_12_3months == 0, cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & pt_ACR_within_12_3months == 1, cenind(censind) tdist transf(c)
*Sex
tab female
somersd _t invhr1 if _st==1 & female == 0, cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & female == 1, cenind(censind) tdist transf(c)
*Age
egen age_group = cut(age_date_2), at(0,80,150) icodes
tab age_group
somersd _t invhr1 if _st==1 & age_group == 0, cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & age_group == 1, cenind(censind) tdist transf(c)
*Age and CKD stage sub-categories
tab age_group stage2
somersd _t invhr1 if _st==1 & age_group == 0 & stage2 == "3a", cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & age_group == 1 & stage2 == "3a", cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & age_group == 0 & stage2 == "3b", cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & age_group == 1 & stage2 == "3b", cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & age_group == 0 & stage2 == "4", cenind(censind) tdist transf(c)
somersd _t invhr1 if _st==1 & age_group == 1 & stage2 == "4", cenind(censind) tdist transf(c)


*3 - PRODUCE CALIBRATION PLOTS OVERALL AND IN SUBGROUPS
*Re-run cox model
stepwise, pr(0.100000) lr: stcox egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_c5_per_year f_ACEiARB if analysis_type == "development"
*First, estimate 5-predicted risks. Then, use pmcalplot with survival option to get plots.
*1. Estimate baseline survival function
predict s, basesurv
*2. Sort data by analysis time and extract baseline survival at t=5 years
sort _t
line s _t
gen Survival_baseline_5yrs = 0.9985138
*3. Individual linear predictor estimates & 5-year survival predictions
predict xb, xb
label variable f_RRT "indicator variable for RRT outcome (0,1)"
hist xb, by(f_RRT) saving(.\Graphs\hist_pred_lp_by_RRT_status.gph, replace) 
twoway (histogram xb if f_RRT==0, color(green%30)) (histogram xb if f_RRT==1, color(red%30)), legend(order(1 "No RRT" 2 "RRT" ) position(2) ring(0)) saving(.\Graphs\hist_pred_lp_by_RRT_overlay.gph, replace) 
gen p_surv_5yrs = Survival_baseline_5yrs^(exp(xb))
gen p_fail_5yrs = 1-p_surv_5yrs 
label variable p_fail_5yrs "Probability of RRT outcome"
centile p_fail_5yrs, centile(20 40 60 80)
*Plot calibration graph in validation cohort
pmcalplot p_fail_5yrs if analysis_type == "validation", survival ci t(5) range(0 0.04) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike saving(.\Graphs\calibration_RRT.gph, replace) 
graph export calibration_RRT.pdf
*zoom in
pmcalplot p_fail_5yrs if analysis_type == "validation", survival ci t(5) range(0 0.006) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") title("Subset: First 4 quintiles") legend(off) nospike saving(.\Graphs\calibration_RRT_4quints.gph, replace) 
*Plot predicted risks by outcome status (another way to demonstrate the good discrimination of the model visually)
hist p_fail_5yrs, by(f_RRT) xtitle("Predicted risk of KRT within 5 years of index date") note("0 = no KRT, 1 = KRT") saving(.\Graphs\hist_pred_by_RRT_status.gph, replace) 
hist p_fail_5yrs if analysis_type == "development", by(f_RRT) xtitle("Probability of KRT within 5 years of index date") caption("0 = no KRT, 1 = KRT") 
hist p_fail_5yrs if analysis_type == "validation", by(f_RRT) xtitle("Probability of KRT within 5 years of index date") caption("0 = no KRT, 1 = KRT") 
hist p_fail_5yrs, by(f_RRT analysis_type)
twoway (histogram p_fail_5yrs if f_RRT==0, color(green%30)) (histogram p_fail_5yrs if f_RRT==1, color(red%30)), legend(order(1 "No KRT" 2 "KRT" ) position(2) ring(0)) saving(.\Graphs\hist_pred_pfail_by_RRT_overlay.gph, replace) 
*Subgroup calibration plots (entire cohort)
*ALL
pmcalplot p_fail_5yrs, survival ci t(5) range(0 0.06) lp(xb) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike title("All") saving(.\Graphs\calibration_RRT_all.gph, replace) 
*CKD stage
pmcalplot p_fail_5yrs if stage2 == "3a", survival ci t(5) range(0 0.015) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike title("CKD Stage 3a") saving(.\Graphs\calibration_RRT_stage3a.gph, replace) 
pmcalplot p_fail_5yrs if stage2 == "3b", survival ci t(5) range(0 0.065) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike title("CKD Stage 3b") saving(.\Graphs\calibration_RRT_stage3b.gph, replace) 
pmcalplot p_fail_5yrs if stage2 == "4", survival ci t(5) range(0 0.41) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike title("CKD Stage 4") saving(.\Graphs\calibration_RRT_stage4.gph, replace) 
*Diabetes
pmcalplot p_fail_5yrs if f_diabetes == 0, survival ci t(5) range(0 0.04) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike title("No diabetes") saving(.\Graphs\calibration_RRT_nodiab.gph, replace) 
pmcalplot p_fail_5yrs if f_diabetes == 1, survival ci t(5) range(0 0.1) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike title("Diabetes") saving(.\Graphs\calibration_RRT_diab.gph, replace) 
*ACR data status
pmcalplot p_fail_5yrs if pt_ACR_within_12_3months == 0, survival ci t(5) range(0 0.025) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike title("No ACR") saving(.\Graphs\calibration_RRT_noacr.gph, replace) 
pmcalplot p_fail_5yrs if pt_ACR_within_12_3months == 1, survival ci t(5) range(0 0.15) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") legend(off) nospike title("Concurrent ACR") saving(.\Graphs\calibration_RRT_acr.gph, replace) 
*Sex
pmcalplot p_fail_5yrs if female == 0, survival ci t(5) range(0 0.1) bin(5) ysize(5) xsize(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") xlabel(, format(%9.2f)) ylabel(, format(%9.2f)) legend(off) nospike title("Male") saving(.\Graphs\calibration_RRT_male.gph, replace)
pmcalplot p_fail_5yrs if female == 1, survival ci t(5) range(0 0.04) bin(5) ysize(5) xsize(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") xlabel(, format(%9.2f)) ylabel(, format(%9.2f)) legend(off) nospike title("Female") saving(.\Graphs\calibration_RRT_female.gph, replace) 
*Age
pmcalplot p_fail_5yrs if age_group == 0, survival ci t(5) range(0 0.1) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") xlabel(, format(%9.2f)) ylabel(, format(%9.2f)) legend(off) nospike title("Age <80 years") saving(.\Graphs\calibration_RRT_age_below80.gph, replace) 
pmcalplot p_fail_5yrs if age_group == 1, survival ci t(5) range(0 0.02) bin(5) xtitle("Predicted 5-year risk of KRT") ytitle("Observed 5-year risk of KRT") xlabel(, format(%9.3f)) ylabel(, format(%9.3f)) legend(off) nospike title("Age >=80 years") saving(.\Graphs\calibration_RRT_age_above80.gph, replace) 









