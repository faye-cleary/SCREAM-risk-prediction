**THIS PROGRAM DOES THE FOLLOWING:
** - 1) DECISION CURVE ANALYSIS COMPARING NEW MODEL WITH KFRE


*Load datasets
use .\Data\stset_RRT_development75, clear
append using .\Data\stset_RRT_validation25
*Merge with ACR data
merge 1:1 lopnr using .\Data\CKD_cohort_nearest_ACR_2010_2018
drop if _m == 2
drop _m
drop date_1 egfr_1
rename nearest_ACR ACR
*Centre and re-define covariates
summ age_date_2
gen age_c_per10yr = (age_date_2 - r(mean))/10
summ egfr_2
gen egfr_c_per_5units = (egfr_2 - r(mean))/5
summ slope_egfr_per_year
gen slope_c5_per_year = (slope - r(mean))/5
*Stepwise backward elimination via automated variable selection
stepwise, pr(0.100000) lr: stcox egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_c5_per_year f_ACEiARB if analysis_type == "development"
*Predicted risk at 5 years
predict s, basesurv
sort _t
line s _t
gen Survival_baseline_5yrs = 0.9983891
predict xb, xb
label variable f_RRT "indicator variable for RRT outcome (0,1)"
gen p_surv_5yrs = Survival_baseline_5yrs^(exp(xb))
gen p_fail_5yrs = 1-p_surv_5yrs 
label variable p_fail_5yrs "P(RRT) new-model"
*KFRE predicted risk at 5 years, for comparison
gen Surv_5yrs = 0.9365
gen logHR_eGFR = -0.5567
gen logHR_age = -0.2201
gen logHR_logACR = 0.4510
gen logHR_sex = 0.2467
gen lp_KFRE = logHR_eGFR*(egfr_2/5 - 7.222) + logHR_sex*((1-female) - 0.5642) + logHR_logACR*(log(ACR) - 5.137) + logHR_age*(age_date_2/10 - 7.036)
gen p_fail_KFRE = 1 - Surv_5yrs^exp(lp_KFRE)
label variable p_fail_KFRE "P(RRT) KFRE"
*Decision curve analysis, new model - all patients
stdca p_fail_5yrs, timepoint(5) smooth legend(pos(1) ring(0) label(1 "Treat all")  label(2 "Treat none")  label(3 "New model")  region(lcolor(none)) bmargin(medlarge)) graphregion(color(white)) yscale(range(-0.04 0.04)) ylabel(-0.04(0.01)0.04) xline(0.05, lpattern(dash) lcolor(gray)) saving(.\Graphs\DCA_neweqn_allpats.gph, replace) 
graph export .\Graphs\DCA_neweqn_allpats.png, replace
stdca p_fail_5yrs, timepoint(5) xstop(0.1) smooth legend(pos(1) ring(0) label(1 "Treat all")  label(2 "Treat none")  label(3 "New model") region(lcolor(none)) bmargin(medlarge)) graphregion(color(white)) yscale(range(-0.04 0.04)) ylabel(-0.04(0.01)0.04) xline(0.05, lpattern(dash) lcolor(gray)) saving(.\Graphs\DCA_neweqn_allpats_reducedrange.gph, replace) 
graph export .\Graphs\DCA_neweqn_allpats_reducedrange.png, replace
*Retain ACR patients only
keep if pt_ACR_within_12_3months == 1
replace ACR = 0.0001 if ACR == 0
*Decision curve analysis, new model vs KFRE - ACR data only
stdca p_fail_5yrs p_fail_KFRE, timepoint(5) smooth legend(pos(1) ring(0) label(1 "Treat all")  label(2 "Treat none")  label(3 "New model")  label(4 "KFRE") region(lcolor(none)) bmargin(medlarge)) graphregion(color(white)) yscale(range(-0.04 0.04)) ylabel(-0.04(0.01)0.04)  xline(0.05, lpattern(dash) lcolor(gray)) saving(.\Graphs\DCA_compare_ACRonly.gph, replace) 
graph export .\Graphs\DCA_compare_ACRonly.png, replace
stdca p_fail_5yrs p_fail_KFRE, timepoint(5) xstop(0.1) smooth legend(pos(1) ring(0) label(1 "Treat all")  label(2 "Treat none")  label(3 "New model")  label(4 "KFRE") region(lcolor(none))) graphregion(color(white)) yscale(range(-0.04 0.04)) ylabel(-0.04(0.01)0.04)  xline(0.05, lpattern(dash) lcolor(gray)) saving(.\Graphs\DCA_compare_ACRonly_reducedrange.gph, replace) 
graph export .\Graphs\DCA_compare_ACRonly_reducedrange.png, replace
*Compute difference in net benefit between the 2 models
stdca p_fail_5yrs p_fail_KFRE, timepoint(5) xstart(0.01) xstop(0.1) xby(0.01) smooth saving(.\Data\NB_by_risk_threshold_2models.dta, replace) 
use .\Data\NB_by_risk_threshold_2models.dta, clear
gen delta_NB = p_fail_KFRE - p_fail_5yrs
label var delta "Increase in net benefit from using KFRE over new eqn"
scatter delta_NB threshold