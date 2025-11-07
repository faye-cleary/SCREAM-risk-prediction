**THIS PROGRAM DOES THE FOLLOWING:
** - 1) COMPARES PREDICTED RISKS FROM THE NEW MODEL WITH THE KFRE, IN THE SUBSET OF PATIENTS WITH ACR DATA
** - 2) COMPARES PATIENT CHARACTERISTICS BY QUINTILES OF PREDICTED RISKS


*1 - COMPARE PREDICTED RISKS FROM THE NEW MODEL WITH THE KFRE, IN THE SUBSET OF PATIENTS WITH ACR DATA
*Load all analysis data, and merge with ACR data
use .\Data\stset_RRT_development75, clear
append using .\Data\stset_RRT_validation25
merge 1:1 lopnr using .\Data\CKD_cohort_nearest_ACR_2010_2018
drop if _m == 2
drop _m
drop date_1 egfr_1
rename nearest_ACR ACR
*Re-run new prediction model in development cohort and store risk scores in all patients.
summ age_date_2
gen age_c_per10yr = (age_date_2 - r(mean))/10
summ egfr_2
gen egfr_c_per_5units = (egfr_2 - r(mean))/5
summ slope_egfr_per_year
gen slope_c5_per_year = (slope - r(mean))/5
stepwise, pr(0.100000) lr: stcox egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_c5_per_year f_ACEiARB if analysis_type == "development"
*Risk scores
predict lp_FC, xb
*Failure probabilities
predict s, basesurv
sort _t
line s _t
gen Survival_baseline_5yrs = 0.9983891
gen p_fail_FC = 1 - Survival_baseline_5yrs^exp(lp_FC)
*Retain ACR patients only
keep if pt_ACR_within_12_3months == 1
count
replace ACR = 0.0001 if ACR == 0
*Rank scores of new prediction model
sort lp_FC
gen rank_lp_FC = _n
*KFRE - 4 variable, 5 year equation, non-NorthAmerica calibration
gen Surv_5yrs = 0.9365
gen logHR_eGFR = -0.5567
gen logHR_age = -0.2201
gen logHR_logACR = 0.4510
gen logHR_sex = 0.2467
gen lp_KFRE = logHR_eGFR*(egfr_2/5 - 7.222) + logHR_sex*((1-female) - 0.5642) + logHR_logACR*(log(ACR) - 5.137) + logHR_age*(age_date_2/10 - 7.036)
gen p_fail_KFRE = 1 - Surv_5yrs^exp(lp_KFRE)
*Rank scores of original KFRE prediction model
sort lp_KFRE
gen rank_lp_KFRE = _n
*Plots linear prediction hist on same axes
twoway (histogram lp_FC, color(blue%30)) (histogram lp_KFRE, color(ebblue%30)), legend(order(1 "New model" 2 "KFRE" ) position(2) ring(0))
*Correlation between scores
scatter lp_FC lp_KFRE, msize(vtiny) xtitle("KFRE linear predictions") ytitle("New equation linear predictions") saving(.\Graphs\scatter_LP_KFRE_FC.gph, replace) 
scatter rank_lp_FC rank_lp_KFRE, msize(vtiny) xtitle("Rank of KFRE linear predictions") ytitle("Rank of new equation linear predictions") saving(.\Graphs\scatter_rank_LP_KFRE_FC.gph, replace) 
*Difference in ranks of scores 
count
local max_rank = r(N)
display `max_rank'
gen diff_rank = rank_lp_FC - rank_lp_KFRE
hist diff_rank
gen diff_rank_perc_max = diff_rank/`max_rank'*100
summ diff_rank_perc_max, de
hist diff_rank_perc_max, xtitle("Percent shift in rank: Difference in ranks of prediction score as percentage of maximum rank" "(New model vs KFRE)") text(0.029 70 "P5: -35.1%" 0.027 70 "Q1: -10.6%" 0.025 70 "Q2: 0.4%" 0.023 70 "Q3: 11.9%" 0.021 70 "P95: 31.9%") saving(.\Graphs\diff_perc_rank_KFRE_FC.gph, replace) 
*Stratified by outcome status
twoway (histogram  diff_rank_perc_max if f_RRT==0, xtitle("Percent shift in rank: Difference in ranks of prediction score as percentage of maximum rank" "(New model vs KFRE)") color(green%30)) (histogram  diff_rank_perc_max if f_RRT==1, color(red%30)), legend(order(1 "No RRT" 2 "RRT" ) position(2) ring(0)) saving(.\Graphs\diff_perc_rank_KFRE_FC_byRRT.gph, replace) 
*Difference in risk predictions
gen diff_p_fail_FC_KFRE = p_fail_FC - p_fail_KFRE
label variable diff_p_fail_FC_KFRE "Difference between model predicted risks of KRT (new - KFRE)"
gen abs_diff = abs(diff_p_fail_FC_KFRE)
summ diff_p_fail_FC_KFRE, de
summ abs_diff, de
hist diff_p_fail_FC_KFRE, xtitle("Difference in predicted risk of kidney failure" "(New model vs KFRE)") xscale(range(-1 1)) caption("Median difference = 0.0011. Median absolute difference = 0.0022.") saving(.\Graphs\diff_pred_KFRE_FC.gph, replace) 
hist diff_p_fail_FC_KFRE if diff_p_fail_FC_KFRE >-0.1 & diff_p_fail_FC_KFRE <0.1, xtitle("Difference in predicted risk of kidney failure" "(New model vs KFRE)") xscale(range(-0.1 0.1)) caption("Capped region -0.1 to 0.1. Median difference = 0.0014. Median absolute difference = 0.0023." "IQR diff: 0.0000 to 0.0057, 90% between -0.0081 to 0.0621." "IQR abs diff: 0.0007 to 0.0082, 90% between 0.0001 to 0.0786.") saving(.\Graphs\diff_pred_KFRE_FC_reducedrange.gph, replace) 
summ p_fail_FC, de 
summ p_fail_KFRE, de
*Plot p_fail both models same axes 
twoway (histogram p_fail_FC, color(blue%30)) (histogram p_fail_KFRE, color(ebblue%30)), legend(order(1 "New model" 2 "KFRE" ) position(2) ring(0))
*KFRE predictions
label variable lp_KFRE "linear prediction"
twoway (histogram lp_KFRE if f_RRT==0, color(green%30)) (histogram lp_KFRE if f_RRT==1, color(red%30)), legend(order(1 "No RRT" 2 "RRT" ) position(2) ring(0)) saving(.\Graphs\hist_pred_lp_by_RRT_overlay_KFRE.gph, replace) 
*New eqn predictions if ACR data
twoway (histogram lp_FC if f_RRT==0, color(green%30)) (histogram lp_FC if f_RRT==1, color(red%30)), legend(order(1 "No RRT" 2 "RRT" ) position(2) ring(0)) saving(.\Graphs\hist_pred_lp_by_RRT_overlay_NewEqn_ACRonly.gph, replace) 
*Bland-altman plots for predicted risks (skewed) and log odds of predicted risks (approx. normally distributed)
gen mean_p_fail_FC_KFRE = (p_fail_FC + p_fail_KFRE)/2
gen diff_logit = log(p_fail_FC/(1-p_fail_FC)) - log(p_fail_KFRE/(1-p_fail_KFRE))
gen mean_logit = (log(p_fail_FC/(1-p_fail_FC)) + log(p_fail_KFRE/(1-p_fail_KFRE)))/2
centile mean_p_fail_FC_KFRE, c(0.5 99.5)
scatter diff_p_fail_FC_KFRE mean_p_fail_FC_KFRE if mean_p_fail_FC_KFRE > `r(c_1)' & mean_p_fail_FC_KFRE < `r(c_2)', msize(tiny) msymbol(X) yline(0, lpattern(dash)) saving(.\Graphs\bland_altman_p_FC_KFRE.gph, replace)
centile mean_logit, c(0.5 99.5)
scatter diff_logit mean_logit if mean_logit > `r(c_1)' & mean_logit < `r(c_2)', msize(tiny) msymbol (X) xtitle("Average of log odds of predicted risks (new, KFRE)", size(3.5)) ytitle("Difference in log odds of predicted risks (new - KFRE)", size(3.5)) yline(0, lpattern(dash)) saving(.\Graphs\bland_altman_logit_FC_KFRE.gph, replace)
*Compare whether 5% risk threshold met for individuals between equations
gen threshold_FC = (p_fail_FC>0.05)
gen threshold_KFRE = (p_fail_KFRE>0.05)
tab threshold_FC threshold_KFRE, row col
*Estimate C statistic separately for new model and KFRE in entire cohort
gen hr_KFRE = exp(lp_KFRE)
gen invhr_KFRE=1/hr_KFRE
gen hr_FC = exp(lp_FC)
gen invhr_FC=1/hr_FC
gen censind=1-_d if _st==1
somersd _t invhr_KFRE if _st==1, cenind(censind) tdist transf(c)
somersd _t invhr_FC if _st==1, cenind(censind) tdist transf(c)
*KFRE is marginally better than new equation in this ACR only cohort.
*Check calibration of KFRE (does KFRE underestimate or overestimate overall?)
pmcalplot p_fail_KFRE, survival ci t(5) bin(5) xtitle("Predicted 5-year risk of RRT") ytitle("Observed 5-year risk of RRT") legend(off) nospike 
pmcalplot p_fail_KFRE, survival ci t(5) bin(5) xtitle("Predicted 5-year risk of RRT") ytitle("Observed 5-year risk of RRT") legend(off) nospike range(0 0.2) saving(.\Graphs\calib_KFRE_5quint.gph, replace) 
pmcalplot p_fail_KFRE, survival ci t(5) bin(5) xtitle("Predicted 5-year risk of RRT") ytitle("Observed 5-year risk of RRT") legend(off) nospike range(0 0.01) saving(.\Graphs\calib_KFRE_4quint.gph, replace) 
centile p_fail_KFRE, centile(20 40 60 80)
*Observed-expected event ratio KFRE
*expected
summ p_fail_KFRE, de
local p_expected_5yrs = r(mean)
*observed
sts graph
sts gen survf = s
sort _t
local s_KM_5yrs = 0.96777855
local p_KM_5yrs = 1 - `s_KM_5yrs'
*ratio
local ratio_O_E = `p_KM_5yrs'/`p_expected_5yrs'
*Display
display "Observed event probability: `p_KM_5yrs'"
display "Expected event probability: `p_expected_5yrs'"
display "Ratio of O/E: `ratio_O_E'"
*Correlation
correlate p_fail_KFRE p_fail_FC
*Save risk predictions
preserve
keep lopnr-stage slope* p_fail_KFRE p_fail_FC ACR rank*
save .\Data\risk_predictions_2equations, replace
restore
*Observed-expected event ratio new equation
use .\Data\stset_RRT_development75, clear
append using .\Data\stset_RRT_validation25
summ age_date_2
gen age_c_per10yr = (age_date_2 - r(mean))/10
summ egfr_2
gen egfr_c_per_5units = (egfr_2 - r(mean))/5
summ slope_egfr_per_year
gen slope_c5_per_year = (slope - r(mean))/5
stepwise, pr(0.100000) lr: stcox egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_c5_per_year f_ACEiARB if analysis_type == "development"
predict lp_FC, xb
predict s, basesurv
sort _t
line s _t
gen Survival_baseline_5yrs = 0.9985138
gen p_fail_FC = 1 - Survival_baseline_5yrs^exp(lp_FC)
*Count patients included
count
*expected
summ p_fail_FC, de
local p_expected_5yrs = r(mean)
*observed
sts graph
sts gen survf = s
sort _t
local s_KM_5yrs = 0.98971482
local p_KM_5yrs = 1 - `s_KM_5yrs'
*ratio
local ratio_O_E = `p_KM_5yrs'/`p_expected_5yrs'
*Display
display "Observed event probability: `p_KM_5yrs'"
display "Expected event probability: `p_expected_5yrs'"
display "Ratio of O/E: `ratio_O_E'"
*Result: 1.08 in entire CKD cohort
*REPEAT IN VALIDATION COHORT
keep if analysis_type == "validation"
count
*expected
summ p_fail_FC, de
local p_expected_5yrs = r(mean)
*observed
sts graph
drop survf
sts gen survf = s
sort _t
local s_KM_5yrs = 0.99380879
local p_KM_5yrs = 1 - `s_KM_5yrs'
*ratio
local ratio_O_E = `p_KM_5yrs'/`p_expected_5yrs'
*Display
display "Observed event probability: `p_KM_5yrs'"
display "Expected event probability: `p_expected_5yrs'"
display "Ratio of O/E: `ratio_O_E'"
*Result: 1.00 in validation cohort


**2 - COMPARE PATIENT CHARACTERISTICS BY QUINTILES OF PREDICTED RISKS
use .\Data\risk_predictions_2equations, clear
xtile quint_FC = p_fail_FC, nq(5)
xtile quint_KFRE = p_fail_KFRE, nq(5)
egen ACR_cat = cut(ACR), at(0,30,300,10000)
*new equation
forvalues i = 1(1)5 {
	display "Q`i' FC"
	summ p_fail_FC if quint_FC == `i'
	summ age_date_2 if quint_FC == `i', de
	tab female if quint_FC == `i'
	tab f_diabetes if quint_FC == `i'
	tab f_hypertension if quint_FC == `i'
	tab stage if quint_FC == `i'
	summ ACR if quint_FC == `i', de
	tab ACR_cat if quint_FC == `i'
	}
*KFRE
forvalues i = 1(1)5 {
	display "Q`i' KFRE"
	summ p_fail_KFRE if quint_FC == `i'
	summ age_date_2 if quint_KFRE == `i', de
	tab female if quint_KFRE == `i'
	tab f_diabetes if quint_KFRE == `i'
	tab f_hypertension if quint_KFRE == `i'
	tab stage if quint_KFRE == `i'
	summ ACR if quint_KFRE == `i', de
	tab ACR_cat if quint_KFRE == `i'
	}



