**THIS PROGRAM DOES THE FOLLOWING:
** - 1) SPLITS THE ENTIRE CKD COHORT INTO A DEVELOPMENT AND VALIDATION COHORT
** - 2) RUNS COX REGRESSION IN THE DEVELOPMENT DATASET, AND EVALUATES NAIVE C-STATISTIC
** - 3) RUNS A BOOTSTRAP PROCEDURE TO ESTIMATE C-STATISTICS AND OPTIMISM IN EACH OF 200 BOOTSTRAP,
**      RETURNS OPTIMISM-ADJUSTED C STATISTIC IN THE DEVELOPMENT DATASET
** - 4) GENERATE MODEL ESTIMATING 5 YEAR PREDICTED RISKS


**1 - SPLIT THE ENTIRE CKD COHORT INTO A DEVELOPMENT AND VALIDATION COHORT
*Load stset survival data - RRT outcome
use .\Data\stset_RRT, clear
*Kaplan Meier curve
sts graph, failure ci ylabel(0(.005)0.03) title("Kaplan-Meier Failure Estimate - RRT") legend(off) saving(.\Graphs\KM_RRT.gph, replace) 
*Split 3:1 into development and validation cohorts, sorted by index date
sort date_2
count
local tot = r(N)
local cutoff = `tot'/4*3
local ceil_cutoff = ceil(`cutoff')
gen obs = _n
gen analysis_type = "development" if obs < `ceil_cutoff'
replace analysis_type = "validation" if obs >= `ceil_cutoff'
*Development dataset
preserve
keep if analysis_type == "development"
save .\Data\stset_RRT_development75, replace
restore
*Validation dataset
preserve
keep if analysis_type == "validation"
save .\Data\stset_RRT_validation25, replace
restore
*Check follow up time for analyses - RRT
use .\Data\stset_RRT_development75, clear
append using .\Data\stset_RRT_validation25
*KM - by cohort
sts graph , failure ci ylabel(0(.005)0.03) title("Kaplan-Meier Failure Estimate - RRT") legend(off) by(analysis_type) legend(position(6)) saving(.\Graphs\KM_RRT_by_cohort.gph, replace)
*KM - by index date year
gen year = year(date_2)  
sts graph , failure ci ylabel(0(.005)0.03) title("Kaplan-Meier Failure Estimate - RRT") by(year) legend(cols(1)) saving(.\Graphs\KM_RRT_by_year.gph, replace) 


**2 - RUN COX REGRESSION IN THE DEVELOPMENT DATASET, AND EVALUATE NAIVE C-STATISTIC
*Load development dataset
use .\Data\stset_RRT_development75, clear
*Centre and re-define covariates
summ age_date_2
gen age_c_per10yr = (age_date_2 - r(mean))/10
summ egfr_2
gen egfr_c_per_5units = (egfr_2 - r(mean))/5
summ slope_egfr_per_year
gen slope_c5_per_year = -(slope_egfr_per_year - r(mean))/5
*Stepwise backward elimination via automated variable selection
stepwise, pr(0.100000) lr: stcox egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_c5_per_year f_ACEiARB
*Estimate C-index
estat concordance
local C_original = r(C)
display "C_original: `C_original'"
estat ic


**3 - RUN A BOOTSTRAP PROCEDURE TO ESTIMATE C-STATISTICS AND OPTIMISM IN EACH OF 200 BOOTSTRAP SAMPLES
*Bootstrap procedure for estimating optimism-corrected performance
*1. Generate bootstrap sample of 8501 patients with replacement from original sample
*2. Fit model on boostrap sample
*3. Estimate C-index of bootstrap model on boostrap sample (apparent boostrap performance)
*4. Estimate C-index of bootstrap model on original sample (test performance)
*5. Calculate optimism = bootstrap performance - test performance
*6. Repeat bootstrap sampling, model fitting and performance estimation in 200 boostrap samples
*7. Compute average optimism
*8. Compute optimism-corrected C-index = C-index from original model - avg. optimism

*First write a program to carry out boostrap statistics estimation in a single boostrap sample
program bootstrap_statistics, rclass
*Take a boostrap sample of size N (= 8501 in our case)
bsample
*Fit model to boostrap sample
stepwise, pr(0.100000) lr: stcox egfr_2 age_date_2 female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_egfr_per_year f_ACEiARB
*Estimate concordance in boostrap sample
estat concordance
local C_boostrap = r(C)
*Estimate concordance in original sample
merge m:1 lopnr using .\Data\stset_RRT_development75
duplicates drop lopnr, force
drop _m
estat concordance
local C_test = r(C)
*Estimate optimism
local Optimism = `C_boostrap' - `C_test'
return scalar Optimism = `Optimism'
end

*Repeat bootstrap sample and estimation procedures in 200 bootstrap samples
simulate Optimism = r(Optimism), reps(200): bootstrap_statistics
*Save dataset of all optimism estimates from boostrap samples
save .\Data\RRT_optimism_estimates_boostrap, replace
*Return average optimism
summ Optimism
local Optimism_avg = r(mean)
summ Optimism, de
display "Average optimism: `Optimism_avg'"
*Compute optimism-corrected C-index = C-index from original model - avg. optimism
local C_final = `C_original' - `Optimism_avg'
display "optimism-corrected C-index = `C_final'"


**4 - GENERATE MODEL ESTIMATING 5 YEAR PREDICTED RISK
use .\Data\stset_RRT_development75, clear
*1. Centre and re-define covariates
summ age_date_2
gen age_c_per10yr = (age_date_2 - r(mean))/10
summ egfr_2
gen egfr_c_per_5units = (egfr_2 - r(mean))/5
summ slope_egfr_per_year
gen slope_c5_per_year = (slope - r(mean))/5
*2. Re-run cox model with new baseline group and variables
stepwise, pr(0.100000) lr: stcox egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_c5_per_year f_ACEiARB
*3. Re-run, outputting log(HR) coefficients
stepwise, pr(0.100000) lr: stcox egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_HF f_CHD f_AF f_stroke f_PAD f_COPD f_AKI slope_c5_per_year f_ACEiARB, nohr
*Aside: Produce confidence intervals for  HR
foreach var in egfr_c_per_5units age_c_per10yr female f_diabetes f_hypertension f_AF f_PAD f_AKI slope_c5_per_year f_ACEiARB {
	local logHR = _b[`var']
	local se_logHR = _se[`var']
	local lower_logHR = `logHR' - 1.96*`se_logHR'
	local upper_logHR = `logHR' + 1.96*`se_logHR'
	display "`var': log(HR) = `logHR', SE = `se_logHR', lower = `lower_logHR', upper = `upper_logHR'"
	local HR = exp(`logHR')
	local lower_HR = exp(`lower_logHR')
	local upper_HR = exp(`upper_logHR')
	display "`var': HR = `HR', lower = `lower_HR', upper = `upper_HR'"
}
*4. Estimate baseline survival function
predict s, basesurv
*5. Sort data by analysis time and extract baseline survival at t=5 years
sort _t
line s _t
gen Survival_baseline_5yrs = 0.9983895
predict xb, xb
gen Pred_surv_5yrs = Survival_baseline_5yrs^(exp(xb))


