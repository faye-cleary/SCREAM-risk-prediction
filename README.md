# SCREAM Risk Prediction for Kidney Failure
Developing a new albuminuria-free risk prediction equation for kidney failure in patients with chronic kidney disease: retrospective cohort study 

Stata scripts are provided for key analysis code for this research project.

[Under review at BMJ Medicine]

## Abstract

**Objectives** 		The commonly adopted kidney failure risk equation (KFRE) requires urine albumin:creatinine ratio (uACR) data which is not routinely available in the majority of patients. We aimed to develop new risk prediction equations for kidney failure in patients with chronic kidney disease (CKD), that do not require uACR data. 

**Design** 		    Retrospective cohort study

**Setting** 		  Stockholm CREAtinine Measurements (SCREAM) database, containing routinely collected electronic healthcare records in both primary and outpatient care from the region of Stockholm, Sweden

**Participants** 	116,158 adults with CKD stages 3-4, defined by 2 estimated glomerular filtration rate (eGFR) results <60 to ≥15 ml/min/1.73m², at least 90 days apart, with no intermediate eGFR ≥60 ml/min/1.73m², between 1 January 2010 and 31 December 2018

**Main outcome measures** 	Kidney failure, defined by first initiation of kidney replacement therapy (KRT), recorded within 5 years following the index date

**Results** 		  Using temporal split-sample validation, development and validation cohorts included 85,012 patients (736 KRT events) and 28,338 patients (114 KRT events), respectively. Following Cox regression using automated backwards selection, the final model included 10 predictors (in order of statistical significance): eGFR, age, diabetes, sex, atrial fibrillation, anti-hypertensive drugs, peripheral artery disease, eGFR decline, acute kidney injury, and hypertension. Model discrimination was excellent in both the development cohort (C statistic 0.941 (95% CI 0.932 to 0.951)) and validation cohort (C statistic 0.944 (95% CI 0.923 to 0.965)). In 26,229 patients with uACR data, the 4-variable KFRE showed marginal improvement in discrimination over our new equation (KFRE: C statistic 0.950 (95% CI 0.942 to 0.958); new equation: C statistic 0.926 (0.915 to 0.936)). However, the KFRE under-estimated risk in our cohort, with an observed/expected event probability ratio of 2.11, suggesting re-calibration is required.

**Conclusions** 	It is possible to predict risk of kidney failure in a general CKD population with high accuracy using data that is routinely available, without requiring uACR results.