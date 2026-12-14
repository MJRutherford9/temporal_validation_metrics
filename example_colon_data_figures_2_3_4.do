
**CODE STARTS HERE AFTER SET UP OF PARAMETERS, MODEL STATEMENTS AND STSET CALLS	

***LOADS THE EXAMPLE DATASET - RESTRICT CALENDAR YEARS AND KEEP ON COMPLETE STAGE INFORMATION
use "https://pclambert.net/data/colon.dta" if stage!=0 & inrange(yydx,${start_year},${end_year}), clear

**CLARIFY CODING FOR SEX VARIABLE
gen female = sex == 2

**STSET USING THE COHORT APPROACH
${stset_cohort}

**CREATE A BINARY STAGE CUT OFF FOR THE FIRST EXAMPLE FIGURE
**HERE LOCALISED&REGIONAL VS DISTANT
gen stage_bin=stage==3

*GENERATE THE MARGINAL SURVIVAL CURVE BY STAGE BINARY VARIABLE	
sts gen s_cohort=f, by(stage_bin)

**STSET USING THE PERIOD APPROACH
${stset_period}

*GENERATE THE MARGINAL SURVIVAL CURVE BY STAGE BINARY VARIABLE	
sts gen s_period=f, by(stage_bin)

**STSET USING THE COHORT APPROACH TO CREATE PLOT BY CALENDAR YEAR
${stset_cohort}
 
**FIGURE 2 IN PAPER***
***PLOT OF THE PERIOD AND COHORT FAILURE CURVES BY STAGE BINARY VARIABLE
**ADDITIONALY ADD FAINT LINES FOR EACH CONTRIBUTING CALENDAR YEAR 
sts graph, by(yydx stage_bin)  plot2opts(color("252 146 114%55") pstyle(p1line))  plot4opts(color("251 106 74%55") pstyle(p1line)) plot6opts(color("239 59 44%55") pstyle(p1line))  plot8opts(color("203 24 29%55"))  plot10opts(color("165 15 21%55") pstyle(p1line)) plot12opts(pstyle(p1line) color("103 0 13%55")) plot14opts(pstyle(p1line) color("103 0 13%55"))  ///
 plot1opts(color("158 202 225%55") pstyle(p1line))  plot3opts(color("107 174 214%55") pstyle(p1line)) plot5opts(color("66 146 198%55") pstyle(p1line))  plot7opts(color("33 113 181%55") pstyle(p1line))  plot9opts(color("18 81 156%55") pstyle(p1line)) plot11opts(color("8 48 107%55") pstyle(p1line)) plot13opts(pstyle(p1line) color("8 48 107%55"))legend(off) addplot(scatteri  0.32 1.7 "Early Stage", mlabcolor("scheme p1") msymbol(none) || scatteri  0.7 1.7 "Late Stage", mlabcolor("scheme p2") msymbol(none) || line s_cohort _t if stage_bin==0, connect(stairstep) lwidth(thick) lcolor("scheme p1") sort || line s_cohort _t if stage_bin==1, lwidth(thick) sort connect(stairstep) lcolor("scheme p2") || line s_period _t if stage_bin==0, connect(stairstep) lwidth(thick) lpattern(dash) lcolor("scheme p1") sort || line s_period _t if stage_bin==1, lwidth(thick) lpattern(dash) sort connect(stairstep) lcolor("scheme p2")) title("") xtitle("Time since diagnosis (years)") ytitle("Failure Proportion") plotregion(margin(zero)) failure xlabel(0(1)${exittime}) name(Figure_2,replace)



	

${stset_cohort}
	
**FIT ORIGINAL COHORT MODEL
${stpm3_model}

**COHORT MODEL: MAKE THE LINEAR PREDICTOR PREDICTION AT 3 YEARS
capture drop tt
predict lp, xbnotime timevar(${predict_time}) merge

**COHORT MODEL: MAKE THE FAILURE  PREDICTION AT 3 YEARS
capture drop tt
predict fail_standard, failure timevar(${predict_time}) merge

*DEFINE THE RISK-GROUPS THAT SPLIT THE LINEAR PREDICTOR
xtile split_lp = lp, n(${risk_groups})


**CALCULATE THE PSO IN THE RISK-GROUPS
*THIS GROUPED APPROACH IS NOT STRICTLY NECESSARY FOR THE COHORT ANALYSIS
levelsof split_lp, local(levs_split)

foreach grp of local levs_split {  
    stpsurv if split_lp == `grp', at(${predict_time}) failure ///
        gen(PSO_cohort_`grp') 
}

**COMBINE THE STRATIFIED PSO INTO A SINGLE COVARIATE
egen obs_fail_cohort = rowmax(PSO_cohort_*)
drop PSO_cohort_*




* PERFORM TEMPORAL RECALIBRATION - HERE USING AN OFFSET APPROACH

${stset_period}

**SET MODELLING CONSTRAINT FOR LINEAR PREDICTOR
constraint 1 _b[lp] = 1

**FIT FPM WITH OFFSET TERM IN PERIOD SUBSAMPLE TO UPDATE THE BASELINE
stpm3 lp, scale(lncumh) constraints(1) df(7)


**TEMPORAL RECALIBRATION ESTIMATES: MAKE THE FAILURE  PREDICTION AT 3 YEARS
capture drop tt
predict fail_recal, failure timevar(${predict_time}) merge


**FULL PERIOD ANALYSIS MODEL INSTEAD
${stpm3_model}
capture drop tt

**PERIOD MODEL: MAKE THE FAILURE  PREDICTION AT 3 YEARS
predict fail_period, failure timevar(${predict_time}) merge

		

**BACK TO COHORT SETTING - WANT TO KEEP ALL INDIVIDUALS IN COHORT, NOT PERIOD
${stset_cohort}

**FULL COHORT ESTIMATE*
stpsurv, at(3) failure ///
        gen(PSO_cohort) 
		
*O:E AND BRIER SCORE - FULL COHORT OBSERVED RISK*

sts gen fail_cohort_KM=f

**GET OBSERVED RISK AT PREDICTED TIMEPOINT IN COHORT DATA
su fail_cohort_KM if _t<=${predict_time} & _d==1

global f_obs=r(max)

**PREDICTED RISKS FOR ALL THREE MODELS**
su fail_period
global f_exp_period=r(mean)

su fail_recal
global f_exp_recal=r(mean)

su fail_standard
global f_exp_standard=r(mean)

**O/E RATIOS FOR THREE MODELS*
di "O/E ratio (standard)= `=${f_obs}/${f_exp_standard}'"
di "O/E ratio (recal)= `=${f_obs}/${f_exp_recal}'"
di "O/E ratio (period)= `=${f_obs}/${f_exp_period}'"

global o_e_ratio_c_standard: display %4.3f `=${f_obs}/${f_exp_standard}'
global o_e_ratio_c_recal: display %4.3f `=${f_obs}/${f_exp_recal}'
global o_e_ratio_c_period: display %4.3f `=${f_obs}/${f_exp_period}'

**USE THE PSOs TO CALCULATE THE BRIER SCORE FOR EACH MODEL PREDICTION
{
gen brier_score_standard = (fail_standard)^2-2*(fail_standard*PSO_cohort)+PSO_cohort
su brier_score_standard
global brier_mean_standard=r(mean)
}
**USE THE PSOs TO CALCULATE THE BRIER SCORE FOR EACH MODEL PREDICTION
{
gen brier_score_recal = (fail_recal)^2-2*(fail_recal*PSO_cohort)+PSO_cohort
su brier_score_recal
global brier_mean_recal=r(mean)
}
**USE THE PSOs TO CALCULATE THE BRIER SCORE FOR EACH MODEL PREDICTION
{
gen brier_score_period = (fail_period)^2-2*(fail_period*PSO_cohort)+PSO_cohort
su brier_score_period
global brier_mean_period=r(mean)
}
**USE THE PSOs TO CALCULATE THE BRIER SCORE FOR THE NULL PREDICTION
{
gen brier_score_null = (${f_obs})^2-2*(${f_obs}*PSO_cohort)+PSO_cohort
su brier_score_null
global brier_mean_null=r(mean)
}

**STORE BRIER SCORES FOR PLOTS
global brier_c_standard: display %4.3f ${brier_mean_standard}
global brier_c_recal: display %4.3f ${brier_mean_recal}
global brier_c_period: display %4.3f ${brier_mean_period}

**COULD USE IPA MEASURES INSTEAD OF BRIER SCORE
global IPA_c_standard: display %4.3f `=1-(${brier_mean_standard}/${brier_mean_null})'
global IPA_c_recal: display %4.3f `=1-(${brier_mean_recal}/${brier_mean_null})'
global IPA_c_period: display %4.3f `=1-(${brier_mean_period}/${brier_mean_null})'


**BACK TO THE PERIOD SUBSAMPLE - HERE STSET FOR PERIOD ANALYSIS
${stset_period}

**CREATE THE GROUPED PSO IN THE PERIOD SUBSAMPLE - HERE TARGETTING FAILURE IN PERIOD ANALYSIS
**GROUPING IS CRUCIAL. USE THE PROGNOSTIC INDEX GROUPS FROM THE COHORT SAMPLE**
foreach grp of local levs_split {  
    stpsurv if split_lp == `grp', at(${predict_time}) failure ///
        gen(PSO_period_`grp') 

}

**POOL THE GROUPED PSO INTO A SINGLE VARIABLE
egen obs_fail_period = rowmax(PSO_period_*)
drop PSO_period_*


**BACK TO COHORT SETTING - WANT TO KEEP ALL INDIVIDUALS IN COHORT, NOT PERIOD FOR COHORT PLOT*
${stset_cohort}
		
		
**MAKE 10 GROUPS FOR CALIBRATION PLOT**		
xtile split_lp_10 = lp, n(10)

tempfile cal_recal_PSO
*CREATE THE OBSERVED AND PREDICTED RISKS IN THE 10 RISKGROUPS FOR THE SCATTER PLOT OVERLAYING THE CALIBRATION CURVE
{
preserve 
	keep if _st==1 
	 
	collapse (mean) obs_fail_collapse_cohort=obs_fail_cohort pred_fail_standard=fail_standard pred_fail_recal=fail_recal, by(split_lp_10) 
	 
	save `cal_recal_PSO', replace
restore 
}


**CREATE THE RUNNING SMOOTHER AND PLOT THE CALIBRATION PLOT**
{
preserve


	**POSSIBLE TO TUNE THE SMOOTHING PARAMETERS HERE...
	capture drop run_pred_standard
	running obs_fail_cohort fail_standard, gen(run_pred_standard) double span(0.2) nograph

	**POSSIBLE TO TUNE THE SMOOTHING PARAMETERS HERE...
	capture drop run_pred_recal
	running obs_fail_cohort fail_recal, gen(run_pred_recal) double span(0.2) nograph

	append using `cal_recal_PSO'

	*5. Calibration plot
	



	*Creating the calibration plot  
	twoway ///
		(scatter obs_fail_collapse_cohort pred_fail_standard, color(${cohort_color})) ///
		(scatter obs_fail_collapse_cohort pred_fail_recal, color(${temp_color})) ///
		(line  run_pred_standard  fail_standard, sort ///
			lcolor(${cohort_color}) lwidth(medthick) ) ///
		(line  run_pred_recal fail_recal, sort ///
			lcolor(${temp_color}) lwidth(medthick) ) ///
		(function y=x, ///
			lcolor(black) lpattern(dash)) ///
		, xlabel(0(0.1)1, format(%2.1f)) ///
		  ylabel(0(0.1)1, format(%2.1f)) ///
		  xscale(range(0 1)) ///
		  yscale(range(0 1)) ///
		  xtitle("Predicted Failure Probability (model-based)") ///
		  ytitle("Observed Failure Probability" "(Average PSO - cohort)") ///
		  legend(order(3 "Full cohort model" 4 "Temporal Recalibration" 5 "Perfect calibration")) ///
		  aspectratio(1) plotregion(margin(zero)) name(Figure_3,replace) ///
		  text(0.99 0.01 "{bf: O:E ratio:}" , placement(e) color(black) size(small)) ///
		  text(0.95 0.02 "Cohort model: ${o_e_ratio_c_standard}" , placement(e) color(${cohort_color}) size(vsmall)) ///
		  text(0.91 0.02 "Recalibration: ${o_e_ratio_c_recal}", placement(e) color(${temp_color}) size(vsmall)) ///
		  text(0.86 0.01 "{bf: Brier Score:}" , placement(e) color(black) size(small)) ///
		  text(0.82 0.02 "Cohort model: ${brier_c_standard}" , placement(e) color(${cohort_color}) size(vsmall)) ///
		  text(0.78 0.02 "Recalibration: ${brier_c_recal}", placement(e) color(${temp_color}) size(vsmall))
	  
restore	  
}

	  
**NOW APPROACH THE CALIBRATION PLOT FOR THE PERIOD SUBSAMPLE TARGET INSTEAD**


*PERIOD SAMPLE
${stset_period}

**THIS NOW KEEPS ONLY PEOPLE AT RISK IN THE WINDOW
**I.E. THOSE DIAGNOSED IN THE PERIOD WINDOW...
**...OR THOSE WHO SURVIVE LONG ENOUGH TO CONTRIBUTE*
**THIS WILL CREATE INFORMATIVE LEFT TRUNCATION***

keep if _st==1

*O:E AND BRIER SCORE - PERIOD OBSERVED RISK*

sts gen fail_KM_period=f

su fail_KM_period if _t<=${predict_time}

global f_period=r(max)


**CREATE A MODEL THAT PREDICTS COVARIATE DISTRIBUTION FOR THOSE DIAGNOSED IN THE WINDOW*
**THESE WEIGHTS WILL RESET THE COVARIATE DISTRIBUTION
gen ind=_t0==0

logit ind i.stage##c._ns_f1_age* i.subsite female
predict prob_t0, p

gen weight=1 if ind==1
replace weight=prob_t0/(1-prob_t0) if ind==0


**PERIOD RISK CHANGES THESE VALUES FOR THE SUMMARISE - BE CAREFUL(!!)
su fail_period
su fail_period if _t0==0
su fail_period [iweight=weight]
global f_exp_period=r(mean)

su fail_recal [iweight=weight]
global f_exp_recal=r(mean)


su fail_standard [iweight=weight]
global f_exp_standard=r(mean)


global o_e_ratio_p_standard: display %4.3f `=${f_period}/${f_exp_standard}'
global o_e_ratio_p_recal: display %4.3f `=${f_period}/${f_exp_recal}'
global o_e_ratio_p_period: display %4.3f `=${f_period}/${f_exp_period}'


**USE THE PSOs TO CALCULATE THE BRIER SCORE FOR EACH MODEL PREDICTION
{
gen brier_score_standard_p = (fail_standard)^2-2*(fail_standard*obs_fail_period)+obs_fail_period
su brier_score_standard_p  if _t0==0
su brier_score_standard_p  [iweight=weight]

global brier_mean_standard=r(mean)
}

**USE THE PSOs TO CALCULATE THE BRIER SCORE FOR EACH MODEL PREDICTION
{
gen brier_score_recal_p = (fail_recal)^2-2*(fail_recal*obs_fail_period)+obs_fail_period
su brier_score_recal_p   if _t0==0
su brier_score_recal_p  [iweight=weight]
 
global brier_mean_recal=r(mean)
}

**USE THE PSOs TO CALCULATE THE BRIER SCORE FOR EACH MODEL PREDICTION
{
gen brier_score_period_p = (fail_period)^2-2*(fail_period*obs_fail_period)+obs_fail_period
su brier_score_period_p   if _t0==0
su brier_score_period_p   [iweight=weight]

global brier_mean_period=r(mean)
}


**STORE BRIER SCORES FOR PLOTS
global brier_p_standard: display %4.3f ${brier_mean_standard}
global brier_p_recal: display %4.3f ${brier_mean_recal}
global brier_p_period: display %4.3f ${brier_mean_period}

*CREATE THE OBSERVED AND PREDICTED RISKS IN THE 10 RISKGROUPS FOR THE SCATTER PLOT OVERLAYING THE CALIBRATION CURVE
{
tempfile cal_recal_PSO
*Creating the observed probabilities of failure
preserve 
 
collapse (mean) obs_fail_collapse_period=obs_fail_period pred_fail_standard=fail_standard pred_fail_recal=fail_recal pred_fail_period=fail_period, by(split_lp_10) 
 
save `cal_recal_PSO', replace
restore 
}

**CREATE THE RUNNING SMOOTHER AND PLOT THE CALIBRATION PLOT**

capture drop run_pred_standard
running obs_fail_period fail_standard, gen(run_pred_standard) double span(0.2) nograph

capture drop run_pred_recal
running obs_fail_period fail_recal, gen(run_pred_recal) double nograph  span(0.2)

capture drop run_pred_period
running obs_fail_period fail_period, gen(run_pred_period) double nograph  span(0.2)

append using `cal_recal_PSO'
 
*Creating the calibration plot  - TARGETTING THE PERIOD SUBSAMPLE OBSERVED RISK
twoway ///
    (scatter obs_fail_collapse_period pred_fail_standard, color(${cohort_color})) ///
    (scatter obs_fail_collapse_period pred_fail_recal, color(${temp_color})) ///
    (scatter obs_fail_collapse_period pred_fail_period, color(${period_color})) ///	
	(line  run_pred_standard  fail_standard, sort ///
        lcolor(${cohort_color}) lwidth(medthick) ) ///
    (line  run_pred_recal fail_recal, sort ///
        lcolor(${temp_color}) lwidth(medthick) ) ///
    (line  run_pred_period fail_period, sort ///
        lcolor(${period_color}) lwidth(medthick) ) ///		
    (function y=x, ///
        lcolor(black) lpattern(dash)) ///
    , xlabel(0(0.1)1, format(%2.1f)) ///
      ylabel(0(0.1)1, format(%2.1f)) ///
      xscale(range(0 1)) ///
      yscale(range(0 1)) ///
      xtitle("Predicted Failure Probability (model-based)") ///
      ytitle("Observed Failure Probability" "(Average PSO - period window)") ///
      legend(order(4 "Full cohort model" 5 "Temporal Recalibration" 6 "Period window model" 7 "Perfect calibration")) ///
      aspectratio(1) plotregion(margin(zero))	  name(Figure_4,replace) ///
		  text(0.99 0.01 "{bf: O:E ratio:}" , placement(e) color(black) size(small)) ///
		  text(0.95 0.02 "Cohort model: ${o_e_ratio_p_standard}" , placement(e) color(${cohort_color}) size(vsmall)) ///
		  text(0.91 0.02 "Recalibration: ${o_e_ratio_p_recal}", placement(e) color(${temp_color}) size(vsmall)) ///
		  text(0.87 0.02 "Period model: ${o_e_ratio_p_period}", placement(e) color(${period_color}) size(vsmall)) ///
		  text(0.82 0.01 "{bf: Brier Score:}" , placement(e) color(black) size(small)) ///
		  text(0.78 0.02 "Cohort model: ${brier_p_standard}" , placement(e) color(${cohort_color}) size(vsmall)) ///
		  text(0.74 0.02 "Recalibration: ${brier_p_recal}", placement(e) color(${temp_color}) size(vsmall)) ///
		  text(0.70 0.02 "Period model: ${brier_p_period}", placement(e) color(${period_color}) size(vsmall))


	  