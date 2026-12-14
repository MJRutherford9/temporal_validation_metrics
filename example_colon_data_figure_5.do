**CODE STARTS HERE AFTER SET UP OF PARAMETERS, MODEL STATEMENTS AND STSET CALLS	

***LOADS THE EXAMPLE DATASET - RESTRICT CALENDAR YEARS AND KEEP ON COMPLETE STAGE INFORMATION
use "https://pclambert.net/data/colon.dta" if stage!=0 & inrange(yydx,${start_year},${end_year}), clear

**CLARIFY CODING FOR SEX VARIABLE
gen female = sex == 2

**STSET USING THE COHORT APPROACH
${stset_cohort}
	
**FIT ORIGINAL COHORT MODEL
${stpm3_model}

**STORE ORIGINAL MODEL ESTIMATES*
estimates store orig_mod

**COHORT MODEL: MAKE THE LINEAR PREDICTOR PREDICTION AT 3 YEARS
capture drop tt
predict lp, xbnotime timevar(${predict_time}) merge

**COHORT MODEL: MAKE THE FAILURE  PREDICTION AT 3 YEARS
capture drop tt
predict fail_standard, failure timevar(${predict_time}) merge

*DEFINE THE RISK-GROUPS THAT SPLIT THE LINEAR PREDICTOR
xtile split_lp = lp, n(${risk_groups})

* PERFORM TEMPORAL RECALIBRATION - HERE USING AN OFFSET APPROACH
${stset_period}

**SET MODELLING CONSTRAINT FOR LINEAR PREDICTOR
constraint 1 _b[lp] = 1

**FIT FPM WITH OFFSET TERM IN PERIOD SUBSAMPLE TO UPDATE THE BASELINE
stpm3 lp, scale(lncumh) constraints(1) df(7)

*STORE TEMPORALLY RECALIBRATED MODEL
estimates store temp_recal_mod

**TEMPORAL RECALIBRATION ESTIMATES: MAKE THE FAILURE  PREDICTION AT 3 YEARS
capture drop tt
predict fail_recal, failure timevar(${predict_time}) merge


**FULL PERIOD ANALYSIS MODEL INSTEAD
${stpm3_model}

**STORE PERIOD MODEL ESTIMATES*
estimates store period_mod
	
capture drop tt

**PERIOD MODEL: MAKE THE FAILURE  PREDICTION AT 3 YEARS
predict fail_period, failure timevar(${predict_time}) merge

levelsof split_lp, local(levs_split)

**CREATE THE GROUPED PSO IN THE PERIOD SUBSAMPLE - HERE TARGETTING FAILURE IN PERIOD ANALYSIS
**GROUPING IS CRUCIAL. USE THE PROGNOSTIC INDEX GROUPS FROM THE COHORT SAMPLE**
foreach grp of local levs_split {  
    stpsurv if split_lp == `grp', at(${predict_time}) failure ///
        gen(PSO_period_`grp') 

}

**POOL THE GROUPED PSO INTO A SINGLE VARIABLE
egen obs_fail_period = rowmax(PSO_period_*)
drop PSO_period_*


**CREATE THE RUNNING SMOOTHER AND PLOT THE CALIBRATION PLOT**

capture drop run_pred_standard
running obs_fail_period fail_standard, gen(run_pred_standard) double span(0.2) nograph

capture drop run_pred_recal
running obs_fail_period fail_recal, gen(run_pred_recal) double nograph  span(0.2)

capture drop run_pred_period
running obs_fail_period fail_period, gen(run_pred_period) double nograph  span(0.2)


**SAVE CUT DOWN DATASET
keep age subsite female stage obs_fail_period fail* run*


tempfile cut_down_data
save `cut_down_data', replace

**THIS IS A LONG LOOP AND NEED TO BE RUN ALL TOGETHER
**250 BOOTSTRAP SAMPLES HERE*
forvalues b=1/250 {
	quietly {
		
		use "https://pclambert.net/data/colon.dta" if stage!=0 & inrange(yydx,${start_year},${end_year}), clear

		**CLARIFY CODING FOR SEX VARIABLE
		gen female = sex == 2		
		
		**TAKE A BOOTSTRAP SAMPLE AND RE-FIT ALL MODELS, OVERWRITING PREDICTIONS EACH TIME*
		bsample
		
		${stset_cohort}
			
		**FIT ORIGINAL COHORT MODEL
		${stpm3_model}

		matrix b_orig=e(b)

		constraint drop _all
		local constraint_list

		fvexpand `e(varlist)'

		foreach var in `r(varlist)' {
				constraint free
				constraint `r(free)' _b[`var'] = `=_b[`var']'
				local constraint_list "`constraint_list' `r(free)'"
		}


		foreach var in `e(splinelist_tvc)' {
			constraint free
			constraint `r(free)' _b[time: `var'] = `=_b[time: `var']'
			local constraint_list "`constraint_list' `r(free)'"
		}
		
		constraint list		
		
		**STORE ORIGINAL MODEL ESTIMATES*
		estimates store orig_mod
		
		**COHORT MODEL: MAKE THE LINEAR PREDICTOR PREDICTION AT 3 YEARS
		capture drop tt
		predict lp, xbnotime timevar(${predict_time}) merge	

		* PERFORM TEMPORAL RECALIBRATION - HERE USING THE CONSTRAINED COEFFIECIENT APPROACH
		${stset_period}

		**FIT FPM WITH OFFSET TERM IN PERIOD SUBSAMPLE TO UPDATE THE BASELINE
		${stpm3_model} constraint(`constraint_list') initvaluesloop difficult from(b_orig)

		*STORE TEMPORALLY RECALIBRATED MODEL
		estimates store temp_recal_mod

		**FULL PERIOD ANALYSIS MODEL INSTEAD
		${stpm3_model}

		**STORE PERIOD MODEL ESTIMATES*
		estimates store period_mod
			
		
		**SCATTER THE BOOTSTRAP PREDICTIONS AGAINST ORIGINAL MODEL PREDICTIONS
		**INSTABILITY PLOTS
		**SOME PRESERVE/RESTORES USED TO OVERCOME STATA MEMORY LIMITS*
		use `cut_down_data', clear

		estimates restore orig_mod
		capture drop tt
		predict fail_standard_`b', fail timevar(3) merge
						
		local graph_standard_stab `graph_standard_stab' (scatter fail_standard_`b' fail_standard, sort color("141 160 203%20"))			
			
		estimates restore temp_recal_mod
		capture drop tt
		predict fail_recal_`b', fail timevar(3) merge
						
		local graph_recal_stab `graph_recal_stab' (scatter fail_recal_`b' fail_recal, sort color("244 106 37%20"))			
		estimates restore period_mod
		capture drop tt
		predict fail_period_`b', fail timevar(3) merge
						
		local graph_period_stab `graph_period_stab' (scatter fail_period_`b' fail_period, sort color("40 161 151%20"))			
					
					
		save `cut_down_data', replace	  

		}
	}

	preserve

	keep fail_period* run_*

	tw  (function y=x, range(0 1) lpattern(dash) lcolor(gs5))   `graph_period_stab', legend(off) name(period_stab,replace) subtitle("Period model") aspect(1) xlabel(0(0.1)1, format(%2.1f)  angle(315)) ///
		  ylabel(0(0.1)1, format(%2.1f)) ///
		  xscale(range(0 1)) ///
		  yscale(range(0 1)) ///
		  plotregion(margin(zero)) nodraw		  
		  
	restore

		  	  
	preserve

	keep fail_recal* run_*

		  	  
	tw  (function y=x, range(0 1) lpattern(dash) lcolor(gs5))   `graph_recal_stab', legend(off) name(recal_stab,replace) subtitle("Temporal Recalibration") aspect(1) xlabel(0(0.1)1, format(%2.1f)  angle(315)) ///
		  ylabel(0(0.1)1, format(%2.1f)) ///
		  xscale(range(0 1)) ///
		  yscale(range(0 1)) ///
		  plotregion(margin(zero)) nodraw		  
	restore

	preserve

	keep fail_standard* run_*

	tw  (function y=x, range(0 1) lpattern(dash) lcolor(gs5))   `graph_standard_stab', legend(off) name(standard_stab,replace) subtitle("Cohort model") aspect(1) xlabel(0(0.1)1, format(%2.1f) angle(315)) ///
		  ylabel(0(0.1)1, format(%2.1f)) ///
		  xscale(range(0 1)) ///
		  yscale(range(0 1)) ///
		  plotregion(margin(zero)) nodraw

		  
	restore


graph combine standard_stab recal_stab period_stab , rows(1) ycommon name(Figure_5, replace) l1title("Estimated risk from bootstrap sample model") b1title("Estimated risk from developed model")

	
	