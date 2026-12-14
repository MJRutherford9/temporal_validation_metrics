clear all

**SET YOUR OWN WORKING DIRECTORY HERE TO WHERE THE DO FILES ARE STORED

**SET SOME PARAMETERS AS GLOBAL MACROS**

**EXIT TIME FOR STSET*
	global exittime 3

**PREDICTION TIME POINT OF INTEREST*
	global predict_time 3

**CALENDAR START FOR ANALYSIS*
	global start_year=1988

**END YEAR 6 YEARS LATER TO MATCH LUNG DATA IN PAPER**
	global end_year=${start_year}+6

**START OF PERIOD WINDOW - 1 YEAR BEFORE ENDYEAR
	global period_start=${end_year}-1

**NUMBER OF RISK-GROUPS FOR THE STRATIFIED PSO*
	global risk_groups 10

**MODEL THAT WILL BE FIT TO COHORT AND PERIOD DATASETS
	global stpm3_model stpm3 female i.subsite @ns(age, df(3))##i.stage, df(7) scale(lncumh)

**OUR STSET CALL FOR THE COHORT SUBSAMPLE
	global stset_cohort stset exit, origin(dx) failure(status==1,2) id(id) scale(365.25) exit(time min(dx+${exittime}*365.24, mdy(12,31,${end_year})))

**OUR STSET CALL FOR THE PERIOD SUBSAMPLE
	global stset_period stset exit, origin(dx) failure(status==1,2) id(id) scale(365.25) enter(time mdy(1,1,${period_start})) exit(time min(dx+${exittime}*365.24, mdy(12,31,${end_year})))
	
**COLOURS FOR PLOTS*
global cohort_color `""141 160 203""'
global temp_color `""244 106 37""'
global period_color `""40 161 151""'	
	
	
**THESE TWO DO FILES RUN THE CODE TO CREATE THE FIGURES IN THE PAPER FOR THE PUBLICLY AVAILABLE COLON DATA

***THIS CODE CREATES THE EXPLORATORY PLOTS AND CALIBRATION PLOTS 
do example_colon_data_figures_2_3_4.do 



***THIS CODE CREATES THE BOOTSTRAP INSTABILITY PLOT AND TAKES A LONG TIME TO RUN
***CAN UNCOMMENT BUT TAKES A WHILE
*do example_colon_data_figure_5.do 
