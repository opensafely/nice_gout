version 16

/*==============================================================================
DO FILE NAME:			Produce temporal plots
PROJECT:				OpenSAFELY NICE 
AUTHOR:					M Russell								
DATASETS USED:			Rounded and redacted data tables
USER-INSTALLED ADO: 	 
  (place .ado file(s) in analysis folder)						
==============================================================================*/

*Set filepaths
/*
global projectdir "C:\Users\k1754142\OneDrive\PhD Project\OpenSAFELY NICE\nice_gout"
global running_locally = 1 // Running on local machine
global img png
*/

global projectdir `c(pwd)'
global running_locally = 0 // Running on OpenSAFELY console
global img svg

capture mkdir "$projectdir/output/data"
capture mkdir "$projectdir/output/figures"
capture mkdir "$projectdir/output/tables"

*Open log file
global logdir "$projectdir/logs"
cap log close
log using "$logdir/temporal_plots.log", replace

*Set Ado file path
adopath + "$projectdir/analysis/extra_ados"

*Set disease list, characteristics of interest, and study dates (passed from yaml)
global arglist disease demographic studystart_date studyend_date studyfup_date intervention_date_2
args $arglist

if $running_locally ==0 {
	foreach var of global arglist {
		local `var' : subinstr local `var' "|" " ", all
		global `var' "``var''"
		di "$`var'"
	}
}

if $running_locally ==1 {
	global disease "gout"
	global demographic "agegroup sex ethnicity imd region"
	global studystart_date "2016-07-01"
	global studyend_date "2025-06-30"
	global studyfup_date "2026-06-30"
	global intervention_date_2 "2022-06-01"
}

di "$disease"
di "$studystart_date"
di "$studyend_date"
di "$studyfup_date"
di "$intervention_date_2"

global intervention_date "$intervention_date_2"
di "$intervention_date"

*Start year, end year, intervention date (derived from above)
foreach date in studystart studyend studyfup intervention {
	local year = real(substr("$`date'_date", 1, 4))
	local month = real(substr("$`date'_date", 6, 2))
	local year_month = ym(`year', `month')
	global `date' `year_month'
	global `date'_year `year'
	*global `date'_tm = `year_month'	
	di %tm $`date'
	di %ty $`date'_year
}

*Set sensitivity intervention dates
global intervention_sens1 = $intervention + 12
di %tm $intervention_sens1
global intervention_sens2 = $intervention - 12
di %tm $intervention_sens2

set type double

set scheme plotplainblind

*Single line figures for full cohort (month year variables) ==================================*/

**File to store primary ITSA results for the subsequent report
tempname reportpost
tempfile reportresults

postfile `reportpost' str32 table str80 outcome str8 term ///
    double estimate ci_lower ci_upper p_value ///
    using `reportresults', replace

**File to store sensitivity results
tempname senspost
tempfile sensresults

postfile `senspost' str20 table str60 outcome str30 analysis_type trend_change ci_lower ci_upper p_value using `sensresults', replace

**Loop through data tables with different inclusion criteria

foreach table in flare_blood ultrisk posttarget postult atultinitiation postdiagnosis baseline {
	
	**Import rounded and redacted data tables
	capture	import delimited "$projectdir/output/tables/data_table_`table'.csv", clear

	if _rc {
		di as error "Unable to import data_table_`table'.csv; skipping"
		continue
	}

	quietly count

	if r(N) == 0 {
		di as text "data_table_`table'.csv contains no rows; skipping"
		continue
	}

	di "`table'"

	**Extract outcomes of interest from data table
	levelsof outcome_name, local(outcomes)
	di `outcomes'
	
	**Loop through outcomes of interest for full cohort
	foreach outcome in `outcomes' {

		preserve
		
		**Keep outcome of interest
		keep if outcome_name == "`outcome'"
		di "`outcome'"
		
		**Reshape to long format
		reshape long count_ total_ prop_, i(month_year outcome_name outcome_desc) j(demographic) string
		gen demog_group = substr(demographic, 1, 3)
		gen demog_level = substr(demographic, 5, .)
		replace demog_level = subinstr(demog_level, "_", " ", .)
		rename count_ count
		rename total_ total
		rename prop_ prop
		replace prop = prop*100 //change to %
		drop demographic
		
		**Keep full cohort only
		keep if demog_group == "all"
		
		**Convert date format
		rename month_year month_year_s
		gen month_year = monthly(month_year_s, "MY") 
		format month_year %tmMon-CCYY
		drop month_year_s
		order month_year, after(outcome_desc)
		
		***Restrict data to study end
		keep if inrange(month_year, $studystart, $studyend)
		
		***Skip outcome if no observed proportions remain
		quietly count if !missing(prop, month_year)
		if r(N) == 0 {
			di as text "Skipping `table' / `outcome': no observed proportions"
			restore
			continue
		}
		
		**Generate 3-monthly moving averages for proportions
		sort month_year
		gen prop_ma = (prop[_n-1]+prop[_n]+prop[_n+1])/3

		**Set y-axis format and title
		quietly summarize prop, meanonly
		local pmin = r(min)
		local pmax = r(max)

		if (`pmax' <= 10) {
			local ymin 0
			local ystep 1
			local ymax 10
		}
		else if (`pmax' <= 30) {
			local ymin 0
			local ystep 10
			local ymax 50
		}
		else if (`pmin' >= 70) {
			local ymin 50
			local ystep 10
			local ymax 100
		}
		else {
			local ymin 0
			local ystep 10
			local ymax 100
		}
		
		local format "format(%9.0f)"
		local ytitle "Percentage of patients"

		***Set x-axis bounds and formatting and title
		quietly summarize month_year if !missing(prop), meanonly
		local xmin = r(min)
		local xmax = r(max)

		local xmin_year = year(dofm(`xmin'))
		local xmax_year = year(dofm($studyend + 12))

		local xlabel ""

		forvalues y = `xmin_year'(1)`xmax_year' {
			local m = ym(`y', 1)
			local xlabel `xlabel' `m' "`y'"
		}

		di as txt `"`xlabel'"'

		***Set x-axis title (amend as appropriate)
		if inlist("`table'", "baseline", "postdiagnosis") {
			local xtitle "Date of diagnosis"
		}
		else if inlist("`table'", "atultinitiation", "postult", "ult_drug") {
			local xtitle "Date of ULT initiation"
		}
		else if "`table'" == "posttarget" {
			local xtitle "Date of urate target attainment"
		}
		else if "`table'" == "ultrisk" {
			local xtitle "Date of risk factor onset for ULT initiation"
		}
		else if inlist("`table'", "flare_blood", "flare_drug", "flares") {
			local xtitle "Date of flare"
		}
		else {
			local xtitle ""
		}
		
		***Set title
		local outcome_desc = outcome_desc

		***Temporal plot over study period (scatter with moving average)
		twoway scatter prop month_year, ytitle("`ytitle'", size(medsmall)) color(emerald%30) msymbol(circle) || line prop_ma month_year, lcolor(emerald) lstyle(solid) yscale(range(`ymin' `ymax')) ylabel(`ymin'(`ystep')`ymax', `format' nogrid labsize(small)) xaxis(1 2) xtitle("`xtitle'", size(medsmall) margin(medsmall) axis(2)) xlabel(`xlabel', nogrid labsize(small) axis(2)) xlabel($intervention "NICE Guideline", axis(1) labsize(small) labcolor(navy)) xtitle("", axis(1)) xscale(noline axis(1)) title("", size(medium) margin(b=2)) xline($intervention) legend(off) xsize(16) ysize(9) name("`outcome'", replace) saving("$projectdir/output/figures/temporal_plot_`outcome'.gph", replace)
		graph export "$projectdir/output/figures/temporal_plot_`table'_`outcome'.$img", replace width(5000)
		
		**Export the aggregate data used in the figure
		gen plot_date = string(month_year, "%tmCCYY-NN")
		export delimited plot_date outcome_name outcome_desc prop prop_ma using "$projectdir/output/tables/temporal_plot_`table'_`outcome'.csv", replace

		**ITSA graphs
				
		***Extract minimum follow-up duration from variable name
		if regexm("`outcome'", "([0-9]+)m") {
			local fup_months = regexs(1)
		}
		else {
			local fup_months = 0
		}
		di "`fup_months'"
		
		***Define time window			
		local start = $studystart
		local end = ($studyfup - `fup_months')
		keep if inrange(month_year, `start', `end')
		sort month_year
		
		***Identify first observed proportion
		quietly count if !missing(prop)

		if r(N) == 0 {
			di "Skipping ITSA for `outcome': no observed proportions"
		}
		else {
			****Remove leading months if missing
			quietly summarize month_year if !missing(prop), meanonly
			local first_observed = r(min)
			drop if month_year < `first_observed'

			***Check for missing values or gaps after the series begins
			sort month_year
			quietly count if missing(prop)
			local n_missing = r(N)

			gen d = month_year - month_year[_n-1] if _n > 1
			quietly count if d > 1 & !missing(d)
			local n_gaps = r(N)
			drop d

			if (`n_missing' > 0 | `n_gaps' > 0) {
				di "Skipping ITSA for `outcome': missing proportions or gaps after start of time series"
			}
			else {
			
			***Do ITSA if no gaps in time series data (Newey Standard Errors with 5 lags)
			sort month_year
			
			****Set time series
			tsset month_year
			
			****Generate time variable from month 0
			gen t = month_year - `start'
			
			****Loop over primary and sensitivity intervention dates
			foreach analysis in primary sens1 sens2 {

				local suffix = cond("`analysis'" == "primary", "", "_`analysis'")

				if "`analysis'" == "primary" {
					local intervention = $intervention
					local intlabel "NICE Guideline"
				}
				else {
					local intervention = ${intervention_`analysis'}
					
					if "`analysis'" == "sens1" local intlabel "NICE Guideline + 12 months"
					if "`analysis'" == "sens2" local intlabel "NICE Guideline - 12 months"
				}

				local graphname = substr(strtoname("`outcome'`suffix'"), 1, 32)
			
				****Intervention timing
				local t0 = `intervention' - `start'

				****Define post-intervention binary indicator and months from intervention
				capture drop post t_post yhat
				gen post = month_year >= `intervention'
				gen t_post = (t - `t0')*post

				****Fit segmented regression with NW SEs (with 5 lags) and 
				newey prop c.t i.post c.t_post, lag(5)
				
				****Extract coefficients (annualised), 95% CIs and p-values
				local crit = invttail(e(df_r), 0.025)

				local b_pre = 12*(_b[t])
				local lci_pre = 12*(_b[t] - `crit'*_se[t])
				local uci_pre = 12*(_b[t] + `crit'*_se[t])

				local b_step = _b[1.post] //this one shouldn't be annualised
				local lci_step = _b[1.post] - `crit'*_se[1.post]
				local uci_step = _b[1.post] + `crit'*_se[1.post]

				local b_chg = 12*(_b[c.t_post])
				local lci_chg = 12*(_b[c.t_post] - `crit'*_se[c.t_post])
				local uci_chg = 12*(_b[c.t_post] + `crit'*_se[c.t_post])

				local p_pre: display %5.3f 2*ttail(e(df_r), abs(_b[t] / _se[t]))
				local p_step: display %5.3f 2*ttail(e(df_r), abs(_b[1.post] / _se[1.post]))
				local p_chg: display %5.3f 2*ttail(e(df_r), abs(_b[c.t_post] / _se[c.t_post]))

				****Post-intervention trend
				lincom _b[t] + _b[c.t_post]
				local b_post = 12*r(estimate)
				local lci_post = 12*r(lb)
				local uci_post = 12*r(ub)
				local p_post: display %5.3f r(p)
				
				****Store primary ITSA results 
				if "`analysis'" == "primary" {
					local report_p_post = r(p)
					local report_p_step = 2*ttail(e(df_r), abs(_b[1.post] / _se[1.post]))
					local report_p_pre = 2*ttail(e(df_r), abs(_b[t] / _se[t]))
					local report_p_chg = 2*ttail(e(df_r), abs(_b[c.t_post] / _se[c.t_post]))

					foreach term in step pre post chg {
						post `reportpost' ("`table'") ("`outcome'") ("`term'") ///
							(`b_`term'') (`lci_`term'') (`uci_`term'') (`report_p_`term'')
					}
				}

				****Formatting
				local f_pre: display %9.2f `b_pre'
				local f_step: display %9.2f `b_step'
				local f_chg: display %9.2f `b_chg'
				local f_post: display %9.2f `b_post'

				local f_lci_pre: display %9.2f `lci_pre'
				local f_uci_pre: display %9.2f `uci_pre'
				local f_lci_step: display %9.2f `lci_step'
				local f_uci_step: display %9.2f `uci_step'
				local f_lci_chg: display %9.2f `lci_chg'
				local f_uci_chg: display %9.2f `uci_chg'
				local f_lci_post: display %9.2f `lci_post'
				local f_uci_post: display %9.2f `uci_post'
				
				foreach x in f_pre f_step f_chg f_post f_lci_pre f_uci_pre f_lci_step f_uci_step f_lci_chg f_uci_chg f_lci_post f_uci_post {
					local `x' = strtrim("``x''")
				}

				****Format very small p-values
				foreach p in p_pre p_step p_chg p_post {
					if trim("``p''") == "0.000" {
						local `p' "<0.001"
					}
					else {
						local `p' "=``p''"
					}
				}

				****Generate text box for key ITSA values
				local boxlines ""

				foreach s in ///
					`"Pre-trend: `f_pre'%/yr"' ///
					`"95% CI `f_lci_pre' to `f_uci_pre'; p`p_pre'"' ///
					`"Post-trend: `f_post'%/yr"' ///
					`"95% CI `f_lci_post' to `f_uci_post'; p`p_post'"' ///
					`"Trend change: `f_chg'%/yr"' ///
					`"95% CI `f_lci_chg' to `f_uci_chg'; p`p_chg'"' ///
					`"Step change: `f_step'%"' ///
					`"95% CI `f_lci_step' to `f_uci_step'; p`p_step'"' {

					local boxlines `"`boxlines' `"`s'"'"'
				}
					
				*Where to place box
				quietly summarize month_year if e(sample), meanonly
				local xmax = r(max)
				local xmin = r(min)
				local xrange = `xmax' - `xmin'
				local xbox = `xmax' + 0.03*`xrange'

				quietly summarize prop if e(sample), meanonly
				*local ytop = r(max)
				*local ybot = r(min)
				*local yrange = `ytop' - `ybot'
				local ybox = `ymin' + 0.25*(`ymax' - `ymin')

				****Predicted values for plotting
				predict yhat if e(sample)

				****Plot observed and fitted lines
				twoway scatter prop month_year if e(sample), ytitle("`ytitle'", size(medsmall)) color(emerald%30) msymbol(circle) || line yhat month_year if e(sample) & month_year<`intervention', lcolor(emerald) lstyle(solid) || line yhat month_year if e(sample) & month_year>=`intervention', lcolor(emerald) lstyle(solid) yscale(range(`ymin' `ymax')) ylabel(`ymin'(`ystep')`ymax', `format' nogrid labsize(small)) xaxis(1 2) xtitle("`xtitle'", size(medsmall) margin(medsmall) axis(2)) xlabel(`xlabel', nogrid labsize(small) axis(2)) xlabel(`intervention' "`intlabel'", axis(1) labsize(small) labcolor(navy)) xtitle("", axis(1)) xscale(noline axis(1)) title("", size(medium) margin(b=2)) xline(`intervention') legend(off) xsize(16) ysize(9) ///
				graphregion(margin(r=25)) plotregion(margin(r=15)) ///
				text(`ybox' `xbox' `boxlines', place(e) just(left) box bcolor(white) margin(small) size(small) linegap(1)) ///
				name("`graphname'", replace)
				graph export "$projectdir/output/figures/temporal_plot_`table'_`outcome'_itsa`suffix'.$img", replace width(5000)
				
				**Export the aggregate data used in the figure
				export delimited plot_date outcome_name outcome_desc prop yhat post if e(sample) using "$projectdir/output/tables/temporal_plot_`table'_`outcome'_itsa`suffix'.csv", replace
				
				if "`analysis'" == "primary" {
					actest, lag(18)
				}
				
				****Sensitivity analysis for alternative Newey-West lag specifications, seasonality and COVID-19 (for primary analysis only)
				if "`analysis'" == "primary" {

					foreach L in 3 5 12 {

						quietly newey prop c.t i.post c.t_post, lag(`L')

						local crit = invttail(e(df_r), 0.025)

						local sens_b_chg = 12*_b[c.t_post]
						local sens_se_chg = 12*_se[c.t_post]
						local sens_lci_chg = `sens_b_chg' - `crit'*`sens_se_chg'
						local sens_uci_chg = `sens_b_chg' + `crit'*`sens_se_chg'
						local sens_p_chg = 2*ttail(e(df_r), abs(_b[c.t_post] / _se[c.t_post]))

						post `senspost' ("`table'") ("`outcome'") ("NW lag `L'") (`sens_b_chg') (`sens_lci_chg') (`sens_uci_chg') (`sens_p_chg')
					}

					capture drop calmonth
					gen calmonth = month(dofm(month_year))

					capture drop covid
					gen covid = inrange(month_year, ym(2020,3), ym(2022,2))

					quietly newey prop c.t i.post c.t_post, lag(5)

					local crit = invttail(e(df_r), 0.025)

					local b_noseason = 12*_b[c.t_post]
					local se_noseason = 12*_se[c.t_post]
					local lci_noseason = `b_noseason' - `crit'*`se_noseason'
					local uci_noseason = `b_noseason' + `crit'*`se_noseason'
					local p_noseason = 2*ttail(e(df_r), abs(_b[c.t_post] / _se[c.t_post]))

					post `senspost' ("`table'") ("`outcome'") ("Primary: NW lag 5") (`b_noseason') (`lci_noseason') (`uci_noseason') (`p_noseason')

					quietly newey prop c.t i.post c.t_post i.calmonth, lag(5)

					local crit = invttail(e(df_r), 0.025)

					local b_season = 12*_b[c.t_post]
					local se_season = 12*_se[c.t_post]
					local lci_season = `b_season' - `crit'*`se_season'
					local uci_season = `b_season' + `crit'*`se_season'
					local p_season_chg = 2*ttail(e(df_r), abs(_b[c.t_post] / _se[c.t_post]))

					testparm i.calmonth
					local p_season = r(p)

					post `senspost' ("`table'") ("`outcome'") ("Season adjusted") (`b_season') (`lci_season') (`uci_season') (`p_season_chg')

					quietly newey prop c.t i.post c.t_post covid, lag(5)

					local crit = invttail(e(df_r), 0.025)

					local b_covid = 12*_b[c.t_post]
					local se_covid = 12*_se[c.t_post]
					local lci_covid = `b_covid' - `crit'*`se_covid'
					local uci_covid = `b_covid' + `crit'*`se_covid'
					local p_covid = 2*ttail(e(df_r), abs(_b[c.t_post] / _se[c.t_post]))

					post `senspost' ("`table'") ("`outcome'") ("COVID adjusted") (`b_covid') (`lci_covid') (`uci_covid') (`p_covid')
					}
				}
			}
		}
		restore
	}
}

**Export primary ITSA results
postclose `reportpost'
use `reportresults', clear
export delimited using "$projectdir/output/tables/itsa_primary.csv", replace

postclose `senspost'

use `sensresults', clear

format trend_change ci_lower ci_upper %6.2f
format p_value %9.4f

gen analysis_order = .
replace analysis_order = 1 if analysis_type == "Primary: NW lag 5"
replace analysis_order = 2 if analysis_type == "NW lag 3"
replace analysis_order = 3 if analysis_type == "NW lag 12"
replace analysis_order = 4 if analysis_type == "Season adjusted"
replace analysis_order = 5 if analysis_type == "COVID adjusted"

sort table analysis_order 
drop analysis_order

export delimited using "$projectdir/output/tables/itsa_sensitivity.csv", replace

*Multi-line figures by demographic characteristics (month year variables) ==================================*/

**Loop through data tables
foreach table in flare_blood ultrisk posttarget postult atultinitiation postdiagnosis baseline {
	
	***Import rounded and redacted data tables
	capture import delimited "$projectdir/output/tables/data_table_`table'.csv", clear
	
	if _rc {
		di as error "Unable to import data_table_`table'.csv; skipping"
		continue
	}

	quietly count

	if r(N) == 0 {
		di as text "data_table_`table'.csv contains no rows; skipping"
		continue
	}

	di "`table'"
	
	tempfile table_base
	save `table_base', replace
		
	**Extract outcomes of interest from data table
	levelsof outcome_name, local(outcomes)
	di `outcomes'

	**Loop through outcomes of interest
	foreach outcome in `outcomes' {
		
		use `table_base', clear
	
		keep if outcome_name == "`outcome'"
		di "`outcome'"
		
		**Reshape to long format
		reshape long count_ total_ prop_, i(month_year outcome_name outcome_desc) j(demographic) string
		gen demog_group = substr(demographic, 1, 3)
		gen demog_level = substr(demographic, 5, .)
		replace demog_level = subinstr(demog_level, "_", " ", .)
		replace demog_level = proper(demog_level)
		rename count_ count
		rename total_ total
		rename prop_ prop
		replace prop = prop*100 //change to %
		drop demographic
		
		**Remove not known categories
		drop if regexm(demog_level, "Not Known")
		
		**Save temporary file for that outcome
		tempfile outcome_base
		save `outcome_base', replace
		
		**Loop through demographic variables of interest
		foreach demog_var in $demographic {
			
			use `outcome_base', clear
			
			di "`demog_var'"
			keep if demog_group == substr("`demog_var'", 1, 3)

			***Skip if no demographic results exist for this outcome
			count
			if r(N) == 0 {
				di as text "No `demog_var' results for `outcome'; skipping."
				continue
			}

			***Skip if all proportions are missing
			count if !missing(prop)
			if r(N) == 0 {
				di as text "All `demog_var' proportions missing for `outcome'; skipping."
				continue
			}

			***Optional: replace demographic levels to missing where >50% of proportions are missing
			bysort demog_level: egen prop_missing = mean(missing(prop))
			replace prop = . if prop_missing > 0.5
			drop prop_missing
	
			***Convert date format
			rename month_year month_year_s
			gen month_year = monthly(month_year_s, "MY") 
			format month_year %tmMon-CCYY
			drop month_year_s
			order month_year, after(outcome_desc)
			
			***Restrict data to study end
			keep if inrange(month_year, $studystart, $studyend)
			
			***Skip outcome if no observed proportions remain
			quietly count if !missing(prop, month_year)
			if r(N) == 0 {
				di as text "Skipping `table' / `outcome' / `demog_var': no observed proportions"
				continue
			}
				
			***Generate 3-monthly moving averages for proportions
			bys demog_level (month_year): gen prop_ma = (prop[_n-1]+prop[_n]+prop[_n+1])/3

			**Set y-axis format and title
			quietly summarize prop, meanonly
			local pmin = r(min)
			local pmax = r(max)

			if (`pmax' <= 10) {
				local ymin 0
				local ystep 1
				local ymax 10
			}
			else if (`pmax' <= 30) {
				local ymin 0
				local ystep 10
				local ymax 50
			}
			else if (`pmin' >= 70) {
				local ymin 50
				local ystep 10
				local ymax 100
			}
			else {
				local ymin 0
				local ystep 10
				local ymax 100
			}
			
			local format "format(%9.0f)"
			local ytitle "Percentage of patients"

			***Set x-axis format and title
			quietly summarize month_year if !missing(prop), meanonly
			local xmin = r(min)
			local xmax = r(max)

			local xmin_year = year(dofm(`xmin'))
			local xmax_year = year(dofm($studyend + 12))

			local xlabel ""

			forvalues y = `xmin_year'(1)`xmax_year' {
				local m = ym(`y', 1)
				local xlabel `xlabel' `m' "`y'"
			}

			di as txt `"`xlabel'"'
			
			if inlist("`table'", "baseline", "postdiagnosis") {
				local xtitle "Date of diagnosis"
			}
			else if inlist("`table'", "atultinitiation", "postult", "ult_drug") {
				local xtitle "Date of ULT initiation"
			}
			else if "`table'" == "posttarget" {
				local xtitle "Date of urate target attainment"
			}
			else if "`table'" == "ultrisk" {
				local xtitle "Date of risk factor onset for ULT initiation"
			}
			else if inlist("`table'", "flare_blood", "flare_drug", "flares") {
				local xtitle "Date of flare"
			}
			else {
				local xtitle ""
			}
			
			***Set title
			local outcome_desc = outcome_desc
			
			***Choose colour palette based on demographic variable (change as needed)
			if "`demog_var'" == "sex" {
				local colours "orange midblue"
				local legtitle ""
			}
			else if "`demog_var'" == "agegroup" {
				local colours "sand forest_green ebblue dknavy"
				local legtitle "Age group"
			}
			else if inlist("`demog_var'", "imd") {
				local colours "sand forest_green ltblue ebblue dknavy"
				local legtitle "IMD quintile"
			}
			else if inlist("`demog_var'", "ethnicity") {
				local colours "sand forest_green ltblue ebblue dknavy"
				local legtitle "Ethnicity"
			}
			else if inlist("`demog_var'", "region") {
				local colours "sand forest_green ltblue ebblue dknavy orange cranberry red blue"
				local legtitle "Region"
			}
			else {
				local colours "sand forest_green ltblue ebblue dknavy dknavy orange cranberry red blue"
				local legtitle ""
			}

			***Store plots and legend labels
			local plots ""
			local legorder ""
			local leglabels ""
			
			***Extract variables of interest from data table
			levelsof demog_level, local(demog_subset)
			
			local i = 0
			foreach subset of local demog_subset {
				di as txt `"`subset'"'
				local ++i
				local colour : word `i' of `colours'
				if "`colour'"=="" local colour "black"

				/*
				****Two plots per subset: scatter and moving average line
				local thisplot scatter prop month_year if demog_level==`"`subset'"', mcolor(`colour'%20) msymbol(circle) || line prop_ma month_year if demog_level==`"`subset'"', lcolor(`colour') lpattern(solid)
				
				if `i' == 1 local plots `thisplot'
				else local plots `plots' || `thisplot'
				di as txt `"`plots'"'

				****Legend: keep only the moving average lines (2,4,6,...)
				local lineidx = 2*`i'
				local legorder `legorder' `lineidx'
				local outcome_disp : subinstr local subset "_" " " , all   //
				local leglabels `leglabels' label(`lineidx' "`outcome_disp'")
				di as txt `"`leglabels'"'
				*/
			
				****Single plot per subset: moving average line
				local thisplot line prop_ma month_year if demog_level==`"`subset'"', lcolor(`colour') lpattern(solid)
				
				if `i' == 1 local plots `thisplot'
				else local plots `plots' || `thisplot'
				di as txt `"`plots'"'

				****Legend: keep only the moving average lines
				local lineidx = `i'
				local legorder `legorder' `lineidx'
				local outcome_disp : subinstr local subset "_" " " , all
				if demog_group == "reg" {
					local outcome_disp = proper("`outcome_disp'")
				}
				else {
				local outcome_disp = lower("`outcome_disp'")
				local outcome_disp = upper(substr("`outcome_disp'",1,1)) + substr("`outcome_disp'",2,.)
				}
				local leglabels `leglabels' label(`lineidx' "`outcome_disp'")
				di as txt `"`leglabels'"'
			}
			
			***Shorten name if long variable
			local gname = strtoname("`table'_`outcome'_`demog_var'")
			local gname = substr("`gname'", 1, 32)

			***Build plots
			twoway `plots' ytitle("`ytitle'", size(medsmall)) yscale(range(`ymin' `ymax')) ylabel(`ymin'(`ystep')`ymax', `format' nogrid labsize(small)) xaxis(1 2) xtitle("`xtitle'", size(medsmall) margin(medsmall) axis(2)) xlabel(`xlabel', nogrid labsize(small) axis(2)) xlabel($intervention "NICE Guideline", axis(1) labsize(small) labcolor(navy)) xtitle("", axis(1)) xscale(noline axis(1)) title("", size(medium) margin(b=2)) xline($intervention) legend(region(fcolor(white%0)) title("`legtitle'", size(small) margin(b=1)) order(`legorder') `leglabels') xsize(16) ysize(9) name(`gname', replace) saving("$projectdir/output/figures/temporal_plot_`table'_`outcome'_`demog_var'.gph", replace)
			graph export "$projectdir/output/figures/temporal_plot_`table'_`outcome'_`demog_var'.$img", replace width(5000)
			
			**Export the aggregate data used in the figure
			gen plot_date = string(month_year, "%tmCCYY-NN")
			export delimited plot_date outcome_name outcome_desc demog_group demog_level prop prop_ma using "$projectdir/output/tables/temporal_plot_`table'_`outcome'_`demog_var'.csv", replace
			drop plot_date
		}	
	}	
}

*Single line figures for full cohort (yearly variables) ==================================*/

**Individuals prescribed febuxostat (with/without MACE)

foreach table in febux_mace {
	
	**Import rounded and redacted data tables
	capture import delimited "$projectdir/output/tables/data_table_`table'.csv", clear
	
	if _rc {
		di as error "Unable to import data_table_`table'.csv; skipping"
		continue
	}

	quietly count

	if r(N) == 0 {
		di as text "data_table_`table'.csv contains no rows; skipping"
		continue
	}

	di "`table'"

	**Extract outcomes of interest from data table
	levelsof outcome_name, local(outcomes)
	di `outcomes'

	**Loop through outcomes of interest for full cohort
	foreach outcome in `outcomes' {

		preserve
		
		**Keep outcome of interest
		keep if outcome_name == "`outcome'"
		di "`outcome'"
		
		**Reshape to long format
		reshape long count_ total_ prop_, i(month_year outcome_name outcome_desc) j(demographic) string
		gen demog_group = substr(demographic, 1, 3)
		gen demog_level = substr(demographic, 5, .)
		replace demog_level = subinstr(demog_level, "_", " ", .)
		rename count_ count
		rename total_ total
		rename prop_ prop
		replace prop = prop*100 //change to %
		drop demographic
		
		**Keep full cohort only
		keep if demog_group == "all"
		
		**Skip outcomes with no usable proportions or dates
		quietly count if !missing(prop, month_year)
		if r(N) == 0 {
			di as text "Skipping `table' / `outcome': no observed proportions"
			restore
			continue
		}
		
		**Format numeric year as a Stata annual date
		format month_year %ty
		order month_year, after(outcome_desc)
				
		**Set y-axis format and title
		quietly summarize prop, meanonly
		local pmin = r(min)
		local pmax = r(max)

		if (`pmax' <= 10) {
			local ymin 0
			local ystep 1
			local ymax 10
		}
		else if (`pmax' <= 30) {
			local ymin 0
			local ystep 10
			local ymax 50
		}
		else if (`pmin' >= 70) {
			local ymin 50
			local ystep 10
			local ymax 100
		}
		else {
			local ymin 0
			local ystep 10
			local ymax 100
		}
		
		local format "format(%9.0f)"
		local ytitle "Percentage of patients"

		***Set x-axis format and title
		quietly summarize month_year if !missing(prop), meanonly
		local xmin_year = r(min)
		local xmax_year = r(max)

		local xlabel ""

		forvalues y = `xmin_year'(1)`xmax_year' {
			local nextyear = mod(`y' + 1, 100)
			local nextyear_str : display %02.0f `nextyear'
			local xlabel `xlabel' `y' "`y'/`nextyear_str'"
		}
		
		di as txt `"`xlabel'"'

		if "`table'" == "febux_mace" {
			local xtitle "Date of febuxostat initiation"
		}
		else {
			local xtitle ""
		}
		
		***Set title
		local outcome_desc = outcome_desc
		
		sort month_year

		***Temporal plot over study period (scatter with moving average)
		twoway connected prop month_year, ytitle("`ytitle'", size(medsmall)) mcolor(emerald%30) msymbol(circle) lcolor(emerald) lstyle(solid) yscale(range(`ymin' `ymax')) ylabel(`ymin'(`ystep')`ymax', `format' nogrid labsize(small)) xaxis(1 2) xtitle("`xtitle'", size(medsmall) margin(medsmall) axis(1)) xlabel(`xlabel', nogrid labsize(small) axis(1)) xlabel($intervention_year "NICE Guideline", axis(2) labsize(small) labcolor(navy) nogrid) xtitle("", axis(2)) xscale(noline axis(2)) title("", size(medium) margin(b=2)) xline($intervention_year) legend(off) xsize(16) ysize(9) name("`outcome'", replace) saving("$projectdir/output/figures/temporal_plot_`outcome'_year.gph", replace)
		graph export "$projectdir/output/figures/temporal_plot_`table'_`outcome'_year.$img", replace width(5000)
		
		**Export the aggregate data used in the figure
		gen plot_date = string(month_year, "%04.0f")
		export delimited plot_date outcome_name outcome_desc prop using "$projectdir/output/tables/temporal_plot_`table'_`outcome'_year.csv", replace
		drop plot_date

		restore
	}
}

*Multi-line figures by demographic characteristics (yearly variables) ==================================*
/*
**Loop through data tables
foreach table in flare_blood ultrisk posttarget postult atultinitiation postdiagnosis baseline {
	
	***Import rounded and redacted data tables
	capture import delimited "$projectdir/output/tables/data_table_`table'.csv", clear
	
	if _rc {
		di as error "Unable to import data_table_`table'.csv; skipping"
		continue
	}

	quietly count

	if r(N) == 0 {
		di as text "data_table_`table'.csv contains no rows; skipping"
		continue
	}

	di "`table'"
	
	tempfile table_base
	save `table_base', replace
		
	**Extract outcomes of interest from data table
	levelsof outcome_name, local(outcomes)
	di `outcomes'

	**Loop through outcomes of interest
	foreach outcome in `outcomes' {
		
		use `table_base', clear
	
		keep if outcome_name == "`outcome'"
		di "`outcome'"
		
		**Reshape to long format
		reshape long count_ total_ prop_, i(month_year outcome_name outcome_desc) j(demographic) string
		gen demog_group = substr(demographic, 1, 3)
		gen demog_level = substr(demographic, 5, .)
		replace demog_level = subinstr(demog_level, "_", " ", .)
		replace demog_level = proper(demog_level)
		rename count_ count
		rename total_ total
		rename prop_ prop
		replace prop = prop*100 //change to %
		drop demographic
		
		**Remove not known categories
		drop if regexm(demog_level, "Not Known")
		
		**Save temporary file for that outcome
		tempfile outcome_base
		save `outcome_base', replace
		
		**Loop through demographic variables of interest
		*foreach demog_var in $demographic {
		foreach demog_var in ethnicity {
			
			use `outcome_base', clear
			
			di "`demog_var'"
			keep if demog_group == substr("`demog_var'", 1, 3)

			***Skip if no demographic results exist for this outcome
			count
			if r(N) == 0 {
				di as text "No `demog_var' results for `outcome'; skipping."
				continue
			}

			***Skip if all proportions are missing
			count if !missing(prop)
			if r(N) == 0 {
				di as text "All `demog_var' proportions missing for `outcome'; skipping."
				continue
			}
	
			***Convert date format
			rename month_year month_year_s
			gen month_year = monthly(month_year_s, "MY") 
			format month_year %tmMon-CCYY
			drop month_year_s
			order month_year, after(outcome_desc)

			***Restrict data to study end
			keep if inrange(month_year, $studystart, $studyend)
			
			***Skip outcome if no observed proportions remain
			quietly count if !missing(prop, month_year)
			if r(N) == 0 {
				di as text "Skipping `table' / `outcome': no observed proportions"
				restore
				continue
			}

			***Generate year (from July to June)
			gen year = year(dofm(month_year)) - (month(dofm(month_year)) < 7)

			***Collapse monthly counts and denominators to year
			collapse (sum) count total, by(year outcome_name outcome_desc demog_group demog_level)

			***Recalculate annual proportion
			gen prop = 100 * count / total
				
			**Set y-axis format and title
			quietly summarize prop, meanonly
			local pmin = r(min)
			local pmax = r(max)

			if (`pmax' <= 10) {
				local ymin 0
				local ystep 1
				local ymax 10
			}
			else if (`pmax' <= 30) {
				local ymin 0
				local ystep 10
				local ymax 50
			}
			else if (`pmin' >= 70) {
				local ymin 50
				local ystep 10
				local ymax 100
			}
			else {
				local ymin 0
				local ystep 10
				local ymax 100
			}
			
			local format "format(%9.0f)"
			local ytitle "Percentage of patients"

			***Set x-axis format and title
			quietly summarize year if !missing(prop), meanonly
			local xmin_year = r(min)
			local xmax_year = r(max)

			local xlabel ""

			/*
			forvalues y = `xmin_year'(1)`xmax_year' {
				local xlabel `xlabel' `y' "`y'"
			}
			*/
			
			local xlabel ""

			forvalues y = `xmin_year'(1)`xmax_year' {
				local nextyear = mod(`y' + 1, 100)
				local nextyear_str : display %02.0f `nextyear'
				local xlabel `xlabel' `y' "`y'/`nextyear_str'"
			}

			di as txt `"`xlabel'"'
			
			if inlist("`table'", "baseline", "postdiagnosis") {
				local xtitle "Date of diagnosis"
			}
			else if inlist("`table'", "atultinitiation", "postult", "ult_drug") {
				local xtitle "Date of ULT initiation"
			}
			else if "`table'" == "posttarget" {
				local xtitle "Date of urate target attainment"
			}
			else if "`table'" == "ultrisk" {
				local xtitle "Date of risk factor onset for ULT initiation"
			}
			else if inlist("`table'", "flare_blood", "flare_drug", "flares") {
				local xtitle "Date of flare"
			}
			else {
				local xtitle ""
			}
			
			***Set title
			local outcome_desc = outcome_desc
			
			***Choose colour palette based on demographic variable (change as needed)
			if "`demog_var'" == "sex" {
				local colours "orange midblue"
				local legtitle ""
			}
			else if "`demog_var'" == "agegroup" {
				local colours "sand forest_green ebblue dknavy"
				local legtitle "Age group"
			}
			else if inlist("`demog_var'", "imd") {
				local colours "sand forest_green ltblue ebblue dknavy"
				local legtitle "IMD quintile"
			}
			else if inlist("`demog_var'", "ethnicity") {
				local colours "sand forest_green ltblue ebblue dknavy"
				local legtitle "Ethnicity"
			}
			else if inlist("`demog_var'", "region") {
				local colours "sand forest_green ltblue ebblue dknavy orange cranberry red blue"
				local legtitle "Region"
			}
			else {
				local colours "sand forest_green ltblue ebblue dknavy dknavy orange cranberry red blue"
				local legtitle ""
			}

			***Store plots and legend labels
			local plots ""
			local legorder ""
			local leglabels ""
			
			***Extract variables of interest from data table
			levelsof demog_level, local(demog_subset)
			
			local i = 0
			foreach subset of local demog_subset {
				di as txt `"`subset'"'
				local ++i
				local colour : word `i' of `colours'
				if "`colour'"=="" local colour "black"
			
				****Single plot per subset
				local thisplot connected prop year if demog_level==`"`subset'"', lcolor(`colour') lpattern(solid) mcolor(`colour'%30) msymbol(circle)
				
				if `i' == 1 local plots `thisplot'
				else local plots `plots' || `thisplot'
				di as txt `"`plots'"'

				****Legend
				local lineidx = `i'
				local legorder `legorder' `lineidx'
				local outcome_disp : subinstr local subset "_" " " , all
				if demog_group == "reg" {
					local outcome_disp = proper("`outcome_disp'")
				}
				else {
				local outcome_disp = lower("`outcome_disp'")
				local outcome_disp = upper(substr("`outcome_disp'",1,1)) + substr("`outcome_disp'",2,.)
				}
				local leglabels `leglabels' label(`lineidx' "`outcome_disp'")
				di as txt `"`leglabels'"'
			}
			
			***Shorten name if long variable
			local gname = strtoname("`table'_`outcome'_`demog_var'")
			local gname = substr("`gname'", 1, 32)
			
			sort demog_level year

			***Build plots
			twoway `plots' ytitle("`ytitle'", size(medsmall)) yscale(range(`ymin' `ymax')) ylabel(`ymin'(`ystep')`ymax', `format' nogrid labsize(small)) xaxis(1 2) xtitle("`xtitle'", size(medsmall) margin(medsmall) axis(2)) xlabel(`xlabel', nogrid labsize(small) axis(2)) xlabel($intervention_year "NICE Guideline", axis(1) labsize(small) labcolor(navy)) xtitle("", axis(1)) xscale(noline axis(1)) title("", size(medium) margin(b=2)) xline($intervention_year) legend(region(fcolor(white%0)) title("`legtitle'", size(small) margin(b=1)) order(`legorder') `leglabels') xsize(16) ysize(9) name(`gname', replace) saving("$projectdir/output/figures/temporal_plot_`table'_`outcome'_`demog_var'_year.gph", replace)
			graph export "$projectdir/output/figures/temporal_plot_`table'_`outcome'_`demog_var'_year.$img", replace width(5000)
		}	
	}	
}
*/

*Multi-line figures for selected blood tests and comorbidities (grouped binary variables) (full cohort) =============*/

**Outcome groups of interest (change if needed)
local bloods `" "creatinine_within_12m", "hba1c_within_12m", "cholesterol_within_12m" "'
local comorbidities `" "depression_12m", "cva_12m", "chd_12m", "diabetes_12m", "ckd_comb_12m" "'

foreach table in postdiagnosis {
	
	di "`table'"

	**Loop through outcome groups of interest
	foreach group in bloods comorbidities {
		
		di "`group'"
		
		**Import rounded and redacted data tables
		capture import delimited "$projectdir/output/tables/data_table_`table'.csv", clear
		
		if _rc {
			di as error "Unable to import data_table_`table'.csv; skipping"
			continue
		}

		quietly count

		if r(N) == 0 {
			di as text "data_table_`table'.csv contains no rows; skipping"
			continue
		}

		di "`table'"
		
		**Keep outcomes of interest
		keep if inlist(outcome_name, ``group'')
		
		**Reshape to long format
		reshape long count_ total_ prop_, i(month_year outcome_name outcome_desc) j(demographic) string
		gen demog_group = substr(demographic, 1, 3)
		gen demog_level = substr(demographic, 5, .)
		replace demog_level = subinstr(demog_level, "_", " ", .)
		rename count_ count
		rename total_ total
		rename prop_ prop
		replace prop = prop*100 //change to %
		drop demographic
		
		**Keep full cohort only
		keep if demog_group == "all"
		
		**Convert date format
		rename month_year month_year_s
		gen month_year = monthly(month_year_s, "MY") 
		format month_year %tmMon-CCYY
		drop month_year_s
		order month_year, after(outcome_desc)
		
		***Restrict data to study end
		keep if inrange(month_year, $studystart, $studyend)
		
		***Skip outcome if no observed proportions remain
		quietly count if !missing(prop, month_year)
		if r(N) == 0 {
			di as text "Skipping `table' / `outcome': no observed proportions"
			continue
		}
		
		**Generate 3-monthly moving averages for proportions
		sort month_year
		bys outcome_name (month_year): gen prop_ma = (prop[_n-1]+prop[_n]+prop[_n+1])/3

		**Set y-axis format and title
		quietly summarize prop, meanonly
		local pmin = r(min)
		local pmax = r(max)

		if (`pmax' <= 10) {
			local ymin 0
			local ystep 1
			local ymax 10
		}
		else if (`pmax' <= 30) {
			local ymin 0
			local ystep 10
			local ymax 50
		}
		else if (`pmin' >= 70) {
			local ymin 50
			local ystep 10
			local ymax 100
		}
		else {
			local ymin 0
			local ystep 10
			local ymax 100
		}
		
		local format "format(%9.0f)"
		local ytitle "Percentage of patients"
					
		***Set x-axis format and title
		quietly summarize month_year if !missing(prop), meanonly
		local xmin = r(min)
		local xmax = r(max)

		local xmin_year = year(dofm(`xmin'))
		local xmax_year = year(dofm($studyend + 12))

		local xlabel ""

		forvalues y = `xmin_year'(1)`xmax_year' {
			local m = ym(`y', 1)
			local xlabel `xlabel' `m' "`y'"
		}

		di as txt `"`xlabel'"'
				
		if inlist("`table'", "baseline", "postdiagnosis") {
			local xtitle "Date of diagnosis"
		}
		else {
			local xtitle ""
		}
		
		***Extract variables of interest from data table
		levelsof outcome_name, local(outcomes)
		di as txt `"`outcomes'"'
		
		***Colour palette to cycle through
		local colours "sand forest_green ltblue ebblue dknavy"

		***Store plots and legend labels
		local plots ""
		local legorder ""
		local leglabels ""

		local i = 0
		foreach outcome of local outcomes {
			local ++i
			local colour : word `i' of `colours'
			if "`colour'"=="" local colour "black"
			
			****Single plot per subset: moving average line
			local thisplot line prop_ma month_year if outcome_name==`"`outcome'"', lcolor(`colour') lpattern(solid)
			
			if `i' == 1 local plots `thisplot'
			else local plots `plots' || `thisplot'
			di as txt `"`plots'"'
			
			****Get matching outcome description
			levelsof outcome_desc if outcome_name=="`outcome'", local(outcome_disp) clean

			****Legend: keep only the moving average lines
			local lineidx = `i'
			local legorder `legorder' `lineidx'
			local leglabels `leglabels' label(`lineidx' `"`outcome_disp'"')
			di as txt `"`leglabels'"'
		}

		***Build plots
		twoway `plots' ytitle("`ytitle'", size(medsmall)) yscale(range(`ymin' `ymax')) ylabel(`ymin'(`ystep')`ymax', `format' nogrid labsize(small)) xaxis(1 2) xtitle("`xtitle'", size(medsmall) margin(medsmall) axis(2)) xlabel(`xlabel', nogrid labsize(small) axis(2)) xlabel($intervention "NICE Guideline", axis(1) labsize(small) labcolor(navy)) xtitle("", axis(1)) xscale(noline axis(1)) title("", size(medium) margin(b=2)) xline($intervention) legend(order(`legorder') `leglabels') xsize(16) ysize(9) name("`table'_`group'", replace) saving("$projectdir/output/figures/temporal_plot_`table'_`group'.gph", replace)
		graph export "$projectdir/output/figures/temporal_plot_`table'_`group'.$img", replace width(5000)
		
		**Export the aggregate data used in the figure
		gen plot_date = string(month_year, "%tmCCYY-NN")
		export delimited plot_date outcome_name outcome_desc prop prop_ma using "$projectdir/output/tables/temporal_plot_`table'_`group'.csv", replace
		drop plot_date
	}
}

*Multi-line figures for ULT drug survival (grouped binary variables) =============*/

**Outcome groups of interest (change if needed)
local drugs `" "allopurinol_ongoing_12m", "febuxostat_ongoing_12m" "'
local legtitle "Drug survival"

foreach table in postult {
	
	di "`table'"

	**Loop through outcome groups of interest
	foreach group in drugs {
		
		di "`group'"
		
		**Import rounded and redacted data tables
		capture import delimited "$projectdir/output/tables/data_table_`table'.csv", clear
		
		if _rc {
			di as error "Unable to import data_table_`table'.csv; skipping"
			continue
		}

		quietly count

		if r(N) == 0 {
			di as text "data_table_`table'.csv contains no rows; skipping"
			continue
		}

		di "`table'"
		
		**Keep outcomes of interest
		keep if inlist(outcome_name, ``group'')
		
		**Reshape to long format
		reshape long count_ total_ prop_, i(month_year outcome_name outcome_desc) j(demographic) string
		gen demog_group = substr(demographic, 1, 3)
		gen demog_level = substr(demographic, 5, .)
		replace demog_level = subinstr(demog_level, "_", " ", .)
		rename count_ count
		rename total_ total
		rename prop_ prop
		replace prop = prop*100 //change to %
		drop demographic
		
		**Keep full cohort only
		keep if demog_group == "all"
		
		**Convert date format
		rename month_year month_year_s
		gen month_year = monthly(month_year_s, "MY") 
		format month_year %tmMon-CCYY
		drop month_year_s
		order month_year, after(outcome_desc)
		
		***Restrict data to study end
		keep if inrange(month_year, $studystart, $studyend)
		
		***Skip outcome if no observed proportions remain
		quietly count if !missing(prop, month_year)
		if r(N) == 0 {
			di as text "Skipping `table' / `outcome': no observed proportions"
			continue
		}
		
		**Generate 3-monthly moving averages for proportions
		sort month_year
		bys outcome_name (month_year): gen prop_ma = (prop[_n-1]+prop[_n]+prop[_n+1])/3

		**Set y-axis format and title
		quietly summarize prop, meanonly
		local pmin = r(min)
		local pmax = r(max)

		if (`pmax' <= 10) {
			local ymin 0
			local ystep 1
			local ymax 10
		}
		else if (`pmax' <= 30) {
			local ymin 0
			local ystep 10
			local ymax 50
		}
		else if (`pmin' >= 70) {
			local ymin 50
			local ystep 10
			local ymax 100
		}
		else {
			local ymin 0
			local ystep 10
			local ymax 100
		}
		
		local format "format(%9.0f)"
		local ytitle "Percentage of patients"
					
		***Set x-axis format and title
		quietly summarize month_year if !missing(prop), meanonly
		local xmin = r(min)
		local xmax = r(max)

		local xmin_year = year(dofm(`xmin'))
		local xmax_year = year(dofm($studyend + 12))

		local xlabel ""

		forvalues y = `xmin_year'(1)`xmax_year' {
			local m = ym(`y', 1)
			local xlabel `xlabel' `m' "`y'"
		}

		di as txt `"`xlabel'"'
		
		if inlist("`table'", "atultinitiation", "postult", "ult_drug") {
			local xtitle "Date of ULT initiation"
		}
		else {
			local xtitle ""
		}
		
		***Extract variables of interest from data table
		levelsof outcome_name, local(outcomes)
		di as txt `"`outcomes'"'
		
		***Colour palette to cycle through
		local colours "sand forest_green ltblue ebblue dknavy dknavy orange cranberry red blue"

		***Store plots and legend labels
		local plots ""
		local legorder ""
		local leglabels ""

		local i = 0
		foreach outcome of local outcomes {
			local ++i
			local colour : word `i' of `colours'
			if "`colour'"=="" local colour "black"
			
			****Single plot per subset: moving average line
			local thisplot line prop_ma month_year if outcome_name==`"`outcome'"', lcolor(`colour') lpattern(solid)
			
			if `i' == 1 local plots `thisplot'
			else local plots `plots' || `thisplot'
			di as txt `"`plots'"'
			
			****Use shortened variable name for legend
			local pos = strpos("`outcome'", "_")
			if `pos' > 0 {
				local outcome_disp = substr("`outcome'", 1, `pos' - 1)
			}
			else {
				local outcome_disp = "`outcome'"
			}
			local outcome_disp = upper(substr("`outcome_disp'",1,1)) + substr("`outcome_disp'",2,.)

			****Legend: keep only the moving average lines
			local lineidx = `i'
			local legorder `legorder' `lineidx'
			local leglabels `leglabels' label(`lineidx' `"`outcome_disp'"')
			di as txt `"`leglabels'"'
		}

		***Build plots
		twoway `plots' ytitle("`ytitle'", size(medsmall)) yscale(range(`ymin' `ymax')) ylabel(`ymin'(`ystep')`ymax', `format' nogrid labsize(small)) xaxis(1 2) xtitle("`xtitle'", size(medsmall) margin(medsmall) axis(2)) xlabel(`xlabel', nogrid labsize(small) axis(2)) xlabel($intervention "NICE Guideline", axis(1) labsize(small) labcolor(navy)) xtitle("", axis(1)) xscale(noline axis(1)) title("", size(medium) margin(b=2)) xline($intervention) legend(order(`legorder') `leglabels' title("`legtitle'", size(small) margin(b=1))) xsize(16) ysize(9) name("`table'_`group'", replace) saving("$projectdir/output/figures/temporal_plot_`table'_`group'.gph", replace)
		graph export "$projectdir/output/figures/temporal_plot_`table'_`group'.$img", replace width(5000)
		
		**Export the aggregate data used in the figure
		gen plot_date = string(month_year, "%tmCCYY-NN")
		export delimited plot_date outcome_name outcome_desc prop prop_ma using "$projectdir/output/tables/temporal_plot_`table'_`group'.csv", replace
		drop plot_date
	}
}

*Multi-line figures for categorical variables (full cohort) ==================================

foreach table in ult_drug flares {
	
    ***Import rounded and redacted data tables
    capture import delimited "$projectdir/output/tables/data_table_`table'.csv", clear
    if _rc {
        di as error "Unable to import data_table_`table'.csv; skipping"
        continue
    }

    quietly count
    if r(N) == 0 {
        di as text "data_table_`table'.csv contains no rows; skipping"
        continue
    }

    di as txt `"`xlabel'"'

	***Convert date format
	rename month_year month_year_s
	gen month_year = monthly(month_year_s, "MY") 
	format month_year %tmMon-CCYY
	drop month_year_s
	order month_year, after(outcome_desc)
	
	***Restrict data to study end
	keep if inrange(month_year, $studystart, $studyend)
	
	***Skip outcome if no observed proportions remain
	quietly count if !missing(month_year)
	if r(N) == 0 {
		di as text "Skipping `table' / `outcome': no observed proportions"
		continue
	}
	
	**Reshape to long format
	reshape long count_ total_ prop_, i(month_year outcome_name outcome_desc) j(demographic) string
	gen demog_group = substr(demographic, 1, 3)
	gen demog_level = substr(demographic, 5, .)
	replace demog_level = subinstr(demog_level, "_", " ", .)
	rename count_ count
	rename total_ total
	rename prop_ prop
	drop demographic
	
	**Keep full cohort only
	keep if demog_group == "all"
	
	***For flares, exclude "No captured drug" and recalculate proportions
	if "`table'" == "flares" {
		
		drop if outcome_desc == "No captured drug"

		***New denominator = total of remaining drug categories within each month
		bysort month_year outcome_name: egen treated_total = total(count)

		replace total = treated_total
		replace prop = count / treated_total

		drop treated_total
	}

	***Change to %
	replace prop = prop*100
	
	***Skip table if no usable proportions remain
	quietly count if !missing(prop, month_year)
	if r(N) == 0 {
		di as text "Skipping `table': no observed proportions"
		continue
	}
				
	***Generate 3-monthly moving averages for proportions
	bysort outcome_name outcome_desc (month_year): gen prop_ma = (prop[_n-1] + prop[_n] + prop[_n+1])/3

	**Set y-axis format and title
	local format "format(%9.0f)"
	local ytitle "Percentage of patients"
	
	***Set x-axis bounds and formatting and title
	quietly summarize month_year if !missing(prop), meanonly
	local xmin = r(min)
	local xmax = r(max)

	local xmin_year = year(dofm(`xmin'))
	local xmax_year = year(dofm($studyend + 12))

	local xlabel ""

	forvalues y = `xmin_year'(1)`xmax_year' {
		local m = ym(`y', 1)
		local xlabel `xlabel' `m' "`y'"
	}

	di as txt `"`xlabel'"'
		
	if inlist("`table'", "baseline", "postdiagnosis") {
		local xtitle "Date of diagnosis"
	}
	else if inlist("`table'", "atultinitiation", "postult", "ult_drug") {
		local xtitle "Date of ULT initiation"
	}
	else if inlist("`table'", "flare_blood", "flare_drug", "flares") {
		local xtitle "Date of flare"
	}
	else {
		local xtitle ""
	}
	
	***Extract variables of interest from data table
	levelsof outcome_name, local(outcome_groups)
	local n_outcomes : word count `outcome_groups'

	di as text "Table: `table'"
	di as text "Number of outcome_name values: `n_outcomes'"
	di as text `"Outcome groups: `outcome_groups'"'

	***Loop over outcome_name values
	foreach outcome_group of local outcome_groups {

		***Extract levels within this outcome_name
		levelsof outcome_desc if outcome_name == "`outcome_group'", local(outcomes)
		local n_lines : word count `outcomes'

		di as text "Number of lines: `n_lines'"
		di as text `"Outcome descriptions: `outcomes'"'

		if `n_lines' == 0 {
			di as error "No outcome_desc levels found for `outcome_group'; skipping"
			continue
		}
		
		***Colour palette to cycle through
		local colours "sand forest_green ltblue dknavy"

		***Store plots and legend labels
		local plots ""
		local legorder ""
		local leglabels ""

		local i = 0
		
		***Loop over outcome levels
		foreach outcome of local outcomes {
			local ++i
			local colour : word `i' of `colours'
			if "`colour'"=="" local colour "black"
			
			****Single plot per subset: moving average line
			local thisplot line prop_ma month_year if outcome_name == "`outcome_group'" & outcome_desc == `"`outcome'"', lcolor(`colour') lpattern(solid)
			
			if `i' == 1 local plots `thisplot'
			else local plots `plots' || `thisplot'
			di as txt `"`plots'"'

			****Legend: keep only the moving average lines
			local lineidx = `i'
			local legorder `legorder' `lineidx'
			local leglabels `leglabels' label(`lineidx' `"`outcome'"')
			di as txt `"`leglabels'"'
		}
	
	***Build plots
    twoway `plots' ytitle("`ytitle'", size(medsmall)) ylabel(0(10)100, `format' nogrid labsize(small)) yscale(range(0(20)100)) xaxis(1 2) xtitle("`xtitle'", size(medsmall) margin(medsmall) axis(2)) xlabel(`xlabel', nogrid labsize(small) axis(2)) xlabel($intervention "NICE Guideline", axis(1) labsize(small) labcolor(navy)) xtitle("", axis(1)) xscale(noline axis(1)) title("", size(medium) margin(b=2)) xline($intervention) legend(order(`legorder') `leglabels') xsize(16) ysize(9) name("`table'_`outcome_group'", replace) saving("$projectdir/output/figures/temporal_plot_`table'_`outcome_group'.gph", replace)
	graph export "$projectdir/output/figures/temporal_plot_`table'_`outcome_group'.$img", replace width(5000)
	
	**Export the aggregate data used in the figure
	gen plot_date = string(month_year, "%tmCCYY-NN")
	export delimited plot_date outcome_name outcome_desc prop prop_ma if outcome_name == "`outcome_group'" using "$projectdir/output/tables/temporal_plot_`table'_`outcome_group'.csv", replace
	drop plot_date
	}
}

log close