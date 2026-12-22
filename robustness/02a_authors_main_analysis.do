/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       02a_authors_main_analysis.do
Purpose:       reruns the paper's main analysis with the authors'
               specification on the reconstructed data, with these
               corrections:
               - the clean-control windows see the full history from 1990
                 (no left-censoring);
               - the 14 regions without climate data are not in the panel;
               - zero-precipitation months are kept;
               - probabilities are stored in double precision;
               - the drought classification gap is closed;
               - Figure 3 uses rebuilt clean controls.
Author:        original code: Usman, Gonzalez-Torres Fernandez and Parker;
               changes marked "AV": Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  ftools, reghdfe, require, estout (ssc)
----------------------------------------------------
Creation Date:     11 May 2025 (authors' main_analysis.do)
Modification Date: 22 Dec 2026
Do-file version:   01
References:        Usman, Gonzalez-Torres Fernandez and Parker (2025),
                   Figures 1-7
Needs:             $robust/Final_data_AV.dta (01)
Output:            $output/02a_authors_main_analysis.log
                   $output/main/Figure_*.png
==================================================*/

capture log close
log using "$output/02a_authors_main_analysis.log", replace text

************************* STATA Packages 
**** STATA Packages 
foreach p in ftools reghdfe require estout {
    capture which `p'
    if _rc ssc install `p', replace
}

**************** Local Projections with Difference in Difference (Main analysis and sectoral analysis)

use "$robust/Final_data_AV.dta", clear

/*
%%%%%%%%%%%%%%%%%%%%%%%%%%%% Main ANALYSIS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
*/

******************* Define the pre/post windows and stabilization period 
local post_window 	4                   // Post disaster window 
local pre_window 	2                 // Pre disaster window to control for pretrends 
local L = 4                          // set time-window for defining clean controls
                                        // (note:doing so, you are assuming that effects stabilize 
                                        // after L periods; see Section 3.2 in DGJT, 2023)
****** declare panel dataset
egen ID_var = group(Territory_ID)    // unit identification variable 
xtset ID_var year  // declare panel database

** log transformations 
gen output= 100*ln(GDP) // gdp is in millions euro	
gen working_age = 100*ln(working_pop)		
gen lCapitalstock = 100*ln(Capitalstock)						
gen investment = 100*ln(GFCF)
gen productivity = 100*ln(prod_hw)
gen lproductivity_pp = 100*ln(productivity_pp)
gen ltotal_hours = 100*ln(total_hours)	
gen lHW = 100*ln(HW)	
gen ltotal_employment= 100*ln(total_employment)
gen lpop = 100*ln(population_nuts3)

*** dependent variable set 0
#delimit ;						
vl create dependent_variables = (output productivity investment working_age);
#delimit cr			

*** dependent variable set 1
#delimit ;						
vl create dependent_variables_set1 = (output);
#delimit cr			

*** dependent variable set 2	
#delimit ;						
vl create dependent_variables_set2 = (output productivity investment);
#delimit cr		
			
sort ID_var year
*******************************************************
***    LP-DiD USING ALL ADMISSIBLE CLEAN CONTROLS ***
	
// Create variables that are useful for running LP-DiD regressions

foreach dv of varlist $dependent_variables {
	forval h = 0/`post_window' {
		qui gen D`h'`dv' = F`h'.`dv' - L.`dv'
		}

	forval h = 2/`pre_window' {
		gen Dm`h'`dv' = L`h'.`dv' - L.`dv'
	}

}

************************ Predicted hazards for heatwaves, floods and droughts
sort Territory_ID year

** For baseline events 
gen predicted_hazard_droughts = 0                  // = 1 (treatment)
gen predicted_hazard_floods = 0
gen predicted_hazard_heatwave = 0
replace predicted_hazard_droughts = 1 if drought_event== 1    // Droughts
replace predicted_hazard_floods =1 if flood_event_max3days==1 // Floods 
replace predicted_hazard_heatwave =1 if hotsummer_2C ==1     // Summer heatwave

gen treat = 0 //  common treatment variable showing hazard of any event in a particular year
replace treat = 1 if predicted_hazard_droughts ==1 | predicted_hazard_floods == 1 | predicted_hazard_heatwave== 1

* AV: treatment dummies for the threshold robustness checks (Figure 3).
* Same definition as treat, only the heatwave threshold changes.
gen predicted_hazard_heatwave175 = (hotsummer_175C == 1)
gen predicted_hazard_heatwave225 = (hotsummer_225C == 1)
gen treat175 = (predicted_hazard_droughts==1 | predicted_hazard_floods==1 | predicted_hazard_heatwave175==1)
gen treat225 = (predicted_hazard_droughts==1 | predicted_hazard_floods==1 | predicted_hazard_heatwave225==1)
assert treat175 >= treat    // lower threshold: every 2C event is also a 1.75C event
assert treat225 <= treat    // higher threshold: every 2.25C event is also a 2C event

xtset ID_var year

local string "abs(L.treat)!=1"

forv k=2/`L' {
	local string = "`string' & abs(L`k'.treat)!=1"
}
disp "`string'"

gen CCS_0 = 0
replace CCS_0 = 1 if `string'

forval j = 1/`post_window' {
	local i = `j'-1 
	gen CCS_`j' = 0
	replace CCS_`j' = 1 if CCS_`i'==1 & abs(F`j'.treat)!=1
	}	

gen CCS_m1 = CCS_0

forval j = 2/`pre_window' {
	local i = `j'-1 
	gen CCS_m`j' = 0
	replace CCS_m`j' = 1 if CCS_m`i'==1 & L.CCS_m`i'==1
	}

* AV: clean-control flags for treat175 and treat225 (prefixes CCS175_, CCS225_),
* built exactly like CCS_* above and, like them, before the year filter.
foreach s in 175 225 {
	local string "abs(L.treat`s')!=1"
	forv k = 2/`L' {
		local string "`string' & abs(L`k'.treat`s')!=1"
	}
	gen CCS`s'_0 = (`string')
	forval j = 1/`post_window' {
		local i = `j'-1
		gen CCS`s'_`j' = (CCS`s'_`i'==1 & abs(F`j'.treat`s')!=1)
	}
	gen CCS`s'_m1 = CCS`s'_0
	forval j = 2/`pre_window' {
		local i = `j'-1
		gen CCS`s'_m`j' = (CCS`s'_m`i'==1 & L.CCS`s'_m`i'==1)
	}
}


* select period now AFTER gen clean controls!
keep if year > 1994
drop if year > 2022

* t is only a plotting index: the first 7 rows of the data get t = -2..4,
* and the coefficients are stored in those rows. It must be created AFTER the
* year filter. Created before it, rows 1-5 (region 1, years 1990-1994) carry
* t = -2..2 and are deleted by the filter, so only t = 3, 4 survive and the
* IRFs are empty up to year 3.
sort ID_var year
gen t = _n - `pre_window' - 1                // t = 0 means the time of event
replace t = . if t > `post_window'


**************       LPDID HEATWAVES (FIGURE 1)

preserve 
// 
*LP-DiD using a time window for clean controls (previously treated units re-enter the control sample L periods after treatment) and without ruling out composition effects

foreach dv of varlist $dependent_variables {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
                    treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_2C i.hotspring_2C i.hotautumn_2C ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_heatwave==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)), 	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'                              ///
                treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_2C i.hotspring_2C i.hotautumn_2C  ///   /* treatment indicator */
                if ((treat == 1 & predicted_hazard_heatwave == 1 | treat == 0) & (CCS_`post_window' == 1 & CCS_m`pre_window' == 1)),  ///   /* clean treatment and control condition */
                absorb(year Territory_ID) vce(cluster Territory_ID) level(90) /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a 
					}
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')

*** Graph
graph twoway ///
    (rarea d68 u68 t, fcolor(red%15) lcolor(red%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(red%10) lcolor(red%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 1 `dv'", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Heatwaves" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
	
	graph export "$output/main/Figure_1_`dv'.png", replace

		}		
	
restore 

**************       LPDID HEATWAVES (FIGURE 2)


preserve 
// 
*Cold regions 

foreach dv of varlist $dependent_variables_set2 {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
                    treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_2C i.hotspring_2C i.hotautumn_2C ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_heatwave==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)) & Baseline_climate ==1, 	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'                              ///
                treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_2C i.hotspring_2C i.hotautumn_2C  ///   /* treatment indicator */
                if ((treat == 1 & predicted_hazard_heatwave == 1 | treat == 0) & (CCS_`post_window' == 1 & CCS_m`pre_window' == 1)) & Baseline_climate ==1,  ///   /* clean treatment and control condition */
                absorb(year Territory_ID) vce(cluster Territory_ID) level(90) /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a 
					}
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')

*** Graph
graph twoway ///
    (rarea d68 u68 t, fcolor(red%15) lcolor(red%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(red%10) lcolor(red%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 2 `dv' cold regions", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Heatwaves" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
	
	graph export "$output/main/Figure_2_`dv'_cold.png", replace

		}		

restore 


preserve 
// 
*Temperate regions 

foreach dv of varlist $dependent_variables_set2 {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
                    treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_2C i.hotspring_2C i.hotautumn_2C ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_heatwave==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)) & Baseline_climate ==2, 	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'                              ///
                treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_2C i.hotspring_2C i.hotautumn_2C  ///   /* treatment indicator */
                if ((treat == 1 & predicted_hazard_heatwave == 1 | treat == 0) & (CCS_`post_window' == 1 & CCS_m`pre_window' == 1)) & Baseline_climate ==2,  ///   /* clean treatment and control condition */
                absorb(year Territory_ID) vce(cluster Territory_ID) level(90) /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a 
					}
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')

*** Graph
graph twoway ///
    (rarea d68 u68 t, fcolor(red%15) lcolor(red%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(red%10) lcolor(red%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 2 `dv' temperate regions", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Heatwaves" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
	
	graph export "$output/main/Figure_2_`dv'_temperate.png", replace

}

restore 


preserve 
// 
*Hot regions 

foreach dv of varlist $dependent_variables_set2 {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
                    treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_2C i.hotspring_2C i.hotautumn_2C ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_heatwave==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)) & Baseline_climate ==3, 	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'                              ///
                treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_2C i.hotspring_2C i.hotautumn_2C  ///   /* treatment indicator */
                if ((treat == 1 & predicted_hazard_heatwave == 1 | treat == 0) & (CCS_`post_window' == 1 & CCS_m`pre_window' == 1)) & Baseline_climate ==3,  ///   /* clean treatment and control condition */
                absorb(year Territory_ID) vce(cluster Territory_ID) level(90) /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a 
					}
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')

*** Graph
graph twoway ///
    (rarea d68 u68 t, fcolor(red%15) lcolor(red%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(red%10) lcolor(red%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 2 `dv' hot regions", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Heatwaves" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
	
	graph export "$output/main/Figure_2_`dv'_hot.png", replace

		}		
	
restore


**************       LPDID HEATWAVES (FIGURE 3)

preserve 
// 
*Threshold 1.75 degree

* AV: use the 1.75 degree treatment and its own clean-control flags
* (built before the year filter, see top of file). They are swapped in only
* inside this preserve/restore block, so the regressions below stay unchanged.
qui replace treat = treat175
qui replace predicted_hazard_heatwave = predicted_hazard_heatwave175
forval j = 0/`post_window' {
	qui replace CCS_`j' = CCS175_`j'
}
forval j = 1/`pre_window' {
	qui replace CCS_m`j' = CCS175_m`j'
}


foreach dv of varlist $dependent_variables_set1 {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
                    treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_175C i.hotspring_175C i.hotautumn_175C ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_heatwave==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)), 	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'                              ///
                treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_175C i.hotspring_175C i.hotautumn_175C  ///   /* treatment indicator */
                if ((treat == 1 &  predicted_hazard_heatwave== 1 | treat == 0) & (CCS_`post_window' == 1 & CCS_m`pre_window' == 1)) ,  ///   /* clean treatment and control condition */
                absorb(year Territory_ID) vce(cluster Territory_ID) level(90) /* time indicators */
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a 
					}
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')

*** Graph
graph twoway ///
    (rarea d68 u68 t, fcolor(red%15) lcolor(red%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(red%10) lcolor(red%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 3 Threshold 1.75 degree Celcius", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Heatwaves" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
	graph export "$output/main/Figure_3a.png", replace

		}		
	
restore


******************

preserve 
// 
*Threshold 2.25 degree

* AV: use the 2.25 degree treatment and its own clean-control flags
* (built before the year filter, see top of file). They are swapped in only
* inside this preserve/restore block, so the regressions below stay unchanged.
qui replace treat = treat225
qui replace predicted_hazard_heatwave = predicted_hazard_heatwave225
forval j = 0/`post_window' {
	qui replace CCS_`j' = CCS225_`j'
}
forval j = 1/`pre_window' {
	qui replace CCS_m`j' = CCS225_m`j'
}

foreach dv of varlist $dependent_variables_set1 {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
                    treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_225C i.hotspring_225C i.hotautumn_225C ///   /* treatment indicator */
				if 	((treat==1 &  predicted_hazard_heatwave==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)), 	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'                              ///
                treat l.`dv' l2.`dv' l3.`dv' l4.`dv' i.hotwinter_225C i.hotspring_225C i.hotautumn_225C  ///   /* treatment indicator */
                if ((treat == 1 & predicted_hazard_heatwave == 1 | treat == 0) & (CCS_`post_window' == 1 & CCS_m`pre_window' == 1)),  ///   /* clean treatment and control condition */
                absorb(year Territory_ID) vce(cluster Territory_ID) level(90) /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a 
					}
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')

*** Graph
graph twoway ///
    (rarea d68 u68 t, fcolor(red%15) lcolor(red%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(red%10) lcolor(red%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
	title("Figure 3 Threshold 2.25 degree Celcius", size(medium)) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Heatwaves" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
	
	graph export "$output/main/Figure_3b.png", replace

		}		
	
restore



**************       LPDID DROUGHTS (FIGURE 4)

preserve 
foreach dv of varlist $dependent_variables {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'    ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_droughts==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)),	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'  	  																		///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_droughts==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)),	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Baseline_climate == 1 (cold regions), Baseline_climate == 2 (temperate), Baseline_climate = 3 (hot)

						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a
					}
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')

graph twoway ///
    (rarea d68 u68 t, fcolor(orange%15) lcolor(navy%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(orange%10) lcolor(navy%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 4 `dv'", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Drought" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))				
	disp "`dv'"

   graph export "$output/main/Figure_4_`dv'.png", replace
		}	
		
restore 



**************       LPDID FLOODS (FIGURE 5)

preserve 
foreach dv of varlist $dependent_variables {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)) ,	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Income_group == 1 (for low income),  Income_group == 2 (for middle income) and Income_group ==3 (for high income)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'  	  																		///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)),	 ///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Income_group == 1 (for low income),  Income_group == 2 (for middle income) and Income_group ==3 (for high income)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a
					} 
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')


graph twoway ///
    (rarea d68 u68 t, fcolor(navy%30) lcolor(navy%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(navy%10) lcolor(navy%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 5 `dv'", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Floods" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
				disp "`dv'"
	     graph export "$output/main/Figure_5_`dv'.png", replace
		}				
		
restore 

**************       LPDID FLOODS (FIGURE 6)

*** low income 
preserve 
foreach dv of varlist $dependent_variables_set2 {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1))  & Income_group == 1,	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Income_group == 1 (for low income),  Income_group == 2 (for middle income) and Income_group ==3 (for high income)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'  	  																		///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)) & Income_group == 1,	 ///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Income_group == 1 (for low income),  Income_group == 2 (for middle income) and Income_group ==3 (for high income)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a
					} 
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')


graph twoway ///
    (rarea d68 u68 t, fcolor(navy%30) lcolor(navy%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(navy%10) lcolor(navy%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 6 `dv' low income", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Floods" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
				disp "`dv'"
	     graph export "$output/main/Figure_6_`dv'_lowincome.png", replace
		}				
		
restore 

**** middle income 

preserve 
foreach dv of varlist $dependent_variables_set2 {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1))  & Income_group == 2,	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Income_group == 1 (for low income),  Income_group == 2 (for middle income) and Income_group ==3 (for high income)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'  	  																		///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)) & Income_group == 2,	 ///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Income_group == 1 (for low income),  Income_group == 2 (for middle income) and Income_group ==3 (for high income)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a
					} 
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')


graph twoway ///
    (rarea d68 u68 t, fcolor(navy%30) lcolor(navy%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(navy%10) lcolor(navy%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 6 `dv' middle income", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Floods" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
				disp "`dv'"
	     graph export "$output/main/Figure_6_`dv'_middleincome.png", replace
		}				
		
restore 

**** high income 

preserve 
foreach dv of varlist $dependent_variables_set2 {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1))  & Income_group == 3,	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Income_group == 1 (for low income),  Income_group == 2 (for middle income) and Income_group ==3 (for high income)
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'  	  																		///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)) & Income_group == 3,	 ///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
** For subgroup analysis select: Income_group == 1 (for low income),  Income_group == 2 (for middle income) and Income_group ==3 (for high income)
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a
					} 
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')


graph twoway ///
    (rarea d68 u68 t, fcolor(navy%30) lcolor(navy%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(navy%10) lcolor(navy%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 6 `dv' high income", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Floods" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
				disp "`dv'"
	     graph export "$output/main/Figure_6_`dv'_highincome.png", replace
		}				
		
restore 


/*
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%% SECTORAL ANALYSIS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
*/



merge 1:1 Territory_ID year using "$repo/GVA_NACE_sector"
keep if _merge == 3
drop  _merge

foreach var in Agriculture Manufacturing Construction Services{
gen ln_`var'=100*ln(`var')
}


#delimit ;		

	vl create dependent_variables_sector = (ln_Agriculture ln_Manufacturing ln_Construction ln_Services);

#delimit cr						/* Changes the delimiter back to carriage return */

	
sort ID_var year

foreach dv of varlist $dependent_variables_sector {
	forval h = 0/`post_window' {
		qui gen D`h'`dv' = F`h'.`dv' - L.`dv'
		}

	forval h = 2/`pre_window' {
		gen Dm`h'`dv' = L`h'.`dv' - L.`dv'
	}


}


**************       LPDID FLOODS SECTOR ANALYSIS (FIGURE 7)

preserve 
foreach dv of varlist $dependent_variables_sector {
    eststo clear
    capture drop b u d u68 d68 Zero
    gen b_lpdid_5a_`dv' = .
    gen tstat_lpdid_5a_`dv' = .
    gen Zero = 0 if t != .
    gen b = 0
    gen u = 0  // New variable for upper 90% confidence bound
    gen d = 0   // New variable for upper 90% confidence bound
    gen u68 = 0  // New variable for upper 68% confidence bound
    gen d68 = 0  // New variable for lower 68% confidence bound
			forval h = 0/`post_window' {
				qui reghdfe D`h'`dv' 	    							 ///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)) ,	///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
					qui replace b_lpdid_5a_`dv'= _b[treat] if t==`h'
					qui replace tstat_lpdid_5a_`dv' = _b[treat]/_se[treat] if t==`h'
       
        replace b = _b[treat] if t == `h'
        replace u = _b[treat] + 1.645 * _se[treat] if t == `h'  // 90% upper bound
        replace d = _b[treat] - 1.645 * _se[treat] if t == `h'  // 90% lower bound
        
        replace u68 = _b[treat] + 1.0 * _se[treat] if t == `h'  // 68% upper bound
        replace d68 = _b[treat] - 1.0 * _se[treat] if t == `h'  // 68% lower bound
					qui eststo D`h'lpdid_5a
				
					if `h'>1 & `h'<=`pre_window' {
						qui reghdfe Dm`h'`dv'  	  																		///
						treat  l.`dv'  l2.`dv'  l3.`dv'  l4.`dv'     ///   /* treatment indicator */
				if 	((treat==1 & predicted_hazard_floods==1  | treat==0)  & (CCS_`post_window'==1 &  CCS_m`pre_window'==1)),	 ///   /* clean treatment and control condition */
						absorb(year Territory_ID) vce(cluster Territory_ID) level(90)		   		   /* time indicators */
						qui replace b_lpdid_5a_`dv' = _b[treat] if t==-`h'
						qui replace tstat_lpdid_5a_`dv'= _b[treat]/_se[treat] if t==-`h'
						
            replace b = _b[treat] if t == -`h'
            replace u = _b[treat] + 1.645 * _se[treat] if t == -`h'  // 90% upper bound
            replace d = _b[treat] - 1.645 * _se[treat] if t == -`h'  // 90% lower bound
            
            replace u68 = _b[treat] + 1.0 * _se[treat] if t == -`h'  // 68% upper bound
            replace d68 = _b[treat] - 1.0 * _se[treat] if t == -`h'  // 68% lower bound
            
						qui eststo Dm`h'lpdid_5a
					} 
				}
				
			nois esttab, se nocons keep(treat)
			disp(b)
			disp(b_lpdid_5a_`dv')


graph twoway ///
    (rarea d68 u68 t, fcolor(navy%30) lcolor(navy%0)) ///  // 68% confidence intervals
    || (rarea d u t, fcolor(navy%10) lcolor(navy%0)) ///  // 90% confidence intervals
    || (line b t, lcolor(navy) yline(0, lcolor(black)) ///  // Treatment effect line and zero line
	title("Figure 7 `dv'", size(medium)) ///
    xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
    graphregion(color(white)) plotregion(color(white)) xline(0, lcolor(red)) ///
	xtitle("years since event", size(medium)) ///
    legend(order(3 "Floods" 1 "68% confidence interval" 2 "90% confidence interval") ///
    size(medium) pos(6) rows(2)  col(1)))
				disp "`dv'"
	graph export "$output/main/Figure_7_`dv'.png", replace
		}				
		
restore 

log close
exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. The authors' code is kept as it is; every change is marked "AV".
2. Run from 00_master.do, which sets $repo, $robust and $output.


Version Control:
01  22 Dec 2026  first complete version
