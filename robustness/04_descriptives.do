/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       04_descriptives.do
Purpose:       serial and spatial correlation of the events and of the
               residuals (descriptive part)
Author:        Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  reghdfe (ssc); 03_setup.do
----------------------------------------------------
Creation Date:     04 Dec 2026
Modification Date: 22 Dec 2026
Do-file version:   01
References:        Schoetz (2025), Nature, Matters Arising
Needs:             $robust/Final_data_AV.dta (01, via 03_setup.do)
                   $robust/nuts3_centroids.dta (build_centroids.do)
Output:            $output/04_descriptives.log
                   $output/descriptives/D1_*.png, D2_*.png
                   $output/descriptives/schoetz_correlation_table.csv
----------------------------------------------------
Sections:
  1.0 Sample                1.4 What the clean-control rule throws away
  1.1 Events over time      1.5 Spatial clustering of the events
  1.2 Serial correlation    1.6 Residuals of the paper's LP-DiD
  1.3 Compound events       1.7 Correlation table a la Schoetz (2025)
==================================================*/

/*==================================================
              0: Program set up
==================================================*/
set more off
capture log close
log using "$output/04_descriptives.log", replace text

include "$robust/03_setup.do"

/*==================================================
              1: Descriptives
==================================================*/
di as res _n(2) "======================  1: DESCRIPTIVES  ======================"

*----------1.0: Sample
tab year if !missing(hotsummer_2C), missing   // years with climate data
count if insample
local Nall = r(N)
count if !has_climate & insample
di as txt "Region-years without climate data: " r(N) " of " `Nall'

* region-years in 1995-2022 without GDP (drop out of all regressions)
count if missing(output) & insample
tab Territory_ID if missing(output) & insample

*----------1.1: Event frequency over time (common shocks / spatial clustering)
preserve
keep if has_climate
collapse (mean) hz_heatwave hz_floods hz_droughts, by(year)
twoway (line hz_heatwave year, lcolor(red)) ///
       (line hz_floods   year, lcolor(navy)) ///
       (line hz_droughts year, lcolor(orange)), ///
       ytitle("share of NUTS3 regions hit") xtitle("") ///
       legend(order(1 "Heatwave" 2 "Flood" 3 "Drought") rows(1) pos(6)) ///
	   xline(1998.5, lcolor(gs8) lpattern(dash)) ///
       graphregion(color(white))
graph export "$output/descriptives/D1_event_share_by_year.png", replace
restore

*----------1.2: Serial correlation of events
foreach z of local hazards {
    di as res _n "---- `z': serial correlation ----"
    di as txt "Transition probabilities  P(event in t | event in t-1)"
    xttrans hz_`z' if has_climate, freq
    di as txt "Pooled autocorrelations, lags 1-4"
    corr hz_`z' L1_hz_`z' L2_hz_`z' L3_hz_`z' L4_hz_`z' if has_climate
    di as txt "Persistence net of region and year FE (linear probability model;"
    di as txt "slightly biased downward with region FE and T = 28)"
    reghdfe hz_`z' L1_hz_`z' L2_hz_`z' if has_climate, absorb(ID_var year) vce(cluster ID_var)
}

*----------1.3: Compound events (same year)
di as res _n "---- Co-occurrence of hazards in the same year ----"
corr hz_heatwave hz_floods hz_droughts if has_climate
tab hz_heatwave hz_droughts if has_climate, row

*----------1.4: What the clean-control restriction throws away
di as res _n "---- Events kept by the clean-treatment / clean-control rule (L = `L') ----"
foreach z of local hazards {
    qui count if hz_`z'==1 & has_climate
    local nall = r(N)
    qui count if clean_paper_`z'==1 & has_climate
    local npaper = r(N)
    qui count if clean_`z'==1 & has_climate
    local nclean = r(N)
    di as txt %10s "`z'" ":  all events " %6.0f `nall' ///
        "   clean (authors) " %5.0f `npaper' ///
        "   clean (full history) " %5.0f `nclean' ///
        "   share kept " %5.2f `nclean'/`nall'
}
qui count if treat==0 & has_climate
local n0 = r(N)
qui count if treat==0 & has_climate & CCS_`post_window'==1 & CCS_m`pre_window'==1
di as txt "No-event region-years kept as clean controls: " r(N) " of " `n0'

* Effect of cutting the sample at 1995 before building the clean-control flags
foreach z of local hazards {
    gen byte _wrong  = clean_paper_`z'==1 & clean_`z'==0
    gen byte _missed = clean_paper_`z'==0 & clean_`z'==1
    assert inrange(year, 1996, 1999) if _wrong
    assert year == 1995 if _missed
    di as res _n "`z': wrongly clean under the authors' rule, by year"
    tab year if _wrong
    di as res "`z': clean, but missed by the authors' rule (1995)"
    count if _missed
    drop _wrong _missed
}

* Comparison with the paper (275 heatwaves, 316 floods, 326 droughts):
* Clean events under the authors' rule: how many enter the h = 0 regression?
foreach z of local hazards {
    di as res _n "`z': clean events under the authors' rule"
    qui count if clean_paper_`z'==1 & missing(output)
    di as txt "  without GDP data:                             " r(N)
    qui count if clean_paper_`z'==1 & year < 1999
    di as txt "  in 1995-1998 (GDP lags missing):              " r(N)

    local condP ((treat==1 & hz_`z'==1) | treat==0) & CCSP_`post_window'==1 & CCSP_m`pre_window'==1 & insample
    qui reghdfe D0output treat L1_output L2_output L3_output L4_output `ctrl_`z'' if `condP', absorb(year ID_var)
    qui count if e(sample) & treat==1
    di as txt "  used in the h = 0 regression:                 " r(N)
    qui count if e(sample) & treat==1 & clean_`z'==0
    di as txt "    of these, not clean with the full history:  " r(N)
    qui count if e(sample) & treat==0 & !(CCS_`post_window'==1 & CCS_m`pre_window'==1)
    di as txt "  controls not clean with the full history:     " r(N)
}

* Is the selection of clean events related to climate zone or income?
foreach z of local hazards {
    di as res _n "`z': events by baseline climate, all vs. clean (column %)"
    tab Baseline_climate clean_`z' if hz_`z'==1 & insample, col nofreq
    di as res "`z': events by income group, all vs. clean (column %)"
    tab Income_group clean_`z' if hz_`z'==1 & insample, col nofreq
}

* All vs clean events by year
preserve
keep if has_climate
collapse (sum) hz_* clean_*, by(year)
* Bars are overlaid: all events (grey) > clean as used by the authors (light blue)
* > clean with the full event history checked (dark blue). Where the light blue
* bar sticks out above the dark one, events only looked clean because years
* before 1995 were not observed.
foreach z of local hazards {
    twoway (bar hz_`z' year, color(gs12) barwidth(0.8)) ///
           (bar clean_paper_`z' year, color(eltblue) barwidth(0.8)) ///
           (bar clean_`z' year, color(navy) barwidth(0.5)), ///
        legend(order(1 "all events" 2 "clean under the authors' rule" ///
                     3 "clean events, full history checked") rows(1) size(small) pos(6)) ///
        ytitle("number of NUTS3 regions") xtitle("") ///
		xline(1998.5, lcolor(gs8) lpattern(dash)) 
    graph export "$output/descriptives/D2_clean_events_`z'.png", replace
}
restore


*----------1.5: Spatial correlation of events
* Question: are events correlated across regions in the same year beyond the
* EU-wide common shock that year FE remove? If yes, NUTS3 clustering treats
* correlated observations as independent and understates the SEs.
* (a) "R2 of means": share of the variance of the event dummy explained by
*     the mean within year / country-year / NUTS1-year / NUTS2-year.
*     Finer groups explain more mechanically (fewer regions per group).
* (b) "ICC net of year": intra-class correlation of the event dummy within
*     the group, after removing the EU-wide year mean, i.e. the part that
*     year FE do NOT absorb.
* (c) Regression of a region's own event on the share of its neighbours
*     with the same event in the same year, with region and year FE.

foreach z of local hazards {
    di as res _n "---- `z': spatial clustering of events ----"

    * total variance of the event dummy (denominator of the R2)
    qui sum hz_`z' if has_climate
    local v0 = r(Var)

    * remove the EU-wide year mean: _r is the variation that year FE leave
    bysort year: egen _ym = mean(hz_`z') if has_climate
    gen _r = hz_`z' - _ym

    di as txt %14s "grouping" %12s "R2 of means" %18s "ICC net of year"
    foreach g in year ctry_year nuts1_year nuts2_year {

        * (a) deviation from the group mean; R2 = 1 - remaining variance /
        *     total variance = share explained by the group means
        bysort `g': egen _m = mean(hz_`z') if has_climate
        gen _e = hz_`z' - _m
        qui sum _e if has_climate
        local r2 = 1 - r(Var)/`v0'

        * (b) ICC of the year-demeaned events within the group (loneway:
        *     one-way ANOVA; r(rho) = between-group share of the variance,
        *     corrected for group size). Not defined for the year itself,
        *     since _r has mean zero in every year by construction.
        if "`g'" != "year" {
            qui loneway _r `g' if has_climate
            local icc = r(rho)
        }
        else local icc = .

        di as txt %14s "`g'" %12.3f `r2' %18.3f `icc'
        drop _m _e
    }
    drop _ym _r

    * (c) nb2_ / nbc_: share of the OTHER NUTS3 regions in the same NUTS2 /
    *     country with the same event in the same year (built in 03_setup).
    *     A coefficient near 1 on nb2_ means: if all neighbours are hit, the
    *     region is almost certainly hit too.
    di as txt "Own event on neighbours' events (other NUTS3 in same NUTS2 / country), region and year FE"
    reghdfe hz_`z' nb2_`z' nbc_`z' if has_climate, absorb(ID_var year) vce(cluster ID_var)
}

*----------1.6: Residuals of paper's LP-DiD: serial and spatial correlation

* run paper's LP-DiD, save residuals and run two checks
foreach z of local hazards {
    foreach h in 0 `post_window' {
        di as res _n "---- Residuals: `z', output, h = `h' ----"
		
		* paper's specification, _res stores residuals for estimation sample
        capture drop _res
        qui reghdfe D`h'output treat L1_output L2_output L3_output ///
			L4_output `ctrl_`z'' if `cond_`z'', ///
			absorb(year ID_var) vce(cluster ID_var) residuals(_res)
		
		* serial correlation: regress residual on its own lag, 
		* uses only regions with two consecutive clean years, hence smaller N
        di as txt "AR(1) of residuals within region"
        sort ID_var year // bysort/loneway above changed the sort order
        reg _res L._res, cluster(ID_var) // AR(1) of residuals within region
		
		
		* spatial correlation: share of resid variance common to all regions:
        qui loneway _res ctry_year // in same country-year
        di as txt "ICC of residuals within country-year: " %6.3f r(rho)
        qui loneway _res nuts2_year // in same NUTS2-year
        di as txt "ICC of residuals within NUTS2-year:   " %6.3f r(rho)
    }
}
capture drop _res
sort ID_var year

* After country x year FE: is there correlation left within NUTS2-year?
foreach z of local hazards {
    di as res _n "---- `z': correlation left after country x year FE ----"
    * residuals of the LP-DiD with country x year FE (h = 0 and h = 4)
    foreach h in 0 `post_window' {
        capture drop _rescy
        qui reghdfe D`h'output treat L1_output L2_output L3_output L4_output `ctrl_`z'' ///
            if `cond_`z'', absorb(ctry_year ID_var) residuals(_rescy)
        qui loneway _rescy nuts2_year
        di as txt "h = `h': ICC of residuals within NUTS2-year: " %6.3f r(rho)
    }
    * events net of the country-year mean
    capture drop _m _r
    bysort ctry_year: egen _m = mean(hz_`z') if has_climate
    gen _r = hz_`z' - _m
    qui loneway _r nuts2_year if has_climate
    di as txt "ICC of events within NUTS2-year, net of country-year: " %6.3f r(rho)
    drop _m _r _rescy
}
sort ID_var year

*----------1.7: Correlation table a la Schoetz (2025, Nature, Matters Arising)
* Spatial rows: for each pair of regions, correlation of their time series
*   (over years); mean, Q25, Q75 within groups of pairs (country / NUTS1 /
*   NUTS2 membership, distance bands from the NUTS3 centroids).
* Temporal rows: for each pair of years, correlation of the cross-sections
*   (over regions).
* Variables: residuals of the LP regression (output, h = 0 and h = 4) on all
*   region-years with climate data, the h = 0 residuals with country x year FE,
*   and the three hazard dummies net of the EU-wide year mean.
* Output: log + $output/descriptives/schoetz_correlation_table.csv
local minobs 2          // pairs need at least 2 common observations, as in Schoetz
* Mata functions tomat() and pairrho(): defined in 03_setup.do

* add mean, Q25, Q75 and number of pairs of rho as a row to matrix R
capture program drop rhorow
program rhorow
    syntax [if], name(string)
    local names ""
    capture confirm matrix R
    if !_rc local names : rownames R
    quietly summarize rho `if', detail
    matrix R = nullmat(R) \ (r(mean), r(p25), r(p75), r(N))
    matrix rownames R = `names' `name'
end

* merge with NUTS 2021 centroids
preserve
merge m:1 Territory_ID using "$robust/nuts3_centroids.dta", ///
	keep(master match) keepusing(lon lat) nogen
keep if insample

* residuals of the LP regression on all region-years (no clean-control filter)
foreach h in 0 `post_window' {
    qui reghdfe D`h'output treat L1_output L2_output L3_output L4_output if has_climate, ///
        absorb(year ID_var) residuals(res`h')
}
qui reghdfe D0output treat L1_output L2_output L3_output L4_output if has_climate, ///
    absorb(ctry_year ID_var) residuals(res0_cy)
* hazards net of the year mean
foreach z of local hazards {
    bysort year: egen _m = mean(hz_`z') if has_climate
    gen hzd_`z' = hz_`z' - _m
    drop _m
}
local schvars res0 res`post_window' res0_cy hzd_heatwave hzd_floods hzd_droughts

tempfile base regions schall
save `base'

* one row per region: country, NUTS1, NUTS2, centroid
bysort ID_var: keep if _n == 1
keep ID_var ctry_id nuts1_id nuts2_id lat lon
rename ID_var rid
save `regions'

foreach v of local schvars {
    di as txt "Correlation table for `v' ..."
    capture matrix drop R
    use `base', clear
    keep if !missing(`v')
    egen int tid = group(year)
    mata: Y = tomat(st_data(., "ID_var tid `v'"))

    * temporal: pairs of years, correlation across regions
    clear
    mata: P = pairrho(Y', `minobs')
    mata: st_addobs(rows(P))
    getmata (t1 t2 rho n) = P
    rhorow,                 name(t_all)
    rhorow if t2 == t1 + 1, name(t_consec)

    * spatial: pairs of regions, correlation over years
    clear
    mata: P = pairrho(Y, `minobs')
    mata: st_addobs(rows(P))
    getmata (rid1 rid2 rho n) = P
    drop if missing(rho)
    foreach s in 1 2 {
        rename rid`s' rid
        merge m:1 rid using `regions', keep(master match) nogen
        rename (rid ctry_id nuts1_id nuts2_id lat lon) ///
               (rid`s' ctry`s' n1_`s' n2_`s' lat`s' lon`s')
    }
    gen byte same    = ctry1 == ctry2
    gen byte same_n1 = n1_1  == n1_2
    gen byte same_n2 = n2_1  == n2_2
    gen dist = 2*6371*asin(sqrt(sin((lat2-lat1)*_pi/360)^2 + ///
               cos(lat1*_pi/180)*cos(lat2*_pi/180)*sin((lon2-lon1)*_pi/360)^2))

    rhorow,                        name(s_all)
    rhorow if  same,               name(s_same_ctry)
    rhorow if !same,               name(s_diff_ctry)
    rhorow if  same_n1,            name(s_same_n1)
    rhorow if !same_n1 & same,     name(s_diff_n1_same_c)
    rhorow if  same_n2,            name(s_same_n2)
    rhorow if !same_n2 & same,     name(s_diff_n2_same_c)
    rhorow if  same_n1 & !same_n2, name(s_same_n1_diff_n2)
    rhorow if dist < 100,                 name(s_dist_0_100)
    rhorow if dist >= 100 & dist < 200,   name(s_dist_100_200)
    rhorow if dist >= 200 & dist < 500,   name(s_dist_200_500)
    rhorow if dist >= 500 & dist < 1000,  name(s_dist_500_1000)
    rhorow if dist >= 1000 & dist < .,    name(s_dist_over_1000)
    rhorow if !same & dist < 200,         name(s_diff_ctry_u200)

    matrix colnames R = mean q25 q75 pairs
    matrix R_`v' = R
    di as res _n "Schoetz-type correlation table: `v'"
    matlist R_`v', format(%9.3f)
}
capture mata: mata drop Y P

* one csv with all tables
local first 1
foreach v of local schvars {
    clear
    svmat R_`v', names(col)
    gen str24 group = ""
    local rn : rownames R_`v'
    local i 0
    foreach r of local rn {
        local ++i
        qui replace group = "`r'" in `i'
    }
    gen str16 variable = "`v'"
    if !`first' append using `schall'
    save `schall', replace
    local first 0
}
order variable group
export delimited using "$output/descriptives/schoetz_correlation_table.csv", replace
restore
sort ID_var year

log close
exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. Clean events are counted under the authors' rule (CCSP flags, 1995 cut)
   and with the full event history (CCS flags); see 03_setup.do, section 2.
2. Run from 00_master.do, which sets $repo, $robust and $output.


Version Control:
01  22 Dec 2026  first complete version
