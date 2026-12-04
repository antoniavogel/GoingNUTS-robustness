*******************************************************************************
*  correlation_robustness.do
*
*  Serial and spatial correlation checks + alternative inference / estimators
*  for the LP-DiD in Parker, Usman et al. (2025), "Going NUTS"
*
*  PART 0  Setup (same variables, treatment and clean-control logic as
*          main_analysis.do)
*  PART 1  Descriptives: serial and spatial correlation of the events and of
*          the LP residuals
*  PART 2A Same point estimates, different standard errors
*  PART 2B Different specifications / estimators (point estimates move)
*  PART 3  Graphs and summary tables
*
*  Needs Final_data.dta (output of prepare_data.do).
*  Run the whole file in one go: it relies on locals.
*  Results: robustness_results.dta / .csv, graphs D*.png and R*.png,
*           log in correlation_robustness.log
*******************************************************************************

local post_window 4
local pre_window  2
local L           4                // clean-control window used in the paper
local dvs         output productivity investment
local hazards     heatwave floods droughts
local reps        999              // wild bootstrap draws
local have_coords 1                // 1 = also run Conley SEs (needs nuts3_centroids.dta in $repo)
local conley_km   200              // Conley distance cutoff in km

capture log close
log using "$output/correlation_robustness.log", replace text

* packages (installed only if missing)
foreach p in ftools reghdfe xtscc boottest xtcd2 {
    capture which `p'
    if _rc ssc install `p', replace
}
if `have_coords' {
    capture which acreg
    if _rc ssc install acreg, replace
    capture noisily acregpackcheck      // installs hdfe, ranktest, ivreg2 etc.
}

*cleanplots
net install cleanplots, from("https://tdmize.github.io/data") replace
set scheme cleanplots, perm

*******************************************************************************
* Small helper programs
*******************************************************************************

* (1) Clean-control indicators, same logic as main_analysis.do lines 96-118
capture program drop make_ccs
*     Optional 4th/5th argument: treatment variable and prefix of the flags
*     (default: treat and CCS). Used below to rebuild the authors' version.
program define make_ccs
    args L post pre tvar pfx
    if "`tvar'" == "" local tvar treat
    if "`pfx'"  == "" local pfx  CCS
    sort ID_var year                     // L./F. operators need panel sort order
    capture drop `pfx'_*
    local string "abs(L.`tvar')!=1"
    forvalues k = 2/`L' {
        local string "`string' & abs(L`k'.`tvar')!=1"
    }
    gen `pfx'_0 = (`string')
    forvalues j = 1/`post' {
        local i = `j' - 1
        gen `pfx'_`j' = (`pfx'_`i'==1 & abs(F`j'.`tvar')!=1)
    }
    gen `pfx'_m1 = `pfx'_0
    forvalues j = 2/`pre' {
        local i = `j' - 1
        gen `pfx'_m`j' = (`pfx'_m`i'==1 & L.`pfx'_m`i'==1)
    }
end

* (2) Left-hand side and outcome-lag controls for horizon h
*     Post-event horizons: y(t+h) - y(t-1), controls y(t-1) ... y(t-4) (as in the paper)
*     Pre-event horizons:  y(t-k) - y(t-1), controls y(t-k-1) ... y(t-k-4)
*     NOTE: the paper uses y(t-1)...y(t-4) also for the pre-period. Since
*     y(t-2) - y(t-1) is an exact linear combination of those controls, the
*     paper's pre-trend coefficient is zero by construction. Here the lags
*     are shifted so the pre-trend test is informative.
capture program drop lp_vars
program define lp_vars
    args dv h
    if `h' >= 0 {
        c_local y    D`h'`dv'
        c_local lags L1_`dv' L2_`dv' L3_`dv' L4_`dv'
    }
    else {
        local k = -`h'
        local a = `k' + 1
        local b = `k' + 2
        local c = `k' + 3
        local d = `k' + 4
        c_local y    Dm`k'`dv'
        c_local lags L`a'_`dv' L`b'_`dv' L`c'_`dv' L`d'_`dv'
    }
end

* (3) Post the coefficient of the last estimation to the results file (90% CI)
capture program drop post_b
program define post_b
    args block method dv haz h coef
    local z = invnormal(0.95)
    post results ("`block'") ("`method'") ("`dv'") ("`haz'") (`h') ///
        (_b[`coef']) (_se[`coef']) ///
        (_b[`coef'] - `z'*_se[`coef']) (_b[`coef'] + `z'*_se[`coef']) (e(N)) ///
        (2*normal(-abs(_b[`coef']/_se[`coef'])))
end


*******************************************************************************
* PART 0  Setup
*******************************************************************************

use "$robust/Final_data_unfiltered.dta", clear
* Keep ALL years in memory so that leads/lags and the clean-control flags can
* see events before 1995 (climate data start in 1990). The paper's period
* 1995-2022 is imposed only on the estimation sample (insample).
gen byte insample = inrange(year, 1995, 2022)
egen ID_var = group(Territory_ID)
xtset ID_var year

gen output       = 100*ln(GDP)
gen productivity = 100*ln(prod_hw)
gen investment   = 100*ln(GFCF)

* NUTS hierarchy from the NUTS3 code (e.g. DE111 -> DE11 -> DE1 -> DE)
gen nuts2 = substr(Territory_ID, 1, 4)
gen nuts1 = substr(Territory_ID, 1, 3)
gen ctry  = substr(Territory_ID, 1, 2)
egen nuts2_id   = group(nuts2)
egen nuts1_id   = group(nuts1)
egen ctry_id    = group(ctry)
egen ctry_year  = group(ctry year)
egen nuts1_year = group(nuts1 year)
egen nuts2_year = group(nuts2 year)

* Hazards, exactly as in main_analysis.do (predicted_hazard_* renamed hz_*)
gen hz_heatwave = (hotsummer_2C == 1)
gen hz_floods   = (flood_event_max3days == 1)
gen hz_droughts = (drought_event == 1)
gen treat       = (hz_heatwave==1 | hz_floods==1 | hz_droughts==1)
gen hz_any      = treat

* Rows that came only from the macro data have missing hazards. The paper's
* code turns these into treat = 0, i.e. potential clean controls.
gen has_climate = !missing(hotsummer_2C) & !missing(flood_event_max3days) & !missing(drought_event) & insample

* Seasonal heat controls, used only in the heatwave regressions (as in the paper)
local ctrl_heatwave hotwinter_2C hotspring_2C hotautumn_2C

* Outcome differences and lags
local maxlag = `pre_window' + 4
foreach dv of local dvs {
    forvalues h = 0/`post_window' {
        gen D`h'`dv' = F`h'.`dv' - L.`dv'
    }
    forvalues h = 2/`pre_window' {
        gen Dm`h'`dv' = L`h'.`dv' - L.`dv'
    }
    forvalues k = 1/`maxlag' {
        gen L`k'_`dv' = L`k'.`dv'
    }
}

* Leads and lags of the hazards (for the standard LP in 2B)
foreach z of local hazards {
    forvalues k = 1/4 {
        gen L`k'_hz_`z' = L`k'.hz_`z'
        gen F`k'_hz_`z' = F`k'.hz_`z'
    }
}

* Neighbour exposure: share of the OTHER NUTS3 regions in the same NUTS2
* (nb2_) or the same country (nbc_) hit by the same hazard in the same year
foreach w in `hazards' any {
    foreach g in nuts2 ctry {
        local s = cond("`g'"=="nuts2", "nb2", "nbc")
        bysort `g' year: egen nb_sum = total(hz_`w') if has_climate
        bysort `g' year: egen nb_cnt = count(hz_`w') if has_climate
        gen `s'_`w' = (nb_sum - hz_`w') / (nb_cnt - 1) if nb_cnt > 1
        drop nb_sum nb_cnt
    }
}
* Regions alone in their NUTS2, or without climate data: exposure set to 0
foreach v of varlist nb2_* nbc_* {
    replace `v' = 0 if missing(`v')
}
xtset ID_var year

* Clean controls as in the paper
make_ccs `L' `post_window' `pre_window'

* Paper's estimation sample for each hazard
foreach z of local hazards {
    local cond_`z' ((treat==1 & hz_`z'==1) | treat==0) & CCS_`post_window'==1 & CCS_m`pre_window'==1 & insample
    gen clean_`z' = (hz_`z'==1 & treat==1 & CCS_`post_window'==1 & CCS_m`pre_window'==1 & insample)
}

* The authors' version: their Final_data.dta starts in 1995, so years before
* 1995 are invisible and count as "no event". Reproduce this by setting the
* treatment to missing outside 1995-2022 and rebuilding the flags (prefix CCSP).
gen treat_paper = treat if insample
make_ccs `L' `post_window' `pre_window' treat_paper CCSP
foreach z of local hazards {
    gen clean_paper_`z' = (hz_`z'==1 & treat==1 & CCSP_`post_window'==1 & CCSP_m`pre_window'==1 & insample)
}

* Year dummies for xtscc
quietly tab year, gen(yr_)
drop yr_1


*******************************************************************************
* PART 1  Descriptives
*******************************************************************************

di as res _n(2) "======================  PART 1: DESCRIPTIVES  ======================"

* ---- 1.0 Sample ----------------------------------------------------------
tab year if !missing(hotsummer_2C), missing   // years with climate data
count if insample
local Nall = r(N)
count if !has_climate & insample
di as txt "Region-years without climate data (coded as 'no event' in the paper): " r(N) " of " `Nall'

* ---- 1.1 Event frequency over time (common shocks / spatial clustering) ---
preserve
keep if has_climate
collapse (mean) hz_heatwave hz_floods hz_droughts, by(year)
twoway (line hz_heatwave year, lcolor(red)) ///
       (line hz_floods   year, lcolor(navy)) ///
       (line hz_droughts year, lcolor(orange)), ///
       ytitle("share of NUTS3 regions hit") xtitle("") ///
       legend(order(1 "Heatwave" 2 "Flood" 3 "Drought") rows(1) pos(6)) ///
       title("D1  Share of regions with an event, by year", size(medium)) ///
       graphregion(color(white))
graph export "$output/D1_event_share_by_year.png", replace
restore

* ---- 1.2 Serial correlation of events -----------------------------------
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

* ---- 1.3 Compound events (same year) ------------------------------------
di as res _n "---- Co-occurrence of hazards in the same year ----"
corr hz_heatwave hz_floods hz_droughts if has_climate
tab hz_heatwave hz_droughts if has_climate, row

* ---- 1.4 What the clean-control restriction throws away -----------------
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

* Is the selection of clean events related to climate zone or income?
foreach z of local hazards {
    di as res _n "`z': events by baseline climate, all vs. clean (column %)"
    tab Baseline_climate clean_`z' if hz_`z'==1, col nofreq
    di as res "`z': events by income group, all vs. clean (column %)"
    tab Income_group clean_`z' if hz_`z'==1, col nofreq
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
        legend(order(1 "all events" 2 "clean events used by the authors" ///
                     3 "clean events, full history checked") rows(1) size(small) pos(6)) ///
        ytitle("number of NUTS3 regions") xtitle("") ///
        title("D2  `z': all vs. clean events", size(medium)) graphregion(color(white))
    graph export "$output/D2_clean_events_`z'.png", replace
}
restore

* ---- 1.5 Spatial correlation of events ----------------------------------
* (a) Share of the variance of the event dummy explained by group-year means.
*     Finer groups explain more mechanically; compare with the ICC in (b).
* (b) Intra-class correlation within country-year / NUTS1-year / NUTS2-year
*     after removing the EU-wide year mean (i.e. what year FE do NOT absorb).
foreach z of local hazards {
    di as res _n "---- `z': spatial clustering of events ----"
    qui sum hz_`z' if has_climate
    local v0 = r(Var)
    bysort year: egen _ym = mean(hz_`z') if has_climate
    gen _r = hz_`z' - _ym
    di as txt %14s "grouping" %12s "R2 of means" %18s "ICC net of year"
    foreach g in year ctry_year nuts1_year nuts2_year {
        bysort `g': egen _m = mean(hz_`z') if has_climate
        gen _e = hz_`z' - _m
        qui sum _e if has_climate
        local r2 = 1 - r(Var)/`v0'
        if "`g'" != "year" {
            qui loneway _r `g' if has_climate
            local icc = r(rho)
        }
        else local icc = .
        di as txt %14s "`g'" %12.3f `r2' %18.3f `icc'
        drop _m _e
    }
    drop _ym _r
    di as txt "Own event on neighbours' events (other NUTS3 in same NUTS2 / country), region and year FE"
    reghdfe hz_`z' nb2_`z' nbc_`z' if has_climate, absorb(ID_var year) vce(cluster ID_var)
}

* ---- 1.6 Residuals of the paper's LP-DiD: serial and spatial correlation ---
* Serial: overlapping horizons make residuals MA(h) by construction. Clustering
*         by NUTS3 already handles any within-region serial correlation.
* Spatial: this is what NUTS3 clustering does NOT handle. Pesaran CD test and
*          ICC of residuals within country-year / NUTS2-year (year FE removed).
foreach z of local hazards {
    foreach h in 0 `post_window' {
        di as res _n "---- Residuals: `z', output, h = `h' ----"
        capture drop _res
        qui reghdfe D`h'output treat L1_output L2_output L3_output L4_output `ctrl_`z'' ///
            if `cond_`z'', absorb(year ID_var) vce(cluster ID_var) residuals(_res)
        di as txt "AR(1) of residuals within region"
        sort ID_var year                 // bysort/loneway above changed the sort order
        reg _res L._res, cluster(ID_var)
        di as txt "Pesaran CD test of cross-sectional dependence"
        capture noisily xtcd2 _res
        qui loneway _res ctry_year
        di as txt "ICC of residuals within country-year: " %6.3f r(rho)
        qui loneway _res nuts2_year
        di as txt "ICC of residuals within NUTS2-year:   " %6.3f r(rho)
    }
}
capture drop _res
sort ID_var year

* ---- 1.7 Correlation table a la Schoetz (2025, Nature, Matters Arising) -----
* Same approach as 03a-residual-correlation-new.do:
* Spatial rows: for each pair of regions, correlation of their time series
*   (over years); mean, Q25, Q75 within groups of pairs (country / NUTS1 /
*   NUTS2 membership, distance bands from the NUTS3 centroids).
* Temporal rows: for each pair of years, correlation of the cross-sections
*   (over regions).
* Variables: residuals of the LP regression (output, h = 0 and h = 4) on all
*   region-years with climate data, the h = 0 residuals with country x year FE,
*   and the three hazard dummies net of the EU-wide year mean.
* Output: log + $output/schoetz_correlation_table.csv
* Runtime: about a minute per variable (loop over ~660,000 region pairs)
local minobs 2          // pairs need at least 2 common observations, as in Schoetz

capture mata: mata drop tomat() pairrho()
mata:
// long data (region index, year index, value) -> T x N matrix
real matrix tomat(real matrix D)
{
    real scalar k
    real matrix Y
    Y = J(max(D[., 2]), max(D[., 1]), .)
    for (k = 1; k <= rows(D); k++) Y[D[k, 2], D[k, 1]] = D[k, 3]
    return(Y)
}

// correlation between all pairs of columns of Y, using the rows where both
// are non-missing; missing if fewer than nmin common rows.
// returns one row per pair: column index i, column index j, rho, n
real matrix pairrho(real matrix Y, real scalar nmin)
{
    real scalar k, i, j, r
    real colvector ok
    real matrix P
    k = cols(Y)
    P = J(k*(k-1)/2, 4, .)
    r = 0
    for (i = 1; i < k; i++) {
        for (j = i + 1; j <= k; j++) {
            r++
            ok = (Y[., i] :< .) :& (Y[., j] :< .)
            P[r, .] = (i, j, ., sum(ok))
            if (sum(ok) >= nmin) {
                P[r, 3] = correlation(select((Y[., i], Y[., j]), ok))[2, 1]
            }
        }
    }
    return(P)
}
end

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

preserve
merge m:1 Territory_ID using "$repo/robustness/nuts3_centroids.dta", keep(master match) keepusing(lon lat) nogen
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

* baseline vs country x year FE residuals side by side (h = 0)
matrix T1 = R_res0, R_res0_cy
matrix coleq T1 = yearFE yearFE yearFE yearFE cyFE cyFE cyFE cyFE
di as res _n "Residuals h = 0: year FE vs country x year FE"
matlist T1, format(%9.3f)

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
export delimited using "$output/schoetz_correlation_table.csv", replace
restore
sort ID_var year


*******************************************************************************
* PART 2 Alternative inference and alternative estimators
*******************************************************************************

* Write results to the same folder that Part 3 reads from ($output)
di as res "Results will be written to: $output"
capture postclose results
postfile results str5 block str40 method str14 dv str10 hazard int h ///
    double(b se lo hi) long N double p using "$output/robustness_results.dta", replace

if `have_coords' {
    * nuts3_centroids.dta: area-weighted polygon centroids (WGS84) of the
    * GISCO NUTS 2024 regions (nuts3_2024_rg_03m.gpkg); vars Territory_ID lon lat
    merge m:1 Territory_ID using "$robust/nuts3_centroids.dta", keep(master match) keepusing(lon lat)

    * The panel may use older NUTS codes than 2024. Report what did not match ...
    qui count if _merge == 1
    di as res _n "Region-years whose NUTS3 code has no 2024 centroid: " r(N)
    if r(N) > 0 tab Territory_ID if _merge == 1
    gen byte coord_source = (_merge == 3)
    drop _merge

    * ... and give unmatched regions the mean centroid of their matched NUTS2
    * siblings (approximate; flagged with coord_source = 2)
    foreach v in lat lon {
        bysort nuts2: egen _m_`v' = mean(`v')
        replace `v' = _m_`v' if missing(`v')
        drop _m_`v'
    }
    replace coord_source = 2 if coord_source == 0 & !missing(lat)
    label define coord_source 0 "none" 1 "exact NUTS3 match" 2 "NUTS2 sibling mean"
    label values coord_source coord_source
    di as res "Coordinates by source (region-years):"
    tab coord_source
    xtset ID_var year
}

* ---- 2A  Same regression as the paper, different standard errors -----------
di as res _n(2) "======================  PART 2A: INFERENCE  ======================"
local acreg_shown 0     // show acreg's full error message once
local boot_shown  0     // show boottest's full output once if it returns no p-value

local cl1 ID_var
local cl2 nuts2_id
local cl3 nuts1_id
local cl4 ctry_id
local cl5 ID_var year
local nm1 "1 NUTS3 (baseline)"
local nm2 "2 NUTS2"
local nm3 "3 NUTS1"
local nm4 "4 Country"
local nm5 "5 Two-way NUTS3 & year"

foreach z of local hazards {
    foreach dv of local dvs {
        di as txt "2A: `z' -> `dv'"
        forvalues h = -`pre_window'/`post_window' {
            if `h' == -1 continue
            lp_vars `dv' `h'
            local X treat `lags' `ctrl_`z''
            local c `cond_`z''

            * 1-5: cluster-robust at different levels
            forvalues m = 1/5 {
                capture qui reghdfe `y' `X' if `c', absorb(year ID_var) vce(cluster `cl`m'')
                if !_rc post_b SE "`nm`m''" `dv' `z' `h' treat
            }

            * 6: Driscoll-Kraay (robust to cross-sectional AND serial correlation;
            *    note that T = 28 is short for this estimator)
            local dkl = max(2, `h' + 1)
            capture qui xtscc `y' `X' yr_* if `c', fe lag(`dkl')
            if !_rc post_b SE "6 Driscoll-Kraay" `dv' `z' `h' treat

            * 7: wild cluster bootstrap at country level (27 clusters)
            *    The p-value is always stored. The 90% CI is stored when boottest
            *    returns one (it can be unbounded with few clusters -> missing).
            *    areg instead of reghdfe: boottest returned no results after reghdfe
            *    (all p-values missing in the last run). Same estimator: region FE
            *    absorbed, year FE as dummies.
            capture qui areg `y' `X' i.year if `c', absorb(ID_var) vce(cluster ctry_id)
            if !_rc {
                local bb = _b[treat]
                local NN = e(N)
                capture qui boottest treat, reps(`reps') level(90) weighttype(webb) nograph seed(12345)
                local rc = _rc
                if `rc' {
                    di as err "boottest failed (rc = `rc'): `z' `dv' h = `h'"
                }
                else {
                    local pb = r(p)
                    if missing(`pb') & !`boot_shown' {
                        di as err "---- boottest returned no p-value; full output once ----"
                        noisily boottest treat, reps(`reps') level(90) weighttype(webb) nograph seed(12345)
                        return list
                        local boot_shown 1
                    }
                    local lob = .
                    local hib = .
                    capture confirm matrix r(CI)
                    if !_rc {
                        matrix CI = r(CI)
                        local nr  = rowsof(CI)
                        local lob = CI[1,1]
                        local hib = CI[`nr',2]
                    }
                    post results ("SE") ("7 Wild bootstrap country") ("`dv'") ("`z'") (`h') ///
                        (`bb') (.) (`lob') (`hib') (`NN') (`pb')
                }
            }

            * 8: Conley spatial + serial HAC (acreg, Colella et al. 2019).
            *    Bartlett kernel: avoids missing SEs at some cutoffs (Statalist).
            if `have_coords' {
                capture qui acreg `y' `X' if (`c') & !missing(lat, lon), id(ID_var) time(year) ///
                    pfe1(ID_var) pfe2(year) spatial latitude(lat) longitude(lon) ///
                    dist(`conley_km') lag(`dkl') bartlett
                if _rc {
                    local rca = _rc
                    di as err "acreg failed (rc = `rca'): `z' `dv' h = `h'"
                    if !`acreg_shown' {
                        di as err "---- full acreg output for this first failure ----"
                        capture noisily acreg `y' `X' if (`c') & !missing(lat, lon), id(ID_var) time(year) ///
                            pfe1(ID_var) pfe2(year) spatial latitude(lat) longitude(lon) ///
                            dist(`conley_km') lag(`dkl') bartlett
                        local acreg_shown 1
                    }
                }
                else post_b SE "8 Conley `conley_km'km" `dv' `z' `h' treat
            }
        }
    }
}

* ---- 2B  Alternative specifications (point estimates change) --------------
*      All with NUTS3 clustering, so differences come from the point estimates
di as res _n(2) "======================  PART 2B: SPECIFICATIONS  ======================"

foreach z of local hazards {
    local others : list hazards - z
    foreach dv of local dvs {
        di as txt "2B: `z' -> `dv'"
        forvalues h = -`pre_window'/`post_window' {
            if `h' == -1 continue
            lp_vars `dv' `h'
            local X treat `lags' `ctrl_`z''
            local c `cond_`z''

            * 0: exact replication of the paper (pre-period zero by construction)
            local lagsP `lags'
            if `h' < 0 local lagsP L1_`dv' L2_`dv' L3_`dv' L4_`dv'
            capture qui reghdfe `y' treat `lagsP' `ctrl_`z'' if `c', absorb(year ID_var) vce(cluster ID_var)
            if !_rc post_b SPEC "0 Paper replication" `dv' `z' `h' treat

            * 1: baseline with informative pre-trend
            capture qui reghdfe `y' `X' if `c', absorb(year ID_var) vce(cluster ID_var)
            if !_rc post_b SPEC "1 Baseline (pre-trend lags fixed)" `dv' `z' `h' treat

            * 2: country x year FE: compare regions within the same country-year
            capture qui reghdfe `y' `X' if `c', absorb(ctry_year ID_var) vce(cluster ID_var)
            if !_rc post_b SPEC "2 Country x year FE" `dv' `z' `h' treat

            * 3: control for neighbour exposure (spillovers)
            capture qui reghdfe `y' `X' nb2_`z' if `c', absorb(year ID_var) vce(cluster ID_var)
            if !_rc post_b SPEC "3 + NUTS2 neighbour exposure" `dv' `z' `h' treat

            * 4: spatially clean controls: no same-hazard event elsewhere in the NUTS2
            capture qui reghdfe `y' `X' if (`c') & (treat==1 | nb2_`z'==0), absorb(year ID_var) vce(cluster ID_var)
            if !_rc post_b SPEC "4 Spatially clean controls" `dv' `z' `h' treat

            * 5: drop region-years without climate data
            capture qui reghdfe `y' `X' if (`c') & has_climate, absorb(year ID_var) vce(cluster ID_var)
            if !_rc post_b SPEC "5 Only obs with climate data" `dv' `z' `h' treat

            * 7: standard LP on all obs, no clean-control restriction. Controls for
            *    lags of all hazards, other hazards in t, and leads of the shock up to
            *    t+h (Teulings & Zubanov 2014). Post-event horizons only.
            if `h' >= 0 {
                local hzl
                foreach w of local hazards {
                    local hzl `hzl' L1_hz_`w' L2_hz_`w' L3_hz_`w' L4_hz_`w'
                }
                local oth
                foreach w of local others {
                    local oth `oth' hz_`w'
                }
                local leads
                forvalues k = 1/`h' {
                    local leads `leads' F`k'_hz_`z'
                }
                capture qui reghdfe `y' hz_`z' `oth' `hzl' `leads' `lags' `ctrl_`z'' if has_climate, ///
                    absorb(year ID_var) vce(cluster ID_var)
                if !_rc post_b SPEC "7 Standard LP, all obs (TZ leads)" `dv' `z' `h' hz_`z'
            }
        }
    }
}

* 6: different clean-control windows L
foreach LL in 1 2 6 {
    make_ccs `LL' `post_window' `pre_window'
    foreach z of local hazards {
        foreach dv of local dvs {
            forvalues h = -`pre_window'/`post_window' {
                if `h' == -1 continue
                lp_vars `dv' `h'
                capture qui reghdfe `y' treat `lags' `ctrl_`z'' if `cond_`z'', absorb(year ID_var) vce(cluster ID_var)
                if !_rc post_b SPEC "6 Clean window L=`LL'" `dv' `z' `h' treat
            }
        }
    }
}
make_ccs `L' `post_window' `pre_window'      // back to the paper's window

* ---- 2C  Leave one event year out (jackknife by event year) ----------------
*      Drops all observations dated t = that year (treated AND controls), so the
*      episode no longer contributes. Its events still count as treatments when
*      the clean-control indicators are built (conservative).
*      NUTS2 clustering throughout, with a NUTS2-clustered baseline for comparison.
di as res _n(2) "======================  PART 2C: LEAVE ONE YEAR OUT  ======================"

foreach z of local hazards {
    if "`z'" == "heatwave" local yrs 2003 2018 2019 2021 2022
    else qui levelsof year if clean_`z'==1 & year >= 1999, local(yrs)
    foreach dv of local dvs {
        di as txt "2C: `z' -> `dv'  (years: `yrs')"
        forvalues h = -`pre_window'/`post_window' {
            if `h' == -1 continue
            lp_vars `dv' `h'
            local X treat `lags' `ctrl_`z''
            local c `cond_`z''

            capture qui reghdfe `y' `X' if `c', absorb(year ID_var) vce(cluster nuts2_id)
            if !_rc post_b JACK "baseline (all years)" `dv' `z' `h' treat

            foreach yy of local yrs {
                capture qui reghdfe `y' `X' if (`c') & year != `yy', absorb(year ID_var) vce(cluster nuts2_id)
                if !_rc post_b JACK "drop `yy'" `dv' `z' `h' treat
            }

            * heatwave: how much comes from 2003 alone?
            if "`z'" == "heatwave" {
                capture qui reghdfe `y' `X' if (`c') & (treat==0 | year==2003), absorb(year ID_var) vce(cluster nuts2_id)
                if !_rc post_b JACK "only 2003" `dv' `z' `h' treat
            }
        }
    }
}

postclose results


*******************************************************************************
* PART 3  Graphs and summary tables
*******************************************************************************

use "$output/robustness_results.dta", clear
export delimited using "$output/robustness_results.csv", replace

* ---- Summary: CI width relative to NUTS3 clustering (post-event horizons) ---
gen width = hi - lo
bysort hazard dv h: egen wbase = max(cond(block=="SE" & method=="1 NUTS3 (baseline)", width, .))
gen wratio = width / wbase if block=="SE"
* (missing counts as +infinity in Stata, so guard against missing bounds)
gen sig = (lo > 0 | hi < 0) if h >= 0 & !missing(lo, hi)
capture confirm variable p
if _rc {
    di as err "$output/robustness_results.dta has no p-values: it comes from an older run."
    di as err "Run the whole do-file again so that Part 2 rewrites it."
    exit 111
}
replace sig = (p < 0.10) if method == "7 Wild bootstrap country" & h >= 0 & !missing(p)

di as res _n "90% CI width relative to NUTS3 clustering (mean / min / max over hazards, outcomes, h = 0..4)"
tabstat wratio if block=="SE" & h>=0, by(method) stat(mean min max) format(%5.2f)

foreach z in heatwave floods droughts {
    di as res _n "`z': share of post-event horizons with 90% CI excluding zero (output)"
    tabstat sig if block=="SE" & hazard=="`z'" & dv=="output", by(method) stat(mean) format(%4.2f)
}

* ---- Wild bootstrap p-values next to NUTS3 p-values (output) ---------------
di as res _n "Wild bootstrap (country) vs NUTS3 p-values, output"
preserve
keep if block=="SE" & dv=="output" & inlist(method, "1 NUTS3 (baseline)", "7 Wild bootstrap country")
keep hazard h method p
replace method = cond(method=="1 NUTS3 (baseline)", "p_nuts3", "p_wildboot")
reshape wide p, i(hazard h) j(method) string
list hazard h pp_nuts3 pp_wildboot, sepby(hazard) noobs
restore

* ---- Leave-one-year-out: range of estimates, output -----------------------
foreach z in heatwave floods droughts {
    di as res _n "`z' -> output: min / max over dropped event years (NUTS2 clustering)"
    tabstat b if block=="JACK" & hazard=="`z'" & dv=="output" & strpos(method, "drop") & h>=0, ///
        by(h) stat(min max) format(%6.2f)
}
di as res _n "Heatwave -> output: baseline vs. drop 2003 vs. only 2003"
list method h b lo hi if block=="JACK" & hazard=="heatwave" & dv=="output" ///
    & inlist(method, "baseline (all years)", "drop 2003", "only 2003"), sepby(method) noobs

* ---- Reference period t = -1 (normalised to zero) for the plots ------------
preserve
keep block method dv hazard
duplicates drop
gen h = -1
foreach v in b se lo hi {
    gen double `v' = 0
}
tempfile ref
save `ref'
restore
append using `ref'
sort block hazard dv method h

* ---- R1: confidence intervals by inference method -------------------------
egen mid = group(method) if block=="SE"
qui sum mid
gen xpos = h + (mid - (r(max)+1)/2)*0.07 if block=="SE"

foreach z in heatwave floods droughts {
    foreach dv in output productivity investment {
        local plots
        local leg
        local k 0
        levelsof method if block=="SE" & hazard=="`z'" & dv=="`dv'", local(ms)
        foreach m of local ms {
            local ++k
            local plots `plots' (rcap lo hi xpos if block=="SE" & hazard=="`z'" & dv=="`dv'" & method=="`m'")
            local leg `leg' `k' `"`m'"'
        }
        twoway `plots' ///
            (connected b h if block=="SE" & hazard=="`z'" & dv=="`dv'" & method=="1 NUTS3 (baseline)", ///
                lcolor(black) mcolor(black) msize(small)), ///
            yline(0, lcolor(gs8)) xline(0, lcolor(red) lpattern(dash)) ///
            xlabel(-`pre_window'(1)`post_window') xtitle("years since event") ///
            ytitle("100 x log difference") ///
            title("R1  `z' -> `dv': 90% CIs by inference method", size(medium)) ///
            legend(order(`leg') cols(2) size(vsmall) pos(6)) graphregion(color(white))
        graph export "$output/R1_SE_`z'_`dv'.png", replace
    }
}

* ---- R2: point estimates by specification ---------------------------------
foreach z in heatwave floods droughts {
    foreach dv in output productivity investment {
        local plots
        local leg
        local k 1
        levelsof method if block=="SPEC" & hazard=="`z'" & dv=="`dv'", local(ms)
        foreach m of local ms {
            local ++k
            local plots `plots' (connected b h if block=="SPEC" & hazard=="`z'" & dv=="`dv'" & method=="`m'", msize(small))
            local leg `leg' `k' `"`m'"'
        }
        twoway (rarea lo hi h if block=="SPEC" & hazard=="`z'" & dv=="`dv'" & method=="1 Baseline (pre-trend lags fixed)", ///
                    color(gs13)) `plots', ///
            yline(0, lcolor(gs8)) xline(0, lcolor(red) lpattern(dash)) ///
            xlabel(-`pre_window'(1)`post_window') xtitle("years since event") ///
            ytitle("100 x log difference") ///
            title("R2  `z' -> `dv': point estimates by specification", size(medium)) ///
            legend(order(1 "90% CI baseline" `leg') cols(2) size(vsmall) pos(6)) graphregion(color(white))
        graph export "$output/R2_SPEC_`z'_`dv'.png", replace
    }
}

* ---- R3: leave one event year out ------------------------------------------
* grey: one line per dropped year; black + band: baseline (NUTS2 clustering)
sort block hazard dv method h
foreach z in heatwave floods droughts {
    foreach dv in output productivity investment {
        local cnd block=="JACK" & hazard=="`z'" & dv=="`dv'"
        local extra
        local leg 1 "90% CI baseline (NUTS2)" 2 "drop one year" 3 "baseline"
        if "`z'" == "heatwave" {
            local extra (connected b h if `cnd' & method=="drop 2003", lcolor(red) mcolor(red) msize(small)) ///
                        (connected b h if `cnd' & method=="only 2003", lcolor(orange) mcolor(orange) msize(small))
            local leg `leg' 4 "drop 2003" 5 "only 2003"
        }
        twoway (rarea lo hi h if `cnd' & method=="baseline (all years)", color(gs13)) ///
               (line b h if `cnd' & strpos(method, "drop"), connect(L) lcolor(gs9) lwidth(thin)) ///
               (connected b h if `cnd' & method=="baseline (all years)", lcolor(black) mcolor(black) msize(small)) ///
               `extra', ///
            yline(0, lcolor(gs8)) xline(0, lcolor(red) lpattern(dash)) ///
            xlabel(-`pre_window'(1)`post_window') xtitle("years since event") ///
            ytitle("100 x log difference") ///
            title("R3  `z' -> `dv': leave one event year out", size(medium)) ///
            legend(order(`leg') cols(3) size(vsmall) pos(6)) graphregion(color(white))
        graph export "$output/R3_JACK_`z'_`dv'.png", replace
    }
}

log close
