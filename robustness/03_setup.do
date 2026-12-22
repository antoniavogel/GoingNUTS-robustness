/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       03_setup.do
Purpose:       shared setup for 04, 05, 06a, 06b, 07: settings, packages,
               helper programs (make_ccs, lp_vars, post_b, Mata functions
               tomat and pairrho), variables, hazards, clean-control flags
               and estimation samples
Author:        Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  ftools, reghdfe, xtscc, boottest, xtcd2, acreg (ssc)
----------------------------------------------------
Creation Date:     04 Dec 2026
Modification Date: 22 Dec 2026
Do-file version:   01
References:        the authors' main_analysis.do (clean-control logic)
Needs:             $robust/Final_data_AV.dta (01)
Output:            none; data and locals in memory of the calling file
----------------------------------------------------
Not run on its own: the analysis files load it with
    include "$robust/03_setup.do"
("include" instead of "do", so that the locals defined here - windows,
hazard lists, estimation conditions - are available in the calling file).
==================================================*/

/*==================================================
              0: Settings and packages
==================================================*/
*----------0.1: Settings
local post_window 4
local pre_window  2
local L           4                // clean-control window used in the paper
local dvs         output productivity investment
local hazards     heatwave floods droughts
local reps        999              // wild bootstrap draws
local have_coords 1                // 1 = also run Conley SEs (needs nuts3_centroids.dta in $robust)
local conley_km   200              // Conley distance cutoff in km


*----------0.2: Packages (installed only if missing)
foreach p in ftools reghdfe xtscc boottest xtcd2 {
    capture which `p'
    if _rc ssc install `p', replace
}
if `have_coords' {
    capture which acreg
    if _rc ssc install acreg, replace
    capture noisily acregpackcheck      // installs hdfe, ranktest, ivreg2 etc.
}


/*==================================================
              1: Helper programs
==================================================*/
*----------1.1: Clean-control indicators
* Same logic as main_analysis.do lines 96-118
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

*----------1.2: Left-hand side and outcome-lag controls for horizon h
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

*----------1.3: Post the coefficient of the last estimation (90% CI)
capture program drop post_b
program define post_b
    args block method dv haz h coef
    if missing(_se[`coef']) | _se[`coef'] == 0 {           // coefficient omitted: no estimate
        post results ("`block'") ("`method'") ("`dv'") ("`haz'") (`h') (.) (.) (.) (.) (e(N)) (.)
        exit
    }
    local z = invnormal(0.95)
    post results ("`block'") ("`method'") ("`dv'") ("`haz'") (`h') ///
        (_b[`coef']) (_se[`coef']) ///
        (_b[`coef'] - `z'*_se[`coef']) (_b[`coef'] + `z'*_se[`coef']) (e(N)) ///
        (2*normal(-abs(_b[`coef']/_se[`coef'])))
end

*----------1.4: Mata functions for the correlation tables a la Schoetz (04, 06a)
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

/*==================================================
              2: Data: variables, hazards, clean controls, samples
==================================================*/

use "$robust/Final_data_AV.dta", clear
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

* Leads and lags of the hazards (for the standard LP in 05, section 1.2)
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
* The authors' data have no 1994 row, so no 1995 event can be clean in their code
replace CCSP_m`pre_window' = 0 if year == 1995
foreach z of local hazards {
    gen clean_paper_`z' = (hz_`z'==1 & treat==1 & CCSP_`post_window'==1 & CCSP_m`pre_window'==1 & insample)
}

* Year dummies for xtscc
quietly tab year, gen(yr_)
drop yr_1

/* End of do-file */
/*
><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. No "exit" at the end: this file is loaded with include, and the calling
   file continues after it.
2. The sample is restricted to 1995-2022 only through insample, so leads,
   lags and clean-control flags see the events before 1995.


Version Control:
01  22 Dec 2026  first complete version
*/
