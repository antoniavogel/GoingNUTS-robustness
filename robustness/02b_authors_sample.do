/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       02b_authors_sample.do
Purpose:       checks and Figure 3 comparison on the AUTHORS' own final
               data set ($repo/Final_data.dta)
Author:        Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  ftools, reghdfe, boottest (ssc)
----------------------------------------------------
Creation Date:     17 Dec 2026
Modification Date: 22 Dec 2026
Do-file version:   01
References:        Usman, Gonzalez-Torres Fernandez and Parker (2025),
                   Figures 2-6; the authors' main_analysis.do
Needs:             $repo/Final_data.dta (the authors' prepare_data.do)
Output:            $output/02b_authors_sample.log
                   $output/authors/Figure_3*.png, Figure_4*.png,
                   Figure_5*.png, Figure_6*.png
                   $output/authors/paper_irf.dta (for 08)
                   $robust/maps/used_events.dta (for 06b)
----------------------------------------------------
Sections:
  1  Clean events: reported number vs. events that enter the regression
  2  Pre-trend coefficient: zero by construction
  3  Sample: regions without climate data, gaps in the panel
  4  Pooled indicators: persistence and concentration in hot regions
  5  Figure 3 (heatwave thresholds 1.75 / 2.25 C): authors' code vs. clean
     controls rebuilt from the redefined treatment
  6  Floods and droughts: with vs. without the regions without climate data
  7  Regions whose events are used (for the map in 06b_maps.do)
  8  Inference on the authors' sample
  9  Income groups: authors' terciles vs fixed terciles per region (Figure 6)
==================================================*/

/*==================================================
              0: Program set up
==================================================*/
capture log close
log using "$output/02b_authors_sample.log", replace text

*----------0.1: Packages and data
foreach p in ftools reghdfe {
    capture which `p'
    if _rc ssc install `p', replace
}
capture mkdir "$output/authors"

capture confirm file "$repo/Final_data.dta"
if _rc {
    di as err "$repo/Final_data.dta not found: run the authors' prepare_data.do first."
    exit 601
}
use "$repo/Final_data.dta", clear

*----------0.2: Authors' setup (main_analysis.do, lines 14-118)

local post_window 4
local pre_window  2
local L = 4

egen ID_var = group(Territory_ID)
xtset ID_var year
keep if year > 1994
drop if year > 2022
gen output = 100*ln(GDP)

sort ID_var year

* plotting index, as in the authors' code
gen t = _n - `pre_window' - 1          
replace t = . if t > `post_window'

* outcome differences D0-D4 and Dm2
forval h = 0/`post_window' {
    qui gen D`h'output = F`h'.output - L.output
}
forval h = 2/`pre_window' {
    gen Dm`h'output = L`h'.output - L.output
}

* hazard dummies and treat
gen predicted_hazard_droughts = (drought_event == 1)
gen predicted_hazard_floods   = (flood_event_max3days == 1)
gen predicted_hazard_heatwave = (hotsummer_2C == 1)
gen treat = (predicted_hazard_droughts==1 | predicted_hazard_floods==1 | predicted_hazard_heatwave==1)

* program authors_ccs is the authors' clean-control loop
capture program drop authors_ccs
program define authors_ccs
    args L post pre
    capture drop CCS_*
    xtset ID_var year
    local string "abs(L.treat)!=1"
    forv k = 2/`L' {
        local string = "`string' & abs(L`k'.treat)!=1"
    }
    gen CCS_0 = 0
    replace CCS_0 = 1 if `string'
    forval j = 1/`post' {
        local i = `j'-1
        gen CCS_`j' = 0
        replace CCS_`j' = 1 if CCS_`i'==1 & abs(F`j'.treat)!=1
    }
    gen CCS_m1 = CCS_0
    forval j = 2/`pre' {
        local i = `j'-1
        gen CCS_m`j' = 0
        replace CCS_m`j' = 1 if CCS_m`i'==1 & L.CCS_m`i'==1
    }
end

quietly authors_ccs `L' `post_window' `pre_window'
local clean CCS_`post_window'==1 & CCS_m`pre_window'==1

local ctrl_heatwave i.hotwinter_2C i.hotspring_2C i.hotautumn_2C
local ctrl_floods
local ctrl_droughts

/*==================================================
              1: Clean events: reported vs. used in the regression (h = 0)
==================================================*/
* reported     all clean events 1995-2022 (paper: 275 / 316 / 326)
* 1995_98      clean events in 1995-1998: no lagged GDP, never in regression
* singletons   only clean observation of their region; dropped by reghdfe
* no_outcome   remaining events without outcome data (residual)
* in_reg       clean events in the h = 0 regression
* controls     clean controls in the h = 0 regression
* ctrl_noclim  clean controls without any climate data

di as res _n(2) "====== 1  CLEAN EVENTS: REPORTED VS. USED IN THE REGRESSION ======"

matrix CE = J(3, 7, .)
local r 0
foreach z in heatwave floods droughts {
    local ++r
    local c (treat==1 & predicted_hazard_`z'==1 | treat==0) & `clean'

    qui count if treat==1 & predicted_hazard_`z'==1 & `clean'
    local nrep = r(N)
    qui count if treat==1 & predicted_hazard_`z'==1 & `clean' & year < 1999
    local n9598 = r(N)

    qui reghdfe D0output treat L(1/4).output `ctrl_`z'' if `c', absorb(year Territory_ID) keepsingletons
    qui count if e(sample) & treat==1
    local nkeep = r(N)

    qui reghdfe D0output treat L(1/4).output `ctrl_`z'' if `c', absorb(year Territory_ID)
    qui count if e(sample) & treat==1
    local nreg = r(N)
    qui count if e(sample) & treat==0
    local nctrl = r(N)

    di as res _n "`z': clean controls without climate data, by region"
    tab Territory_ID if e(sample) & treat==0 & missing(hotsummer_2C)

    qui count if e(sample) & treat==0 & missing(hotsummer_2C)
    local nnoclim = r(N)

    matrix CE[`r', 1] = (`nrep', `n9598', `nkeep'-`nreg', `nrep'-`n9598'-`nkeep', `nreg', `nctrl', `nnoclim')
}
matrix rownames CE = heatwave floods droughts
matrix colnames CE = reported 1995_98 singletons no_outcome in_reg controls ctrl_noclim
matlist CE, format(%9.0f)

/*==================================================
              2: Pre-trend coefficient (authors' specification)
==================================================*/
* Zero by construction:
* Dm2output = y(t-2) - y(t-1) is an exact linear combination of the controls
* y(t-1) and y(t-2): perfect fit (R2 = 1), coefficient and SE ~ 0.

di as res _n(2) "====== 2  PRE-TREND COEFFICIENT, AUTHORS' SPECIFICATION ======"

foreach z in heatwave floods droughts {
    local c (treat==1 & predicted_hazard_`z'==1 | treat==0) & `clean'
    qui reghdfe Dm2output treat L(1/4).output `ctrl_`z'' if `c', ///
        absorb(year Territory_ID) vce(cluster Territory_ID)
    di as txt %10s "`z'" "   b = " %10.2e _b[treat] "   se = " %10.2e _se[treat] "   R2 = " %6.4f e(r2)
}

/*==================================================
              3: Sample: regions without climate data, gaps in the panel
==================================================*/

di as res _n(2) "====== 3  SAMPLE ======"

* regions without any climate data (kept by authors' merge, all hazards = 0)
egen byte _noclim = min(missing(hotsummer_2C)), by(ID_var)
egen byte _tag = tag(ID_var)
di as txt _n "Regions without any climate data:"
count if _tag & _noclim
tab Territory_ID if _tag & _noclim

* region-years missing from the panel (gaps): year before gap, missing years
sort ID_var year
by ID_var: gen _gap = year[_n+1] - year - 1 if _n < _N
di as txt _n "Gaps in the panel (year before the gap, number of missing years):"
list Territory_ID year _gap if _gap > 0 & !missing(_gap), noobs
drop _noclim _tag _gap
sort ID_var year

/*==================================================
              4: Pooled indicators: persistence, hot regions
==================================================*/
* P_e / P_noe  P(event in t | event / no event in t-1), region-years with climate data
* hot_all      share of all events in the hot climate tercile
* hot_clean    share of clean events (authors' rule) in the hot climate tercile

di as res _n(2) "====== 4  POOLED INDICATORS (AUTHORS' DATA) ======"

xtset ID_var year
gen byte _clim = !missing(hotsummer_2C)
matrix PI = J(3, 4, .)
local r 0
foreach z in floods droughts heatwave {
    local ++r
    local v predicted_hazard_`z'
    qui sum `v' if _clim & L._clim==1 & L.`v'==1
    local pe = r(mean)
    qui sum `v' if _clim & L._clim==1 & L.`v'==0
    local pn = r(mean)
    qui count if `v'==1 & _clim
    local ne = r(N)
    qui count if `v'==1 & _clim & Baseline_climate==3
    local hot = r(N)/`ne'
    qui count if treat==1 & `v'==1 & `clean'
    local nc = r(N)
    qui count if treat==1 & `v'==1 & `clean' & Baseline_climate==3
    local hotc = r(N)/`nc'
    matrix PI[`r', 1] = (`pe', `pn', `hot', `hotc')
}
matrix rownames PI = floods droughts heatwave
matrix colnames PI = P_e P_noe hot_all hot_clean
matlist PI, format(%8.3f)
drop _clim

/*==================================================
              5: Figure 3: heatwave thresholds, authors' code vs.
                 rebuilt clean controls
==================================================*/
* original: treatment redefined, clean-control flags still from 2 C events
*           (exactly as in main_analysis.do, lines 426-595)
* fixed:    flags rebuilt from the redefined treatment (authors' own loop)

di as res _n(2) "====== 5  FIGURE 3: THRESHOLDS, ORIGINAL VS. REBUILT CLEAN CONTROLS ======"

foreach thr in 175 225 {
    local fig = cond("`thr'" == "175", "3a", "3b")
    local ctrl i.hotwinter_`thr'C i.hotspring_`thr'C i.hotautumn_`thr'C
    foreach ver in original fixed {
        preserve

        replace predicted_hazard_heatwave = (hotsummer_`thr'C == 1)
        replace treat = (predicted_hazard_droughts==1 | predicted_hazard_floods==1 | predicted_hazard_heatwave==1)
        if "`ver'" == "fixed" quietly authors_ccs `L' `post_window' `pre_window'
        local c (treat==1 & predicted_hazard_heatwave==1 | treat==0) & CCS_`post_window'==1 & CCS_m`pre_window'==1

        foreach v in b u d u68 d68 {
            gen `v' = 0
        }
        matrix R = J(`post_window' + 2, 4, .)
        local rn

        * pre-period as in the paper (zero by construction), then h = 0 ... 4
        local row 0
        foreach h in -2 0 1 2 3 4 {
            local ++row
            if `h' < 0 local y Dm2output
            else       local y D`h'output
            qui reghdfe `y' treat L(1/4).output `ctrl' if `c', ///
                absorb(year Territory_ID) vce(cluster Territory_ID)
            qui replace b   = _b[treat]                    if t == `h'
            qui replace u   = _b[treat] + 1.645*_se[treat] if t == `h'
            qui replace d   = _b[treat] - 1.645*_se[treat] if t == `h'
            qui replace u68 = _b[treat] + _se[treat]       if t == `h'
            qui replace d68 = _b[treat] - _se[treat]       if t == `h'
            matrix R[`row', 1] = (_b[treat], _se[treat], 2*ttail(e(df_r), abs(_b[treat]/_se[treat])), e(N))
            if `h' < 0 local rn `rn' pre2
            else       local rn `rn' h`h'
        }
        matrix rownames R = `rn'
        matrix colnames R = b se p N
        di as res _n "Threshold `thr' (`ver')"
        matlist R, format(%9.3f)

        graph twoway ///
            (rarea d68 u68 t, fcolor(red%15) lcolor(red%0)) ///
            (rarea d u t, fcolor(red%10) lcolor(red%0)) ///
            (line b t, lcolor(navy)), ///
            yline(0, lcolor(black)) xline(0, lcolor(red)) ///
            xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
            graphregion(color(white)) plotregion(color(white)) ///
            xtitle("years since event", size(medium)) ///
            legend(order(3 "Heatwaves" 1 "68% confidence interval" 2 "90% confidence interval") ///
                size(medium) pos(6) rows(2) col(1))
        local suffix = cond("`ver'" == "fixed", "_fixed", "")
        graph export "$output/authors/Figure_`fig'`suffix'.png", replace

        restore
    }
}

/*==================================================
              6: Floods and droughts: with vs. without the regions
                 without climate data
==================================================*/
* all           authors' sample (Figures 4 and 5, output)
* climate_only  same, but without the 14 regions without any climate data

di as res _n(2) "====== 6  CONTROLS WITHOUT CLIMATE DATA: EFFECT ON THE ESTIMATES ======"

foreach z in floods droughts {
    * figure number, colours and legend label as in authors' Figures 4 and 5
    if "`z'" == "droughts" {
        local fig 4
        local f68 orange%15
        local f90 orange%10
        local lab Drought
    }
    else {
        local fig 5
        local f68 navy%30
        local f90 navy%10
        local lab Floods
    }

    foreach ver in all climate_only {
        preserve
        local c (treat==1 & predicted_hazard_`z'==1 | treat==0) & `clean'
        if "`ver'" == "climate_only" local c `c' & !missing(hotsummer_2C)

        foreach v in b u d u68 d68 {
            gen `v' = 0
        }
        matrix R = J(`post_window' + 2, 4, .)
        local rn
        local row 0

        * pre-period as in paper (zero by construction), then h = 0 ... 4
        foreach h in -2 0 1 2 3 4 {
            local ++row
            if `h' < 0 local y Dm2output
            else       local y D`h'output
            qui reghdfe `y' treat L(1/4).output if `c', ///
                absorb(year Territory_ID) vce(cluster Territory_ID)
            qui replace b   = _b[treat]                    if t == `h'
            qui replace u   = _b[treat] + 1.645*_se[treat] if t == `h'
            qui replace d   = _b[treat] - 1.645*_se[treat] if t == `h'
            qui replace u68 = _b[treat] + _se[treat]       if t == `h'
            qui replace d68 = _b[treat] - _se[treat]       if t == `h'
            matrix R[`row', 1] = (_b[treat], _se[treat], 2*ttail(e(df_r), abs(_b[treat]/_se[treat])), e(N))
            if `h' < 0 local rn `rn' pre2
            else       local rn `rn' h`h'
        }
        matrix rownames R = `rn'
        matrix colnames R = b se p N
        di as res _n "`z' (`ver')"
        matlist R, format(%9.3f)

        graph twoway ///
            (rarea d68 u68 t, fcolor(`f68') lcolor(navy%0)) ///
            (rarea d u t, fcolor(`f90') lcolor(navy%0)) ///
            (line b t, lcolor(navy)), ///
            yline(0, lcolor(black)) xline(0, lcolor(red)) ///
            xlabel(-2(1)4, nogrid labsize(medlarge)) ylabel(, nogrid) ///
            graphregion(color(white)) plotregion(color(white)) ///
            xtitle("years since event", size(medium)) ///
            legend(order(3 "`lab'" 1 "68% confidence interval" 2 "90% confidence interval") ///
                size(medium) pos(6) rows(2) col(1))
        local suffix = cond("`ver'" == "climate_only", "_climonly", "")
        graph export "$output/authors/Figure_`fig'_output`suffix'.png", replace

        restore
    }
}

/*==================================================
              7: Regions whose events are used (map in 06b_maps.do)
==================================================*/
* per region and hazard: 
*	2 = at least one clean event used in the h = 0 regression; 
*	1 = clean event(s), but none used (1995-1998, singleton or no outcome); *	0 = no clean event

* marks the events, creates two dummies at the region-year level
foreach z in floods droughts {
    local c (treat==1 & predicted_hazard_`z'==1 | treat==0) & `clean'
    qui reghdfe D0output treat L(1/4).output if `c', absorb(year Territory_ID) // rerun same h=0 regression as section 1
    gen byte used_`z'  = e(sample) & treat==1 //clean event inside estimation sample
    gen byte clean_`z' = treat==1 & predicted_hazard_`z'==1 & `clean' //clean event at all, whether used or not
}

* check that the samples match (event counts should equal in_req)
count if used_floods      // should be 171, as in section 1
count if used_droughts    // should be 90

* collapses to regions, each dummy now means "this region has as least one such event in 1995-2022"
preserve
collapse (max) used_* clean_*, by(Territory_ID)

* assigns a category per region:
label define cat 0 "no clean event" 1 "clean event(s), none used" 2 "event used in regression"
foreach z in floods droughts {
    gen byte cat_`z' = 2*used_`z' + (clean_`z' & !used_`z')
    label values cat_`z' cat
    tab cat_`z'
}
keep Territory_ID cat_*
rename Territory_ID NUTS_ID
save "$robust/maps/used_events.dta", replace
restore

/*==================================================
              8: Inference on the authors' sample
==================================================*/
* 8.1 How many independent shocks identify the effects? Clean events in the
*    h = 0 regression by year and country. If they come from few years or
*    countries, clustering by NUTS3 treats correlated events as independent,
*    and a wild bootstrap by country rests on few treated clusters.
* 8.2 p-values at h = 0 ... 4 under
*    NUTS3 clusters (paper) | country clusters, t(G-1) | wild bootstrap by
*    country | country x year FE (coefficient and NUTS2-clustered p-value)

di as res _n(2) "====== 8  INFERENCE ON THE AUTHORS' SAMPLE ======"

capture which boottest
if _rc ssc install boottest, replace
local reps 999

quietly authors_ccs `L' `post_window' `pre_window'
capture drop ctry ctry_id
gen ctry = substr(Territory_ID, 1, 2)
egen ctry_id = group(ctry)
capture drop nuts2 nuts2_id
gen nuts2 = substr(Territory_ID, 1, 4)
egen nuts2_id = group(nuts2)

*----------8.1: Distribution of the clean events
matrix IN = J(3, 7, .)
local r 0
foreach z in heatwave floods droughts {
    local ++r
    local c (treat==1 & predicted_hazard_`z'==1 | treat==0) & `clean'
    qui reghdfe D0output treat L(1/4).output `ctrl_`z'' if `c', absorb(year Territory_ID)
    capture drop _ev _t _ny _nc
    gen _ev = e(sample) & treat==1

    qui count if _ev
    local n = r(N)
    egen _t = tag(year) if _ev
    qui count if _t == 1
    local ny = r(N)
    drop _t
    egen _t = tag(ctry) if _ev
    qui count if _t == 1
    local nc = r(N)
    drop _t
    egen _t = tag(ctry year) if _ev
    qui count if _t == 1
    local ncy = r(N)
    drop _t
    egen _t = tag(ctry) if e(sample)          // countries in the whole sample (G)
    qui count if _t == 1
    local G = r(N)
    drop _t

    egen _ny = total(_ev), by(year)           // events in the largest year
    qui sum _ny
    local topy = r(max) / `n'
    egen _nc = total(_ev), by(ctry)           // events in the largest country
    qui sum _nc
    local topc = r(max) / `n'

    matrix IN[`r', 1] = (`n', `ny', `nc', `ncy', `topy', `topc', `G')

    di as res _n "`z': clean events in the h = 0 regression by year and country"
    tab year if _ev
    tab ctry if _ev, sort
    drop _ev _ny _nc
}
matrix rownames IN = heatwave floods droughts
matrix colnames IN = events years countries ctry_years top_year top_ctry G
matlist IN, format(%9.2f)

*----------8.2: p-values under alternative inference
foreach z in heatwave floods droughts {
    local c (treat==1 & predicted_hazard_`z'==1 | treat==0) & `clean'
    matrix P = J(`post_window' + 1, 6, .)
    local rn
    forvalues h = 0/`post_window' {
        local row = `h' + 1
        local rn `rn' h`h'
        local X treat L(1/4).output `ctrl_`z''

        * paper: NUTS3 clusters
        qui reghdfe D`h'output `X' if `c', absorb(year Territory_ID) vce(cluster Territory_ID)
        matrix P[`row', 1] = _b[treat]
        matrix P[`row', 2] = 2*ttail(e(df_r), abs(_b[treat]/_se[treat]))

        * country clusters; reghdfe uses t(G-1) critical values
        qui reghdfe D`h'output `X' if `c', absorb(year Territory_ID) vce(cluster ctry_id)
        matrix P[`row', 3] = 2*ttail(e(df_r), abs(_b[treat]/_se[treat]))

        * wild cluster bootstrap by country (areg: boottest fails after reghdfe)
        qui areg D`h'output `X' i.year if `c', absorb(Territory_ID) vce(cluster ctry_id)
        capture qui boottest treat, reps(`reps') weighttype(webb) nograph seed(12345)
        if !_rc matrix P[`row', 4] = r(p)

        * country x year FE: compares regions within the same country and year
        capture qui reghdfe D`h'output `X' if `c', ///
            absorb(Territory_ID ctry_id#year) vce(cluster nuts2_id)
        if !_rc & _se[treat] > 0 {
            matrix P[`row', 5] = _b[treat]
            matrix P[`row', 6] = 2*ttail(e(df_r), abs(_b[treat]/_se[treat]))
        }
    }
    matrix rownames P = `rn'
    matrix colnames P = b p_nuts3 p_ctry p_wild b_cxy p_cxy
    di as res _n "`z': output, authors' sample"
    matlist P, format(%9.3f)
}

*----------8.3: Save the paper's estimates for the final figure (08)
* Paper specification on the authors' data: year FE, NUTS3 clusters, 90% CI.
* Also heatwaves by baseline climate (Figure 2), for the appendix figure.
capture postclose paper
postfile paper str10 hazard int h double(b se lo hi) ///
    using "$output/authors/paper_irf.dta", replace
foreach z in heatwave floods droughts {
    local c (treat==1 & predicted_hazard_`z'==1 | treat==0) & `clean'
    forvalues h = 0/`post_window' {
        qui reghdfe D`h'output treat L(1/4).output `ctrl_`z'' if `c', ///
            absorb(year Territory_ID) vce(cluster Territory_ID)
        post paper ("`z'") (`h') (_b[treat]) (_se[treat]) ///
            (_b[treat] - 1.645*_se[treat]) (_b[treat] + 1.645*_se[treat])
    }
}
* heatwaves by baseline climate (Figure 2 of the paper): hw_cold, hw_temp, hw_hot
local cname1 hw_cold
local cname2 hw_temp
local cname3 hw_hot
forvalues k = 1/3 {
    local c (treat==1 & predicted_hazard_heatwave==1 | treat==0) & `clean' & Baseline_climate==`k'
    forvalues h = 0/`post_window' {
        qui reghdfe D`h'output treat L(1/4).output `ctrl_heatwave' if `c', ///
            absorb(year Territory_ID) vce(cluster Territory_ID)
        post paper ("`cname`k''") (`h') (_b[treat]) (_se[treat]) ///
            (_b[treat] - 1.645*_se[treat]) (_b[treat] + 1.645*_se[treat])
    }
}
postclose paper


/*==================================================
              9: Income groups: authors' terciles vs fixed terciles
                 per region (Figure 6)
==================================================*/
* authors: xtile over all region-years (prepare_data.do, line 390), so the
*          groups drift with GDP growth and depend on GDP in the event year
* fixed:   terciles of each region's average GDP per capita in 1995-1999

di as res _n(2) "====== 9  INCOME GROUPS: AUTHORS' VS FIXED PER REGION ======"

confirm variable gdp_per_capita
quietly authors_ccs `L' `post_window' `pre_window'

*----------9.1: Fixed groups
capture drop gdppc_9599 Income_group_fixed
egen gdppc_9599 = mean(cond(inrange(year, 1995, 1999), gdp_per_capita, .)), by(Territory_ID)
egen byte _tag = tag(Territory_ID) if !missing(gdppc_9599)
xtile _grp = gdppc_9599 if _tag == 1, n(3)
egen Income_group_fixed = max(_grp), by(Territory_ID)
drop _tag _grp

*----------9.2: Descriptives for the text
egen _min = min(Income_group), by(Territory_ID)
egen _max = max(Income_group), by(Territory_ID)
egen byte _tag = tag(Territory_ID)
count if _tag & !missing(_min)                   // regions with a group
count if _tag & _min != _max & !missing(_min)    // regions that switch group
tab year Income_group if inlist(year, 1995, 2008, 2022), row
tab Income_group Income_group_fixed, row
drop _min _max _tag

*----------9.3: IRFs: output by hazard and income group, rolling vs fixed
* rolling: authors' terciles over all region-years (Income_group)
* fixed:   terciles of each region's average GDP per capita in 1995-1999
* Same specification as the paper (NUTS3 clusters, 90% CIs); h = -1 is the
* reference year with coefficient 0.

tempfile irf
capture postclose irf
postfile irf str10 hazard byte group str7 version int h double(b se N) using `irf'

foreach z in heatwave floods droughts {
    local c (treat==1 & predicted_hazard_`z'==1 | treat==0) & `clean'
    foreach g in 1 2 3 {
        foreach ver in rolling fixed {
            local gv = cond("`ver'" == "rolling", "Income_group", "Income_group_fixed")
            post irf ("`z'") (`g') ("`ver'") (-1) (0) (0) (.)      // reference year
            forvalues h = 0/`post_window' {
                capture qui reghdfe D`h'output treat L(1/4).output `ctrl_`z'' ///
                    if `c' & `gv' == `g', absorb(year Territory_ID) vce(cluster Territory_ID)
                if !_rc & _se[treat] > 0 {
                    post irf ("`z'") (`g') ("`ver'") (`h') (_b[treat]) (_se[treat]) (e(N))
                }
                else {
                    post irf ("`z'") (`g') ("`ver'") (`h') (.) (.) (.)
                }
            }
        }
    }
}
postclose irf

preserve
use `irf', clear
gen lo = b - 1.645*se
gen hi = b + 1.645*se
gen x  = h + cond(version == "rolling", -0.1, 0.1)   // offset so CIs don't overlap

* table for the log
gen p = 2*normal(-abs(b/se)) if h >= 0
reshape wide b se lo hi x p N, i(hazard group h) j(version) string
sort hazard group h
list hazard group h brolling prolling Nrolling bfixed pfixed Nfixed if h >= 0, ///
    sepby(hazard group) noobs abbreviate(10)
reshape long
sort hazard group version h

* one panel per hazard and income group
local names
foreach z in heatwave floods droughts {
    local Z = proper("`z'")
    foreach g in 1 2 3 {
        local t : word `g' of "low income" "middle income" "high income"
        local cnd hazard == "`z'" & group == `g'
        twoway (rcap lo hi x if `cnd' & version == "rolling", lcolor(gs10)) ///
               (connected b x if `cnd' & version == "rolling", lcolor(gs10) mcolor(gs10) msize(small)) ///
               (rcap lo hi x if `cnd' & version == "fixed", lcolor(navy)) ///
               (connected b x if `cnd' & version == "fixed", lcolor(navy) mcolor(navy) msize(small)), ///
            yline(0, lcolor(gs8)) xline(0, lcolor(red) lpattern(dash)) ///
            xlabel(-1(1)`post_window') xtitle("years since event", size(small)) ytitle("") ///
            title("`Z', `t'", size(medsmall)) legend(off) ///
            graphregion(color(white)) name(p_`z'_`g', replace) nodraw
        local names `names' p_`z'_`g'
    }
}
graph combine `names', cols(3) graphregion(color(white)) xsize(12) ysize(10) ///
    note("Grey: rolling income groups (authors). Navy: fixed groups (average GDP per capita 1995-1999). 90% confidence intervals.", size(vsmall))
graph export "$output/authors/Figure_6_income_groups.png", replace width(2400)

* paper's Figure 6 covers floods only: one row for the comment
graph combine p_floods_1 p_floods_2 p_floods_3, cols(3) graphregion(color(white)) ///
    xsize(12) ysize(4) ycommon ///
    note("Grey: rolling income groups (authors). Navy: fixed groups (average GDP per capita 1995-1999). 90% confidence intervals.", size(small))
graph export "$output/authors/Figure_6_floods_income.png", replace width(2400)
restore

log close
exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. Runs on the authors' data, not on Final_data_AV.dta from 01, so the
   checks show what the paper's own sample contains.
2. Run from 00_master.do, which sets $repo, $robust and $output.


Version Control:
01  22 Dec 2026  first complete version
