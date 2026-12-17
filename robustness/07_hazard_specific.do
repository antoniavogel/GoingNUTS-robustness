*******************************************************************************
*  07_hazard_specific.do  -  LP-DiD with hazard-specific clean controls
*
*  The paper requires a window without ANY event (heatwave, flood or drought)
*  from t-5 to t+4. With a correctly standardised SPI, floods and droughts each
*  hit about 24% of region-years, so almost no clean region-years remain and
*  the regional estimates cannot be computed (06_spi_comparison.do, part B).
*
*  Here the window only excludes events of the SAME hazard. The other two
*  hazards enter as controls: year t, lags 1-4 and, after the event, leads
*  1..h (weather is exogenous, so controlling for later weather of another
*  type does not bias the effect; it keeps other shocks out of the estimate).
*
*  Definitions:  P = pooled SPI (authors)
*                R = regional SPI (region x calendar month / quarter, 1991-2020)
*                S = regional SPI, droughts on meteorological seasons
*  Heatwaves are the same in all versions; only the other-hazard controls and
*  hence the samples differ.
*  Outcome:      output only (100 x log GDP)
*  Methods:      NUTS3 clustering (paper), country x year FE (NUTS2
*                clustering), wild cluster bootstrap by country
*
*  Output: $output/07_hazard_specific.log, $output/spi/hazard_specific.dta/.csv,
*          graphs $output/spi/H1_*.png
*******************************************************************************

capture log close
log using "$output/07_hazard_specific.log", replace text

include "$robust/03_setup.do"


*******************************************************************************
* Setup: hazard indicators and hazard-specific clean-control flags
*******************************************************************************

gen P_heatwave = hz_heatwave
gen P_floods   = hz_floods
gen P_droughts = hz_droughts

gen R_heatwave = hz_heatwave
gen R_floods   = (flood_event_max3days_reg == 1)
gen R_droughts = (drought_event_reg == 1)

gen S_heatwave = hz_heatwave
gen S_floods   = R_floods
gen S_droughts = (drought_event_reg_seas == 1)

local vers_heatwave P R
local vers_floods   P R
local vers_droughts P R S
local name_P pooled
local name_R regional
local name_S seasonal

* Same window rule as the paper (make_ccs), but built from the hazard itself:
* C<v>_<z>_4 == 1 & C<v>_<z>_m2 == 1  <=>  no event of hazard z (definition v)
* in t-5 ... t-1 and t+1 ... t+4. Year t itself: 1 = treated, 0 = control.
foreach z of local hazards {
    foreach v of local vers_`z' {
        make_ccs `L' `post_window' `pre_window' `v'_`z' C`v'_`z'
        local c`v'_`z' C`v'_`z'_`post_window'==1 & C`v'_`z'_m`pre_window'==1 & insample
    }
}
sort ID_var year


*******************************************************************************
* A  Size of the clean samples
*******************************************************************************

di as res _n "Clean treated and clean control region-years (output observed in t-1 and t)"
di as txt %10s "hazard" %10s "version" %10s "treated" %10s "controls" %12s "hot treated"
foreach z of local hazards {
    foreach v of local vers_`z' {
        qui count if `c`v'_`z'' & `v'_`z'==1 & !missing(D0output)
        local nt = r(N)
        qui count if `c`v'_`z'' & `v'_`z'==1 & !missing(D0output) & Baseline_climate == 3
        local nh = r(N)
        qui count if `c`v'_`z'' & `v'_`z'==0 & !missing(D0output)
        di as txt %10s "`z'" %10s "`name_`v''" %10.0f `nt' %10.0f r(N) %12.2f `nh'/`nt'
    }
}


*******************************************************************************
* B  Estimates (output only)
*******************************************************************************
* For each hazard z and SPI version v, horizons h = -2, 0, ..., 4 (h = -1 is
* the reference year), three ways of inference:
*   NUTS3              year FE, SEs clustered by NUTS3 region (paper)
*   Country x year FE  country-by-year FE, SEs clustered by NUTS2 region
*   Wild bootstrap     year FE, wild cluster bootstrap by country (p-value, 90% CI)

di as res _n(2) "======================  B: ESTIMATES  ======================"

capture postclose results
* same columns as post_b in 03_setup.do (dv is always "output" here)
postfile results str8 block str24 method str14 dv str10 hazard int h ///
    double(b se lo hi) long N double p using "$output/spi/hazard_specific.dta", replace

foreach z of local hazards {
    local others : list hazards - z
    foreach v of local vers_`z' {
        local c  `c`v'_`z''           // clean sample of hazard z, version v
        local tv `v'_`z'              // treatment dummy
        local bl `name_`v''           // pooled / regional / seasonal
        di as txt "B: `z' -> output (`bl')"

        forvalues h = -`pre_window'/`post_window' {
            if `h' == -1 continue
            lp_vars output `h'        // returns `y' and the lag controls `lags'

            * other hazards (same definition): year t and lags 1-4,
            * after the event also leads 1..h
            local oth
            foreach w of local others {
                local oth `oth' L(0/4).`v'_`w'
                if `h' >= 1 local oth `oth' F(1/`h').`v'_`w'
            }
            local X `tv' `lags' `oth' `ctrl_`z''

            * (1) NUTS3 clustering (paper)
            capture qui reghdfe `y' `X' if `c', absorb(year ID_var) vce(cluster ID_var)
            if !_rc post_b `bl' "NUTS3" output `z' `h' `tv'

            * (2) country x year FE, NUTS2 clustering
            capture qui reghdfe `y' `X' if `c', absorb(ctry_year ID_var) vce(cluster nuts2_id)
            if !_rc post_b `bl' "Country x year FE" output `z' `h' `tv'

            * (3) wild cluster bootstrap by country (areg: boottest fails after reghdfe)
            capture qui areg `y' `X' i.year if `c', absorb(ID_var) vce(cluster ctry_id)
            if !_rc {
                local bb = _b[`tv']
                local NN = e(N)
                capture qui boottest `tv', reps(`reps') level(90) weighttype(webb) nograph seed(12345)
                if !_rc {
                    local pb  = r(p)
                    local lob = .
                    local hib = .
                    capture matrix CI = r(CI)          // 90% CI; several rows if disjoint
                    if !_rc {
                        local lob = CI[1, 1]
                        local hib = CI[rowsof(CI), 2]
                    }
                    post results ("`bl'") ("Wild bootstrap") ("output") ("`z'") (`h') ///
                        (`bb') (.) (`lob') (`hib') (`NN') (`pb')
                }
            }
        }
    }
}
* ---- B2 Authors' design on the corrected data --------------------------------
* Treatment `treat' and sample `cond_z' from 03_setup.do: all-hazard clean
* controls with the pooled SPI, as in the paper, but with the full event history,
* without the regions lacking climate data and with the coding issues fixed.
* Only inference changes relative to 02:
*   (a) year FE, wild cluster bootstrap by country (90% CI)
*   (b) country x year FE, NUTS2 clustering
* h = -2 uses shifted lag controls, so the pre-trend test is informative.
foreach z of local hazards {
    di as txt "B2: `z' -> output (authors' design, corrected data)"
    forvalues h = -`pre_window'/`post_window' {
        if `h' == -1 continue
        lp_vars output `h'
        local X treat `lags' `ctrl_`z''
        local c `cond_`z''

        * (b) country x year FE, NUTS2 clustering
        capture qui reghdfe `y' `X' if `c', ///
                    absorb(ctry_year ID_var) vce(cluster nuts2_id)
        if !_rc post_b authors "Country x year FE" output `z' `h' treat

        * (a) year FE, wild cluster bootstrap by country
        capture qui areg `y' `X' i.year if `c', ///
                    absorb(ID_var) vce(cluster ctry_id)
        if !_rc {
            local bb = _b[treat]
            local NN = e(N)
            capture qui boottest treat, reps(`reps') level(90) weighttype(webb) nograph seed(12345)
            if !_rc {
                local pb  = r(p)
                local lob = .
                local hib = .
                capture matrix CI = r(CI)
                if !_rc {
                    local lob = CI[1, 1]
                    local hib = CI[rowsof(CI), 2]
                }
                post results ("authors") ("Wild bootstrap") ("output") ("`z'") (`h') ///
                    (`bb') (.) (`lob') (`hib') (`NN') (`pb')
            }
        }
    }
}

* ---- B3 Heatwaves by baseline climate (cold / temperate / hot) --------------
* Heatwave effects separately for the authors' three baseline climate groups
* (Baseline_climate 1 cold, 2 temperate, 3 hot), as in Figure 2 of the paper:
* terciles of the regions' mean summer (JJA) temperature 1991-2020, fixed over
* time. Treated and controls come from the same group. Two designs:
*   block "authors"   authors' design on the corrected data (as B2)
*   block "regional"  hazard-specific design, regional-SPI flood and drought
*                     controls (as B)
* Stored as hazard hw_cold / hw_temp / hw_hot. The "regional" estimates are
* also used for the summer-2026 projections (cost package, 01a and 04), and
* both blocks for the appendix figure by baseline climate (08).
local cname1 hw_cold
local cname2 hw_temp
local cname3 hw_hot
* number of clean heatwaves per group (h = 0, output observed)
di as res _n "Clean heatwaves by baseline climate (treated / controls)"
forvalues k = 1/3 {
    qui count if `cond_heatwave' & Baseline_climate == `k' & treat == 1 & !missing(D0output)
    local na = r(N)
    qui count if `cond_heatwave' & Baseline_climate == `k' & treat == 0 & !missing(D0output)
    local nac = r(N)
    qui count if `cR_heatwave' & Baseline_climate == `k' & R_heatwave == 1 & !missing(D0output)
    local nr = r(N)
    qui count if `cR_heatwave' & Baseline_climate == `k' & R_heatwave == 0 & !missing(D0output)
    di as txt "`cname`k'':  authors' design `na' / `nac'   hazard-specific `nr' / `r(N)'"
}

forvalues k = 1/3 {
    * ---- (i) authors' design on the corrected data (as B2) ----
    local c `cond_heatwave' & Baseline_climate == `k'
    di as txt "B3: heatwave -> output, authors' design, Baseline_climate = `k'"
    forvalues h = -`pre_window'/`post_window' {
        if `h' == -1 continue
        lp_vars output `h'
        local X treat `lags' `ctrl_heatwave'

        capture qui reghdfe `y' `X' if `c', absorb(ctry_year ID_var) vce(cluster nuts2_id)
        if !_rc post_b authors "Country x year FE" output `cname`k'' `h' treat

        capture qui areg `y' `X' i.year if `c', absorb(ID_var) vce(cluster ctry_id)
        if !_rc {
            local bb = _b[treat]
            local NN = e(N)
            capture qui boottest treat, reps(`reps') level(90) weighttype(webb) nograph seed(12345)
            if !_rc {
                local pb  = r(p)
                local lob = .
                local hib = .
                capture matrix CI = r(CI)
                if !_rc {
                    local lob = CI[1, 1]
                    local hib = CI[rowsof(CI), 2]
                }
                post results ("authors") ("Wild bootstrap") ("output") ("`cname`k''") (`h') ///
                    (`bb') (.) (`lob') (`hib') (`NN') (`pb')
            }
        }
    }

    * ---- (ii) hazard-specific design, regional SPI (as B) ----
    local c `cR_heatwave' & Baseline_climate == `k'
    di as txt "B3: heatwave -> output, hazard-specific design, Baseline_climate = `k'"
    forvalues h = -`pre_window'/`post_window' {
        if `h' == -1 continue
        lp_vars output `h'
        local oth
        foreach w in floods droughts {
            local oth `oth' L(0/4).R_`w'
            if `h' >= 1 local oth `oth' F(1/`h').R_`w'
        }
        local X R_heatwave `lags' `oth' `ctrl_heatwave'

        * NUTS3 clustering (paper)
        capture qui reghdfe `y' `X' if `c', absorb(year ID_var) vce(cluster ID_var)
        if !_rc post_b regional "NUTS3" output `cname`k'' `h' R_heatwave

        * country x year FE, NUTS2 clustering
        capture qui reghdfe `y' `X' if `c', absorb(ctry_year ID_var) vce(cluster nuts2_id)
        if !_rc post_b regional "Country x year FE" output `cname`k'' `h' R_heatwave

        * year FE, wild cluster bootstrap by country (90% CI)
        capture qui areg `y' `X' i.year if `c', absorb(ID_var) vce(cluster ctry_id)
        if !_rc {
            local bb = _b[R_heatwave]
            local NN = e(N)
            capture qui boottest R_heatwave, reps(`reps') level(90) weighttype(webb) nograph seed(12345)
            if !_rc {
                local pb  = r(p)
                local lob = .
                local hib = .
                capture matrix CI = r(CI)
                if !_rc {
                    local lob = CI[1, 1]
                    local hib = CI[rowsof(CI), 2]
                }
                post results ("regional") ("Wild bootstrap") ("output") ("`cname`k''") (`h') ///
                    (`bb') (.) (`lob') (`hib') (`NN') (`pb')
            }
        }
    }
}

postclose results


*******************************************************************************
* C  Table and graphs
*******************************************************************************

use "$output/spi/hazard_specific.dta", clear
export delimited using "$output/spi/hazard_specific.csv", replace

* ---- C1 Table: one row per version and horizon ------------------------------
foreach z of local hazards {
    di as res _n "`z' -> output, hazard-specific clean controls"
    preserve
    keep if hazard == "`z'" & block != "authors"
    gen str2 m = cond(method == "NUTS3", "n3", cond(method == "Country x year FE", "cy", "wb"))
    keep block h m b p N
    reshape wide b p N, i(block h) j(m) string
    keep block h Nn3 bn3 pn3 pwb bcy pcy
    order block h Nn3 bn3 pn3 pwb bcy pcy
    format bn3 bcy %7.2f
    format pn3 pwb pcy %6.3f
    list, sepby(block) noobs abbreviate(12)
    restore
}

* authors' design on the corrected data (B2)
di as res _n "Authors' design on the corrected data"
sort hazard method h
list hazard method h b lo hi p N if block == "authors" & inlist(hazard, "heatwave", "floods", "droughts"), ///
    sepby(hazard method) noobs abbreviate(10)

* heatwaves by baseline climate (B3)
di as res _n "Heatwaves by baseline climate (authors' design and hazard-specific design)"
sort block hazard method h
list block hazard method h b lo hi p N if inlist(hazard, "hw_cold", "hw_temp", "hw_hot"), ///
    sepby(block hazard method) noobs abbreviate(10)

* ---- C2 Graphs: versions side by side, 90% CIs -------------------------------
* add the reference year t = -1 with coefficient 0
preserve
keep block method hazard
duplicates drop
gen h = -1
foreach v in b se lo hi {
    gen double `v' = 0
}
tempfile ref
save `ref'
restore
append using `ref'
gen xpos = h + cond(block == "pooled", -0.1, cond(block == "regional", 0, 0.1))
sort block hazard method h

foreach z of local hazards {
    foreach m in "NUTS3" "Country x year FE" {
        local fm = cond("`m'" == "NUTS3", "NUTS3", "cyFE")
        local cnd hazard == "`z'" & method == "`m'"
        local extra
        local leg 2 "pooled SPI (authors)" 4 "regional SPI"
        if "`z'" == "droughts" {
            local extra (rcap lo hi xpos if `cnd' & block == "seasonal", lcolor(orange)) ///
                        (connected b xpos if `cnd' & block == "seasonal", lcolor(orange) mcolor(orange) msize(small))
            local leg `leg' 6 "regional SPI, seasons"
        }
        twoway (rcap lo hi xpos if `cnd' & block == "pooled",   lcolor(gs9)) ///
               (connected b xpos if `cnd' & block == "pooled",   lcolor(gs9) mcolor(gs9) msize(small)) ///
               (rcap lo hi xpos if `cnd' & block == "regional", lcolor(navy)) ///
               (connected b xpos if `cnd' & block == "regional", lcolor(navy) mcolor(navy) msize(small)) ///
               `extra', ///
            yline(0, lcolor(gs8)) xline(0, lcolor(red) lpattern(dash)) ///
            xlabel(-`pre_window'(1)`post_window') xtitle("years since event") ///
            ytitle("100 x log difference") ///
            legend(order(`leg') rows(1) pos(6)) ///
            graphregion(color(white))
        graph export "$output/spi/H1_`z'_output_`fm'.png", replace
    }
}

log close
