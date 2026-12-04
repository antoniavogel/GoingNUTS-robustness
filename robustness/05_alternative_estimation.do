*******************************************************************************
*  05_alternative_estimation.do  -  alternative inference and specifications
*
*  2A Same point estimates, different standard errors (clustering levels,
*     Driscoll-Kraay, wild cluster bootstrap by country, Conley)
*  2B Different specifications (country x year FE, spillovers, clean windows,
*     standard LP on all observations)
*  2C Leave one event year out
*  3  Summary tables and graphs R1-R3
*
*  Output: $output/05_alternative_estimation.log,
*          $output/robustness_results.dta / .csv, graphs R1-R3
*******************************************************************************

capture log close
log using "$output/05_alternative_estimation.log", replace text

include "$robust/03_setup.do"


*******************************************************************************
* PART 2 Alternative inference and alternative estimators
*******************************************************************************

* Write results to the same folder that Part 3 reads from ($output)
di as res "Results will be written to: $output/robust/"
capture postclose results
postfile results str5 block str40 method str14 dv str10 hazard int h ///
    double(b se lo hi) long N double p using "$output/robust/robustness_results.dta", replace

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

use "$output/robust/robustness_results.dta", clear
export delimited using "$output/robust/robustness_results.csv", replace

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
        graph export "$output/robust/R1_SE_`z'_`dv'.png", replace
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
        graph export "$output/robust/R2_SPEC_`z'_`dv'.png", replace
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
        graph export "$output/robust/R3_JACK_`z'_`dv'.png", replace
    }
}

log close
