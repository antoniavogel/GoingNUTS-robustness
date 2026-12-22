/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       07_hazard_specific.do
Purpose:       LP-DiD with hazard-specific clean controls
Author:        Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  reghdfe, boottest (ssc); 03_setup.do
----------------------------------------------------
Creation Date:     17 Dec 2026
Modification Date: 22 Dec 2026
Do-file version:   01
References:        Usman, Gonzalez-Torres Fernandez and Parker (2025)
Needs:             $robust/Final_data_AV.dta (01, via 03_setup.do)
Output:            $output/07_hazard_specific.log
                   $output/spi/hazard_specific.dta / .csv (for 08)
                   $output/spi/drought_diagnostics.dta / .csv
                   $output/spi/H1_*.png
----------------------------------------------------
The paper requires a window without ANY event (heatwave, flood or drought)
from t-5 to t+4. With a correctly standardised SPI, floods and droughts each
hit about 24% of region-years, so almost no clean region-years remain and
the regional estimates cannot be computed (06a_spi_comparison.do, section 2).

Here the window only excludes events of the SAME hazard. The other two
hazards enter as controls: year t, lags 1-4 and, after the event, leads
1..h (weather is exogenous, so controlling for later weather of another
type does not bias the effect; it keeps other shocks out of the estimate).

Definitions:  P = pooled SPI (authors)
              R = regional SPI (region x calendar month / quarter, 1991-2020)
              S = regional SPI, droughts on meteorological seasons
Heatwaves are the same in all versions; only the other-hazard controls and
hence the samples differ.
Outcome:      output only (100 x log GDP)
Methods:      NUTS3 clustering (paper), country x year FE (NUTS2
              clustering), wild cluster bootstrap by country

Sections:
  1  Size of the clean samples
  2  Estimates: 2.1 hazard-specific design, 2.2 authors' design on the
     corrected data, 2.3 heatwaves by baseline climate
  3  Drought diagnostics, calendar quarters (R) vs seasons (S)
  4  Tables and graphs of section 2
==================================================*/

/*==================================================
              0: Program set up
==================================================*/
capture log close
log using "$output/07_hazard_specific.log", replace text

include "$robust/03_setup.do"

*----------0.1: Hazard indicators and hazard-specific clean-control flags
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


/*==================================================
              1: Size of the clean samples
==================================================*/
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


/*==================================================
              2: Estimates (output only)
==================================================*/
* For each hazard z and SPI version v, horizons h = -2, 0, ..., 4 (h = -1 is
* the reference year), three ways of inference:
*   NUTS3              year FE, SEs clustered by NUTS3 region (paper)
*   Country x year FE  country-by-year FE, SEs clustered by NUTS2 region
*   Wild bootstrap     year FE, wild cluster bootstrap by country (p-value, 90% CI)

di as res _n(2) "======================  2: ESTIMATES  ======================"

capture postclose results
* same columns as post_b in 03_setup.do (dv is always "output" here)
postfile results str8 block str24 method str14 dv str10 hazard int h ///
    double(b se lo hi) long N double p using "$output/spi/hazard_specific.dta", replace

*----------2.1: Hazard-specific design (pooled, regional and seasonal SPI)
foreach z of local hazards {
    local others : list hazards - z
    foreach v of local vers_`z' {
        local c  `c`v'_`z''           // clean sample of hazard z, version v
        local tv `v'_`z'              // treatment dummy
        local bl `name_`v''           // pooled / regional / seasonal
        di as txt "2.1: `z' -> output (`bl')"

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

            * (3) wild cluster bootstrap by country (areg: boottest allows only one set of absorbed fixed effects)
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

*----------2.2: Authors' design on the corrected data
* Treatment `treat' and sample `cond_z' from 03_setup.do: all-hazard clean
* controls with the pooled SPI, as in the paper, but with the full event history,
* without the regions lacking climate data and with the coding issues fixed.
* Only inference changes relative to 02a:
*   (a) year FE, wild cluster bootstrap by country (90% CI)
*   (b) country x year FE, NUTS2 clustering
* h = -2 uses shifted lag controls, so the pre-trend test is informative.
foreach z of local hazards {
    di as txt "2.2: `z' -> output (authors' design, corrected data)"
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

*----------2.3: Heatwaves by baseline climate (cold / temperate / hot)
* Heatwave effects separately for the authors' three baseline climate groups
* (Baseline_climate 1 cold, 2 temperate, 3 hot), as in Figure 2 of the paper:
* terciles of the regions' mean summer (JJA) temperature 1991-2020, fixed over
* time. Treated and controls come from the same group. Two designs:
*   block "authors"   authors' design on the corrected data (as 2.2)
*   block "regional"  hazard-specific design, regional-SPI flood and drought
*                     controls (as 2.1)
* Stored as hazard hw_cold / hw_temp / hw_hot; both blocks are used for the
* appendix figure by baseline climate in 08_corrected_figure.do.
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
    * ---- (i) authors' design on the corrected data (as 2.2) ----
    local c `cond_heatwave' & Baseline_climate == `k'
    di as txt "2.3: heatwave -> output, authors' design, Baseline_climate = `k'"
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

    * ---- (ii) hazard-specific design, regional SPI (as 2.1) ----
    local c `cR_heatwave' & Baseline_climate == `k'
    di as txt "2.3: heatwave -> output, hazard-specific design, Baseline_climate = `k'"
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


/*==================================================
              3: Drought diagnostics: calendar quarters (R) vs
                 meteorological seasons (S)
==================================================*/
* In section 2.1 the drought effect is negative with calendar quarters (R) and
* positive with meteorological seasons (S). The two definitions share only
* about half of their drought years (annual correlation 0.40). Checks:
*   3.1  which clean events identify each version (h = 0 regression sample)
*   3.2  heatwave controls: (a) as in 2.1, (b) without the heatwave controls,
*       (c) without the drought events that coincide with a heatwave
*   3.3  leave one year out, leave one country out
*   3.4  is the difference between R and S significant? (stacked regression)
*   3.5  drought years with / without a summer drought (JAS for R, JJA for S);
*       needs drought_jas_reg and drought_jja_reg_seas from 01
* Clean samples as in 2.1 (no drought of the same definition in t-5 ... t+4
* apart from t), year FE, SEs clustered by NUTS3 region; 3.4 also reports a
* wild cluster bootstrap by country.
* Output: $output/spi/drought_diagnostics.dta / .csv; tables in the log.
* Runs before section 4 because 4 replaces the data in memory.

* Right-hand side as in section 2.1 for version v and horizon h: drought dummy,
* outcome lags and the other hazards (t, lags 1-4, after the event leads 1..h).
* hw = 0 leaves out the heatwave controls (3.2b). Returns locals y and X.
capture program drop d_rhs
program define d_rhs
    args v h hw
    lp_vars output `h'
    local X `v'_droughts `lags'
    local others floods
    if `hw' local others heatwave floods
    foreach w of local others {
        local X `X' L(0/4).`v'_`w'
        if `h' >= 1 local X `X' F(1/`h').`v'_`w'
    }
    c_local y `y'
    c_local X `X'
end

* Post the coefficient on tv of the last regression (p-value from the normal
* distribution, as post_b); ntreat = treated observations in the regression
* (optional 6th argument: extra condition for that count, e.g. "& ver == 0").
capture program drop post_d
program define post_d
    args check ver omit h tv extra
    qui count if e(sample) & `tv' == 1 `extra'
    local nt = r(N)
    if missing(_se[`tv']) | _se[`tv'] == 0 {
        post diag ("`check'") ("`ver'") ("`omit'") (`h') (.) (.) (.) (e(N)) (`nt')
        exit
    }
    post diag ("`check'") ("`ver'") ("`omit'") (`h') (_b[`tv']) (_se[`tv']) ///
        (2*normal(-abs(_b[`tv']/_se[`tv']))) (e(N)) (`nt')
end

capture postclose diag
postfile diag str24 check str10 version str12 omitted int h ///
    double(b se p) long(N ntreat) using "$output/spi/drought_diagnostics.dta", replace

*----------3.1: Which clean events identify each version?
foreach v in R S {
    d_rhs `v' 0 1
    capture qui reghdfe `y' `X' if `c`v'_droughts', absorb(year ID_var) vce(cluster ID_var)
    if _rc gen byte used_`v' = 0
    else   gen byte used_`v' = e(sample) & `v'_droughts == 1
}
di as res _n "3.1 Clean drought events used at h = 0: R (rows) vs S (columns)"
tab used_R used_S if used_R | used_S
di as res _n "3.1 R events that are drought years under S, and vice versa"
tab S_droughts if used_R
tab R_droughts if used_S
foreach v in R S {
    qui count if used_`v'
    if r(N) == 0 {
        di as err "3.1 version `v': no clean drought events"
        continue
    }
    di as res _n "3.1 version `v': clean drought events by year"
    tab year if used_`v'
    di as res "3.1 version `v': by country"
    tab ctry if used_`v', sort
    di as res "3.1 version `v': heatwave in the same year; baseline climate"
    tab `v'_heatwave if used_`v'
    tab Baseline_climate if used_`v'
    di as res "3.1 version `v': summer drought in the same year (R: JAS, S: JJA)"
    if "`v'" == "R" tab drought_jas_reg if used_R
    else            tab drought_jja_reg_seas if used_S
    di as res "3.1 version `v': the ten largest country-years"
    preserve
    keep if used_`v'
    contract ctry year, freq(events)
    egen total = total(events)
    gen share = events / total
    gsort -events year ctry
    list ctry year events share if _n <= 10, noobs
    restore
}

*----------3.2: Heatwave controls
foreach v in R S {
    di as txt "3.2: `v'"
    forvalues h = -`pre_window'/`post_window' {
        if `h' == -1 continue
        * (a) as in section 2.1
        d_rhs `v' `h' 1
        capture qui reghdfe `y' `X' if `c`v'_droughts', absorb(year ID_var) vce(cluster ID_var)
        if !_rc post_d "3.2a_as_in_2.1" `v' "none" `h' `v'_droughts
        * (c) drought events in a heatwave year dropped; controls unchanged
        capture qui reghdfe `y' `X' if `c`v'_droughts' & !(`v'_droughts == 1 & `v'_heatwave == 1), ///
            absorb(year ID_var) vce(cluster ID_var)
        if !_rc post_d "3.2c_no_hot_events" `v' "none" `h' `v'_droughts
        * (b) without the heatwave controls
        d_rhs `v' `h' 0
        capture qui reghdfe `y' `X' if `c`v'_droughts', absorb(year ID_var) vce(cluster ID_var)
        if !_rc post_d "3.2b_no_heat_ctrls" `v' "none" `h' `v'_droughts
    }
}

*----------3.3: Leave one year / one country out
* drop_year drops the region-years dated in that year (events and controls);
* drop_country drops all regions of that country.
qui levelsof year if insample & year >= 1999, local(loo_years)
qui levelsof ctry if has_climate, local(loo_ctries)
foreach v in R S {
    di as txt "3.3: `v'"
    forvalues h = -`pre_window'/`post_window' {
        if `h' == -1 continue
        d_rhs `v' `h' 1
        foreach yy of local loo_years {
            capture qui reghdfe `y' `X' if `c`v'_droughts' & year != `yy', ///
                absorb(year ID_var) vce(cluster ID_var)
            if !_rc post_d "3.3_drop_year" `v' "`yy'" `h' `v'_droughts
        }
        foreach cc of local loo_ctries {
            capture qui reghdfe `y' `X' if `c`v'_droughts' & ctry != "`cc'", ///
                absorb(year ID_var) vce(cluster ID_var)
            if !_rc post_d "3.3_drop_country" `v' "`cc'" `h' `v'_droughts
        }
    }
}

*----------3.4: Is the difference between R and S significant?
* Both versions in one regression: the data are stacked twice (ver = 0: R,
* ver = 1: S), every control and fixed effect is interacted with ver, and the
* SEs are clustered by the original NUTS3 region (or bootstrapped by country),
* so the covariance between the two estimates is taken into account.
* Coefficient on drt = effect under R (equals 3.2a); on drt_S = S minus R.
* Heatwave and flood controls are the same in both versions (S_heatwave =
* R_heatwave, S_floods = R_floods); time-series operators do not work after
* expand, so their lags and leads are stored as variables first.
preserve
foreach w in heatwave floods {
    forvalues k = 0/4 {
        gen byte _L`k'_`w' = L`k'.R_`w'
    }
    forvalues k = 1/`post_window' {
        gen byte _F`k'_`w' = F`k'.R_`w'
    }
}
gen byte inR = (`cR_droughts')
gen byte inS = (`cS_droughts')
keep if inR | inS
expand 2, gen(ver)
gen byte drt   = cond(ver == 0, R_droughts, S_droughts)
gen byte drt_S = drt * ver
gen byte inst  = cond(ver == 0, inR, inS)
egen long idver = group(ID_var ver)
forvalues h = -`pre_window'/`post_window' {
    if `h' == -1 continue
    lp_vars output `h'
    local C `lags'
    foreach w in heatwave floods {
        local C `C' _L0_`w' _L1_`w' _L2_`w' _L3_`w' _L4_`w'
        if `h' >= 1 {
            forvalues k = 1/`h' {
                local C `C' _F`k'_`w'
            }
        }
    }
    di as txt "3.4: h = `h'"
    * NUTS3 clustering
    capture qui reghdfe `y' drt drt_S i.ver#c.(`C') if inst, ///
        absorb(idver year#ver) vce(cluster ID_var)
    if !_rc {
        post_d "3.4_NUTS3" "R" "none" `h' drt "& ver == 0"
        post_d "3.4_NUTS3" "S_minus_R" "none" `h' drt_S
    }
    * wild cluster bootstrap by country: p-value for S minus R
    capture qui areg `y' drt drt_S i.ver#c.(`C') i.ver#i.year if inst, ///
        absorb(idver) vce(cluster ctry_id)
    if !_rc {
        local bb = _b[drt_S]
        local NN = e(N)
        capture qui boottest drt_S, reps(`reps') level(90) weighttype(webb) nograph seed(12345)
        if !_rc post diag ("3.4_wildboot") ("S_minus_R") ("none") (`h') ///
            (`bb') (.) (r(p)) (`NN') (.)
    }
}
restore

*----------3.5: Summer droughts vs other drought events
* Same clean samples as in 2.1; only the treated events are split by whether the
* drought year includes a summer drought (R: Jul-Sep quarter, S: Jun-Aug season).
gen byte R_summer = (drought_jas_reg == 1)
gen byte S_summer = (drought_jja_reg_seas == 1)
foreach v in R S {
    di as txt "3.5: `v'"
    forvalues h = -`pre_window'/`post_window' {
        if `h' == -1 continue
        d_rhs `v' `h' 1
        capture qui reghdfe `y' `X' if `c`v'_droughts' & !(`v'_droughts == 1 & `v'_summer == 0), ///
            absorb(year ID_var) vce(cluster ID_var)
        if !_rc post_d "3.5_summer_events" `v' "none" `h' `v'_droughts
        capture qui reghdfe `y' `X' if `c`v'_droughts' & !(`v'_droughts == 1 & `v'_summer == 1), ///
            absorb(year ID_var) vce(cluster ID_var)
        if !_rc post_d "3.5_other_events" `v' "none" `h' `v'_droughts
    }
}

postclose diag

*----------3.6: Summary tables
preserve
use "$output/spi/drought_diagnostics.dta", clear
export delimited using "$output/spi/drought_diagnostics.csv", replace

tempfile d_all d_full
save `d_all'
format h %3.0f
format b se %7.2f
format p %6.3f
format N ntreat %6.0f

* 3.2, 3.5: R and S side by side (b, p, number of treated events)
di as res _n "3.2, 3.5  drought -> output, NUTS3 clustering: R (calendar quarters) vs S (seasons)"
di as txt    "        3.2a as in section 2.1; 3.2b without heatwave controls; 3.2c without drought"
di as txt    "        events in a heatwave year; 3.5 summer-drought vs other drought events"
keep if inlist(substr(check, 1, 3), "3.2", "3.5")
keep check version h b p ntreat
reshape wide b p ntreat, i(check h) j(version) string
list check h bR pR ntreatR bS pS ntreatS, sepby(check) noobs abbreviate(8)

* 3.4: S minus R from the stacked regression
di as res _n "3.4  S minus R (stacked regression): bR = effect under R, bdif = S - R,"
di as txt    "    pdif = p-value with NUTS3 clustering, pwb = wild bootstrap by country"
use `d_all', clear
keep if inlist(check, "3.4_NUTS3", "3.4_wildboot")
gen str3 m = cond(check == "3.4_wildboot", "wb", cond(version == "R", "R", "dif"))
keep m h b se p
reshape wide b se p, i(h) j(m) string
format bR bdif sedif %7.2f
format pdif pwb %6.3f
list h bR bdif sedif pdif pwb, noobs

* 3.3: leave one out
di as res _n "3.3  leave one out: b_full = full-sample estimate (3.2a); smallest and"
di as txt    "    largest estimate with the unit left out; how many of them are positive"
use `d_all', clear
keep if check == "3.2a_as_in_2.1"
keep version h b
rename b b_full
save `d_full'
use `d_all', clear
keep if inlist(check, "3.3_drop_year", "3.3_drop_country") & !missing(b)
merge m:1 version h using `d_full', keep(master match) nogenerate
bysort check version h (b): gen double b_min = b[1]
by check version h: gen double b_max = b[_N]
by check version h: gen omit_min = omitted[1]
by check version h: gen omit_max = omitted[_N]
by check version h: egen int n_pos = total(b > 0)
by check version h: gen int n_runs = _N
by check version h: keep if _n == 1
replace check = subinstr(check, "3.3_drop_", "", 1)
rename (version omit_min omit_max n_pos n_runs) (ver at_min at_max npos runs)
format b_full b_min b_max %7.2f
format h npos runs %3.0f
format check %-7s
format ver %3s
format at_min at_max %6s
list check ver h b_full b_min at_min b_max at_max npos runs, noobs clean
restore


/*==================================================
              4: Tables and graphs of section 2
==================================================*/

use "$output/spi/hazard_specific.dta", clear
export delimited using "$output/spi/hazard_specific.csv", replace

*----------4.1: Table: one row per version and horizon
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

* authors' design on the corrected data (2.2)
set linesize 120                  // wide enough for the two lists below
di as res _n "Authors' design on the corrected data"
format b lo hi p %7.3f
sort hazard method h
list hazard method h b lo hi p N if block == "authors" & inlist(hazard, "heatwave", "floods", "droughts"), ///
    sepby(hazard method) noobs abbreviate(10)

* heatwaves by baseline climate (2.3)
di as res _n "Heatwaves by baseline climate (authors' design and hazard-specific design)"
sort block hazard method h
list block hazard method h b lo hi p N if inlist(hazard, "hw_cold", "hw_temp", "hw_hot"), ///
    sepby(block hazard method) noobs abbreviate(10)

*----------4.2: Graphs: versions side by side, 90% CIs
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
exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. Labels in drought_diagnostics.dta (variable check) follow the section
   numbers, e.g. "3.2a_as_in_2.1" = section 3.2, check (a).
2. Section 2 stores all estimates in hazard_specific.dta; 08 reads it.
3. Run from 00_master.do, which sets $repo, $robust and $output.


Version Control:
01  22 Dec 2026  first complete version
