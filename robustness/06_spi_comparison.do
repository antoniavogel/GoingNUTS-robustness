capture log close
log using "$output/06_spi_comparison.log", replace text

****************************************************************************
*  06_spi_comparison.do  -  pooled SPI (authors) vs region-specific SPI
*
*  The authors fit one gamma distribution to all regions and months together,
*  so wet regions get "floods" and dry regions "droughts" in many years. The
*  region-specific SPI (01_prepare_data.do) fits one distribution per
*  region and calendar month (floods) or quarter (droughts).
*  Heatwaves are unchanged, but their estimation sample changes too, because
*  clean controls require "no event of any kind" in the window.
*
*  A  Descriptives: event frequency, regional base rates, persistence,
*     temporal correlation, clean events, climate zones
*  B  LP-DiD estimates with both definitions: NUTS3 clustering (paper),
*     country clustering, country x year FE, wild bootstrap by country (output)
*  C  Graphs S1-S2 and summary table
*
*  Output: $output/06_spi_comparison.log,
*          $output/spi/spi_comparison.dta / .csv, graphs $output/spi/S1_*.png, S2_*.png
****************************************************************************

include "$robust/03_setup.do"

* ---- Hazards with the regional SPI -------------------------------------------
gen hz_heatwave_reg = hz_heatwave                        // unchanged
gen hz_floods_reg   = (flood_event_max3days_reg == 1)
gen hz_droughts_reg = (drought_event_reg == 1)
gen treat_reg       = (hz_heatwave_reg==1 | hz_floods_reg==1 | hz_droughts_reg==1)

* Share of region-years with an event of any kind. The clean-control rule
* needs no event of any kind from t-5 to t+4 (apart from the event in t
* itself), so this share decides how many observations the LP-DiD can use.
qui sum treat if has_climate
di as txt "Share of region-years with any event, pooled SPI (authors): " %5.3f r(mean)
qui sum treat_reg if has_climate
di as txt "Share of region-years with any event, regional SPI:         " %5.3f r(mean)

* clean-control flags for the regional definition (prefix CCSR)
make_ccs `L' `post_window' `pre_window' treat_reg CCSR
foreach z of local hazards {
    local condR_`z' ((treat_reg==1 & hz_`z'_reg==1) | treat_reg==0) & CCSR_`post_window'==1 & CCSR_m`pre_window'==1 & insample
    gen clean_reg_`z' = (hz_`z'_reg==1 & treat_reg==1 & CCSR_`post_window'==1 & CCSR_m`pre_window'==1 & insample)
}
sort ID_var year

* ---- Seasonal drought variant: regional SPI on meteorological seasons -------
* Only the drought definition changes; floods and heatwaves as in the regional version.
gen hz_droughts_seas = (drought_event_reg_seas == 1)
gen treat_seas = (hz_heatwave==1 | hz_floods_reg==1 | hz_droughts_seas==1)
make_ccs `L' `post_window' `pre_window' treat_seas CCSS
local condS_droughts ((treat_seas==1 & hz_droughts_seas==1) | treat_seas==0) & CCSS_`post_window'==1 & CCSS_m`pre_window'==1 & insample
gen clean_seas_droughts = (hz_droughts_seas==1 & treat_seas==1 & CCSS_`post_window'==1 & CCSS_m`pre_window'==1 & insample)
qui count if clean_reg_droughts == 1
di as txt "Clean drought events, regional SPI, calendar quarters: " r(N)
qui count if clean_seas_droughts == 1
di as txt "Clean drought events, regional SPI, seasons:           " r(N)
sort ID_var year

*******************************************************************************
* A  Descriptives
*******************************************************************************

di as res _n(2) "======================  A: DESCRIPTIVES  ======================"

* ---- A0 Monthly flood SPI: pooled vs regional (file saved by 01) -------------
preserve
use "$robust/spi_monthly.dta", clear
di as res _n "Monthly flood indicator: pooled (rows) vs regional (columns)"
tab flood_max3days flood_max3days_reg, cell nofreq

* months the authors' float code lost (probability rounded to 1 -> missing SPI)
gen byte lost = float(Probability_3) == 1
egen n_other = total(flood_max3days == 1 & !lost), by(Territory_ID year)
di as res _n "Flood months lost to float rounding in the authors' code"
list Territory_ID year month SPI_3 SPI_3_reg if lost, sepby(Territory_ID) noobs
di as res "... of these, region-years without any other flood month"
list Territory_ID year month if lost & n_other == 0, noobs
restore

* ---- A1 Agreement between the two definitions ------------------------------
foreach z in floods droughts {
    di as res _n "`z': pooled SPI (rows) vs regional SPI (columns), region-years 1995-2022"
    tab hz_`z' hz_`z'_reg if has_climate, cell nofreq
}

di as res _n "droughts, regional SPI: calendar quarters (rows) vs seasons (columns)"
tab hz_droughts_reg drought_event_reg_seas if has_climate, cell nofreq

* ---- A2 Summary table --------------------------------------------------------
* share       share of region-years with an event
* sd_base     SD across regions of the region's event frequency (regional base
*             rates; about 0.08 would be pure chance with 28 years and p = 0.24)
* P_noe       P(event in t | no event in t-1)
* P_e         P(event in t | event in t-1)
* fe_L1       persistence net of region and year FE (LPM, coefficient on t-1)
* rho_years   mean correlation between the cross-sections of two years
*             (Schoetz temporal row): high = the same regions every year
* hot_all     share of all events in the hot climate tercile
* clean       number of clean events (paper's rule, history from 1990)
* hot_clean   share of clean events in the hot climate tercile
* Heatwaves are defined in the same way in both versions, so their rows are
* identical except for the clean events (the other hazards change the windows).
* Mata functions tomat() and pairrho(): defined in 03_setup.do

capture matrix drop SPI
local rn
foreach z in floods droughts heatwave {
    foreach ver in pooled regional {
        if "`ver'" == "pooled" {
            local v  hz_`z'
            local cl clean_`z'
        }
        else {
            local v  hz_`z'_reg
            local cl clean_reg_`z'
        }

        qui sum `v' if has_climate
        local share = r(mean)

        bysort ID_var: egen _rm = mean(`v') if has_climate
        qui sum _rm if has_climate
        local sdb = r(sd)
        drop _rm
        sort ID_var year

        qui sum `v' if has_climate & L.`v' == 0
        local p01 = r(mean)
        qui sum `v' if has_climate & L.`v' == 1
        local p11 = r(mean)

        qui reghdfe `v' L.`v' if has_climate, absorb(ID_var year)
        local fe1 = _b[L.`v']

        * temporal correlation of the year cross-sections (year mean removed)
        preserve
        keep if has_climate
        bysort year: egen _ym = mean(`v')
        gen double _d = `v' - _ym
        egen int _tid = group(year)
        mata: Y = tomat(st_data(., "ID_var _tid _d"))
        clear
        mata: P = pairrho(Y', 2)
        mata: st_addobs(rows(P))
        getmata (t1 t2 rho n) = P
        qui sum rho
        local rhoy = r(mean)
        restore

        qui count if `v' == 1 & has_climate
        local ne = r(N)
        qui count if `v' == 1 & has_climate & Baseline_climate == 3
        local hot = r(N) / `ne'
        qui count if `cl' == 1
        local nc = r(N)
        qui count if `cl' == 1 & Baseline_climate == 3
        local hotc = cond(`nc' > 0, r(N) / `nc', .)

        matrix SPI = nullmat(SPI) \ (`share', `sdb', `p01', `p11', `fe1', `rhoy', `hot', `nc', `hotc')
        local rn `rn' `z'_`ver'
    }
}
capture mata: mata drop Y P
matrix rownames SPI = `rn'
matrix colnames SPI = share sd_base P_noe P_e fe_L1 rho_years hot_all clean hot_clean
di as res _n "Pooled (authors) vs regional SPI"
matlist SPI, format(%8.3f)

* ---- A3 Graph: distribution of the regional event frequencies -----------------
* Under a region-specific SPI every region should have roughly the same
* frequency; under the pooled SPI wet / dry regions stand out.
foreach z in floods droughts {
    preserve
    keep if has_climate
    collapse (mean) f_pooled = hz_`z' f_regional = hz_`z'_reg, by(ID_var)
    twoway (histogram f_pooled,   width(0.025) start(0) color(gs10%60)) ///
           (histogram f_regional, width(0.025) start(0) color(navy%55)), ///
        legend(order(1 "pooled SPI (authors)" 2 "regional SPI") rows(1) pos(6)) ///
        xtitle("share of years with an event, per region") ytitle("density") ///
        graphregion(color(white))
    graph export "$output/spi/S1_frequency_`z'.png", replace
    restore
}


*******************************************************************************
* B  LP-DiD estimates with both definitions
*******************************************************************************

di as res _n(2) "======================  B: ESTIMATES  ======================"

capture postclose results
postfile results str8 block str24 method str14 dv str10 hazard int h ///
    double(b se lo hi) long N double p using "$output/spi/spi_comparison.dta", replace

foreach z of local hazards {
    local vers pooled regional
    if "`z'" == "droughts" local vers pooled regional seasonal    // AV: timing check for droughts
    foreach ver of local vers {
        if "`ver'" == "pooled"        local c `cond_`z''
        else if "`ver'" == "regional" local c `condR_`z''
        else                          local c `condS_`z''
        foreach dv of local dvs {
            di as txt "B: `z' -> `dv' (`ver' SPI)"
            forvalues h = -`pre_window'/`post_window' {
                if `h' == -1 continue
                lp_vars `dv' `h'
                local X treat `lags' `ctrl_`z''
                if "`ver'" == "regional" local X treat_reg `lags' `ctrl_`z''
                if "`ver'" == "seasonal" local X treat_seas `lags' `ctrl_`z''
                local tv = word("`X'", 1)

                * NUTS3 clustering (paper)
                capture qui reghdfe `y' `X' if `c', absorb(year ID_var) vce(cluster ID_var)
                local rc = _rc
                if !`rc' post_b `ver' "NUTS3" `dv' `z' `h' `tv'

                * size of the estimation sample (h = 0, output)
                if !`rc' & `h' == 0 & "`dv'" == "output" {
                    qui count if e(sample) & `tv'==1
                    di as txt "    h = 0, output: N = " e(N) ", clean events in the regression = " r(N)
                }

                * country clustering
                capture qui reghdfe `y' `X' if `c', absorb(year ID_var) vce(cluster ctry_id)
                if !_rc post_b `ver' "Country" `dv' `z' `h' `tv'

                * country x year FE (NUTS2 clustering, see Schoetz table)
                capture qui reghdfe `y' `X' if `c', absorb(ctry_year ID_var) vce(cluster nuts2_id)
                if !_rc post_b `ver' "Country x year FE" `dv' `z' `h' `tv'

                * wild cluster bootstrap by country (output only, to save time)
                if "`dv'" == "output" {
                    capture qui areg `y' `X' i.year if `c', absorb(ID_var) vce(cluster ctry_id)
                    if !_rc {
                        local bb = _b[`tv']
                        local NN = e(N)
                        capture qui boottest `tv', reps(`reps') level(90) weighttype(webb) nograph seed(12345)
                        if !_rc {
                            local pb  = r(p)
                            local lob = .
                            local hib = .
                            capture confirm matrix r(CI)
                            if !_rc {
                                matrix CI = r(CI)
                                local nr  = rowsof(CI)
                                local lob = CI[1,1]
                                local hib = CI[`nr',2]
                            }
                            post results ("`ver'") ("Wild bootstrap country") ("`dv'") ("`z'") (`h') ///
                                (`bb') (.) (`lob') (`hib') (`NN') (`pb')
                        }
                    }
                }
            }
        }
    }
}
postclose results


*******************************************************************************
* C  Summary table and graphs
*******************************************************************************

use "$output/spi/spi_comparison.dta", clear
export delimited using "$output/spi/spi_comparison.csv", replace

* ---- C1 Output: point estimates and p-values, pooled vs regional ------------
foreach z of local hazards {
    di as res _n "`z' -> output: pooled (authors) vs regional SPI"
    preserve
    keep if hazard == "`z'" & dv == "output" & inlist(method, "NUTS3", "Wild bootstrap country", "Country x year FE")
    gen str6 m = cond(method == "NUTS3", "n3", cond(method == "Country x year FE", "cy", "wb"))
    keep block h m b p N
    reshape wide b p N, i(block h) j(m) string
    keep block h Nn3 bn3 pn3 pwb bcy pcy
    order block h Nn3 bn3 pn3 pwb bcy pcy
    format bn3 bcy %7.2f
    format pn3 pwb pcy %6.3f
    label variable bn3 "b (paper spec)"
    label variable pn3 "p NUTS3"
    label variable pwb "p wild boot"
    label variable bcy "b cXy FE"
    label variable pcy "p cXy FE"
    list, sepby(block) noobs abbreviate(12)
    restore
}

* ---- C2 Graphs: pooled vs regional, NUTS3 90% CIs ---------------------------
* reference period t = -1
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
gen xpos = h + cond(block == "pooled", -0.1, cond(block == "regional", 0, 0.1))
sort block hazard dv method h

foreach z of local hazards {
    foreach dv of local dvs {
        foreach m in "NUTS3" "Country x year FE" {
            local fm = cond("`m'" == "NUTS3", "NUTS3", "cyFE")
            local cnd hazard == "`z'" & dv == "`dv'" & method == "`m'"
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
            graph export "$output/spi/S2_`z'_`dv'_`fm'.png", replace
        }
    }
}

log close
