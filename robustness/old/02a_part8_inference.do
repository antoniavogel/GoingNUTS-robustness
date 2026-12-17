*******************************************************************************
* 8  Inference on the authors' sample
*******************************************************************************
* Paste into 02a_authors_sample.do directly before -log close-.
* Uses the authors' clean-control flags (2 C heatwaves), so only the
* inference changes, not the sample or the point estimates.
*
* 8a How many independent shocks identify the effects? Clean events in the
*    h = 0 regression by year and country. If they come from few years or
*    countries, clustering by NUTS3 treats correlated events as independent,
*    and a wild bootstrap by country rests on few treated clusters.
* 8b p-values at h = 0 ... 4 under
*    NUTS3 clusters (paper) | country clusters, t(G-1) | wild bootstrap by
*    country | country x year FE (coefficient and NUTS3-clustered p-value)

di as res _n(2) "====== 8  INFERENCE ON THE AUTHORS' SAMPLE ======"

capture which boottest
if _rc ssc install boottest, replace
local reps 999

quietly authors_ccs `L' `post_window' `pre_window'
capture drop ctry ctry_id
gen ctry = substr(Territory_ID, 1, 2)
egen ctry_id = group(ctry)

* ---- 8a Distribution of the clean events ------------------------------------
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

* ---- 8b p-values under alternative inference --------------------------------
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
            absorb(Territory_ID ctry_id#year) vce(cluster Territory_ID)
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
