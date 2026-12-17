* ---- 8c Save the paper's estimates for the final figure (08_corrected_figure.do)
* Paste into 02a_authors_sample.do directly after part 8b.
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
