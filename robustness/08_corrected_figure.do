*******************************************************************************
*  08_corrected_figure.do  -  paper vs. corrected estimates (output)
*
*  Two figures, each hazard in two panels with the same colour code:
*    left  panel  "Authors' design": all-hazard clean controls, pooled SPI
*    right panel  "Hazard-specific design": clean controls per hazard,
*                 regional SPI (other hazards as controls)
*  Lines:
*    grey    paper: authors' data, year FE, 90% CI from NUTS3 clusters [02a 8c]
*    navy    corrected data, year FE, 90% wild bootstrap CI by country   [07]
*    orange  corrected data, country x year FE, 90% CI, NUTS2 clusters   [07]
*  Inference follows the Schoetz table (04, section 1.7): with year FE the
*  residuals are correlated within countries but hardly across borders
*  (country clusters; bootstrap because there are only ~20 countries); with
*  country x year FE the remaining correlation is confined to NUTS2 regions.
*  h = -1 is the reference year; h = -2 is the pre-trend test with shifted
*  lag controls (zero by construction in the paper's specification).
*
*  Needs:  $output/authors/paper_irf.dta (02a part 8c)
*          $output/spi/hazard_specific.dta (07, parts B, B2 and B3)
*  Third figure (appendix): heatwaves by the authors' baseline climate
*    groups, 2 x 3: rows = authors' design / hazard-specific design,
*    columns = cold / temperate / hot (07 part B3, 02a part 8c).
*  Output: $output/08_corrected_figure.log,
*          $output/Figure_corrected_heatwave.png,
*          $output/Figure_corrected_floods_droughts.png,
*          $output/Figure_heatwave_climate.png
*******************************************************************************

capture log close
log using "$output/08_corrected_figure.log", replace text

* ---- corrected estimates (07) -----------------------------------------------
use "$output/spi/hazard_specific.dta", clear
keep if inlist(block, "authors", "regional") & ///
        inlist(method, "Wild bootstrap", "Country x year FE")
gen str9 design = cond(block == "authors", "authors", "hazard")
gen str5 line   = cond(method == "Wild bootstrap", "wb", "cy")
keep hazard design line h b lo hi p
tempfile corr
save `corr'

* ---- paper estimates (02a), shown in both panels ----------------------------
use "$output/authors/paper_irf.dta", clear
gen p = 2*normal(-abs(b/se))
gen str5 line = "paper"
keep hazard line h b lo hi p
expand 2
bysort hazard h: gen str9 design = cond(_n == 1, "authors", "hazard")
append using `corr'

* reference year h = -1 with coefficient 0
preserve
keep hazard design line
duplicates drop
gen h  = -1
gen b  = 0
gen lo = 0
gen hi = 0
tempfile ref
save `ref'
restore
append using `ref'

* table for the log (and the text)
sort hazard design line h
list hazard design line h b lo hi p if (h != -1 & line != "paper" | ///
     h != -1 & line == "paper" & design == "authors") & ///
     inlist(hazard, "heatwave", "floods", "droughts"), ///
     sepby(hazard design line) noobs abbreviate(10)

* ---- panels -------------------------------------------------------------------
gen x = h + cond(line == "paper", -0.15, cond(line == "wb", 0, 0.15))

foreach z in heatwave floods droughts {
    local Z = proper("`z'")
    foreach d in authors hazard {
        local dt = cond("`d'" == "authors", "authors' design", "hazard-specific design")
        local cnd hazard == "`z'" & design == "`d'"
        twoway (rcap lo hi x if `cnd' & line == "paper", lcolor(gs10)) ///
               (connected b x if `cnd' & line == "paper", lcolor(gs10) mcolor(gs10) msize(small)) ///
               (rcap lo hi x if `cnd' & line == "wb", lcolor(navy)) ///
               (connected b x if `cnd' & line == "wb", lcolor(navy) mcolor(navy) msize(small)) ///
               (rcap lo hi x if `cnd' & line == "cy", lcolor(orange)) ///
               (connected b x if `cnd' & line == "cy", lcolor(orange) mcolor(orange) ///
                    msize(small) lpattern(dash)), ///
            yline(0, lcolor(gs8)) xline(0, lcolor(red) lpattern(dash)) ///
            xlabel(-2(1)4) xtitle("years since event", size(small)) ytitle("") ///
            title("`Z', `dt'", size(medsmall)) legend(off) ///
            graphregion(color(white)) name(c_`z'_`d', replace) nodraw
    }
}

local lines "Grey: paper (authors' data; 90% CI, NUTS3 clusters). Navy: corrected data, year FE, 90% wild bootstrap CI by country."
local lines2 "Orange, dashed: corrected data, country x year FE, 90% CI with NUTS2 clusters. Left: all-hazard clean controls, pooled SPI. Right: hazard-specific clean controls, regional SPI."

* ---- figure 1: heatwaves --------------------------------------------------
graph combine c_heatwave_authors c_heatwave_hazard, cols(2) ycommon ///
    xsize(10) ysize(4.5) graphregion(color(white)) ///
    note("`lines'" "`lines2'", size(vsmall))
graph export "$output/Figure_corrected_heatwave.png", replace width(2400)

* ---- figure 2: floods and droughts ------------------------------------------
graph combine c_floods_authors c_floods_hazard c_droughts_authors c_droughts_hazard, ///
    cols(2) ycommon xsize(10) ysize(8.5) graphregion(color(white)) ///
    note("`lines'" "`lines2'", size(vsmall))
graph export "$output/Figure_corrected_floods_droughts.png", replace width(2400)

* ---- figure 3 (appendix): heatwaves by baseline climate ---------------------
* table for the log (and the text)
list hazard design line h b lo hi p if (h != -1 & line != "paper" | ///
     h != -1 & line == "paper" & design == "authors") & ///
     inlist(hazard, "hw_cold", "hw_temp", "hw_hot"), ///
     sepby(hazard design line) noobs abbreviate(10)

local tcold "Cold regions"
local ttemp "Temperate regions"
local thot  "Hot regions"
foreach g in cold temp hot {
    * same y-axis for both designs within a climate group (column)
    qui summarize lo if hazard == "hw_`g'", meanonly
    local ymin = r(min)
    qui summarize hi if hazard == "hw_`g'", meanonly
    local ymax = r(max)
    foreach d in authors hazard {
        local dt = cond("`d'" == "authors", "authors' design", "hazard-specific design")
        local cnd hazard == "hw_`g'" & design == "`d'"
        twoway (rcap lo hi x if `cnd' & line == "paper", lcolor(gs10)) ///
               (connected b x if `cnd' & line == "paper", lcolor(gs10) mcolor(gs10) msize(small)) ///
               (rcap lo hi x if `cnd' & line == "wb", lcolor(navy)) ///
               (connected b x if `cnd' & line == "wb", lcolor(navy) mcolor(navy) msize(small)) ///
               (rcap lo hi x if `cnd' & line == "cy", lcolor(orange)) ///
               (connected b x if `cnd' & line == "cy", lcolor(orange) mcolor(orange) ///
                    msize(small) lpattern(dash)), ///
            yline(0, lcolor(gs8)) xline(0, lcolor(red) lpattern(dash)) ///
            yscale(range(`ymin' `ymax')) ylabel(#5) ///
            xlabel(-2(1)4) xtitle("years since event", size(small)) ytitle("") ///
            title("`t`g'', `dt'", size(medsmall)) legend(off) ///
            graphregion(color(white)) name(k_`g'_`d', replace) nodraw
    }
}

local lines3 "Columns: terciles of mean summer temperature 1991-2020 (authors' baseline climate). Top: all-hazard clean controls, pooled SPI. Bottom: hazard-specific clean controls, regional SPI. Each column has its own y-axis."
graph combine k_cold_authors k_temp_authors k_hot_authors ///
              k_cold_hazard  k_temp_hazard  k_hot_hazard, ///
    cols(3) xsize(12) ysize(7) graphregion(color(white)) ///
    note("`lines'" "Orange, dashed: corrected data, country x year FE, 90% CI with NUTS2 clusters." "`lines3'", size(vsmall))
graph export "$output/Figure_heatwave_climate.png", replace width(2400)

log close
