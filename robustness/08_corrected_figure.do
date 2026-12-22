/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       08_corrected_figure.do
Purpose:       figures: paper vs. corrected estimates (output)
Author:        Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  none beyond official Stata
----------------------------------------------------
Creation Date:     17 Dec 2026
Modification Date: 22 Dec 2026
Do-file version:   01
References:        Usman, Gonzalez-Torres Fernandez and Parker (2025),
                   Figures 1, 2, 4 and 5; Schoetz (2025)
Needs:             $output/authors/paper_irf.dta (02b, section 8.3)
                   $output/spi/hazard_specific.dta (07, section 2)
Output:            $output/08_corrected_figure.log
                   $output/corrected/Figure_corrected_heatwave.png
                   $output/corrected/Figure_corrected_floods_droughts.png
                   $output/corrected/Figure_heatwave_climate.png
----------------------------------------------------
Two figures, each hazard in two panels with the same colour code:
  left  panel  "Authors' design": all-hazard clean controls, pooled SPI
  right panel  "Hazard-specific design": clean controls per hazard,
               regional SPI (other hazards as controls)
Lines:
  grey    year FE, 90% CI from NUTS3 clusters, as in the paper: left the
          paper (authors' data) [02b, 8.3], right the hazard-specific
          design on the corrected data [07]
  navy    corrected data, year FE, 90% wild bootstrap CI by country   [07]
  orange  corrected data, country x year FE, 90% CI, NUTS2 clusters   [07]
Inference follows the Schoetz table (04, section 1.7): with year FE the
residuals are correlated within countries but hardly across borders
(country clusters; bootstrap because there are only ~20 countries); with
country x year FE the remaining correlation is confined to NUTS2 regions.
h = -1 is the reference year; h = -2 is the pre-trend test with shifted
lag controls (zero by construction in the paper's specification).

Third figure (appendix): heatwaves by the authors' baseline climate
groups, 2 x 3: rows = authors' design / hazard-specific design,
columns = cold / temperate / hot (07, section 2.3; 02b, section 8.3).
==================================================*/

/*==================================================
              0: Program set up
==================================================*/
capture log close
log using "$output/08_corrected_figure.log", replace text

/*==================================================
              1: Estimates
==================================================*/
*----------1.1: Corrected estimates (07)
use "$output/spi/hazard_specific.dta", clear
keep if inlist(block, "authors", "regional") & ///
        inlist(method, "Wild bootstrap", "Country x year FE", "NUTS3")
gen str9 design = cond(block == "authors", "authors", "hazard")
gen str5 line   = cond(method == "Wild bootstrap", "wb", cond(method == "NUTS3", "n3", "cy"))
keep hazard design line h b lo hi p
tempfile corr
save `corr'

*----------1.2: Paper estimates (02b, section 8.3), left panels only
* (07 has no NUTS3 estimates for the authors' design, so line n3 on the left
* is the paper and on the right the hazard-specific design)
use "$output/authors/paper_irf.dta", clear
gen p = 2*normal(-abs(b/se))
gen str5 line   = "n3"
gen str9 design = "authors"
keep hazard design line h b lo hi p
append using `corr'

*----------1.3: Reference year h = -1 with coefficient 0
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
list hazard design line h b lo hi p if h != -1 & ///
     inlist(hazard, "heatwave", "floods", "droughts"), ///
     sepby(hazard design line) noobs abbreviate(10)

/*==================================================
              2: Figures
==================================================*/
*----------2.1: Panels
gen x = h + cond(line == "n3", -0.15, cond(line == "wb", 0, 0.15))

foreach z in heatwave floods droughts {
    local Z = proper("`z'")
    foreach d in authors hazard {
        local dt = cond("`d'" == "authors", "authors' design", "hazard-specific design")
        local cnd hazard == "`z'" & design == "`d'"
        twoway (rcap lo hi x if `cnd' & line == "n3", lcolor(gs10)) ///
               (connected b x if `cnd' & line == "n3", lcolor(gs10) mcolor(gs10) msize(small)) ///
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

local lines "Grey: year FE, 90% CI with NUTS3 clusters as in the paper (left: the paper's estimates, authors' data; right: hazard-specific design, corrected data)."
local lines2 "Navy: corrected data, year FE, 90% wild bootstrap CI by country. Orange, dashed: corrected data, country x year FE, 90% CI with NUTS2 clusters."
local lines4 "Left: all-hazard clean controls, pooled SPI. Right: hazard-specific clean controls, regional SPI."

*----------2.2: Figure 1: heatwaves
graph combine c_heatwave_authors c_heatwave_hazard, cols(2) ycommon ///
    xsize(10) ysize(4.5) graphregion(color(white)) ///
    note("`lines'" "`lines2'" "`lines4'", size(vsmall))
graph export "$output/corrected/Figure_corrected_heatwave.png", replace width(2400)

*----------2.3: Figure 2: floods and droughts
graph combine c_floods_authors c_floods_hazard c_droughts_authors c_droughts_hazard, ///
    cols(2) ycommon xsize(10) ysize(8.5) graphregion(color(white)) ///
    note("`lines'" "`lines2'" "`lines4'", size(vsmall))
graph export "$output/corrected/Figure_corrected_floods_droughts.png", replace width(2400)

*----------2.4: Figure 3 (appendix): heatwaves by baseline climate
* table for the log (and the text)
list hazard design line h b lo hi p if h != -1 & ///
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
        twoway (rcap lo hi x if `cnd' & line == "n3", lcolor(gs10)) ///
               (connected b x if `cnd' & line == "n3", lcolor(gs10) mcolor(gs10) msize(small)) ///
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
    note("Grey: year FE, 90% CI with NUTS3 clusters as in the paper (top: the paper's estimates, authors' data; bottom: hazard-specific design, corrected data)." ///
         "`lines2'" "`lines3'", size(vsmall))
graph export "$output/corrected/Figure_heatwave_climate.png", replace width(2400)

log close
exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. Drought panels use calendar quarters (regional SPI, version R in 07);
   the seasonal version is in 07 (graph H1_droughts_output_NUTS3.png).
2. Run 02b and 07 first; run from 00_master.do, which sets $output.


Version Control:
01  22 Dec 2026  first complete version
