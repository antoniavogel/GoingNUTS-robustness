*******************************************************************************
*  06b_maps_dots.do  -  dot maps of event frequency per NUTS3 region,
*                       pooled vs regional SPI (no polygons needed)
*
*  Each region is drawn as a dot at its centroid, coloured by its share of
*  years 1995-2022 with a flood / drought. Same colour scale in all maps.
*
*  Needs:  $robust/nuts3_centroids.dta (Territory_ID lon lat)
*          package palettes (SSC) for the colour scale
*  Output: $output/06b_maps_dots.log, $output/spi/M1_<hazard>_<version>.png
*******************************************************************************

capture log close
log using "$output/06b_maps_dots.log", replace text

include "$robust/03_setup.do"

capture which colorpalette
if _rc ssc install palettes, replace
capture findfile lcolrspace.mlib
if _rc ssc install colrspace, replace


*******************************************************************************
* 1  Event frequency per region (1995-2022, region-years with climate data)
*******************************************************************************

gen f_floods_P   = hz_floods
gen f_floods_R   = (flood_event_max3days_reg == 1)
gen f_droughts_P = hz_droughts
gen f_droughts_R = (drought_event_reg == 1)

keep if has_climate
collapse (mean) f_*, by(Territory_ID)
sum f_*                                   // range of the frequencies, for the colour scale

* centroids; regions without a centroid are listed and left out
merge 1:1 Territory_ID using "$robust/nuts3_centroids.dta", keepusing(lon lat) keep(master match)
di as txt "Panel regions without a centroid (not shown on the map):"
list Territory_ID if _merge == 1, noobs
keep if _merge == 3
drop _merge

* simple projection: shrink longitude by cos(50 degrees) so that east-west
* distances are about right in the middle of Europe
gen double x = lon * cos(50 * _pi / 180)
gen double y = lat
qui sum x
local xr = r(max) - r(min)
qui sum y
local yr = r(max) - r(min)
local aspect = `yr' / `xr'


*******************************************************************************
* 2  Colour classes (same cut points in all maps)
*******************************************************************************

local cuts 0 .05 .10 .15 .20 .25 .30 .40 .60 1.001
local labs `" "0-5%" "5-10%" "10-15%" "15-20%" "20-25%" "25-30%" "30-40%" "40-60%" "over 60%" "'
local ncl 9

colorpalette viridis, n(`ncl') reverse nograph
forvalues k = 1/`ncl' {
    local col`k' `r(p`k')'
}


*******************************************************************************
* 3  Maps
*******************************************************************************

foreach z in floods droughts {
    foreach v in P R {
        local nm = cond("`v'" == "P", "pooled", "regional")
        capture drop cls
        egen cls = cut(f_`z'_`v'), at(`cuts') icodes
        replace cls = cls + 1                       // classes 1 ... 9

        * one scatter layer per non-empty class (empty layers would stop twoway)
        local plots
        local leg
        local j 0
        forvalues k = 1/`ncl' {
            qui count if cls == `k'
            if r(N) == 0 continue
            local ++j
            local plots `plots' (scatter y x if cls == `k', msymbol(O) msize(small) ///
                mcolor("`col`k''") mlwidth(none))
            local lab : word `k' of `labs'
            local leg `leg' `j' "`lab'"
        }
        twoway `plots', ///
            aspectratio(`aspect') xscale(off) yscale(off) ///
            xlabel(, nogrid) ylabel(, nogrid) ///
            legend(order(`leg') cols(1) pos(3) size(small) ///
                title("share of years", size(small))) ///
            graphregion(color(white)) plotregion(color(white))
        graph export "$output/spi/M1_`z'_`nm'.png", replace width(2000)
    }
}



log close
