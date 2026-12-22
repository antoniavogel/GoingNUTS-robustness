/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       06b_maps.do
Purpose:       maps of event frequency per NUTS3 region, pooled vs
               regional SPI; map of the regions whose events the authors use
Author:        Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  geoplot, palettes, colrspace, moremata (ssc); 03_setup.do
----------------------------------------------------
Creation Date:     17 Dec 2026
Modification Date: 22 Dec 2026
Do-file version:   01
References:        GISCO NUTS 2021 boundaries (Eurostat)
Needs:             $robust/Final_data_AV.dta (01, via 03_setup.do)
                   $robust/maps/nuts3_2021.dta and nuts3_2021_shp.dta
                   (WGS84 polygons, build_centroids.do)
                   $robust/maps/used_events.dta (02b)
Output:            $output/06b_maps.log
                   $output/spi/M1_*.png, M2_*.png
----------------------------------------------------
For each region: share of years 1995-2022 with a flood / drought, under the
pooled SPI (authors) and the regional SPI. Same colour scale in all maps.
==================================================*/

/*==================================================
              0: Program set up
==================================================*/
capture log close
log using "$output/06b_maps.log", replace text

include "$robust/03_setup.do"

* packages (installed only if missing)
capture which geoplot
if _rc ssc install geoplot, replace
capture which colorpalette
if _rc ssc install palettes, replace
capture findfile lcolrspace.mlib
if _rc ssc install colrspace, replace
capture findfile lmoremata.mlib
if _rc ssc install moremata, replace


/*==================================================
              1: Event frequency per region (1995-2022, with climate data)
==================================================*/

gen f_floods_P   = hz_floods
gen f_floods_R   = (flood_event_max3days_reg == 1)
gen f_droughts_P = hz_droughts
gen f_droughts_R = (drought_event_reg == 1)

preserve
keep if has_climate
collapse (mean) f_*, by(Territory_ID)
rename Territory_ID NUTS_ID
list NUTS_ID f_floods_R if f_floods_R < .10, noobs

sum f_*                                   // range of the frequencies, for the colour scale
tempfile freq
save `freq'
restore


/*==================================================
              2: Polygons: NUTS 2021 (same version as the panel)
==================================================*/
* from build_centroids.do

capture frame drop nuts3
geoframe create nuts3 "$robust/maps/nuts3_2021.dta"

* every panel region has a polygon; polygons outside the panel stay unmatched
frame nuts3 {
    merge 1:1 NUTS_ID using `freq', assert(master match) nogen
}


/*==================================================
              3: Maps of the event frequency (M1)
==================================================*/
* Only regions with data are drawn (outermost regions have no climate data and
* are left out, which also keeps the map extent to Europe). The same cut points
* are used in all four maps so that they can be compared directly.

local cuts 0 .05 .10 .15 .20 .25 .30 .40 .60 1

foreach z in floods droughts {
    foreach v in P R {
        local nm = cond("`v'" == "P", "pooled", "regional")
        geoplot ///
            (area nuts3 f_`z'_`v' if !missing(f_`z'_`v'), ///
                cuts(`cuts') color(viridis, reverse) lcolor(white) lwidth(vvthin)), ///
            legend(position(2)) graphregion(color(white)) project(albers 43 62 1 10 52)
        graph export "$output/spi/M1_`z'_`nm'.png", replace width(2000)
    }
}

/*==================================================
              4: Map: regions whose events enter the authors' estimation (M2)
==================================================*/
* used_events.dta from 02b_authors_sample.do, section 7

frame nuts3 {
    merge 1:1 NUTS_ID using "$robust/maps/used_events.dta", keep(master match) nogen
}
foreach z in floods droughts {
    geoplot ///
        (area nuts3 cat_`z' if !missing(f_`z'_P), discrete ///
            color(gs14 "253 174 97" navy) lcolor(white) lwidth(vvthin)), ///
        legend(position(2)) graphregion(color(white)) project(albers 43 62 1 10 52)
    graph export "$output/spi/M2_`z'_used.png", replace width(2000)
}

log close
exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. Outermost regions have no climate data and are not drawn, which also
   keeps the map extent to Europe.
2. Run from 00_master.do, which sets $repo, $robust and $output.


Version Control:
01  22 Dec 2026  first complete version
