*******************************************************************************
*  06b_maps.do  -  maps of event frequency per NUTS3 region, pooled vs regional SPI
*
*  For each region: share of years 1995-2022 with a flood / drought, under the
*  pooled SPI (authors) and the regional SPI. Same colour scale in all maps.
*
*  Needs:  GISCO NUTS 2024 polygons, level 3, scale 1:3 million, EPSG:3035
*          (equal-area projection for Europe), as ESRI shapefile in $robust/maps:
*          NUTS_RG_03M_2024_3035_LEVL_3.shp (+ .dbf, .shx, .prj)
*          Packages geoplot, palettes, colrspace, moremata (SSC)
*  Output: $output/06b_maps.log, $output/spi/M1_<hazard>_<version>.png
*******************************************************************************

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


*******************************************************************************
* 1  Event frequency per region (1995-2022, region-years with climate data)
*******************************************************************************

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


*******************************************************************************
* 2  Polygons: convert the shapefile once, then load as geoframe
*******************************************************************************

capture confirm file "$robust/maps/nuts3_2024.dta"
if _rc {
    local cwd `c(pwd)'
    cd "$robust/maps"
    spshape2dta "NUTS_RG_03M_2024_3035_LEVL_3", saving(nuts3_2024) replace
    cd "`cwd'"
}

capture frame drop nuts3

geoframe create nuts3 "$robust/maps/nuts3_2024.dta"
	
frame nuts3 {
    merge 1:1 NUTS_ID using `freq'
    di as txt "Panel regions without a 2024 polygon (older NUTS codes; not shown on the map):"
    list NUTS_ID if _merge == 2, noobs
    drop if _merge == 2
    drop _merge
}


*******************************************************************************
* 3  Maps
*******************************************************************************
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
            legend(position(2)) graphregion(color(white))
        graph export "$output/spi/M1_`z'_`nm'.png", replace width(2000)
    }
}

*******************************************************************************
* 4  Map: regions whose events enter the authors' estimation
*******************************************************************************

frame nuts3 {
    merge 1:1 NUTS_ID using "$robust/maps/used_events.dta", keep(master match) nogen
}
foreach z in floods droughts {
    geoplot ///
        (area nuts3 cat_`z' if !missing(f_`z'_P), discrete ///
            color(gs14 "253 174 97" navy) lcolor(white) lwidth(vvthin)), ///
        legend(position(2)) graphregion(color(white))
    graph export "$output/spi/M2_`z'_used.png", replace width(2000)
}

log close
