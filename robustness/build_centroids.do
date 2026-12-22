/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       build_centroids.do
Purpose:       centroid (lon, lat) and polygons of each NUTS3 region
Author:        Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  none beyond official Stata (spshape2dta)
----------------------------------------------------
Creation Date:     21 Dec 2026
Modification Date: 22 Dec 2026
Do-file version:   01
References:        Eurostat GISCO, NUTS 2021, level 3, scale 1:3 million,
                   EPSG:4326; (c) EuroGeographics for the administrative
                   boundaries
Needs:             internet access; $robust/Final_data_AV.dta (01) for the
                   check in section 3
Output:            $robust/nuts3_centroids.dta (Territory_ID lon lat)
                   $robust/maps/nuts3_2021.dta and nuts3_2021_shp.dta
                   (polygons for 06b)
==================================================*/

/*==================================================
              1: Download and convert the GISCO shapefile
==================================================*/
local shp NUTS_RG_03M_2021_4326_LEVL_3
local url "https://gisco-services.ec.europa.eu/distribution/v2/nuts/shp"

* download and unzip into the output folder (not tracked by git)
local cwd `"`c(pwd)'"'
capture mkdir "$output/nuts2021"
cd "$output/nuts2021"
copy "`url'/`shp'.shp.zip" "`shp'.zip", replace
unzipfile "`shp'.zip", replace

* convert to Stata; _CX and _CY are the polygon centroids (here: degrees)
spshape2dta "`shp'", saving(nuts3_2021) replace

* keep the polygons for the maps in 06b_maps.do
copy "nuts3_2021.dta"     "$robust/maps/nuts3_2021.dta", replace
copy "nuts3_2021_shp.dta" "$robust/maps/nuts3_2021_shp.dta", replace

use "nuts3_2021.dta", clear
cd "`cwd'"

/*==================================================
              2: Centroids
==================================================*/
gen double lon = _CX
gen double lat = _CY
capture spset, clear
rename NUTS_ID Territory_ID
keep Territory_ID lon lat
label variable lon "Longitude of NUTS3 centroid (degrees)"
label variable lat "Latitude of NUTS3 centroid (degrees)"
isid Territory_ID
save "$robust/nuts3_centroids.dta", replace

/*==================================================
              3: Check against the panel
==================================================*/
use "$robust/Final_data_AV.dta", clear
keep Territory_ID
duplicates drop
merge 1:1 Territory_ID using "$robust/nuts3_centroids.dta"
tab _merge
list Territory_ID if _merge == 1, noobs     // panel regions without centroid
sum lon lat if _merge == 3
list Territory_ID lon lat if inlist(Territory_ID, "DE212", "FR101", "PT170"), noobs

exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. Run once; the output files are in the repository, so 00_master.do
   does not call this file.
2. The shapefile is downloaded into $output/nuts2021 (not tracked by git).


Version Control:
01  22 Dec 2026  first complete version