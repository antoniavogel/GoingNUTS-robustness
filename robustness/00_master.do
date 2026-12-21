* 00_master.do
clear all
version 19.5
set seed 12345

* Paths
global github_path "https://raw.githubusercontent.com/MilesIParker/GoingNUTS/main"
global repo   "$github_folder/GoingNUTS-robustness"
global robust "$repo/robustness"
global output "$robust/output"

* Create the output folder and its subfolders if they don't exist (output/ is in .gitignore)
* (the parent folder comes first, so mkdir can create the subfolders inside it)
foreach d in "$output" "$output/main" "$output/authors" "$output/descriptives" ///
	"$output/spi" "$output/robust" "$output/robust" "$robust/maps" {
    mata: st_local("exists", strofreal(direxists("`d'")))
    if !`exists' mkdir "`d'"
}

cd "$repo"
sysdir set PLUS "$robust/ado"
* Index the Mata libraries in the new PLUS folder: without this, boottest
* (lboottest.mlib) fails with "boottest_stata() not found" in a fresh Stata
* session, and the "capture qui boottest" calls in 06 and 07 fail silently
mata: mata mlib index

* Run once (already done; nuts3_centroids.dta is included in the repository):
*do "$robust/build_centroids.do"

*do "$robust/01_prepare_data.do"     
*do "$robust/02a_authors_main_analysis.do"
*do "$robust/02b_authors_sample.do"
*do "$robust/04_descriptives.do"
do "$robust/05_alternative_estimation.do"
*do "$robust/06_spi_comparison.do"
*do "$robust/06b_maps.do"
*do "$robust/07_hazard_specific.do"
*do "$robust/08_corrected_figure.do"