/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       00_master.do
Purpose:       sets the paths and runs all do-files in order
Author:        Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  Stata 19.5; user-written packages in robustness/ado
----------------------------------------------------
Creation Date:     04 Dec 2026
Modification Date: 22 Dec 2026
Do-file version:   01
References:        Usman, Gonzalez-Torres Fernandez and Parker (2025),
                   https://github.com/MilesIParker/GoingNUTS
Output:            output/ and its subfolders (not in the repository)
==================================================*/

/*==================================================
              0: Program set up
==================================================*/
clear all
version 19.5
set seed 12345
set linesize 120          // same log width for all do-files

*----------0.1: Paths
global github_path "https://raw.githubusercontent.com/MilesIParker/GoingNUTS/main"
global repo   "$github_folder/GoingNUTS-robustness"
global robust "$repo/robustness"
global output "$robust/output"

*----------0.2: Output folders
* Create the output folder and its subfolders if they don't exist
foreach d in "$output" "$output/main" "$output/authors" "$output/descriptives" ///
	"$output/spi" "$output/robust" "$output/corrected" "$robust/maps" {
    mata: st_local("exists", strofreal(direxists("`d'")))
    if !`exists' mkdir "`d'"
}

*----------0.3: Packages
cd "$repo"
sysdir set PLUS "$robust/ado"
* Index the Mata libraries in the new PLUS folder: without this, boottest
* (lboottest.mlib) fails with "boottest_stata() not found" in a fresh Stata
* session, and the "capture qui boottest" calls in 06a and 07 fail silently
mata: mata mlib index

/*==================================================
              1: Run the do-files
==================================================*/
* Run once (already done; nuts3_centroids.dta is included in the repository):
*do "$robust/build_centroids.do"

do "$robust/01_prepare_data.do"
do "$robust/02a_authors_main_analysis.do"
do "$robust/02b_authors_sample.do"
do "$robust/04_descriptives.do"
do "$robust/05_alternative_estimation.do"
do "$robust/06a_spi_comparison.do"
do "$robust/06b_maps.do"
do "$robust/07_hazard_specific.do"
do "$robust/08_corrected_figure.do"

exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. Set the global $github_folder to the folder that contains
   GoingNUTS-robustness before running this file.
2. 03_setup.do is not run here: 04-07 load it with include.
3. The output folder is in .gitignore and is created by section 0.2.


Version Control:
01  22 Dec 2026  first complete version
