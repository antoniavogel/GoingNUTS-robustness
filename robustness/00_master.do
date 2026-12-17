* 00_master.do
clear all
version 19.5
set seed 12345
global repo   "$github_folder/GoingNUTS"
global robust "$repo/robustness"
global output "$robust/output"
cd "$repo"
sysdir set PLUS "$robust/ado"

do "$robust/01_prepare_data_local.do"     
do "$robust/02_main_analysis.do"
do "$robust/02a_authors_sample.do"
do "$robust/04_descriptives.do"
*do "$robust/05_alternative_estimation.do"
do "$robust/06_spi_comparison.do"
do "$robust/06b_maps.do"
do "$robust/07_hazard_specific.do"
do "$robust/08_corrected_figure.do"