* 00_master.do
clear all
version 19.5
set seed 12345
global repo   "C:/Users/anton/Documents/GitHub/GoingNUTS"
global robust "$repo/robustness"
global output "$robust/output"
cd "$repo"
sysdir set PLUS "$robust/ado"

do "$robust/01_prepare_data_local.do"     
*do "$robust/02_main_analysis.do"
do "$robust/04_descriptives.do"
do "$robust/05_alternative_estimation.do"
do "$robust/06_spi_comparison.do"