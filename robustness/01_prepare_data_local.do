* AV: region-specific SPI, missing-data checks, no year filter at end
* AV marks every command that differs from the authors' prepare_data.do.
* Lines that differ only in formatting (spacing, g/gen) are not marked.
capture log close   // AV
log using "$output/01_prepare_data_local.log", replace text   // AV
********************** Prepare the Data
**** Required STATA Packages 
ssc install gammafit
ssc install fillmissing   // AV
* AV: the authors' 'ssc install tsspell' is removed (tsspell is no longer used)

********************** AV: region-specific SPI
* The authors fit ONE gamma distribution to all regions and months together.
* The standard SPI (McKee et al. 1993; WMO 2012) fits the distribution
* separately for each location and calendar month (or season), on a fixed
* reference period (operational products such as EDO and ERA5-Drought use
* 1991-2020), and applies it to all years.
* spi_regional does this for every group (e.g. region x calendar month):
*   - gamma parameters by Thom's (1958) maximum-likelihood approximation,
*     the estimator used in the original SPI;
*   - zeros handled with the usual mixed distribution H = q + (1-q) G;
*   - SPI = invnormal(H), with H kept away from 0 and 1 so that very extreme
*     values give a large SPI instead of a missing value.
* Usage: spi_regional <variable> <group variable> <new SPI variable> <reference condition> <min positive obs>
*   Reference period example: inrange(year,1991,2020). The minimum positive
*   reference count is set below (default 10); groups that fail are listed in the log.
* AV: the whole program spi_regional is new (every line down to 'end')
capture program drop spi_regional   // AV
program define spi_regional
    * Arguments: x group newvar reference_condition minimum_positive_obs
    args x group newvar ref minpos
    if `"`ref'"' == "" local ref 1
    if `"`minpos'"' == "" local minpos 10

    * Diagnostics are kept in the active dataset so failed groups can be reported.
    local nposvar    `newvar'_npos
    local nrefvar    `newvar'_nref
    local minfailvar `newvar'_minfail
    local fitfailvar `newvar'_fitfail

    tempvar inref pos obsref lnx m lm A a b nall npos q G H
    gen byte `inref' = (`ref')
    gen byte `pos' = (`x' > 0) & !missing(`x')
    gen byte `obsref' = !missing(`x') & `inref'
    gen double `lnx' = ln(`x') if `pos' & `inref'

    * Fit the gamma distribution using positive observations in the reference period.
    bysort `group': egen double `m'  = mean(cond(`pos' & `inref', `x', .))
    bysort `group': egen double `lm' = mean(`lnx')
    bysort `group': egen long `nall' = total(`obsref')
    bysort `group': egen long `npos' = total(`pos' & `inref')

    * Zero probability in the reference period: q = 1 - n_positive / n_observed.
    gen double `q' = 1 - `npos'/`nall' if !missing(`nall') & `nall' > 0

    * Thom shape approximation and corresponding scale parameter.
    gen double `A' = ln(`m') - `lm' if `m' > 0 & !missing(`m', `lm')
    gen double `a' = (1 + sqrt(1 + 4*`A'/3)) / (4*`A') ///
        if !missing(`A', `npos') & `A' > 0 & `npos' >= `minpos'
    gen double `b' = `m' / `a' if `a' > 0 & !missing(`a')

    * Flag groups with too few positive reference observations.
    gen byte `minfailvar' = (missing(`npos') | `npos' < `minpos')

    * Also flag groups where the gamma parameters cannot be estimated validly.
    gen byte `fitfailvar' = 0
    replace `fitfailvar' = 1 if `minfailvar' == 0 & ///
        (missing(`a') | `a' <= 0 | missing(`b') | `b' <= 0 | ///
         missing(`q') | `q' < 0 | `q' > 1)

    * Retain group-level counts for the failure report.
    gen long `nposvar' = `npos'
    gen long `nrefvar' = `nall'

    * Calculate the gamma CDF only for groups passing both validity checks.
    gen double `G' = gammap(`a', `x'/`b') ///
        if `pos' & `minfailvar' == 0 & `fitfailvar' == 0
    replace `G' = 0 if `x' == 0 & `minfailvar' == 0 & `fitfailvar' == 0

    * Mixed distribution handles zero precipitation; missing x remains missing.
    gen double `H' = `q' + (1 - `q')*`G' ///
        if !missing(`x') & `minfailvar' == 0 & `fitfailvar' == 0
    replace `H' = min(max(`H', 1e-12), 1 - 1e-12) if !missing(`H')
    gen double `newvar' = invnormal(`H') if !missing(`H')
end

********************** Import the raw data from the local clone
                 
* AV: replaces the authors' download from GitHub (global github_path; combine, saveas("raw_data.dta"))
* all country files in raw_files (Data_AL.csv, Data_DE_part1.csv, ...)
local files : dir "$repo/raw_files" files "Data_*.csv", respectcase   // AV

local first = 1   // AV
foreach file of local files {   // AV: whole loop is new
    display "Importing `file'"   // AV
    quietly import delimited "$repo/raw_files/`file'", clear   // AV
    if !`first' append using "raw_data.dta"   // AV
    save "raw_data.dta", replace   // AV
    local first = 0   // AV
}

********************** Define the global variables 
global year year 
global date date 
global date date
global country country_long
global Country_ID Country_ID
global Territory_ID Territory_ID

********************** Rename variables 
rename cntr_code ${Country_ID}
rename nuts_id ${Territory_ID} // for merging 

* Keep EU27 sample 
*  "AT" "BE" "BG" "HR" "CY" "CZ" "DK" "EE" "FI" "FR" "DE" "EL" "HU" "IE" "IT" "LV" "LT" "LU" "MT"  "NL"  "PL" "PT" "RO" "SK" "SI"  "ES" "SE" 
*** drop non-EU27 Countries 
drop if ${Country_ID} == "CH" 
drop if ${Country_ID} ==  "IS" 
drop if ${Country_ID} ==  "ME"
drop if ${Country_ID} == "NO" 
drop if ${Country_ID} == "TR" 
drop if ${Country_ID} == "UK" 
drop if ${Country_ID} == "RS"
drop if ${Country_ID} == "AL"
drop if ${Country_ID} == "MK"
drop if ${Country_ID} == "LI"


* Formating the Date variable 
gen date = date(time, "YMD")
format date %td
gen year = year(date)     // year
gen quarter= quarter(date) // calender quarter 
gen month = month(date) // month 

gen calenderyear = yq(year,quarter) // Time variable for our analysis 
format calenderyear %tq
sort ${Territory_ID} year quarter month // sorting based on calander year variables
gen int t_var = ym(year, month) // integer time variable for panel analysis 
format t_var %tm

* Drop missing data 
drop if pr_mean == . & t_mean == . // drop missing values 
* list Territory_ID if pr_mean ==. // check which territories drop out 


* Redefine quarters based on Seasons
gen meteo_quarter = . // Seasonal quarters 
replace meteo_quarter  = 1 if month == 12 | month == 1 | month == 2  // winter 
replace meteo_quarter = 2 if month == 3 | month == 4 | month == 5   // spring 
replace meteo_quarter  = 3 if month == 6 | month == 7 | month == 8   // summers 
replace meteo_quarter  = 4 if month == 9 | month == 10 | month == 11 // fall 

* Adjust the year for December data for meteorological year 
gen meteo_only_year = year 
replace meteo_only_year= year +1 if month == 12
gen meteoyear = yq(meteo_only_year,meteo_quarter)
format meteoyear %tq


***************** Defining the heatwaves 
bysort ${Country_ID} ${Territory_ID} meteo_only_year: egen annual_avg_temp_dev = mean(t_diff_1991_2020) // average annual temperature deviation from historical mean

* Generate long run mean (1991_2020) for meteorological year in each quarter 
egen aux = mean(t_mean) if meteo_only_year > 1990 & meteo_only_year < 2021 & meteo_only_year !=.  , by (${Territory_ID} meteo_quarter) 
egen meteor_avgtemp_quarter_hist = min(aux) , by (${Territory_ID} meteo_quarter) 
drop aux 

* Generate long run mean (1991_2020) for calendar year in each quarter 
egen aux = mean(t_mean) if year > 1990 & year < 2021 & year !=.  , by (${Territory_ID} quarter) 
egen calendar_avgtemp_quarter_hist = min(aux) , by (${Territory_ID} quarter) 
sort ${Territory_ID} meteo_only_year meteo_quarter
drop aux 

* Generate long run mean (1991_2020) for meteorological year in each month 
egen aux = mean(t_mean) if meteo_only_year > 1990 & meteo_only_year < 2021 & meteo_only_year !=.  , by (${Territory_ID} month) 
egen meteor_avgtemp_month_hist = min(aux) , by (${Territory_ID} month) 
drop aux 

* Generate quarterly absolute temperature averages both for meteorological and calendar year 
egen temp_meteo_quarter = mean(t_mean), by (${Territory_ID} meteo_quarter meteo_only_year) // seasonal average of abs temperature 
egen temp_quarter = mean (t_mean), by (${Territory_ID} quarter year) // quarterly average of abs temperature

* A meteorological season is valid only when all three monthly temperatures are observed.
egen n_t_season = count(t_mean), by(${Territory_ID} meteo_quarter meteo_only_year)   // AV
replace temp_meteo_quarter = . if n_t_season != 3   // AV
drop n_t_season   // AV

* Generate quarterly deviations from long run mean 
gen temp_meteo_quarter_dev = temp_meteo_quarter -  meteor_avgtemp_quarter_hist   // Quarterly deviations from historical mean based on seasons 
gen temp_calendar_quarter_dev = temp_quarter - calendar_avgtemp_quarter_hist     // Quarterly deviations from historical mean based on calander year

****************** Create weather dummies

gen winter = .
replace winter = 1 if meteo_quarter ==1
gen spring = .
replace spring = 1 if meteo_quarter ==2
gen summer = .
replace summer = 1 if meteo_quarter ==3
gen autumn = .
replace autumn = 1 if meteo_quarter ==4


**** variables for heat shocks 


*Baseline 

gen  hotsummer_2C =. 
replace hotsummer_2C = 1 if  temp_meteo_quarter_dev >2 & summer==1 &  temp_meteo_quarter_dev!=.
replace hotsummer_2C = 1 if temp_meteo_quarter_dev == 2 & summer==1 & temp_meteo_quarter_dev!=.
replace hotsummer_2C = 0 if  temp_meteo_quarter_dev<2 & summer==1 &  temp_meteo_quarter_dev!=.

gen  hotautumn_2C =. 
replace hotautumn_2C = 1 if  temp_meteo_quarter_dev >2 & autumn==1 &  temp_meteo_quarter_dev!=.
replace hotautumn_2C = 1 if temp_meteo_quarter_dev == 2 & autumn==1 & temp_meteo_quarter_dev!=.
replace hotautumn_2C = 0 if  temp_meteo_quarter_dev<2 & autumn==1 &  temp_meteo_quarter_dev!=.

gen  hotwinter_2C =. 
replace hotwinter_2C = 1 if  temp_meteo_quarter_dev >2 & winter==1 &  temp_meteo_quarter_dev!=.
replace hotwinter_2C = 1 if temp_meteo_quarter_dev == 2 & winter==1 & temp_meteo_quarter_dev!=.
replace hotwinter_2C = 0 if  temp_meteo_quarter_dev<2 & winter==1 &  temp_meteo_quarter_dev!=.

gen  hotspring_2C =. 
replace hotspring_2C = 1 if  temp_meteo_quarter_dev >2 & spring==1 &  temp_meteo_quarter_dev!=.
replace hotspring_2C = 1 if temp_meteo_quarter_dev == 2 & spring==1 & temp_meteo_quarter_dev!=.
replace hotspring_2C = 0 if  temp_meteo_quarter_dev<2 & spring==1 &  temp_meteo_quarter_dev!=.

*Robustness check 1.75

gen  hotsummer_175C =. 
replace hotsummer_175C = 1 if  temp_meteo_quarter_dev >1.75 & summer==1 &  temp_meteo_quarter_dev!=.
replace hotsummer_175C = 1 if temp_meteo_quarter_dev == 1.75 & summer==1 & temp_meteo_quarter_dev!=.
replace hotsummer_175C = 0 if  temp_meteo_quarter_dev<1.75 & summer==1 &  temp_meteo_quarter_dev!=.



gen  hotautumn_175C =. 
replace hotautumn_175C = 1 if  temp_meteo_quarter_dev >1.75 & autumn==1 &  temp_meteo_quarter_dev!=.
replace hotautumn_175C = 1 if temp_meteo_quarter_dev == 1.75 & autumn==1 & temp_meteo_quarter_dev!=.
replace hotautumn_175C = 0 if  temp_meteo_quarter_dev<1.75 & autumn==1 &  temp_meteo_quarter_dev!=.

gen  hotwinter_175C =. 
replace hotwinter_175C = 1 if  temp_meteo_quarter_dev >1.75 & winter==1 &  temp_meteo_quarter_dev!=.
replace hotwinter_175C = 1 if temp_meteo_quarter_dev == 1.75 & winter==1 & temp_meteo_quarter_dev!=.
replace hotwinter_175C = 0 if  temp_meteo_quarter_dev<1.75 & winter==1 &  temp_meteo_quarter_dev!=.

gen  hotspring_175C =. 
replace hotspring_175C = 1 if  temp_meteo_quarter_dev >1.75 & spring==1 &  temp_meteo_quarter_dev!=.
replace hotspring_175C = 1 if temp_meteo_quarter_dev == 1.75 & spring==1 & temp_meteo_quarter_dev!=.
replace hotspring_175C = 0 if  temp_meteo_quarter_dev<1.75 & spring==1 &  temp_meteo_quarter_dev!=.


*Robustness check 2.25

gen  hotsummer_225C =. 
replace hotsummer_225C = 1 if  temp_meteo_quarter_dev >2.25 & summer==1 &  temp_meteo_quarter_dev!=.
replace hotsummer_225C = 1 if temp_meteo_quarter_dev == 2.25 & summer==1 & temp_meteo_quarter_dev!=.
replace hotsummer_225C = 0 if  temp_meteo_quarter_dev<2.25 & summer==1 &  temp_meteo_quarter_dev!=.
replace hotsummer_225C = 0 if  temp_meteo_quarter_dev<-2.25 & summer==1 &  temp_meteo_quarter_dev!=.


gen  hotautumn_225C =. 
replace hotautumn_225C = 1 if  temp_meteo_quarter_dev >2.25 & autumn==1 &  temp_meteo_quarter_dev!=.
replace hotautumn_225C = 1 if temp_meteo_quarter_dev == 2.25 & autumn==1 & temp_meteo_quarter_dev!=.
replace hotautumn_225C = 0 if  temp_meteo_quarter_dev<2.25 & autumn==1 &  temp_meteo_quarter_dev!=.
replace hotautumn_225C = 0 if  temp_meteo_quarter_dev<-2.25 & autumn==1 &  temp_meteo_quarter_dev!=.

gen  hotwinter_225C =. 
replace hotwinter_225C = 1 if  temp_meteo_quarter_dev >2.25 & winter==1 &  temp_meteo_quarter_dev!=.
replace hotwinter_225C = 1 if temp_meteo_quarter_dev == 2.25 & winter==1 & temp_meteo_quarter_dev!=.
replace hotwinter_225C = 0 if  temp_meteo_quarter_dev<2.25 & winter==1 &  temp_meteo_quarter_dev!=.
replace hotwinter_225C = 0 if  temp_meteo_quarter_dev<-2.25 & winter==1 &  temp_meteo_quarter_dev!=.


gen  hotspring_225C =. 
replace hotspring_225C = 1 if  temp_meteo_quarter_dev >2.25 & spring==1 &  temp_meteo_quarter_dev!=.
replace hotspring_225C = 1 if temp_meteo_quarter_dev == 2.25 & spring==1 & temp_meteo_quarter_dev!=.
replace hotspring_225C = 0 if  temp_meteo_quarter_dev<2.25 & spring==1 &  temp_meteo_quarter_dev!=.
replace hotspring_225C = 0 if  temp_meteo_quarter_dev<-2.25 & spring==1 &  temp_meteo_quarter_dev!=.


****************** Defining the floods 

******* Declare panel data
egen ID_var = group(Territory_ID)  // temporarily for time set 
xtset ID_var t_var

* AV: changes to the authors' code in this section
* (1) Months with pr_total == 0 are kept. The authors dropped them, which deleted
*     whole quarters (zero in month 2/5/8/11) or region-years (zero in August).
*     The gamma distributions are fitted on positive values only, so the
*     authors' fitted parameters for the flood metrics do not change.
* (2) Probabilities are stored as double. As float, values above 1 - 3e-8 were
*     rounded to 1 and gave a missing SPI (27 extreme flood months were lost).
* (3) Regional SPI: one distribution per region and calendar month (floods) or
*     calendar quarter (droughts), fitted on the reference period 1991-2020.
* (4) Robustness: regional drought SPI on meteorological seasons (DJF, MAM,
*     JJA, SON), aligned with the heatwave definition.
* (5) Annual events: 1 if any month/quarter/season is an event; 0 only if all
*     12 months (floods) or all 4 quarters/seasons (droughts) are classified;
*     otherwise missing. Heatwave seasons need all three monthly temperatures.
* (6) Regional SPI: a region x month/quarter/season group needs at least 10
*     positive precipitation values in 1991-2020 (spi_min_positive), otherwise
*     its SPI is missing in all years. Months with zero precipitation are still
*     coded as non-floods. Because of (5), one failed group makes all no-event
*     years of that region missing for that measure. Failed groups are listed in the log.
* AV: the authors' 'drop if pr_total == 0' is removed; see note (1)
* AV: 8 months have tiny negative precipitation (numerical artefacts of the
* gridded data; dry summer months on the North Aegean islands). Set to zero.
replace pr_max_3day = 0 if pr_max_3day < 0   // AV
replace pr_total    = 0 if pr_total < 0   // AV
count if pr_total == 0                     // AV: months without precipitation (kept)

******************* Estimate SPI index to predict hazard of floods

* The reference period is fixed for all regional SPI calculations.
local spi_ref inrange(year,1991,2020)   // AV
* Minimum positive observations per region x month/quarter/season.
* Set to 10 by default; change this value here if a different threshold is desired.
local spi_min_positive 10   // AV

*** Baseline metric (flood metric using three days maximum precipitation)
gammafit pr_max_3day if pr_max_3day > 0, vce(cluster Territory_ID)   // AV: positive values only
gen double Probability_3 = gammap(e(alpha), pr_max_3day/e(beta))   // AV: double
gen double SPI_3 = invnormal(Probability_3)   // AV: double
assert !missing(SPI_3) if pr_max_3day > 0 & !missing(pr_max_3day)   // AV

* Categories without gaps; a boundary value goes to the more extreme category
gen hazard_max3days = .
replace hazard_max3days = 7 if SPI_3 >= 2                     // extremely wet
replace hazard_max3days = 6 if SPI_3 >= 1.5 & SPI_3 < 2       // AV: very wet
replace hazard_max3days = 5 if SPI_3 >= 1   & SPI_3 < 1.5     // AV: moderately wet
replace hazard_max3days = 4 if SPI_3 > -1   & SPI_3 < 1       // AV: near normal
replace hazard_max3days = 3 if SPI_3 > -1.5 & SPI_3 <= -1     // AV: moderately dry
replace hazard_max3days = 2 if SPI_3 > -2   & SPI_3 <= -1.5   // AV: severely dry
replace hazard_max3days = 1 if SPI_3 <= -2                    // extremely dry
replace hazard_max3days = . if SPI_3 == .                     // needed: missing >= 2 is true in Stata
assert !missing(hazard_max3days) if !missing(SPI_3)           // AV: no gaps left
gen hazard_max3days_label = word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_max3days)

* A missing precipitation value remains missing; an observed zero is a non-flood.
gen byte flood_max3days = .   // AV: byte
replace flood_max3days = 1 if !missing(SPI_3) & SPI_3 >= 2   // AV
replace flood_max3days = 0 if !missing(SPI_3) & SPI_3 < 2   // AV
replace flood_max3days = 0 if pr_max_3day == 0   // AV

* AV: replaces the authors' tsset / tsspell / egen max(_seq) construction
* Annual event = any observed flood month. Annual non-event requires all 12 months
* to be classified (xtset above already rules out two rows for the same month).
egen byte n_flood3_valid = count(flood_max3days), by(ID_var year)   // AV
egen byte flood_event_max3days = max(flood_max3days), by(ID_var year)   // AV
replace flood_event_max3days = . if flood_event_max3days == 0 & n_flood3_valid < 12   // AV

sort ${Territory_ID} t_var

*** Robustness check: monthly total precipitation

gammafit pr_total if pr_total > 0, vce(cluster Territory_ID)   // AV: positive values only
gen double Probability_1 = gammap(e(alpha), pr_total/e(beta))   // AV
gen double SPI_1 = invnormal(Probability_1)   // AV
assert !missing(SPI_1) if pr_total > 0 & !missing(pr_total)   // AV

* Categories without gaps; a boundary value goes to the more extreme category
gen hazard_monthlyaccum = .
replace hazard_monthlyaccum = 7 if SPI_1 >= 2                     // extremely wet
replace hazard_monthlyaccum = 6 if SPI_1 >= 1.5 & SPI_1 < 2       // AV: very wet
replace hazard_monthlyaccum = 5 if SPI_1 >= 1   & SPI_1 < 1.5     // AV: moderately wet
replace hazard_monthlyaccum = 4 if SPI_1 > -1   & SPI_1 < 1       // AV: near normal
replace hazard_monthlyaccum = 3 if SPI_1 > -1.5 & SPI_1 <= -1     // AV: moderately dry
replace hazard_monthlyaccum = 2 if SPI_1 > -2   & SPI_1 <= -1.5   // AV: severely dry
replace hazard_monthlyaccum = 1 if SPI_1 <= -2                    // extremely dry
replace hazard_monthlyaccum = . if SPI_1 == .                     // needed: missing >= 2 is true in Stata
assert !missing(hazard_monthlyaccum) if !missing(SPI_1)           // AV: no gaps left
gen flood_monthlyaccum_label = word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_monthlyaccum)

gen byte flood_monthlyaccum = .   // AV
replace flood_monthlyaccum = 1 if !missing(SPI_1) & SPI_1 >= 2   // AV
replace flood_monthlyaccum = 0 if !missing(SPI_1) & SPI_1 < 2   // AV
replace flood_monthlyaccum = 0 if pr_total == 0   // AV

* AV: replaces the authors' tsset / tsspell / egen max(_seq) construction
egen byte n_floodtot_valid = count(flood_monthlyaccum), by(ID_var year)   // AV
egen byte flood_event_monthlyaccum = max(flood_monthlyaccum), by(ID_var year)   // AV
replace flood_event_monthlyaccum = . if flood_event_monthlyaccum == 0 & n_floodtot_valid < 12   // AV

*** Regional SPI: region x calendar month (1991-2020 reference period)
egen grp_rm = group(ID_var month)   // AV

spi_regional pr_max_3day grp_rm SPI_3_reg `spi_ref' `spi_min_positive'   // AV
gen byte flood_max3days_reg = (SPI_3_reg >= 2) if !missing(SPI_3_reg)   // AV
replace flood_max3days_reg = 0 if pr_max_3day == 0     // AV: zero precipitation is never a flood (also in failed groups)
egen byte n_flood3_reg_valid = count(flood_max3days_reg), by(ID_var year)   // AV
egen byte flood_event_max3days_reg = max(flood_max3days_reg), by(ID_var year)   // AV
replace flood_event_max3days_reg = . if flood_event_max3days_reg == 0 & n_flood3_reg_valid < 12   // AV

spi_regional pr_total grp_rm SPI_1_reg `spi_ref' `spi_min_positive'   // AV
gen byte flood_monthlyaccum_reg = (SPI_1_reg >= 2) if !missing(SPI_1_reg)   // AV
replace flood_monthlyaccum_reg = 0 if pr_total == 0   // AV
egen byte n_floodtot_reg_valid = count(flood_monthlyaccum_reg), by(ID_var year)   // AV
egen byte flood_event_monthlyaccum_reg = max(flood_monthlyaccum_reg), by(ID_var year)   // AV
replace flood_event_monthlyaccum_reg = . if flood_event_monthlyaccum_reg == 0 & n_floodtot_reg_valid < 12   // AV

* Region x month groups without a regional SPI (too few positive values or
* failed fit). Expected: 0. See AV note (6) for what a failed group implies.
egen byte _tag = tag(grp_rm)                            // AV: one row per region x month
count if _tag & (SPI_3_reg_minfail | SPI_3_reg_fitfail)   // AV
list Territory_ID month SPI_3_reg_npos SPI_3_reg_nref if _tag & (SPI_3_reg_minfail | SPI_3_reg_fitfail), noobs   // AV
count if _tag & (SPI_1_reg_minfail | SPI_1_reg_fitfail)   // AV
list Territory_ID month SPI_1_reg_npos SPI_1_reg_nref if _tag & (SPI_1_reg_minfail | SPI_1_reg_fitfail), noobs   // AV
drop _tag   // AV

* Share of flood months (all 12 months). Regional SPI in 1991-2020: about 0.023 if the
* gamma distribution fits (log of 11 Dec 2026: 0.022 for 3-day max, 0.016 for monthly totals)
sum flood_max3days flood_max3days_reg flood_monthlyaccum flood_monthlyaccum_reg   // AV
sum flood_max3days_reg flood_monthlyaccum_reg if inrange(year, 1991, 2020)   // AV

* Save monthly SPI diagnostics before reducing the data to quarterly rows.
preserve   // AV
keep Territory_ID year month pr_max_3day Probability_3 SPI_3 SPI_3_reg ///
    flood_max3days flood_max3days_reg pr_total Probability_1 SPI_1 SPI_1_reg ///
    flood_monthlyaccum flood_monthlyaccum_reg   // AV
save "$robust/spi_monthly.dta", replace   // AV
restore   // AV

* Inspect unusually extreme regional SPI values (the numerical cap is about +/-7.03).
list Territory_ID year month pr_max_3day if abs(SPI_3_reg) > 7 & !missing(SPI_3_reg)   // AV

drop grp_rm   // AV
sort ${Territory_ID} t_var   // AV: added

*** Drought measures

* Calendar-quarter mean precipitation must use all three monthly observations.
egen pr_accumulated = mean(pr_total), by(${Territory_ID} quarter year)
egen n_months_q = count(pr_total), by(${Territory_ID} quarter year)   // AV
replace pr_accumulated = . if n_months_q != 3   // AV
drop n_months_q   // AV

* Meteorological-season precipitation must also use all three monthly observations.
egen pr_season = mean(pr_total), by(${Territory_ID} meteo_quarter meteo_only_year)   // AV
egen n_months_season = count(pr_total), by(${Territory_ID} meteo_quarter meteo_only_year)   // AV
replace pr_season = . if n_months_season != 3   // AV
drop n_months_season   // AV

* Keep the representative month for each calendar quarter/meteorological season.
keep if month == 2 | month == 5 | month == 8 | month == 11

assert pr_accumulated > 0 if !missing(pr_accumulated)   // AV

gammafit pr_accumulated if pr_accumulated > 0, vce(cluster Territory_ID)   // AV: positive values only
gen double Probability_drought = gammap(e(alpha), pr_accumulated/e(beta))   // AV
gen double SPI_drought = invnormal(Probability_drought)   // AV
assert !missing(SPI_drought) if !missing(pr_accumulated) & pr_accumulated > 0   // AV

* Ordinal hazard classes are retained for descriptive purposes.
* Categories without gaps; a boundary value goes to the more extreme category
gen hazard_drought = .
replace hazard_drought = 7 if SPI_drought >= 2                     // extremely wet
replace hazard_drought = 6 if SPI_drought >= 1.5 & SPI_drought < 2       // AV: very wet
replace hazard_drought = 5 if SPI_drought >= 1   & SPI_drought < 1.5     // AV: moderately wet
replace hazard_drought = 4 if SPI_drought > -1   & SPI_drought < 1       // AV: near normal
replace hazard_drought = 3 if SPI_drought > -1.5 & SPI_drought <= -1     // AV: moderately dry
replace hazard_drought = 2 if SPI_drought > -2   & SPI_drought <= -1.5   // AV: severely dry
replace hazard_drought = 1 if SPI_drought <= -2                    // extremely dry
replace hazard_drought = . if SPI_drought == .                     // needed: missing >= 2 is true in Stata
assert !missing(hazard_drought) if !missing(SPI_drought)           // AV: no gaps left
gen hazarddrought = word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_drought)

* AV: replaces the authors' three indicator_rainfall lines based on hazard_drought
* Define binary drought directly from the continuous SPI threshold (no category gaps).
gen byte indicator_rainfall = (SPI_drought <= -1.5) if !missing(SPI_drought)   // AV

* AV: replaces the authors' tsset / tsspell / egen max construction
* Annual event = any drought quarter; non-event requires all 4 quarters to be classified.
egen byte n_drought_pooled_valid = count(indicator_rainfall), by(ID_var year)   // AV
egen byte drought_event = max(indicator_rainfall), by(ID_var year)   // AV
replace drought_event = . if drought_event == 0 & n_drought_pooled_valid < 4   // AV

*** Regional drought SPI: region x calendar quarter (1991-2020 reference period)
egen grp_rq = group(ID_var quarter)   // AV
spi_regional pr_accumulated grp_rq SPI_drought_reg `spi_ref' `spi_min_positive'   // AV
gen byte indicator_rainfall_reg = ///
    (SPI_drought_reg <= -1.5) if !missing(SPI_drought_reg)   // AV
tab year, sum(indicator_rainfall_reg) means   // AV

egen byte n_drought_reg_valid = count(indicator_rainfall_reg), by(ID_var year)   // AV
egen byte drought_event_reg = max(indicator_rainfall_reg), by(ID_var year)   // AV
replace drought_event_reg = . if drought_event_reg == 0 & n_drought_reg_valid < 4   // AV
* Summer drought: the July-September quarter (row of August; used in 07, part D5)   // AV
egen byte drought_jas_reg = max(cond(quarter == 3, indicator_rainfall_reg, .)), by(ID_var year)   // AV

* Region x quarter groups without a regional SPI. Expected: 0.
egen byte _tag = tag(grp_rq)   // AV
count if _tag & (SPI_drought_reg_minfail | SPI_drought_reg_fitfail)   // AV
list Territory_ID quarter SPI_drought_reg_npos SPI_drought_reg_nref if _tag & (SPI_drought_reg_minfail | SPI_drought_reg_fitfail), noobs   // AV
drop _tag   // AV
drop grp_rq   // AV

*** Regional drought SPI: region x meteorological season (robustness)
* The winter ending in year y is represented by February of year y.
egen grp_rs = group(ID_var meteo_quarter)   // AV
spi_regional pr_season grp_rs SPI_drought_reg_seas `spi_ref' `spi_min_positive'   // AV
gen byte indicator_rainfall_reg_seas = ///
    (SPI_drought_reg_seas <= -1.5) if !missing(SPI_drought_reg_seas)   // AV
tab year, sum(indicator_rainfall_reg_seas) means   // AV

egen byte n_drought_seas_valid = count(indicator_rainfall_reg_seas), by(ID_var year)   // AV
egen byte drought_event_reg_seas = max(indicator_rainfall_reg_seas), by(ID_var year)   // AV
replace drought_event_reg_seas = . if drought_event_reg_seas == 0 & n_drought_seas_valid < 4   // AV
* Summer drought: the June-August season (row of August; used in 07, part D5)   // AV
egen byte drought_jja_reg_seas = max(cond(meteo_quarter == 3, indicator_rainfall_reg_seas, .)), by(ID_var year)   // AV

* Region x season groups without a regional SPI. Expected: 0.
egen byte _tag = tag(grp_rs)   // AV
count if _tag & (SPI_drought_reg_seas_minfail | SPI_drought_reg_seas_fitfail)   // AV
list Territory_ID meteo_quarter SPI_drought_reg_seas_npos SPI_drought_reg_seas_nref if _tag & (SPI_drought_reg_seas_minfail | SPI_drought_reg_seas_fitfail), noobs   // AV
drop _tag   // AV
drop grp_rs   // AV
sort ${Territory_ID} t_var

* SPI assertions account for regional groups intentionally suppressed by the minimum-sample rule.
assert missing(SPI_3_reg) if SPI_3_reg_minfail == 1 | SPI_3_reg_fitfail == 1   // AV
assert missing(SPI_1_reg) if SPI_1_reg_minfail == 1 | SPI_1_reg_fitfail == 1   // AV
assert missing(SPI_drought_reg) if SPI_drought_reg_minfail == 1 | SPI_drought_reg_fitfail == 1   // AV
assert missing(SPI_drought_reg_seas) if SPI_drought_reg_seas_minfail == 1 | SPI_drought_reg_seas_fitfail == 1   // AV

assert !missing(SPI_3_reg) if !missing(pr_max_3day) & ///
    SPI_3_reg_minfail == 0 & SPI_3_reg_fitfail == 0   // AV
assert !missing(SPI_1_reg) if !missing(pr_total) & ///
    SPI_1_reg_minfail == 0 & SPI_1_reg_fitfail == 0   // AV
assert !missing(SPI_drought_reg) if !missing(pr_accumulated) & ///
    SPI_drought_reg_minfail == 0 & SPI_drought_reg_fitfail == 0   // AV
assert !missing(SPI_drought_reg_seas) if !missing(pr_season) & ///
    SPI_drought_reg_seas_minfail == 0 & SPI_drought_reg_seas_fitfail == 0   // AV

* Share of drought quarters. Regional SPI in 1991-2020: about 0.067 if the gamma
* distribution fits (log of 11 Dec 2026: 0.073)
sum indicator_rainfall indicator_rainfall_reg indicator_rainfall_reg_seas   // AV
sum indicator_rainfall_reg indicator_rainfall_reg_seas if inrange(year, 1991, 2020)   // AV

* Which season / quarter makes a year a drought year (estimation years)
tab meteo_quarter indicator_rainfall_reg_seas if inrange(year,1995,2022), row
tab quarter       indicator_rainfall_reg      if inrange(year,1995,2022), row

* Overlap of the summer drought with the summer heatwave
* (the August row carries both JJA and JAS)
tab indicator_rainfall_reg_seas hotsummer_2C if meteo_quarter == 3 & inrange(year,1995,2022), row
tab indicator_rainfall_reg      hotsummer_2C if quarter == 3       & inrange(year,1995,2022), row

**************** convert the quarterly data in annual series 

bysort ${Territory_ID} ${year}: egen aux_hotsummer_2C = max(hotsummer_2C)
bysort ${Territory_ID} ${year}: egen aux_hotwinter_2C= max(hotwinter_2C)
bysort ${Territory_ID} ${year}: egen aux_hotautumn_2C = max(hotautumn_2C)
bysort ${Territory_ID} ${year}: egen aux_hotspring_2C= max(hotspring_2C)

bysort ${Territory_ID} ${year}: egen aux_hotsummer_175C = max(hotsummer_175C)
bysort ${Territory_ID} ${year}: egen aux_hotwinter_175C= max(hotwinter_175C)
bysort ${Territory_ID} ${year}: egen aux_hotautumn_175C = max(hotautumn_175C)
bysort ${Territory_ID} ${year}: egen aux_hotspring_175C= max(hotspring_175C)

bysort ${Territory_ID} ${year}: egen aux_hotsummer_225C = max(hotsummer_225C)
bysort ${Territory_ID} ${year}: egen aux_hotwinter_225C= max(hotwinter_225C)
bysort ${Territory_ID} ${year}: egen aux_hotautumn_225C = max(hotautumn_225C)
bysort ${Territory_ID} ${year}: egen aux_hotspring_225C= max(hotspring_225C)

drop hotsummer_2C hotautumn_2C hotwinter_2C hotspring_2C hotsummer_175C hotautumn_175C hotwinter_175C hotspring_175C hotsummer_225C hotautumn_225C hotwinter_225C hotspring_225C 

rename aux_hotsummer_2C hotsummer_2C
rename aux_hotwinter_2C hotwinter_2C
rename aux_hotautumn_2C  hotautumn_2C
rename aux_hotspring_2C hotspring_2C

rename aux_hotsummer_175C hotsummer_175C
rename aux_hotspring_175C hotspring_175C
rename aux_hotwinter_175C hotwinter_175C
rename aux_hotautumn_175C hotautumn_175C

rename aux_hotsummer_225C hotsummer_225C
rename aux_hotspring_225C  hotspring_225C 
rename aux_hotwinter_225C  hotwinter_225C 
rename aux_hotautumn_225C hotautumn_225C 

**** Define variable to capture baseline climate of regions  

*** Hot/medium/cold regions terciles (1 "Cold" 2 "Medium" 3 "Hot")
xtile Baseline_climate=meteor_avgtemp_quarter_hist if summer ==1,n(3)
by Territory_ID, sort: fillmissing Baseline_climate, with(max) 

* AV: replaces the authors' 'keep if quarter == 3'; any row works because all kept variables are annual
bysort Territory_ID year: keep if _n == 1   // AV: any row: all kept variables are annual
isid Territory_ID year                      // AV: check: exactly one row per region-year

keep Territory_ID Country_ID name_latn year drought_event flood_event_monthlyaccum flood_event_max3days ///
      drought_event_reg drought_event_reg_seas drought_jas_reg drought_jja_reg_seas flood_event_max3days_reg flood_event_monthlyaccum_reg /// AV: regional SPI
     hotwinter_2C hotsummer_2C hotautumn_2C hotspring_2C hotsummer_175C hotwinter_175C hotautumn_175C hotspring_175C hotsummer_225C hotwinter_225C hotautumn_225C hotspring_225C Baseline_climate   // AV: regional SPI variables added

* Diagnostics: count missing annual outcomes/event classifications before merging macro data.
misstable summarize   // AV

**** Label variables 

label variable year "Year"
label variable Baseline_climate "1Cold 2medium 3hot regions"
label variable flood_event_max3days "Flood event: Baseline"
label variable flood_event_monthlyaccum "Flood event: robust check"
label variable drought_event "Drought event: Baseline"
label variable drought_event_reg_seas       "Drought event: regional SPI, meteorological seasons (AV)"   // AV
label variable flood_event_max3days_reg     "Flood event: regional SPI (AV)"   // AV
label variable flood_event_monthlyaccum_reg "Flood event robust check: regional SPI (AV)"   // AV
label variable drought_event_reg            "Drought event: regional SPI (AV)"   // AV
label variable drought_jas_reg              "Summer drought, Jul-Sep quarter: regional SPI (AV)"   // AV
label variable drought_jja_reg_seas         "Summer drought, Jun-Aug season: regional SPI (AV)"   // AV

label variable hotsummer_2C "Heatwave summer 2Celcius: Baseline"
label variable hotsummer_175C "Heatwave summer 1.75Celcius: Robustness check"
label variable hotsummer_225C "Heatwave summer 2.25Celcius: Robustness check"

label variable hotspring_2C "Heatwave spring 2Celcius"
label variable hotspring_175C "Heatwave spring 1.75Celcius"
label variable hotspring_225C "Heatwave spring 2.25Celcius"

label variable hotwinter_2C "Heatwave winter 2Celcius"
label variable hotwinter_175C "Heatwave  winter 1.75Celcius"
label variable hotwinter_225C "Heatwave  winter 2.25Celcius"

label variable hotautumn_2C "Heatwave autumn 2Celcius"
label variable hotautumn_175C "Heatwave autumn 1.75Celcius"
label variable hotautumn_225C "Heatwave  autumn 2.25Celcius"

* AV: does the summer drought overlaps with the heatwaves much more under seasons?
pwcorr drought_event_reg drought_event_reg_seas hotsummer_2C if inrange(year,1995,2022)

****** merge with macro dataset

merge 1:1 Territory_ID year using "$repo/Macrodata_NUTS3.dta" // AV: local copy; merge with macro data
tab Territory_ID if _merge == 2 // AV: no climate data: 14 outermost regions
tab Territory_ID year if _merge == 1 // AV: no macro data: 10 region-years in EL412, EL413 and MT002
* AV: Income_group is computed before dropping the 14 outermost regions (_merge == 2):
* the authors keep all merged rows, so this reproduces their tercile cut-offs
*** Income regions terciles (1 "Low income" 2 "Middle income" 3 "High income")
xtile Income_group=gdp_per_capita, n(3)
label variable Income_group "1low 2middle 3high income regions"
keep if _merge == 3 | _merge == 1   // AV: keeps everything with climate data (the authors keep all rows)
drop _merge

*** AV: fixed income groups per region
* terciles of each region's average GDP per capita in 1995-1999, computed
* across regions (one value per region), so a region stays in one group
egen gdppc_9599 = mean(cond(inrange(year, 1995, 1999), gdp_per_capita, .)), by(Territory_ID)   // AV
egen byte _tag = tag(Territory_ID) if !missing(gdppc_9599)    // AV: one row per region
xtile _grp = gdppc_9599 if _tag == 1, n(3)                    // AV: terciles of regions
egen Income_group_fixed = max(_grp), by(Territory_ID)          // AV: copy to all years
drop _tag _grp   // AV
label variable Income_group_fixed "1low 2middle 3high: region's avg GDP p.c. 1995-1999"   // AV

* checks: about a third of regions per group, and how often the authors' group differs
egen byte _tag = tag(Territory_ID)   // AV
tab Income_group_fixed if _tag, missing   // AV
tab Income_group Income_group_fixed if inrange(year, 1995, 2022), row   // AV
drop _tag   // AV

* switches across income groups
egen _min = min(Income_group), by(Territory_ID)   // AV
egen _max = max(Income_group), by(Territory_ID)   // AV
egen byte _tag = tag(Territory_ID)   // AV
count if _tag & _min != _max & !missing(_min)    // AV: regions that switch group at least once
tab year Income_group if inlist(year, 1995, 2008, 2022), row   // AV
drop _min _max _tag   // AV

*** AV: the authors' year filter (keep if year > 1994; drop if year > 2022) is not applied here

save  "$robust/Final_data_unfiltered.dta", replace // AV: new path and name; Final data for analysis 
log close   // AV