* NEW: region-specific SPI, no year filter at end
* MISSING: changes for missing precipitation/temperature are marked with MISSING
capture log close
log using "$output/01_prepare_data_local.log", replace text
********************** Prepare the Data
**** Required STATA Packages 
ssc install tsspell
ssc install gammafit
ssc install fillmissing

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
* Usage: spi_regional <variable> <group variable> <new SPI variable> [<reference condition>]
*   The optional reference condition restricts the FIT to some years, e.g.
*   inrange(year,1991,2020)  (written without spaces: it is one argument).
capture program drop spi_regional
program define spi_regional
    args x group newvar ref
    if `"`ref'"' == "" local ref 1                             // default: fit on all years
    tempvar inref pos lnx m lm A a b nall npos q G H
    gen byte `inref' = (`ref')
    gen byte `pos' = (`x' > 0) & !missing(`x')
    gen double `lnx' = ln(`x') if `pos' & `inref'
    bysort `group': egen double `m'  = mean(cond(`pos' & `inref', `x', .))
    bysort `group': egen double `lm' = mean(`lnx')
    gen double `A' = ln(`m') - `lm'
    gen double `a' = (1 + sqrt(1 + 4*`A'/3)) / (4*`A')       // shape
    gen double `b' = `m' / `a'                                 // scale
    bysort `group': egen `nall' = count(cond(`inref', `x', .))
    bysort `group': egen `npos' = total(`pos' & `inref')
    gen double `q' = 1 - `npos'/`nall'                         // share of zeros
    gen double `G' = gammap(`a', `x'/`b') if `pos'             // applied to ALL years
    replace `G' = 0 if `x' == 0
    gen double `H' = `q' + (1 - `q')*`G'
    replace `H' = min(max(`H', 1e-12), 1 - 1e-12) if !missing(`H')
    gen double `newvar' = invnormal(`H')
end

********************** Import the raw data from the local clone
                 
* all country files in raw_files (Data_AL.csv, Data_DE_part1.csv, ...)
local files : dir "$repo/raw_files" files "Data_*.csv", respectcase

local first = 1
foreach file of local files {
    display "Importing `file'"
    quietly import delimited "$repo/raw_files/`file'", clear
    if !`first' append using "raw_data.dta"
    save "raw_data.dta", replace
    local first = 0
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
* MISSING: a season counts only if all three months have a temperature. Otherwise the
* season mean comes from one or two months only (e.g. the first winter has no December)
egen n_t_season = count(t_mean), by(${Territory_ID} meteo_quarter meteo_only_year)
replace temp_meteo_quarter = . if n_t_season < 3
drop n_t_season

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
local spi_ref inrange(year,1991,2020)      // reference period for spi_regional (no spaces!)

* AV: 8 months have tiny negative precipitation (numerical artefacts of the
* gridded data; dry summer months on the North Aegean islands). Set to zero.
replace pr_max_3day = 0 if pr_max_3day < 0
replace pr_total    = 0 if pr_total < 0
count if pr_total == 0                     // months without precipitation (kept)

******************* Estimate SPI index to predict hazard of floods 

 *** Baseline metric (flood metric using three days maximum precipitation)
gammafit pr_max_3day if pr_max_3day > 0, vce(cluster Territory_ID)
gen double Probability_3 = gammap(e(alpha), pr_max_3day/e(beta))
gen SPI_3 = invnorm(Probability_3) // SPI Index using max three days precipitation using three days accumulation period 
assert !missing(SPI_3) if pr_max_3day > 0 & !missing(pr_max_3day)   // no probability rounded to 1

gen hazard_max3days = .
replace hazard_max3days = 7 if  SPI_3 >= 2 // extreme wet
replace hazard_max3days = 6 if    inrange(SPI_3,1.5,1.999)  // very wet
replace hazard_max3days = 5 if     inrange(SPI_3,1.0,1.499)  // moderate wet
replace hazard_max3days = 4 if inrange(SPI_3,-0.999,0.999) // near normal
replace hazard_max3days = 3 if inrange(SPI_3,-1.499,-1.0) // moderate dryness 
replace hazard_max3days = 2 if inrange(SPI_3,-1.999,-1.5)  // severe dryness 
replace hazard_max3days = 1 if SPI_3 <=-2 // extreme dryness 
replace hazard_max3days = . if SPI_3 == .
g hazard_max3days_label= word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_max3days)

gen flood_max3days = .
replace flood_max3days  = 1 if hazard_max3days == 7 
replace flood_max3days  = 0 if flood_max3days ==.
replace flood_max3days  = . if missing(pr_max_3day)    // MISSING: missing precipitation is not "no flood"
* (months with zero precipitation stay 0: their SPI_3 is missing, but they are observed)

* MISSING: annual event = at least one flood month in the year. "No event" only if
* all 12 months are observed, otherwise missing. egen max gives the same result as the
* authors' tsspell version and does not depend on how tsspell treats missing values.
egen nm_pr3 = count(pr_max_3day), by(ID_var year)      // observed months per region-year
egen flood_event_max3days = max(flood_max3days), by(ID_var year)
replace flood_event_max3days = . if flood_event_max3days == 0 & nm_pr3 < 12

sort ${Territory_ID} t_var

*** Robustness check (flood metric using total average precipitation in a given month)

gammafit pr_total if pr_total > 0, vce(cluster Territory_ID)
gen double Probability_1 = gammap(e(alpha), pr_total/e(beta))
gen SPI_1 = invnorm(Probability_1) // SPI Index using average precipitaion using monthly accumulation period
assert !missing(SPI_1) if pr_total > 0 & !missing(pr_total)

******************* define SPI_1 index using monthly accumulation

gen hazard_monthlyaccum = .
replace hazard_monthlyaccum = 7 if  SPI_1 >= 2 // extreme wet 
replace hazard_monthlyaccum = 6 if    inrange(SPI_1,1.5,1.999)  // very wet
replace hazard_monthlyaccum = 5 if     inrange(SPI_1,1.0,1.499)  // moderate wet
replace hazard_monthlyaccum = 4 if inrange(SPI_1,-0.999,0.999) // near normal
replace hazard_monthlyaccum = 3 if inrange(SPI_1,-1.499,-1.0) // moderate dryness 
replace hazard_monthlyaccum = 2 if inrange(SPI_1,-1.999,-1.5)  // severe dryness 
replace hazard_monthlyaccum = 1 if SPI_1 <=-2 // extreme dryness 
replace hazard_monthlyaccum = . if SPI_1 == .
g flood_monthlyaccum_label = word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_monthlyaccum)

gen flood_monthlyaccum = .
replace flood_monthlyaccum  = 1 if hazard_monthlyaccum == 7 
replace flood_monthlyaccum  = 0 if flood_monthlyaccum ==.
replace flood_monthlyaccum  = . if missing(pr_total)    // MISSING: missing precipitation is not "no flood"

* MISSING: annual event as above ("no event" only for complete years)
egen nm_prtot = count(pr_total), by(ID_var year)       // observed months per region-year
egen flood_event_monthlyaccum = max(flood_monthlyaccum), by(ID_var year)
replace flood_event_monthlyaccum = . if flood_event_monthlyaccum == 0 & nm_prtot < 12

*** NEW: the same two flood metrics with a region-specific SPI
* one gamma fit per region and calendar month (reference period 1991-2020);
* thresholds as in the paper (SPI >= 2 in any month of the year = flood event)
egen grp_rm = group(ID_var month)

spi_regional pr_max_3day grp_rm SPI_3_reg `spi_ref'
gen flood_max3days_reg = (SPI_3_reg >= 2 & !missing(SPI_3_reg)) if !missing(pr_max_3day)   // MISSING: if added
egen flood_event_max3days_reg = max(flood_max3days_reg), by(ID_var year)
replace flood_event_max3days_reg = . if flood_event_max3days_reg == 0 & nm_pr3 < 12   // MISSING

spi_regional pr_total grp_rm SPI_1_reg `spi_ref'
gen flood_monthlyaccum_reg = (SPI_1_reg >= 2 & !missing(SPI_1_reg)) if !missing(pr_total)   // MISSING: if added
egen flood_event_monthlyaccum_reg = max(flood_monthlyaccum_reg), by(ID_var year)
replace flood_event_monthlyaccum_reg = . if flood_event_monthlyaccum_reg == 0 & nm_prtot < 12   // MISSING

drop grp_rm
sort ${Territory_ID} t_var

assert !missing(SPI_3_reg) if !missing(pr_max_3day)    // every group could be fitted
assert !missing(SPI_1_reg) if !missing(pr_total)
* share of flood months; regional: about 0.023 by construction
* (deviations show changes outside the reference period)
sum flood_max3days flood_max3days_reg

list Territory_ID year month pr_max_3day if abs(SPI_3_reg) > 7

* Monthly flood SPIs for the diagnostics in 06_spi_comparison.do
preserve
keep Territory_ID year month pr_max_3day Probability_3 SPI_3 SPI_3_reg flood_max3days flood_max3days_reg
save "$robust/spi_monthly.dta", replace
restore


********************Define droughts

******************* Precipitation Anomalies to define droughts

*SPI Index with quarterly accumulation period 

egen pr_accumulated = mean(pr_total), by (${Territory_ID} quarter year) // quarterly average of precipitation 
* MISSING: incomplete calendar quarters (same check as for the seasons below)
egen n_months_q = count(pr_total), by(${Territory_ID} quarter year)
replace pr_accumulated = . if n_months_q < 3
drop n_months_q

* AV robustness: the same on meteorological seasons (as the heatwaves)
egen pr_season = mean(pr_total), by(${Territory_ID} meteo_quarter meteo_only_year)
egen n_months = count(pr_total), by(${Territory_ID} meteo_quarter meteo_only_year)
replace pr_season = . if n_months < 3        // incomplete seasons (first winter has no December)
drop n_months

* Collapse data to quarterly level and estimate the SPI index based on 3 months accumulation period
* (months 2, 5, 8, 11: one row per calendar quarter and per meteorological season)

keep if month == 2 | month == 5 | month == 8 | month == 11 // dataset is now quarterly data 

assert pr_accumulated > 0 if !missing(pr_accumulated)   // no completely dry quarter: zeros need no extra treatment

gammafit pr_accumulated if pr_accumulated > 0, vce(cluster Territory_ID)
gen double Probability_drought = gammap(e(alpha), pr_accumulated/e(beta))
gen SPI_drought = invnorm(Probability_drought) // SPI Index using average precipitaion using monthly accumulation period
assert !missing(SPI_drought) if !missing(pr_accumulated)

* NEW: check gap in authors' drought classification: values between -2 and -1.999?
count if SPI_drought > -2 & SPI_drought < -1.999 // 6 quarters have SPI between -2 and -1.999!

** define hazard
******************* define SPI_drought index using accumulated precipitaion for 3 months
gen hazard_drought = .
replace hazard_drought = 7 if  SPI_drought >= 2 // extreme wet 
replace hazard_drought = 6 if    inrange(SPI_drought,1.5,1.999)  // very wet
replace hazard_drought = 5 if     inrange(SPI_drought,1.0,1.499)  // moderate wet
replace hazard_drought = 4 if inrange(SPI_drought,-0.999,0.999) // near normal
replace hazard_drought = 3 if inrange(SPI_drought,-1.499,-1.0) // moderate dryness 
replace hazard_drought = 2 if SPI_drought > -2 & SPI_drought <= -1.5  // severe dryness (AV: no gap to -2)
replace hazard_drought = 1 if SPI_drought <=-2 // extreme dryness 
replace hazard_drought = . if SPI_drought == .
g hazarddrought = word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_drought)

* MISSING: a missing hazard_drought counts as > 2 in Stata, so missing precipitation
* was coded 0. SPI <= -1.5 is the same as hazard 1 or 2; SPI values in the gaps between
* the hazard categories were coded 0 before and still are.
gen indicator_rainfall = (SPI_drought <= -1.5) if !missing(SPI_drought)

* MISSING: annual event = at least one drought quarter; "no event" only if all four
* calendar quarters are complete. (tsspell removed: its output was not used.)
egen nq_cal = count(pr_accumulated), by(ID_var year)    // complete calendar quarters per year
egen drought_event = max(indicator_rainfall), by(ID_var year)
replace drought_event = . if drought_event == 0 & nq_cal < 4
sort ${Territory_ID} t_var

*** NEW: drought metric with a region-specific SPI
* one gamma fit per region and calendar quarter (reference period 1991-2020);
* threshold as in the paper (SPI <= -1.5 in any quarter of the year = drought event)
egen grp_rq = group(ID_var quarter)
spi_regional pr_accumulated grp_rq SPI_drought_reg `spi_ref'
gen indicator_rainfall_reg = (SPI_drought_reg <= -1.5) if !missing(SPI_drought_reg)
tab year, sum(indicator_rainfall_reg) means      // regional drought rate by year
egen drought_event_reg = max(indicator_rainfall_reg), by(ID_var year)
replace drought_event_reg = . if drought_event_reg == 0 & nq_cal < 4   // MISSING
drop grp_rq

*** NEW robustness: the same on meteorological seasons
* The winter of year y (Dec y-1 to Feb y) sits in the February row, so it
* counts towards year y, as for the heatwaves.
egen grp_rs = group(ID_var meteo_quarter)
spi_regional pr_season grp_rs SPI_drought_reg_seas `spi_ref'
gen indicator_rainfall_reg_seas = (SPI_drought_reg_seas <= -1.5) if !missing(SPI_drought_reg_seas)
tab year, sum(indicator_rainfall_reg_seas) means // regional drought rate by year (seasonal variant)
egen drought_event_reg_seas = max(indicator_rainfall_reg_seas), by(ID_var year)
egen nq_seas = count(pr_season), by(ID_var year)       // MISSING: complete seasons per year
replace drought_event_reg_seas = . if drought_event_reg_seas == 0 & nq_seas < 4
drop grp_rs
sort ${Territory_ID} t_var

assert !missing(SPI_drought_reg) if !missing(pr_accumulated)
* share of drought quarters; regional: about 0.067 by construction
sum indicator_rainfall indicator_rainfall_reg indicator_rainfall_reg_seas

**************** convert the quarterly data in annual series 
* MISSING: each heatwave variable has one row per year here (its season), so it is
* missing exactly when that season is incomplete; no extra check needed.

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

keep if quarter == 3 // select any quarter to convert it into annual data

keep Territory_ID Country_ID name_latn year drought_event flood_event_monthlyaccum flood_event_max3days ///
      drought_event_reg drought_event_reg_seas flood_event_max3days_reg flood_event_monthlyaccum_reg /// AV: regional SPI
     hotwinter_2C hotsummer_2C hotautumn_2C hotspring_2C hotsummer_175C hotwinter_175C hotautumn_175C hotspring_175C hotsummer_225C hotwinter_225C hotautumn_225C hotspring_225C Baseline_climate 

* MISSING: number of region-years with missing values, per variable
misstable summarize

**** Label variables 

label variable year "Year"
label variable Baseline_climate "1Cold 2medium 3hot regions"
label variable flood_event_max3days "Flood event: Baseline"
label variable flood_event_monthlyaccum "Flood event: robust check"
label variable drought_event "Drought event: Baseline"
label variable drought_event_reg_seas       "Drought event: regional SPI, meteorological seasons (AV)"
label variable flood_event_max3days_reg     "Flood event: regional SPI (AV)"
label variable flood_event_monthlyaccum_reg "Flood event robust check: regional SPI (AV)"
label variable drought_event_reg            "Drought event: regional SPI (AV)"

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


****** merge with macro dataset

merge 1:1 Territory_ID year using "$repo/Macrodata_NUTS3.dta" // merge with macro data
tab Territory_ID if _merge == 2 // no climate data: 14 outermost regions
tab Territory_ID year if _merge == 1 // no macro data: 10 region-years in EL412, EL413 and MT002
keep if _merge == 3 | _merge == 1 // NEW: keeps everything with climate data
drop _merge

*** Income regions terciles (1 "Low income" 2 "Middle income" 3 "High income")
xtile Income_group=gdp_per_capita, n(3)
label variable Income_group "1low 2middle 3high income regions"

*** NEW: fixed income groups per region
* terciles of each region's average GDP per capita in 1995-1999, computed
* across regions (one value per region), so a region stays in one group
egen gdppc_9599 = mean(cond(inrange(year, 1995, 1999), gdp_per_capita, .)), by(Territory_ID)
egen byte _tag = tag(Territory_ID) if !missing(gdppc_9599)    // one row per region
xtile _grp = gdppc_9599 if _tag == 1, n(3)                    // terciles of regions
egen Income_group_fixed = max(_grp), by(Territory_ID)          // copy to all years
drop _tag _grp
label variable Income_group_fixed "1low 2middle 3high: region's avg GDP p.c. 1995-1999"

* checks: about a third of regions per group, and how often the authors' group differs
egen byte _tag = tag(Territory_ID)
tab Income_group_fixed if _tag, missing
tab Income_group Income_group_fixed if inrange(year, 1995, 2022), row
drop _tag

* switches across income groups
egen _min = min(Income_group), by(Territory_ID)
egen _max = max(Income_group), by(Territory_ID)
egen byte _tag = tag(Territory_ID)
count if _tag & _min != _max & !missing(_min)    // regions that switch group at least once
tab year Income_group if inlist(year, 1995, 2008, 2022), row
drop _min _max _tag

*** Authors filter time period before generating clean controls - dropped here!

save  "$robust/Final_data_unfiltered.dta", replace // Final data for analysis 
log close