/*==================================================
project:       Comment on Usman, Gonzalez-Torres Fernandez and Parker,
               "Going NUTS" (European Economic Review, 2025): robustness
Do-file:       01_prepare_data.do
Purpose:       builds the analysis data: the authors' pooled SPI as the
               replication baseline, plus region-specific SPI measures on
               a fixed 1991-2020 reference period
Author:        original code: Usman, Gonzalez-Torres Fernandez and Parker;
               changes marked "AV": Antonia Vogel
E-mail:        antonia.vogel@kielinstitut.de
url:           https://github.com/antoniavogel/GoingNUTS-robustness
Dependencies:  gammafit, fillmissing (ssc); the authors' combine.ado
----------------------------------------------------
Creation Date:     11 May 2025 (authors' prepare_data.do)
Modification Date: 22 Dec 2026
Do-file version:   01
References:        McKee, Doesken and Kleist (1993); WMO (2012),
                   Standardized Precipitation Index User Guide
Needs:             the authors' climate files (read by combine.ado) and
                   Macrodata_NUTS3.dta from their GitHub repository
Output:            $robust/spi_monthly.dta
                   $robust/Final_data_AV.dta
                   $output/01_prepare_data.log
                   $repo/raw_data.dta (written by the authors'
                   combine.ado; not in the repository)
==================================================*/

capture log close
log using "$output/01_prepare_data.log", replace text

********************** Prepare the Data
**** Required STATA Packages 
foreach p in gammafit fillmissing{
    capture which `p'
    if _rc ssc install `p', replace
}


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
capture program drop spi_regional   
program define spi_regional
    
	* Arguments: x group newvar reference_condition minimum_positive_obs
    args x group newvar ref minpos expectedref
    if `"`ref'"' == "" local ref 1 // if no ref specified, all obs are eligible for parameter estimation
    if `"`minpos'"' == "" local minpos 10 // if no minpos specified, it becomes 10
	if `"`expectedref'"' == "" local expectedref 30 // expected nr of nonmissing obs in each group's ref period
	

    * Diagnostic variables; retained in dataset after program finishes
    local nposvar    `newvar'_npos // nr of positive precip obs in ref period
    local nrefvar    `newvar'_nref // nr of nonmissing precip obs in ref period
    local minfailvar `newvar'_minfail // indicates insufficient positive obs
    local fitfailvar `newvar'_fitfail // indicates invalid estimated gamma parameters
	local refshortvar `newvar'_refshort // dummy for expected nonmissing obs
	
	* Intermediate variables; removed when program exits
    tempvar inref pos obsref lnx m lm A a b nall npos q G H
    gen byte `inref' = (`ref') // identifies obs belonging to ref period
    gen byte `pos' = (`x' > 0) & !missing(`x') // identifies strictly positive precip obs
    gen byte `obsref' = !missing(`x') & `inref' // all nonmissing precip obs in ref period, incl zeros
    gen double `lnx' = ln(`x') if `pos' & `inref' // natural log of positive precip obs in ref period

    * Calculate group-specific precip statistics
    bysort `group': egen double `m'  = mean(cond(`pos' & `inref', `x', .)) // mean positive precip
    bysort `group': egen double `lm' = mean(`lnx') // mean log of positive precip
    bysort `group': egen long `nall' = total(`obsref') // total nr of ref obs
    bysort `group': egen long `npos' = total(`pos' & `inref') // nr of positive ref obs

    * Estimate the probability of zero precip
    gen double `q' = 1 - `npos'/`nall' if !missing(`nall') & `nall' > 0

    * Estimate the gamma distribution parameters using Thom's (1958) approximation
	* Program only estimates parameters if there are at least minpos positive obs
	* It also requires A>0: when all positive precip obs are identical, A=0
    gen double `A' = ln(`m') - `lm' if `m' > 0 & !missing(`m', `lm')
    gen double `a' = (1 + sqrt(1 + 4*`A'/3)) / (4*`A') ///
        if !missing(`A', `npos') & `A' > 0 & `npos' >= `minpos' // gamma shape parameter
    gen double `b' = `m' / `a' if `a' > 0 & !missing(`a') // gamma scale parameter

    * Flag groups with too few positive reference observations
    gen byte `minfailvar' = (missing(`npos') | `npos' < `minpos')

    * Also flag groups where the gamma parameters cannot be estimated validly
    gen byte `fitfailvar' = 0
    replace `fitfailvar' = 1 if `minfailvar' == 0 & ///
        (missing(`a') | `a' < 1e-10 | `a' > 1e17 | missing(`b') | `b' <= 0 | ///
         missing(`q') | `q' < 0 | `q' > 1)

    * Save the diagnostic counts
    gen long `nposvar' = `npos'
    gen long `nrefvar' = `nall'
	
	* Flag groups with fewer than expected reference observations.
	* Diagnostic only: this does NOT exclude groups from SPI estimation.
	gen byte `refshortvar' = (`nall' < `expectedref') if !missing(`nall')

    * Calculate the gamma CDF only for groups passing both validity checks
    gen double `G' = gammap(`a', `x'/`b') ///
        if `pos' & `minfailvar' == 0 & `fitfailvar' == 0
    replace `G' = 0 if `x' == 0 & `minfailvar' == 0 & `fitfailvar' == 0 // assign 0 for zero precip

    * Calculate the mixed cumulative distribution
    gen double `H' = `q' + (1 - `q')*`G' ///
        if !missing(`x') & `minfailvar' == 0 & `fitfailvar' == 0
		
	* Prevent probabilities of exactly zero or one
    replace `H' = min(max(`H', 1e-12), 1 - 1e-12) if !missing(`H')
	
	* Calculate the final SPI
    gen double `newvar' = invnormal(`H') if !missing(`H')
	
    * Group identifiers for diagnostics
    tempvar grouptag
    egen byte `grouptag' = tag(`group')
	
	* Report groups that failed SPI estimation
    quietly count if `grouptag' == 1 & ///
        (`minfailvar' == 1 | `fitfailvar' == 1)
    local nfailed = r(N)
    if `nfailed' > 0 {
        display as error ///
            "`nfailed' group(s) failed SPI estimation."
        display as text "Failed group diagnostics:"
        list `group' `nrefvar' `nposvar' ///
             `minfailvar' `fitfailvar' ///
             if `grouptag' == 1 & ///
             (`minfailvar' == 1 | `fitfailvar' == 1), noobs
    }
    else {
        display as result ///
            "All groups passed the SPI estimation checks."
    }
	
	* Report groups with incomplete reference periods
	quietly count if `grouptag' == 1 & `refshortvar' == 1
    local nshort = r(N)
    if `nshort' > 0 {
        display as error ///
            "`nshort' group(s) have fewer than `expectedref' reference observations."
        display as text "Incomplete reference-period diagnostics:"
        list `group' `nrefvar' `nposvar' ///
             if `grouptag' == 1 & `refshortvar' == 1, noobs
    }
    else {
        display as result ///
            "All groups have at least `expectedref' reference observations."
    }

end

********************** Import the Data from raw_files folder and merge using combine.ado file 
*ADO file 
combine, saveas("raw_data.dta") // this will store the file in STATA memory and local directory 

********************** Define the global variables 
global year year 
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
replace meteo_only_year = year + 1 if month == 12 // shift Dec into following year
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


**** Variables for heat shocks 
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

gen  hotautumn_225C =. 
replace hotautumn_225C = 1 if  temp_meteo_quarter_dev >2.25 & autumn==1 &  temp_meteo_quarter_dev!=.
replace hotautumn_225C = 1 if temp_meteo_quarter_dev == 2.25 & autumn==1 & temp_meteo_quarter_dev!=.
replace hotautumn_225C = 0 if  temp_meteo_quarter_dev<2.25 & autumn==1 &  temp_meteo_quarter_dev!=.

gen  hotwinter_225C =. 
replace hotwinter_225C = 1 if  temp_meteo_quarter_dev >2.25 & winter==1 &  temp_meteo_quarter_dev!=.
replace hotwinter_225C = 1 if temp_meteo_quarter_dev == 2.25 & winter==1 & temp_meteo_quarter_dev!=.
replace hotwinter_225C = 0 if  temp_meteo_quarter_dev<2.25 & winter==1 &  temp_meteo_quarter_dev!=.

gen  hotspring_225C =. 
replace hotspring_225C = 1 if  temp_meteo_quarter_dev >2.25 & spring==1 &  temp_meteo_quarter_dev!=.
replace hotspring_225C = 1 if temp_meteo_quarter_dev == 2.25 & spring==1 & temp_meteo_quarter_dev!=.
replace hotspring_225C = 0 if  temp_meteo_quarter_dev<2.25 & spring==1 &  temp_meteo_quarter_dev!=.


****************** Defining the floods 

**** Declare panel data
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

**** Clean negative precipitation values
foreach v in pr_total pr_max_3day {
    
	* Preserve original values (only once)
    capture confirm variable `v'_original
    if _rc {
        clonevar `v'_original = `v'
    }
    
	* Identify negative observations
    capture drop `v'_corrected
    gen byte `v'_corrected = ///
        (`v' < 0) if !missing(`v')

    quietly count if `v'_corrected == 1
    local ncorrected = r(N)

    * Replace negative values with zero
    replace `v' = 0 if `v'_corrected == 1

    * Verify that no negative values remain
    quietly count if `v' < 0 & !missing(`v')
    local nnegative = r(N)
    assert `v' >= 0 if !missing(`v')

    * Count zero observations
    quietly count if `v' == 0
    local nzero = r(N)

    * Display results
    display as text "--------------------------------------"
    display as text "Variable: `v'"
    display as result "Negative values corrected: `ncorrected'"
    display as result "Remaining negative values: `nnegative'"
    display as result "Zero observations: `nzero'"
    display as text "--------------------------------------"
}

******************* Estimate SPI index to predict hazard of floods
local spi_ref inrange(year,1991,2020) // reference period for regional SPI calculations
local spi_min_positive 10  // minimum positive obs per region x month/quarter/season

**** Baseline metric (flood metric using three days maximum precipitation)
gammafit pr_max_3day if pr_max_3day > 0, vce(cluster Territory_ID)   // positive values only
gen double Probability_3 = gammap(e(alpha), pr_max_3day/e(beta))   // double
gen double SPI_3 = invnormal(Probability_3)   // double
label variable SPI_3 "Authors' pooled gamma-standardized monthly Rx3day"
assert !missing(SPI_3) if pr_max_3day > 0 & !missing(pr_max_3day)   

* Categories without gaps; a boundary value goes to the more extreme category
gen hazard_max3days = .
replace hazard_max3days = 7 if !missing(SPI_3) & SPI_3 >= 2                     // extremely wet
replace hazard_max3days = 6 if !missing(SPI_3) & SPI_3 >= 1.5 & SPI_3 < 2       // very wet
replace hazard_max3days = 5 if !missing(SPI_3) & SPI_3 >= 1   & SPI_3 < 1.5     // moderately wet
replace hazard_max3days = 4 if !missing(SPI_3) & SPI_3 > -1   & SPI_3 < 1       // near normal
replace hazard_max3days = 3 if !missing(SPI_3) & SPI_3 > -1.5 & SPI_3 <= -1     // moderately dry
replace hazard_max3days = 2 if !missing(SPI_3) & SPI_3 > -2   & SPI_3 <= -1.5   // severely dry
replace hazard_max3days = 1 if !missing(SPI_3) & SPI_3 <= -2                    // extremely dry                   
assert !missing(hazard_max3days) if !missing(SPI_3)           // no gaps left
gen hazard_max3days_label = word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_max3days)

* A missing precipitation value remains missing; an observed zero is a non-flood.
gen byte flood_max3days = .   // byte
replace flood_max3days = 1 if !missing(SPI_3) & SPI_3 >= 2   
replace flood_max3days = 0 if !missing(SPI_3) & SPI_3 < 2   
replace flood_max3days = 0 if pr_max_3day == 0   

* AV: replaces the authors' tsset / tsspell / egen max(_seq) construction
* Annual event = any observed flood month. Annual non-event requires all 12 months
* to be classified (xtset above already rules out two rows for the same month).
egen byte n_flood3_valid = count(flood_max3days), by(ID_var year)   
egen byte flood_event_max3days = max(flood_max3days), by(ID_var year)   
replace flood_event_max3days = . if flood_event_max3days == 0 & n_flood3_valid < 12  

sort ${Territory_ID} t_var

**** Robustness check: monthly total precipitation
gammafit pr_total if pr_total > 0, vce(cluster Territory_ID)   // positive values only
gen double Probability_1 = gammap(e(alpha), pr_total/e(beta))   
gen double SPI_1 = invnormal(Probability_1)  
label variable SPI_1 "Authors' pooled gamma-standardized monthly precipitation total" 
assert !missing(SPI_1) if pr_total > 0 & !missing(pr_total)   

* Categories without gaps; a boundary value goes to the more extreme category
gen hazard_monthlyaccum = .
replace hazard_monthlyaccum = 7 if !missing(SPI_1) & SPI_1 >= 2                     // extremely wet
replace hazard_monthlyaccum = 6 if !missing(SPI_1) & SPI_1 >= 1.5 & SPI_1 < 2       // very wet
replace hazard_monthlyaccum = 5 if !missing(SPI_1) & SPI_1 >= 1   & SPI_1 < 1.5     // moderately wet
replace hazard_monthlyaccum = 4 if !missing(SPI_1) & SPI_1 > -1   & SPI_1 < 1       // near normal
replace hazard_monthlyaccum = 3 if !missing(SPI_1) & SPI_1 > -1.5 & SPI_1 <= -1     // moderately dry
replace hazard_monthlyaccum = 2 if !missing(SPI_1) & SPI_1 > -2   & SPI_1 <= -1.5   // severely dry
replace hazard_monthlyaccum = 1 if !missing(SPI_1) & SPI_1 <= -2                    // extremely dry
assert !missing(hazard_monthlyaccum) if !missing(SPI_1)           // no gaps left
gen flood_monthlyaccum_label = word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_monthlyaccum)

gen byte flood_monthlyaccum = .  
replace flood_monthlyaccum = 1 if !missing(SPI_1) & SPI_1 >= 2   
replace flood_monthlyaccum = 0 if !missing(SPI_1) & SPI_1 < 2   
replace flood_monthlyaccum = 0 if pr_total == 0   

* AV: replaces the authors' tsset / tsspell / egen max(_seq) construction
egen byte n_floodtot_valid = count(flood_monthlyaccum), by(ID_var year)   
egen byte flood_event_monthlyaccum = max(flood_monthlyaccum), by(ID_var year)   
replace flood_event_monthlyaccum = . if flood_event_monthlyaccum == 0 & n_floodtot_valid < 12   

**** Regional SPI: region x calendar month (1991-2020 reference period)
egen grp_rm = group(ID_var month)   

spi_regional pr_max_3day grp_rm SPI_3_reg `spi_ref' `spi_min_positive'   
label variable SPI_3_reg "Regional gamma-standardized monthly Rx3day"
gen byte flood_max3days_reg = (SPI_3_reg >= 2) if !missing(SPI_3_reg)   
replace flood_max3days_reg = 0 if pr_max_3day == 0     // zero precipitation is never a flood (also in failed groups)
egen byte n_flood3_reg_valid = count(flood_max3days_reg), by(ID_var year)   
egen byte flood_event_max3days_reg = max(flood_max3days_reg), by(ID_var year)   
replace flood_event_max3days_reg = . if flood_event_max3days_reg == 0 & n_flood3_reg_valid < 12   

spi_regional pr_total grp_rm SPI_1_reg `spi_ref' `spi_min_positive'  
label variable SPI_1_reg "Regional calendar-month SPI-1" 
gen byte flood_monthlyaccum_reg = (SPI_1_reg >= 2) if !missing(SPI_1_reg)   
replace flood_monthlyaccum_reg = 0 if pr_total == 0   
egen byte n_floodtot_reg_valid = count(flood_monthlyaccum_reg), by(ID_var year)   
egen byte flood_event_monthlyaccum_reg = max(flood_monthlyaccum_reg), by(ID_var year)   
replace flood_event_monthlyaccum_reg = . if flood_event_monthlyaccum_reg == 0 & n_floodtot_reg_valid < 12  

* Region x month groups without a regional SPI (too few positive values or
* failed fit). Expected: 0. See AV note (6) for what a failed group implies.
egen byte _tag = tag(grp_rm)                            // one row per region x month
count if _tag & (SPI_3_reg_minfail | SPI_3_reg_fitfail)   
list Territory_ID month SPI_3_reg_npos SPI_3_reg_nref if _tag & (SPI_3_reg_minfail | SPI_3_reg_fitfail), noobs   
count if _tag & (SPI_1_reg_minfail | SPI_1_reg_fitfail)   
list Territory_ID month SPI_1_reg_npos SPI_1_reg_nref if _tag & (SPI_1_reg_minfail | SPI_1_reg_fitfail), noobs
drop _tag 

* Share of classified flood months
sum flood_max3days flood_max3days_reg flood_monthlyaccum flood_monthlyaccum_reg   
sum flood_max3days_reg flood_monthlyaccum_reg if inrange(year, 1991, 2020)   

* Save monthly SPI diagnostics before reducing the data to quarterly rows.
preserve   
keep Territory_ID year month pr_max_3day Probability_3 SPI_3 SPI_3_reg ///
    flood_max3days flood_max3days_reg pr_total Probability_1 SPI_1 SPI_1_reg ///
    flood_monthlyaccum flood_monthlyaccum_reg SPI_3_reg_npos SPI_3_reg_nref ///
	SPI_3_reg_minfail SPI_3_reg_fitfail SPI_1_reg_npos SPI_1_reg_nref ///
	SPI_1_reg_minfail SPI_1_reg_fitfail SPI_3_reg_refshort SPI_1_reg_refshort
save "$robust/spi_monthly.dta", replace   
restore   

* Inspect unusually extreme regional SPI values (the numerical cap is about +/-7.03).
list Territory_ID year month pr_max_3day if abs(SPI_3_reg) > 7 & !missing(SPI_3_reg)   

drop grp_rm   
sort ${Territory_ID} t_var   

**** Drought measures
* Calendar-quarter mean precipitation must use all three monthly observations.
egen pr_accumulated = mean(pr_total), by(${Territory_ID} quarter year)
egen n_months_q = count(pr_total), by(${Territory_ID} quarter year)   
replace pr_accumulated = . if n_months_q != 3   
drop n_months_q  

* Meteorological-season precipitation must also use all three monthly observations.
egen pr_season = mean(pr_total), by(${Territory_ID} meteo_quarter meteo_only_year)   
egen n_months_season = count(pr_total), by(${Territory_ID} meteo_quarter meteo_only_year)   
replace pr_season = . if n_months_season != 3   
drop n_months_season   

* Keep the representative month for each calendar quarter/meteorological season.
keep if month == 2 | month == 5 | month == 8 | month == 11

assert pr_accumulated > 0 if !missing(pr_accumulated)   

gammafit pr_accumulated if pr_accumulated > 0, vce(cluster Territory_ID)   // positive values only
gen double Probability_drought = gammap(e(alpha), pr_accumulated/e(beta))   
gen double SPI_drought = invnormal(Probability_drought)   
assert !missing(SPI_drought) if !missing(pr_accumulated) & pr_accumulated > 0   

* Ordinal hazard classes are retained for descriptive purposes.
* Categories without gaps; a boundary value goes to the more extreme category
gen hazard_drought = .
replace hazard_drought = 7 if !missing(SPI_drought) & SPI_drought >= 2                     	   // extremely wet
replace hazard_drought = 6 if !missing(SPI_drought) & SPI_drought >= 1.5 & SPI_drought < 2     // very wet
replace hazard_drought = 5 if !missing(SPI_drought) & SPI_drought >= 1   & SPI_drought < 1.5   // moderately wet
replace hazard_drought = 4 if !missing(SPI_drought) & SPI_drought > -1   & SPI_drought < 1     // near normal
replace hazard_drought = 3 if !missing(SPI_drought) & SPI_drought > -1.5 & SPI_drought <= -1   // moderately dry
replace hazard_drought = 2 if !missing(SPI_drought) & SPI_drought > -2   & SPI_drought <= -1.5 // severely dry
replace hazard_drought = 1 if !missing(SPI_drought) & SPI_drought <= -2                        // extremely dry
assert !missing(hazard_drought) if !missing(SPI_drought)	// no gaps left
gen hazard_drought_label = word("extremely_dry very_dry moderately_dry normal_precipitation moderately_wet very_wet extremely_wet", hazard_drought)

* Define binary drought directly from the continuous SPI threshold (no category gaps).
gen byte indicator_rainfall = (SPI_drought <= -1.5) if !missing(SPI_drought)   

* Annual event = any drought quarter; non-event requires all 4 quarters to be classified.
egen byte n_drought_pooled_valid = count(indicator_rainfall), by(ID_var year)   
egen byte drought_event = max(indicator_rainfall), by(ID_var year)   
replace drought_event = . if drought_event == 0 & n_drought_pooled_valid < 4   

*** Regional drought SPI: region x calendar quarter (1991-2020 reference period)
egen grp_rq = group(ID_var quarter)   
spi_regional pr_accumulated grp_rq SPI_drought_reg `spi_ref' `spi_min_positive'   
gen byte indicator_rainfall_reg = ///
    (SPI_drought_reg <= -1.5) if !missing(SPI_drought_reg)   
tab year, sum(indicator_rainfall_reg) means   

egen byte n_drought_reg_valid = count(indicator_rainfall_reg), by(ID_var year)   
egen byte drought_event_reg = max(indicator_rainfall_reg), by(ID_var year)   
replace drought_event_reg = . if drought_event_reg == 0 & n_drought_reg_valid < 4   
* Summer drought: the July-September quarter (row of August; used in 07, section 3.5)  
egen byte drought_jas_reg = max(cond(quarter == 3, indicator_rainfall_reg, .)), by(ID_var year)   

* Region x quarter groups without a regional SPI. Expected: 0.
egen byte _tag = tag(grp_rq)   
count if _tag & (SPI_drought_reg_minfail | SPI_drought_reg_fitfail)   
list Territory_ID quarter SPI_drought_reg_npos SPI_drought_reg_nref if _tag & (SPI_drought_reg_minfail | SPI_drought_reg_fitfail), noobs   
drop _tag   
drop grp_rq   

**** Regional drought SPI: region x meteorological season (robustness)
* The winter ending in year y is represented by February of year y.
egen grp_rs = group(ID_var meteo_quarter)   
spi_regional pr_season grp_rs SPI_drought_reg_seas `spi_ref' `spi_min_positive'   
gen byte indicator_rainfall_reg_seas = ///
    (SPI_drought_reg_seas <= -1.5) if !missing(SPI_drought_reg_seas)   
tab year, sum(indicator_rainfall_reg_seas) means  

egen byte n_drought_seas_valid = count(indicator_rainfall_reg_seas), by(ID_var year)   
egen byte drought_event_reg_seas = max(indicator_rainfall_reg_seas), by(ID_var year)   
replace drought_event_reg_seas = . if drought_event_reg_seas == 0 & n_drought_seas_valid < 4   
* Summer drought: the June-August season (row of August; used in 07, section 3.5)  
egen byte drought_jja_reg_seas = max(cond(meteo_quarter == 3, indicator_rainfall_reg_seas, .)), by(ID_var year)   

* Region x season groups without a regional SPI. Expected: 0.
egen byte _tag = tag(grp_rs)   
count if _tag & (SPI_drought_reg_seas_minfail | SPI_drought_reg_seas_fitfail)   
list Territory_ID meteo_quarter SPI_drought_reg_seas_npos SPI_drought_reg_seas_nref if _tag & (SPI_drought_reg_seas_minfail | SPI_drought_reg_seas_fitfail), noobs  
drop _tag   
drop grp_rs   
sort ${Territory_ID} t_var

* SPI assertions account for regional groups intentionally suppressed by the minimum-sample rule.
assert missing(SPI_3_reg) if SPI_3_reg_minfail == 1 | SPI_3_reg_fitfail == 1   
assert missing(SPI_1_reg) if SPI_1_reg_minfail == 1 | SPI_1_reg_fitfail == 1   
assert missing(SPI_drought_reg) if SPI_drought_reg_minfail == 1 | SPI_drought_reg_fitfail == 1   
assert missing(SPI_drought_reg_seas) if SPI_drought_reg_seas_minfail == 1 | SPI_drought_reg_seas_fitfail == 1   

assert !missing(SPI_3_reg) if !missing(pr_max_3day) & ///
    SPI_3_reg_minfail == 0 & SPI_3_reg_fitfail == 0   
assert !missing(SPI_1_reg) if !missing(pr_total) & ///
    SPI_1_reg_minfail == 0 & SPI_1_reg_fitfail == 0   
assert !missing(SPI_drought_reg) if !missing(pr_accumulated) & ///
    SPI_drought_reg_minfail == 0 & SPI_drought_reg_fitfail == 0   
assert !missing(SPI_drought_reg_seas) if !missing(pr_season) & ///
    SPI_drought_reg_seas_minfail == 0 & SPI_drought_reg_seas_fitfail == 0   

* Share of classified drought quarters
sum indicator_rainfall indicator_rainfall_reg indicator_rainfall_reg_seas   
sum indicator_rainfall_reg indicator_rainfall_reg_seas if inrange(year, 1991, 2020)   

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

* Hot/medium/cold regions terciles (1 "Cold" 2 "Medium" 3 "Hot")
xtile Baseline_climate = meteor_avgtemp_quarter_hist if summer == 1, nq(3)
by Territory_ID, sort: fillmissing Baseline_climate, with(max) 

* AV: replaces the authors' 'keep if quarter == 3'; any row works because all kept variables are annual
bysort Territory_ID year: keep if _n == 1   // any row: all kept variables are annual
isid Territory_ID year                      // check: exactly one row per region-year

keep Territory_ID Country_ID name_latn year drought_event flood_event_monthlyaccum flood_event_max3days ///
      drought_event_reg drought_event_reg_seas drought_jas_reg drought_jja_reg_seas flood_event_max3days_reg flood_event_monthlyaccum_reg /// regional SPI
     hotwinter_2C hotsummer_2C hotautumn_2C hotspring_2C hotsummer_175C hotwinter_175C hotautumn_175C hotspring_175C hotsummer_225C hotwinter_225C hotautumn_225C hotspring_225C Baseline_climate   // regional SPI variables added

* Diagnostics: count missing annual outcomes/event classifications before merging macro data.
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
label variable drought_jas_reg              "Summer drought, Jul-Sep quarter: regional SPI (AV)"   
label variable drought_jja_reg_seas         "Summer drought, Jun-Aug season: regional SPI (AV)"   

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

* Overlap of summer drought with summer heatwaves
pwcorr drought_jas_reg drought_jja_reg_seas ///
    hotsummer_2C if inrange(year,1995,2022)

****** merge with macro dataset
merge 1:1 Territory_ID year using "$github_path/Macrodata_NUTS3.dta" // merge with macro data
tab Territory_ID if _merge == 2 // no climate data: 14 outermost regions
tab Territory_ID year if _merge == 1 // no macro data: 10 region-years in EL412, EL413 and MT002

* AV: Income_group is computed before dropping the 14 outermost regions (_merge == 2):
* the authors keep all merged rows, so this reproduces their tercile cut-offs
*** Income regions terciles (1 "Low income" 2 "Middle income" 3 "High income")
xtile Income_group = gdp_per_capita, nq(3)
label variable Income_group "1low 2middle 3high income regions"
keep if _merge == 3 | _merge == 1   // keeps everything with climate data (the authors keep all rows)
drop _merge

**** AV: fixed income groups per region
* terciles of each region's average GDP per capita in 1995-1999, computed
* across regions (one value per region), so a region stays in one group
egen gdppc_9599 = mean(cond(inrange(year, 1995, 1999), gdp_per_capita, .)), by(Territory_ID)   
egen byte _tag = tag(Territory_ID) if !missing(gdppc_9599)    // one row per region
xtile _grp = gdppc_9599 if _tag == 1, nq(3)                    // terciles of regions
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

*** AV: the authors' year filter (keep if year > 1994; drop if year > 2022) is not applied here
save  "$robust/Final_data_AV.dta", replace // new path and name; Final data for analysis 
log close   

exit
/* End of do-file */

><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><

Notes:
1. The authors' code is kept as it is; every change is marked "AV".
2. The region-specific SPI (spi_regional) is fitted on 1991-2020 and applied
   to all years.
3. Run from 00_master.do, which sets $repo, $robust, $output and $github_path.


Version Control:
01  22 Dec 2026  first complete version
