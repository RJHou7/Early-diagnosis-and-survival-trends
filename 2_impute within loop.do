

local cancerlist bladder breast colon cervix hodgkin kidney larynx lung lymphoma oesophagus oral oropharynx ovary pancreas prostate rectum skin stomach testis thyroid

foreach cancer of local cancerlist {

//Load data
use "$original/`cancer'", clear
gen cancer_type = "`cancer'"

if inlist("`cancer'", "prostate") {
	//different age group for prostate
	recode age (min/54=1) (55/64=2) (65/74=3) (75/84=4) (85/max=5), gen(agegrp)
	label define agelab 1 "<55" 2 "55-64" 3 "65-74" 4 "75-84" 5 "85+", replace  
	label values agegrp agelab
}
else {
	recode age (min/44=1) (45/54=2) (55/64=3) (65/74=4) (75/max=5), gen(agegrp)
	label define agelab 1 "<45" 2 "45-54" 3 "55-64" 4 "65-74" 5 "75+", replace  
	label values agegrp agelab
}

//use this period for nows
drop if year < $refyear

//CREATING SPLINE VARIABLES FOR THE IMPUTATION MODEL - NOT ASSUMING LINEAR EFFECT OF AGE
//Not afffected by calendar years
gensplines age, df(4) gen(agens) type(ns)

//SIMPLIFIED SPLINE FUNCTION FOR THE INTERACTION EFFECTS
gensplines age, df(2) gen(agens_int) type(ns)

//indicate stage info is missing or not.
gen missing=stage==.

tempfile origin
save `origin', replace
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////


///***Imputations***///
//imputation for each year separately 
local framelist
levelsof year, local(yearlevs)
foreach year of local yearlevs {
	
use `origin', clear

keep if inrange(year, `year'-1, `year'+1)
gen yearflag = `year'

//set data for survival analysis - here use 1 year of follow-up information
stset dexit, origin(dx) scale(365.24) failure(status==1) id(patientid) exit(time dx+1.1*365.24)

//observation is included in the risk set and is eligible for analysis, _st == 1	
keep if _st==1

//Nelson-Aalen estimate of cumulative hazard
sts gen H=na

//number of deaths for each _t
sts gen d = d

//number at risk each _t, number of obs not experienced the event.
sts gen n = n

//this section construct H_1
//_d identifies obs is failure or not, _d == 1 failure
gen rev_d = 1-_d
//bysort _t (rev_d): gen obs_2 = _n
//first identifies whether obs is the first failure in each _t
bysort _t (rev_d): gen first = _n==1 if _d==1
gen td = _t*d/n if first & _d==1 //only need one td for each _t
gen H1 = sum(td) // H_1 = sum of td from all _t

// imputation interactions, 
//this preserves the different effect of H by sex, age, etc.
//this improves the accurancy of imputations.  
gen lnt=log(_t)
rcsgen lnt, df(2) gen(lnt_rcs) if2(_d==1)

forvalues i=1/2 {
	gen _dt`i'=  _d*lnt_rcs`i'
}

gen sex_H = sex*H
gen sex_H1 = sex*H1

forvalues i=1/2 {
	gen agens_int`i'_H = agens_int`i'*H
}

forvalues i=1/2 {
	gen agens_int`i'_H1 = agens_int`i'*H1
}

//there are missing values in treatment var, so replace with number
replace treatment = 3 if treatment == .

mi set flong
mi register imputed stage
mi register regular sex agens? dep region treatment H _d _dt* ///
H1 sex_H sex_H1 agens_int1_H agens_int2_H agens_int1_H1 agens_int2_H1


if inlist("`cancer'", "testis", "thyroid") {
	mi impute chained (mlogit) stage = i.sex c.agens? i.dep i.region ///
	, add(${nimp}) dots augment force
}
else {
	mi impute chained (mlogit) stage = i.sex c.agens? i.dep i.region ///
	H _d _dt* H1 sex_H sex_H1 agens_int1_H agens_int2_H agens_int1_H1 agens_int2_H1 ///
	, add(${nimp}) dots augment force
}

replace treatment = . if treatment == 3

	//prepare for genindweights
	preserve
		if `year' == $refyear {	
			keep if year == $refyear
			drop yearflag
			gen append = 1
			tempfile indw$refyear
			save `indw$refyear', replace
		}
	restore

//save this year imputation 
tempfile imputed`year'
save `imputed`year'', replace

//end of imputation

}


////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

//reference popmort, use $refyear as reference year
preserve
	use "$original\popmort_dep_region.dta", clear
	keep if _year == $refyear
	drop _year	
	tempfile popmort$refyear
	save `popmort$refyear'
restore

///***Stage and age std estimates***///
tempname fh
local outfiles ""

foreach year of local yearlevs {
    forvalues imp = 1/$nimp {

        use `imputed`year'', clear
        append using `indw$refyear'
        drop if yearflag == $refyear & append == 1
        mi extract `imp', clear

        //$refyear stage and standardised
        genindweights indwt_stage_agestd, ///
            refconditional(year==${refyear}, strata(stage agegrp)) ///
            obsproportion(obsp_stage_agestd) ///
            refproportion(refp_stage_agestd) ///
            by(year)

        drop if year == $refyear & append == 1
        keep if year == yearflag

        * run stpp into a temporary frame
        capture frame drop stpp_work
        stpp PP_`year' using "$original\popmort_dep_region.dta", ///
            agediag(age) datediag(dx) pmmaxyear(2023) ///
            indweights(indwt_stage_agestd) ///
            pmother(sex dep region) list(1) ///
            allcause(AC_sa_`year') ///
            frame(stpp_work, replace) ///
            crudeprob(CP_sa_c_`year' CP_sa_o_`year') ///
            using2(`popmort$refyear', pmyear2(.))

        frame stpp_work: gen _year = `year'
        frame stpp_work: gen _imp  = `imp'

        * save result from this iteration to disk, then drop frame
        tempfile res_`year'_`imp'
        frame stpp_work: save `res_`year'_`imp'', replace
        local outfiles `"`outfiles' `res_`year'_`imp''"'

        frame drop stpp_work
    }
}

* append all saved iteration results
local first = 1
foreach f of local outfiles {
    if `first' {
        use `f', clear
        local first = 0
    }
    else {
        append using `f'
    }
}

keep AC AC_lci AC_uci _year _imp
rename (AC AC_lci AC_uci) (ac_surv ac_lci ac_uci)
keep if ac_surv < .
reshape wide ac*, j(_imp) i(_year)

//calculate average survival across different imputed datasets
//log-transformed average estimates
//very tiny difference with non-log scale average, e.g. 0.0000001 diff
forvalues imp = 1/$nimp {
    gen ln_ac_surv`imp' = ln(ac_surv`imp')
}
egen avr_ln_ac_surv = rowmean(ln_ac_surv*)
gen avr_ac = exp(avr_ln_ac_surv)
////////////////////////////////////////////////////////////////////////////////


//calculate CIs for average PP, assumption: each PP are independent.
//Note: PP estimates and SE are log-transformed in stpp, so we need to log-transformed here as well.
//step 1: calculate log scale variance for each nimp
forvalues imp = 1/$nimp {
    gen ln_var`imp' = ((ln(ac_uci`imp') - ln(ac_lci`imp'))/(2*`=invnormal(0.975)'))^2
}

//step 2: construct log scale combined s.e. across impiutations 
//average variance: U in rubin's rule
egen avr_ln_var = rowmean(ln_var*)
//s.d. among imputations: B in rubin's rule
egen ln_ac_sd = rowsd(ln_ac_surv*)
//s.e. based on rubin's rule
gen avr_ln_ac_se = sqrt(avr_ln_var + (1 + 1/$nimp ) * ln_ac_sd^2)

//step 3: calculate CIs for overall imputations using log scale estimates
gen avr_ac_lci = exp(avr_ln_ac_surv - `=invnormal(0.975)' * avr_ln_ac_se)
gen avr_ac_uci = exp(avr_ln_ac_surv + `=invnormal(0.975)' * avr_ln_ac_se)

//keep _year avr_ac*
rename (avr_ac avr_ac_lci avr_ac_uci) (AC_stagestd AC_stagestd_lci AC_stagestd_uci)
keep _year AC_stage* 

tempfile stagestd_`cancer'_pp
save `stagestd_`cancer'_pp'
//end of rubin's rule for stage std estimates
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////



///***Age std estimates***///
local framelist_age ""
foreach year of local yearlevs {
	use `imputed`year'', clear
	append using `indw$refyear'
	drop if yearflag == $refyear & append == 1
	mi extract 1, clear // Age std estimates will be same for all imputations.

	//$refyear age standardised
	genindweights indwt_agestd, refconditional(year== ${refyear},strata(agegrp)) ///
	obsproportion(obsp_agestd) refproportion(refp_agestd) by(year)
	
	drop if year == $refyear & append == 1
	keep if year == yearflag

	//one year survival
	stpp PP_`year' using "$original\popmort_dep_region.dta", ///
		agediag(age) datediag(dx) pmmaxyear(2022) indweights(indwt_agestd)            ///
		pmother(sex dep region) list(1) allcause(AC_sa_`year') frame(stppage`year', replace)   ///
		crudeprob(CP_sa_c_`year' CP_sa_o_`year') using2(`popmort$refyear', pmyear2(.)) 
	frame stppage`year': gen _year= `year'
	local framelist_age `framelist_age' stppage`year'
}

//append all years estimates
xframeappend `framelist_age'
rename (AC AC_lci AC_uci) (AC_agestd AC_agestd_lci AC_agestd_uci)
keep _year AC_age*
drop if AC_agestd == . 

merge 1:1 _year using `stagestd_`cancer'_pp', keep(match master)
drop _merge


//many observatoins because we impute multiple times. 
save "$analysis\imputed_`cancer'_ac", replace
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////


///***Stage distribution***///
foreach year of local yearlevs {
forvalues imp= 1/$nimp {	
	use `imputed`year'', clear
	mi extract `imp', clear

	
//construct stage bars for stage distribution
//preserve
gen stagebar = stage
tab stagebar, gen(stagebar)

collapse (mean) stagebar1 stagebar2 stagebar3 stagebar4, by(year)

rename(stagebar1 stagebar2 stagebar3 stagebar4) ///
(stageper1_`imp' stageper2_`imp' stageper3_`imp' stageper4_`imp')

gen yearflag = `year'

gen stagebar1bar2_`imp' = stageper1_`imp' + stageper2_`imp'
gen stagebar1bar2bar3_`imp' = stagebar1bar2_`imp' + stageper3_`imp'
gen stagebar1bar2bar3bar4_`imp' = stagebar1bar2bar3_`imp' + stageper4_`imp'


////////////////////////////////////////////////////////////////////////////////
tempfile imputed_`cancer'_`year'_`imp'
save `imputed_`cancer'_`year'_`imp''
}


//Combine all imputations to calculate mean PP estimates
use `imputed_`cancer'_`year'_1', clear   // Start with the first dataset

forvalues imp = 2/$nimp {
   merge 1:1 year using `imputed_`cancer'_`year'_`imp'', nogen
}

rename (stagebar1bar2_* stagebar1bar2bar3_* stagebar1bar2bar3bar4_*) ///
(stage12bar_* stage123bar_* stage1234bar_*)

tempfile imputed_`cancer'_`year'
save `imputed_`cancer'_`year''
}



use `imputed_`cancer'_$refyear', clear

foreach year of local yearlevs {
        if `year' != $refyear {
            append using `imputed_`cancer'_`year''
        }
    }
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////

keep if year == yearflag

//construct average stage proportion
local stagevarlist stageper1 stageper2 stageper3 stageper4 stage12bar stage123bar stage1234bar
foreach stagevar of local stagevarlist{
    egen avr_`stagevar' = rowmean(`stagevar'_*)
}

keep year avr_* yearflag 
rename (avr_stageper* avr_stage12bar avr_stage123bar avr_stage1234bar) ///
(stageper* stage12bar stage123bar stage1234bar)

gen _year = year

  merge 1:1 _year using "$analysis\imputed_`cancer'_ac", nogen

save "$analysis\imputed_`cancer'_ac", replace
}

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
