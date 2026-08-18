*********************************************************************
*  Assignment:    BIOS668 HW6
*  Name:          Sara O'Brien
*  Date:          3/29/23
********************************************************************;

* Deng et al.;

* Sample size calculation; *Test of superiority;
proc power;
	twosamplemeans test=diff
	nulldiff = 0
	meandiff = 1.25
	stddev = 1.88
	ntotal = .
	alpha = 0.05
	power = 0.9;
run;

* Power calculation;
proc power;
	twosamplemeans test=diff
	nulldiff = 0
	meandiff = 1.25
	stddev = 1.8
	ntotal = 88
	alpha = 0.05
	power = .;
run;

* Turkova et al.;

* Sample size calculation; * Test of non-inferiority;
* Margin: 6 percentage points;

* Use two sample noninferiority;

* Std calculation; *Test of noninferiority;
proc power;
	twosamplemeans test=diff
	nulldiff = 0.06
	meandiff = .08
	stddev = .
	sides = U
	ntotal = 1200
	alpha = 0.05
	power = 0.9;
run;

* Sample size calculation;
proc power;
	twosamplemeans test=diff
	nulldiff = 0.06
	meandiff = .08
	stddev = .107

	ntotal = .
	alpha = 0.05
	power = 0.9;
run;

* Power calculation;
proc power;
	twosamplemeans test=diff
	nulldiff = 0.06
	meandiff = -0.4
	stddev = 2.46
	ntotal = 1200
	alpha = 0.05
	power = .;
run;
