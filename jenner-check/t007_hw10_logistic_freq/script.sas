*********************************************************************
*  Assignment:    BIOS668 HW10
*  Name:          Sara O'Brien
*
*  This bundle replaces the original external LIBNAME read (a libname
*  pointing at a local BIOS668 folder, reading a case-control dataset)
*  with a small synthetic dataset shaped like the case-control study
*  the assignment analyzes (case status, breastfeeding-ever indicator,
*  age, and daily caloric intake). No real subject data is used --
*  every row below is fabricated for this bundle. The analysis code
*  (proc freq, proc logistic, proc power) is unchanged from the
*  original assignment.
********************************************************************;

data question1;
	input case bfany age kcal;
	datalines;
1 0 45 1800
1 1 52 2100
1 0 61 1950
1 1 38 1700
1 0 55 2200
1 1 49 1850
1 0 63 2050
1 1 41 1600
1 0 58 2300
1 1 47 1900
0 1 44 1750
0 1 39 1650
0 0 50 2150
0 1 60 1980
0 1 36 1720
0 0 57 2250
0 1 42 1880
0 1 53 1990
0 0 62 2100
0 1 34 1620
;
run;

proc freq data=question1;
	table bfany*case / norow nocol nopercent;
run;

proc logistic data=question1 descending;
	model case=bfany age kcal;
run;

proc power;
	twosamplemeans test=diff
	nulldiff = 0
	meandiff = 0.34
	stddev = .
	ntotal = 352
	alpha = 0.05
	power = 0.9;
run;
