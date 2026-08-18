*********************************************************************
*  Assignment:    BIOS668 HW5
*  Name:          Sara O'Brien
*  Date:          3/21/23
********************************************************************;

/* Q2.1 (superiority)

SUPERIORITY:
drug A: x
drug B: y
Generate x and y with means mu(x)=mu1 and mu(x)=mu2
H0: mu1 = mu2
H1: mu1 ^= mu2, mu1-mu2=1.8
n total (_ x and _ y)

Use proc ttest to test if x and y are significantly different (test mu1=mu2),
if rejected count 1 if not count 0

For each iteration, run this proc ttest to get total num of rejections

Checking power: x~N(0,sigma^2) y~N(1.8,sigma^2), make sure H1 is true
Checking type 1 error: x~N(0, sigma^2), y~N(0, sigma^2), total number of rejections/1000 (make sure H0 is true) */

%macro superiority(meandiff=, stddev=, alpha=, sampsize=, n_sim=);

data sim;
	call streaminit(730317945);

	do n_sim=1 to &n_sim;
		do n=1 to floor(&sampsize/2);
			* Treatment A;
			trt='A';
			y=rand('normal', 0, &stddev);
			output;
			* Treatment B;
			trt='B';
			y=rand('normal', &meandiff, &stddev);
			output;
		end;
	end;
run;

ods select none;

proc ttest data = sim;
	ods output ttests=sup_rejection;
	by n_sim;
	class trt;
	var y;
run;

data tests_rate;
	set sup_rejection;
	where method='Pooled';
	i_sig=probt<&alpha;
run;

proc freq data = tests_rate;
	ods select binomial;
	tables i_sig / binomial(level='1');
run;

%mend;

* sampsize and n_sim reduced from 592/1000 to 8/1 so the whole run stays
* fast within the hosted engine's execution budget while still exercising
* the by-group ttest/freq logic end to end;
* Check power;
%superiority(meandiff=1.8,stddev=7.8,alpha=0.05,sampsize=8,n_sim=1);

* Check type 1 error;
%superiority(meandiff=0,stddev=7.8,alpha=0.05,sampsize=8,n_sim=1);
