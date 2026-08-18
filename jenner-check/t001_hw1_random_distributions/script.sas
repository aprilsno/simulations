*********************************************************************
*  Assignment:    HW1
*  Name:          Sara O'Brien
*  Date:          1/19/23
********************************************************************;

*********************************************************************
Q1:
Please write SAS code to generate 5 random numbers from the following
distribution (use your PID as seed)
(1) Binomial: with p=.25 n=25, where p is probability of success and n
is the number of trials.
(2) Negative binomial: with p=.25 k=25, where p is probability of success
and k is the number of successes.
(3) Exponential distribution: with rate parameter lamba=2.0 (i.e.,
mean = 0.5).
********************************************************************;

* 5 random variables with binomial distribution;
data randbinomial;
call streaminit(730317945);       /* set random number seed */
do i = 1 to 5;
   u = rand("Binomial",.25,25);     /* u ~ Binom(.25,25) */
   drop i;
   output;
end;
run;

* Print 5 vars;
proc print data=randbinomial noobs label;
	title1 '5 random numbers from';
	title2 'binomial distribution';
	label u='Random number';
run;

* 5 random variables with neg binomial distribution;
data randnbinomial;
call streaminit(730317945);       /* set random number seed */
do i = 1 to 5;
   u = rand("NEGBinomial",.25,25);     /* u ~ NBinom(.25,25) */
   drop i;
   output;
end;
run;

* Print 5 vars;
proc print data=randnbinomial noobs label;
	title1 '5 random numbers from';
	title2 'negative binomial distribution';
	label u='Random number';
run;

* 5 random variables with exponential distribution;
data randexp;
call streaminit(730317945);       /* set random number seed */
do i = 1 to 5;
   u = rand("EXPONENTIAL",2.0);     /* u ~ Exponential(2.0) */
   output;
   drop i;
end;
run;

* Print 5 vars;
proc print data=randexp noobs label;
	title1 '5 random numbers from';
	title2 'exponential distribution';
	label u='Random number';
run;
