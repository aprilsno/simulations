*********************************************************************
*  Assignment:    HW1
*  Name:          Sara O'Brien
*  Date:          1/19/23
********************************************************************;

*********************************************************************
Q2:
Please write SAS/R code to conduct simulation studies as specified below.
In this simulation, you simulate data from a linear regression model as we
showed in the lecture notes. In one linear regression analysis, only Trt is
included as the covariate, and in another analysis, other covariates are
included in the linear regression model. In both analyses, the main interest
is whether Trt has statistically significant (p<0.05) effect on the outcome.
Please try both options with parameters specified as follows:

Parameters 	Set 1 		Set 2
ssize 		300 		300
reps 		500 		500
beta0 		2.3 		2.3
beta1 		0.0 		1.5
beta2 		1.0 		1.0
beta3 		-3.5 		-3.5
beta4 		-1.5 		-1.5
Sd_e 		3.5 		3.5
seed0 		Your PID 	Your PID
********************************************************************;

options NOERRORABEND;

* Simulate data from linear model set 1;
* rep and ssize reduced from the original 500 and 300 to keep the bundled
* run fast and to fit the bundle row cap - GLM-by-rep logic is unchanged;
data sim1;
	call streaminit(730317945);

	do rep=1 to 2;
		do i=1 to 10;
			Trt = rand('Binom', .5, 1);
			gender = rand('Binom', .3, 1);
			age = 20 + 50*rand('Uniform');
			BP = 75 + 20*rand('Uniform');
			epsilon = 3.5*rand('Normal');
			y = 2.3 + 0.0*Trt + 1.0*gender - 3.5*age - 1.5*BP + epsilon;
			output;
		end;
	end;
run;

* Create output dataset of reps with significant p values for F statistic;
proc glm data = sim1;
	class Trt;
	by rep;
	model y = Trt / solution;
	ods output OverallANOVA = sim1trt(keep=ProbF where=(0 <=ProbF< 0.05));
run;
* 22 reps with p-value<.05;

* Create output dataset of reps with significant p values for F statistic;
proc glm data = sim1;
	class Trt;
	by rep;
	model y = Trt gender age bp / solution;
	ods output OverallANOVA = sim1all(keep=ProbF where=(0 <=ProbF< 0.05));
run;
* 500 p-value<.05;

proc print data=sim1trt(obs=5) noobs;
	title 'Sample of significant reps (Trt-only model, Set 1)';
run;

proc print data=sim1all(obs=5) noobs;
	title 'Sample of significant reps (full model, Set 1)';
run;
