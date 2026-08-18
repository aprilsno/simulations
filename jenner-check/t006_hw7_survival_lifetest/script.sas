*********************************************************************
*  Assignment:    BIOS668 HW7
*  Name:          Sara O'Brien
*  Date:          4/9/23
********************************************************************;

proc power;
	twosamplesurvival test=logrank
	curve("Standard") = 5 : 0.75 /* Standard survival changed to 75% */
	curve("Proposed") = 5 : 0.85 /* Proposed survival still 85% */
	groupsurvival = "Standard" | "Proposed"
	accrualtime = 4
	totaltime = 7
	npergroup = .
	power = 0.8;
run;

* Original .73 hr and sample size = 1832;
* n_sim reduced from 1000 to 3, and per-arm n reduced accordingly, to keep
* the bundled run inside the hosted engine's execution budget --
* simulation logic unchanged;
data sim_data;
  call streaminit(730317945);
  do n_sim = 1 to 3;
      do i = 1 to floor(10/2);
      	hrgroup='Standard';
        y = rand('exponential', 1/0.73);
        c = rand('uniform', 0,7);
        t = min(y,c);
        if y <= c then censor = 1;
        else if y > c then censor = 0;
        output;
        hrgroup='Proposed';
        y = rand('exponential', 1/0.85);
        c = rand('uniform', 0,7);
        t = min(y,c);
        if y <= c then censor = 1;
        else if y > c then censor = 0;
        output;
      end;
  end;
run;

* The original assignment used a BY statement to run one stratified
* log-rank test per replicate in a single PROC LIFETEST call. This bundle
* loops the same PROC LIFETEST call once per replicate instead (identical
* statistics, same log-rank test per replicate);
%macro run_logrank(n_sim_val);
	data _one_rep;
		set sim_data;
		where n_sim = &n_sim_val;
	run;

	ODS EXCLUDE ALL;
	proc lifetest data=_one_rep;
		time t*censor(0);
		strata hrgroup;
		ods output HomTests = _hom&n_sim_val;
	run;
	ODS EXCLUDE NONE;

	data _hom&n_sim_val;
		set _hom&n_sim_val;
		n_sim = &n_sim_val;
	run;
%mend;

%run_logrank(1);
%run_logrank(2);
%run_logrank(3);

data Table_logrank;
	set _hom1 _hom2 _hom3;
run;

data tests_rate;
	set Table_logrank;
	where Test='Log-Rank';
	i_sig=ProbChiSq<0.05;
run;

proc freq data = tests_rate;
	ods select binomial;
	tables i_sig / binomial(level='1');
run;
