*********************************************************************
*  Assignment:    BIOS668 HW3
*  Name:          Sara O'Brien
*  Date:          2/14/23
********************************************************************;

* ODS PDF FILE line removed for this bundle (was a hardcoded local path);

********************************************
Question 1: Code for simulating 3+3 design
*******************************************;

* Define update function;
proc iml;
  start updata(data_m, l_dose, n_pt, n_dlt);

	if ( (l_dose < 1) | (l_dose >  nrow(data_m) ) ) then do;
        msg = "dose do not treat";
       	return(msg) ;
      	end;

    if (n_dlt > n_pt) then do;
        msg = "ndlt > npt is impossible";
        return(msg) ;
      	end;

    if ( (n_dlt < 0) | (n_pt < 0) ) then do;
        msg = "ndlt & npt must be positive";
        return(msg) ;
      	end;

    if (n_pt = 0) then
       return(data_m);

      	idx = l_dose;
      	data_m[idx, 2] = data_m[idx, 2] + n_pt;
      	data_m[idx, 3] = data_m[idx, 3] + n_dlt;
    	return(data_m);
	finish;

* Define 3+3 decision;
  start TriPTri(data_m, l_dose);
    idx =  l_dose;
    ndlt = data_m[idx, 3];
    npt = data_m[idx, 2];

    mtd = .;

    if (npt = 3) then do;
      if (ndlt = 0) then nextdose = l_dose + 1;
      if (ndlt = 1) then nextdose = l_dose;
      if (ndlt > 1) then nextdose = .;
    end;

    if (npt = 6) then do;
      if (ndlt = 1) then nextdose = l_dose + 1;
      if (ndlt > 1) then nextdose = .;
    end;

      if ( ( (nextdose < 1) | (nextdose > nrow(data_m)) ) | ndlt > 1) then do;
        nextdose = .;
        if (l_dose = 1) then mtd = .;
      if (l_dose > 1 & ndlt > 1) then mtd = l_dose - 1 ;
      if (l_dose > 1 & ndlt <= 1) then mtd = l_dose;
      end;

      res = j(1, 2, 0);
      res[1] = nextdose;
      res[2] = mtd;
      return(res);
  	finish;

* Simulate 1 trial of 3+3;
* Data structure: empty #pt and # DLT;

  start SimulOneTriPTri(TrueRates) ;

  DLevel = NROW(TrueRates);

   Data_mat = j(DLevel , 3, 0); /* dose level, npt, ndlt */
   do Dose = 1 to DLevel;
   		Data_mat[Dose, 1] = Dose;
   end;

    nextdose = 1;
   do until( (nextdose < 1) | (nextdose > DLevel) );
        lastdose = nextdose;
    	call randgen(x, 'BINOM', TrueRates[lastdose], 3);
    	ndlt = x;

    	ttmp = j(1,2,.);
    	ttmp[1] = lastdose;
    	ttmp[2] = ndlt;

      tmp = updata(data_mat, lastdose, 3, ndlt);
    	if ( (nrow(tmp) = DLevel) & (ncol(tmp) = 3) ) THEN data_mat = tmp;

    	myres = TriPTri(data_mat, lastdose);
      nextdose = myres[1];
    end;

  	myres = TriPTri(data_mat, lastdose);
    mtd = myres[2];

    data_res = j(DLevel , 3+2, 0);
    data_res[, 1:3] = data_mat;
    data_res[, 4] = mtd;
    data_res[, 5] = lastdose;

    return(data_res);
  finish;

* Simulate multiple trials of 3+3;
  start SimulTriPTri(TrueRates, Nrep, Seed) ;
    MyTrueRates = TrueRates;
    call randseed(seed);
  	MyDLevel = NROW(MyTrueRates);

    Trip_Data_simul = j(Nrep*MyDLevel, 6, . );
    DO rep = 1 TO Nrep;
      my_data_res =  SimulOneTriPTri(MyTrueRates);
    	tmp_data = insert(my_data_res, j(MyDLevel,1 ,rep), 0, 1);
      idxn = (rep-1)*MyDLevel  ;
      Trip_Data_simul[(idxn+1):(idxn+MyDLevel), ] = tmp_data;
    end;
    return(Trip_Data_simul);
  finish;

* Call the main function for simulating 3+3 trials;
* Nrep reduced from 2000 to 16 (6 dose levels x 16 reps = 96 rows) to keep
* the bundled run fast and fit within the bundle's row cap;
TrueRates = {.08, .12, .15, .21, .35, .40};
Nrep = 16;
Seed = 730317945;
MySimul3p3 = SimulTriPTri(TrueRates, Nrep, Seed) ;

* Export the data matrix to a SAS dataset;
VarName = {"Rep" "DoseLevel" "Num_pt" "Num_DLT" "MTD" "LastDose" };
create TriPTriData from MySimul3p3[colname=VarName];
append from MySimul3p3;
close TriPTriData;

quit;

proc sort data = Triptridata;
  by DoseLevel;
run;

proc univariate data = Triptridata;
  title1 'Mean number of patients treated and DLTs';
  title2 'at each dose level';
  var Num_pt Num_DLT MTD;
  by DoseLevel;
run;

proc freq data = Triptridata (where = (DoseLevel = 1));
  title 'Distributions of estimated MTD';
  table MTD;
  *by DoseLevel;
run;
