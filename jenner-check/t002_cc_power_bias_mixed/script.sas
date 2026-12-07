
/*options nonotes nodate nosource nosource2 errors=0;*/
/*dm "out;clear;log;clear;";*/
/*dm "out;clear;log;clear;";*/
libname sasdata '.';
libname safe '.';
/* mock input standing in for the external SAFE.POWER_115118 table (5 subjects per arm, 10 visits, one loop) */
data safe.power_115118;
	do id = 1 to 10;
		do t = 0 to 9;
			time = t + 1;
			loop = 1; iter = 100; gamma = 1; corr = 0.1; LOD = 18;
			base = 1 + 0.25*sin(time*0.7) + 0.9*exp(-((time-6)**2)/6);
			if id <= 5 then trt = 'A'; else trt = 'B';
			Y = base + (trt = 'B')*0.15 + 0.12*mod(id*7 + time*3, 5) - 0.24;
			conc = abs(Y);
			if abs(Y) < LOD/10 then conc = .;
			output;
		end;
	end;
	drop base;
run;


%GLOBAL n iter multfactor factor ddfm letmesee rho LOD;

%PUT _USER_;


%macro replacement(repdata);
	%let d=1;
	%let file = %scan(&repdata, &d, ' ');
	%do %until(&file = end);




	/*Analysis begins here*/
	
dm "out;clear;log;clear;";
		data rep noprint;
			set safe.&file;
			/*set safe.POWER_125330;*/
		
		/*	if conc = . then Ystar1 = .; else Ystar1 = conc;*/
			if conc = . then Ystar1 = (1*(LOD/10)); else Ystar1 = conc;
			if conc = . then Ystar2 = ((1/2)*(LOD/10)); else Ystar2 = conc;
			if conc = . then Ystar3 = ((1/sqrt(2))*(LOD/10)); else Ystar3 = conc;
			if conc = . then Ystar4 = ((0)*(LOD/10)); else Ystar4 = conc;
		   	Ystar5= Y;
			*if loop = 5;
			*where loop in (1:1000);
		run;
	
dm "out;clear;log;clear;";
		%macro AUC(multdata);
			%let c=1;
			%let dep = %scan(&multdata, &c, ' ');
			%do %until(&dep = end);

 
				data AUCRep&c noprint;
					set rep; where (iter=100);
					if (t=0|t=9) then do;
						if &dep=. then &dep=0;
					end;
					if (&dep=.) then delete;
				/*	drop LagTime LagValue;*/
					LagTime = LAG(time);
					LagValue = LAG(&dep);

					if t = 0 then do;
						LagTime = 0;
						LagValue = 0;
						SumTrapezoid&c=0; **My addition: Does AUC for 'by id';
						Trapezoid&c = .;*My addition: Make sure that trapezoid = 0 at first time point;
						SumTrapezoid&c + Trapezoid&c;
					end;
					else do;
						Trapezoid&c = (time-LagTime)*(&dep+LagValue)/2; 
						SumTrapezoid&c + Trapezoid&c;
					end;
				run;
dm "out;clear;log;clear;";
			%let c = %eval(&c + 1);
		    %let dep = %scan(&multdata, &c);
			%end;
			/*proc print data=AUCRep1;run;*/
			/*proc print data=AUCRep2;run;*/
			/*proc print data=AUCRep3;run;*/
			/*proc print data=AUCRep4;run;*/
			/*proc print data=AUCRep5;run;*/
dm "out;clear;log;clear;";
		    proc sort data=AUCRep1;by loop id;run;
			proc sort data=AUCRep2;by loop id;run;
			proc sort data=AUCRep3;by loop id;run;
			proc sort data=AUCRep4;by loop id;run;
		    proc sort data=AUCRep5;by loop id;run;
		
					
			data AUCRep noprint;
				merge  AUCRep1 AUCRep2 AUCRep3 AUCRep4 AUCRep5;
				by loop id;
			run;
dm "out;clear;log;clear;";
			/*proc print data=AUCRep;run;*/
			data AUCBySubjectRep;
				set AUCRep;
				if time = 10;
				/* here i need to calculate the AUC_CC from the value of Y */
	

AUC1=SumTrapezoid1;AUC2=SumTrapezoid2;AUC3=SumTrapezoid3;AUC4=SumTrapezoid4; AUC5=SumTrapezoid5;
				keep id AUC1 AUC2 AUC3 AUC4  AUC5 trt loop gamma corr iter LOD;
			run;
dm "out;clear;log;clear;";
		
			/*proc print data=AUCRep;run;*/
			proc sort data=AUCBySubjectRep; by loop id;run;
			proc sort data=AUCRep;by loop id;run;
dm "out;clear;log;clear;";
			data replacement;
				merge AUCRep AUCBySubjectRep;
				by loop id;
			run;
			/*proc print data=replacement;run;*/
dm "out;clear;log;clear;";
		%mend;
		%AUC(multdata=   Ystar1 Ystar2 Ystar3 Ystar4  Ystar5 end); **Macro run statement;
		**Check if merge above is right;
dm "out;clear;log;clear;";
		data _null_;
			set replacement;
			call symput('gamma',left(gamma));
			call symput('LOD',left(LOD));
			call symput('corr',left(corr));
			call symput('iter',left(iter));
		run;
		%put _USER_;
dm "out;clear;log;clear;";
		proc sort data=replacement;
			by loop iter;
		run;
		/*proc print data=replacement;run;*/
		/*proc means data=replacement;
			class time;
			var conc;
			where loop = 5;
		run;*/
dm "out;clear;log;clear;";

ods output "Statistics"=lsmeans_ttest5;
				ods output "T-Tests"=pdiff_ttest5;
				proc ttest data=replacement;
					class trt;
					var AUC5;
					by loop iter;
					where  time = 1;
				run;

	%let d = %eval(&d + 1);
	%let file = %scan(&repdata, &d);
	%end;
%mend;

%replacement(repdata= power_115118 end);
