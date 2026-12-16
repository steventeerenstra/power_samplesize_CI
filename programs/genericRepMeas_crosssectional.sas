* may add an analysis with proc mixed, although mixed with reml is equivalent to glimmix with rspl;

*path to executing program;
%macro ExecPrg;
%if %sysfunc(getoption(sysin)) ne %str() %then %do;
  /* Batch Execution */
%sysfunc(getoption(sysin))
%end;
%else %do;
  /* Interactive Execution */
  %sysget(SAS_EXECFILEPATH)
%end;
%mend execprg;

%macro append(base=, data=);
proc datasets nolist;
        append base=&base  data=&data  force;;
run;
quit;
%mend append;


%macro simulate_data(n_clus=, n_rep=, streaminit=, data_time_effects=, data_sim=, sim_start=, sim_end=,
   delta_trt=, sigma2_c=, sigma2_ct=);

/*
The macro "simulate_data" does the simulations with simulation counter from &start_sim to &end_sim;
cluster > subject > time
new subjects in each period, so ***cross-sectionally***;

input:    total number of clusters n_clus (in both groups together), number of measurements n_rep
		  number of clusters in a sequence  and timing of intervention (stepped wedge design)  defined in the data simulation step;
      		and their time effects (variables time_effect1-time_effect&n_rep, via a dataset)
           

output:
a dataset with the simulated outcomes in the variable "outcome";      


/*** generating simulation dataset for >>>cross-sectional<<< design *********************************************************************************/
	* cross-sectional: new subjects in each cluster x time, so hierarchical: hierarchical: clusters > time > subject; 
    * cohort: time is a crossed random effect, both at cluster level and at time level;
			* there are two closed loops: do time=1 to &n_rep;
							    * for the cluster x time random effects, closed within cluster;
								* for the subject x time random effects, closed within subject; 

data &data_sim;
/*** variance parameters **/
sigma2_c=&sigma2_c; *variance of between-cluster random effect on the possibly link-transformed scale (e.g. log);
sigma2_ct=&sigma2_ct; *variance of within-cluster-across-time random effect on (possibly) link-transformed scale;

/*** initialization of the seed***/   
call streaminit(&streaminit);
/*** obtaining time effects **/ 
set &data_time_effects (keep=time_effect1-time_effect&n_rep); * only extract as many fixed time effects you need;
array time_effect{&n_rep} time_effect1-time_effect&n_rep;

do sim=&sim_start to &sim_end;
	do cluster= 1  to &n_clus;
	*cluster level random effect;
	random_c=sqrt(sigma2_c)*rand('normal');
		do time=1 to &n_rep;
		* within-cluster-across-time random effect;
		random_ct=sqrt(sigma2_ct)*rand('normal');	
			time_class=time; * class variable to indicate random time effect;	
			* treatment indicator in stepped wedge design;
			%trt_clusterTime(); * code to set the variable trt depending on cluster, time;
			%clussize_ClusterTimeTrt(); *code for setting the variable clussize depending on cluster, time,trt, possibly if time varying;
			%missing_ClusterTimeTrt(); * code to setting the variable missing depending on cluster, time, trt` (e.g. implementation periods);  
			do subject=1 to clussize;
				if missing=0 then 
				do; * build outcome separate records for H0 and H1, one for each subjects in a cluster-time;
					hypo=0; %data_H0(); output;
					hypo=1; %data_H1(); output;
				end; 
			end;
		end;
	end;
end;
run;
%mend simulate_data;


** analyze ;
%macro glimmix_repmeas(ds_in=, ds_out=, sim_parameters=, analysis_parameters=, glimmix_fe_re=,
						  proc_options =, alpha=);

** other options would be: method=quad(qpoints=100)
**  assumes a dataset with subject level data with variables: sim hypo cluster time trt outcome;
** 	&sim_parameters can be used to add simulation parameters to the output dataset
    e.g. number of simulations, clusters, subjects, covariance structure etc and e.g. also predicted power;
	/* this is done as in a dataset statement, so e.g. sim_parameters=%str(icc=0.05;subjects=15;)*/
**  depending on time as categorical, continuous, or absent, if timenote that we fit with 'noint' option in proc mixed, so time effects are directly 
   estimated (not difference with respect to the baseline=intercept) **;

* sort to get the data corresponding to one hypothesis together;
* and keep only the relevant variables; 
* note subjects are just repeated record within hypo cluster time now with no indexing subject variable; 
proc sort data=&ds_in(keep= sim hypo cluster time trt outcome) ; 
by sim hypo cluster time ;run;

* analyze data;
	ods exclude all;ods noresults; * no output to listing;
	ods output ConvergenceStatus= _conv0;
	ods output ParameterEstimates=_fixed0;
	ods output CovParms=_random0;
proc glimmix data=&ds_in &proc_options;
by sim hypo;
* note: because data sorted on cluster, can leave it out in class statement for efficiency;
* time as continous, so no class variable, but then the model with an intercept;
&glimmix_fe_re;  * model for fixed and random effects and possibly residual; 
run;
	ods output close;  quit;
	ods exclude none; ods results;* output visual;

*** checking convergence status and add simulation and analysis parameters **;
data _conv; length Reason $ 200; set _conv0;
	call symput('converged', status); * echo convergence to log file;
	format status best12.; * to get decimals;
	rename status=noconv;
	* add simulation parameters if specified;
	&sim_parameters;
	* add analyis parameters if specified;
	&analysis_parameters; 
run;

* only keep the results for treatment and time effects and the 95%-CI for coverage;
data _fixed(drop= effect time estimate stderr df tvalue probt alpha lower upper); 
set _fixed0; 
by sim hypo;  
retain trt_reject trt_est trt_ll trt_ul trt_se 	trt_p trt_se2 
	   time_est1-time_est&n_rep time_se1-time_se&n_rep ;
array time_est{1:&n_rep}; array time_se{1:&n_rep};
time = time ; * creates time as . if it does not exists (i.e. if time was not a class variable in the analysis;
if compress(effect)='trt' then do; 	* for simulation summary;
	trt_est=estimate; trt_se=stderr; trt_p=probt;
	trt_reject=(trt_p < &alpha); trt_se2=(trt_se)**2; 
	trt_ll=lower; trt_ul=upper;
	end;
else if compress(effect)='time' then do; 
	if time ne . then do;time_est{time}=estimate; time_se{time}=stderr;end; * if time class var. in analysis;
	else do; time_est1=estimate; time_se1=stderr; end; * if time continuous var. in the analysis;
	end; 
if last.hypo then output;
run;

/* to sort out
* keep the variances of random effects and 95%-CI (approximated by Satterthwaite) for coverage;
* note: if we want to have also cluster x time effects and subject random effects, then adapt this;
data _random(drop=covparm subject estimate stderr zvalue probz alpha lower upper); 
set _random0; 
retain s2_c s2_c_ll s2_c_ul
       s2_s s2_s_ll s2_s_ul;
if lowcase(covparm)='intercept' and lowcase(subject)='cluster' then do; 
	s2_c=estimate; s2_c_ll=lower; s2_c_ul=upper;*s2_c_se=stderr;end;
if lowcase(covparm)='residual' then do; 
	s2_s=estimate; s2_s_ll=lower; s2_s_ul=upper;*s2_s_se;
	output;end;* last record so output now;
run;
and add to the merge below later
*/

* write the dataset with results;
* add coverage, note delta_trt has to available from &sim_parameters;
* add type of analysis;
data &ds_out; merge _conv _fixed ; by sim hypo; * note merge by sim and hypo;
	* if no convergence (could be because iteration stops), then no estimates;
	array estimates(*) trt: time: ;
	if noconv=1 then 
	do;
		do i=1 to dim(estimates); estimates(i)=.;end;
		drop i;
	end;
	/*
	* add coverage if applicable;
	if noconv=1 then do; cover_trt=.;end;
		else if hypo in (0) then 
			do; cover_trt=( (0 ge trt_ll) and (0 le trt_ul) );
			end;
		else if hypo in (1) then 
			do; cover_trt=( (delta_trt ge trt_ll) and (delta_trt le trt_ul) );
			end;
	*/
run;
%mend glimmix_repmeas;


%macro sim_cluster_repmeas(n_clus=, n_rep=, 
delta_trt=, data_time_effects=, sigma2_c=1, sigma2_ct=0,
n_sim=, sim_block=,seed_start=1,
dir='.', store=%str(work), ds_out=, sim_parameters=%str(;));

* hybrid simulation: by-processing but also in blocks;
* store is the directory in which the temporary datasets 
(simulation datasets and the analysis record for each simulation dataset) are kept;
* ds_out is the dataset with all the analyses records of all the simulation datasets;
* ds_out._ is the dataset with power and type I error;

* keep track of progress of this macro;
data _null_;datetime = put(datetime(), datetime19.);call symput('start_datetime',datetime);run;
%put macro sim_study started at &start_datetime; 
* simulatie parameters;
%local sim_parameters; %local n_step; 
%let sim_parameters=%str(n_sim=&n_sim;n_clus=&n_clus;
n_rep=&n_rep;delta_trt=&delta_trt;sigma2_c=&sigma2_c;sigma2_ct=&sigma2_ct);
* default output file names;
%IF &ds_out eq %THEN %DO;
	data _null_; delta_trt_100=abs(round(100*&delta_trt));
	call symput('delta_trt_100', strip(put(delta_trt_100,8.)) ); 
	run;
	%let ds_out=dir.c&n_clus._r&n_rep._tx&delta_trt_100;
%END;

%let n_blocks=%sysevalf(&n_sim/&sim_block,ceil);* number of blocks; 

%DO step=1 %TO &n_blocks;  

	* simulate &sim_block times for one block, use streaminit=&step to get independent streams;
	%simulate_data(streaminit=&step+&seed_start, n_clus=&n_clus, n_rep=&n_rep, data_time_effects=&data_time_effects, 
    data_sim=&store.._outcomes, 
	sim_start=(&step-1)*&sim_block + 1, 
	sim_end=(&step)*&sim_block, 
	delta_trt=&delta_trt, sigma2_c=&sigma2_c,sigma2_ct=&sigma2_ct);

	* analyze these simulation datasets; 
	* using random effect for cluster;
	%analyze_repmeas(ds_in=&store.._outcomes, ds_out=&store.._analyses_re, 
	sim_parameters=&sim_parameters);
	/* using cluster averages: note that we have to define a different output dataset then;
	%clusavg_analyze_repmeas(ds_in=&store.._outcomes, ds_out=&store.._analyses_ca, outcome=&outcome,
	sim_parameters=&sim_parameters);
	*/
	* store the results, note two datasets concatenated;
	%IF &step=1 %THEN %DO;data &ds_out; set &store.._analyses_re /*&store.._analyses_ca */;run; %END;
	%ElSE %DO; %append(base=&ds_out, data=&store.._analyses_re); %END;
%END; 

* summarize results: power and bias from simulation; *note that the variable analysis comes from the simulation parameters;
proc means data=&ds_out  noprint;
 class analysis hypo; id n_sim n_clus n_rep ;
 * no var statement so all variables are averaged;
 *var noconv trt_reject trt_est trt_se2 time_est1-time_est&n_rep r_clusavg cover_trt;
	 output out=&ds_out._(where=((hypo ne .) and analysis ne "") drop=_TYPE_ _FREQ_)
	        mean=  var(trt_est)=var_trt_est  n(trt_est)=n ; 
			*for all variables the average and for trt_est also the variance;
			* note that the file name can only be 36 characters long! ;
run;

* log the ending of this macro;
data _null_;datetime = put(datetime(), datetime19.);call symput('datetime',datetime);run;
%put macro rep_meas started at &start_datetime and completed at &datetime; 

%mend;



/*
*** for each simulation to specify before calling %sim_cluster_repmeas ************************;
Design:
%trt_clusterTime();	%missing_ClusterTimeTrt(); %clussize_ClusterTimeTrt(); 

Outcome:
time effects:
	%let n_time_effects=25;
	data data_time_effects; 
	array time_effect{&n_time_effects} time_effect1-time_effect&n_time_effects; 
	do i=1 to &n_time_effects; time_effect{i}= 0; *0.01 + (i-1)*( 0.01 )/ 10; *exp(0.01)=1.01, so 1% change per year;
	* drift due to time  with +1% over 10 years;
	end;run;
%data_H0(); %data_H1(); 


Analyses models to be done; 
%analyze_repmeas();
* for example multiple analyses;
%macro analyze_repmeas(ds_in=, ds_out=, sim_parameters=%str(;) );
*****analysis 1;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_sol1, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=laplace),  analysis_parameters=%str(analysis="glimmix negbin rspl";),
glimmix_fe_re=%str(model outcome= trt time /dist=negbin link=log solution cl; random intercept /subject=cluster;random intercept /subject=cluster*time;) );
****analysis 2;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_sol2, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=laplace),  analysis_parameters=%str(analysis="glimmix normal rspl";),
glimmix_fe_re=%str(model outcome= trt time /dist=normal link=identity solution cl; random intercept /subject=cluster;random intercept /subject=cluster*time) );
* combine the output dataset with summaries; 
data &ds_out; set _sol1 _sol2: ;run; * better avoid wildcard _sol: if you have for example only do _sol2 then legacy _sol1 may still be added; 
%mend analyze_repmeas;

******************************************************************************************
Other useful practice:
* set the working directory;
x ' cd C:\Users\steer\Nextcloud\sync\Actief\261019 Marit van Wegen\simulation'; *framework and NextCloud;
libname dir "."; * for saving some files;
footnote6 "executing program: %ExecPrg";

*options for debugging;
options symbolgen mlogic mprint macrogen; 
options nosymbolgen nomlogic nomprint nomacrogen;

* for simulating faster in batch mode;
options notes;
options nonotes;

* checks on the simulated after it is performed:
* check design;
data _null_; set _outcomes; if _n_=1 then call symput('first_available_sim', sim); run;
proc tabulate data=_outcomes;where sim=&first_available_sim;
class cluster time;
var trt;
table cluster,time*trt=" "*mean=" "*f=2.1;
run;
*check cluster-period sizes;
proc freq data=_outcomes; where sim=&first_available_sim and hypo=0;table cluster * time/nopercent norow nocol;run;

* output simulation results;
proc print data=dir.&scenario._;var analysis hypo n_sim n_clus n_rep sim noconv sigma2_c delta_trt trt_est var_trt_est  trt_reject ; run;
*/




x ' cd C:\Users\steer\Nextcloud\sync\Actief\261019 Marit van Wegen'; *framework and NextCloud;
libname dir "." filelockwait=5;; * for saving some files with some extended time to avoid 'data is locked errors';
footnote6 "executing program: %ExecPrg";

*for debugging;
options symbolgen mlogic mprint macrogen; 
options nosymbolgen nomlogic nomprint nomacrogen;
* for simulating faster in batch mode;
options notes;
options nonotes;


************************************************************************************************************;
********** common to all designs **********************************************************************;
************************************************************************************************************;
%let n_time_effects=30;
data data_time_effects; 
array time_effect{&n_time_effects} time_effect1-time_effect&n_time_effects; 
do i=1 to &n_time_effects; time_effect{i}= 0; *0.01 + (i-1)*( 0.01 )/ 10; *exp(0.01)=1.01, so 1% change per year;
* drift due to time  with +1% over 10 years;
end;run;

options cpucount=actual; * use all cpu cores;





************************************************************************************************************;
*************** truncated negative binomial distribution SW clusters switching in groups of two*************;
************************************************************************************************************;
* negative binomial data generation; 
%macro data_H0(); * data generation depending on time_effect{time} and random effect of cluster: random_c;
* mean and variance of neg bin;
*alpha_nb denotes the added variance in neg bin, alpha_nb=(var-mu)/mu^2;
/*mu=3.4;var=18.9; alpha_nb=* (var-mu)/mu**2;*/
mu=exp(1.418173+random_c+random_ct); * negbin distr estimated by countreg ; 	
alpha_nb=exp(1.783285); * idem;
* parameters neg bin independent of treatment because of H0;
k=alpha_nb**(-1); p=k/(k+mu);
outcome= min( rand('negbinomial',p,k), 14) ;*truncated at 14;
%mend;

* different effects (to be put into %data_H1;
%macro diff_1day();
if trt=0 then do; 
	/*mu=3.4;var=18.9; alpha_nb=* (var-mu)/mu**2;*/
	mu=exp(1.418173+random_c+random_ct); * from countreg; 	
	alpha_nb=exp(1.783285); * from countreg;
end; 
else if trt=1 then do; 
	/*mu=2.9; var=16.6;	alpha_nb=(var-mu)/mu**2;*/
	mu=exp(1.242377+random_c+random_ct); * from countreg -1 day shifted;
	alpha_nb=exp(2.617472); * from countreg -1 day shifted;
end; 
* parameters neg bin;
k=alpha_nb**(-1); p=k/(k+mu);
outcome= min( rand('negbinomial',p,k), 14) ;*truncated at 14;
%mend;

%macro diff_2day();
if trt=0 then do; 
	/*mu=3.4;var=18.9; alpha_nb=* (var-mu)/mu**2;*/
	mu=exp(1.418173+random_c+random_ct); * from countreg; 	
	alpha_nb=exp(1.783285); * from countreg;
end; 
else if trt=1 then do; 
	/*mu=2.9; var=16.6;	alpha_nb=(var-mu)/mu**2;*/
	mu=exp(1.068545+random_c+random_ct); * from countreg -2 day shifted;
	alpha_nb=exp(3.451367); * from countreg -2 day shifted;
end; 
* parameters neg bin;
k=alpha_nb**(-1); p=k/(k+mu);
outcome= min( rand('negbinomial',p,k), 14) ;*truncated at 14;
%mend;

* analyses; 
%macro analyze_repmeas(ds_in=, ds_out=, sim_parameters=%str(;) );
* determines which analysis/es are done;
* analysis_parameters should at least contain the variable *analysis*;
* time as continuous;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_sol1, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=laplace),  analysis_parameters=%str(analysis="glimmix negbin rspl";),
glimmix_fe_re=%str(model outcome= trt time /dist=negbin link=log solution cl; random intercept /subject=cluster;random intercept /subject=cluster*time;) );
***;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_sol2, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=laplace),  analysis_parameters=%str(analysis="glimmix normal rspl";),
glimmix_fe_re=%str(model outcome= trt time /dist=normal link=identity solution cl; random intercept /subject=cluster;random intercept /subject=cluster*time) );
* combine the output dataset with summaries; 
data &ds_out; set _sol1 _sol2 ;run;
%mend analyze_repmeas;


*>>>>>6 clusters ****; 
/* 12 periods; as follows: 
C T i i i i i i i i i i
C T i i i i i i i i i i
C C C C T i i i i i i i 
C C C C T i i i i i i i 
C C C C C C C T i i i i  
C C C C C C C T i i i i  
*/
*** 'design *****;
%macro trt_clusterTime();
*code to define "trt" depending on "cluster","time";
trt=( time ge 3*ceil(cluster/2) );
%mend;

%macro missing_ClusterTimeTrt();
missing=( time = 3*ceil(cluster/2) -1 );
%mend;
%let n_clus=6;%let n_rep=12;
%let n_subj=20;

%let sd=0.05; 
%let sigma2_c=%sysevalf( &sd**2 );%put &sigma2_c;
%let sigma2_ct=%sysevalf(0.1/0.9 * &sigma2_c);%put &sigma2_ct; *s2_c/(s2_c+s2_ct)=CAC=0.9;


* >>> 1 day diff<<<;
%let delta_trt=1 ; *one day difference shift; 
%macro data_H1(); 
%diff_1day();	
%mend;		
%let scenario=sw_trt&delta_trt._c&n_clus._p&n_rep._s&n_subj;*%put &scenario;
title "&scenario";
%macro clussize_ClusterTimeTrt(); 
clussize=&n_subj;
%mend;
** analysis with RSPL instead of laplace for the negbin model; 
%macro analyze_repmeas(ds_in=, ds_out=, sim_parameters=%str(;) );
* determines which analysis/es are done;
* analysis_parameters should at least contain the variable *analysis*;
* time as continuous;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_sol1, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=RSPL),  analysis_parameters=%str(analysis="glimmix negbin RSPL   ";),
glimmix_fe_re=%str(model outcome= trt time /dist=negbin link=log solution cl; random intercept /subject=cluster;) );
*;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_sol2, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=rspl),  analysis_parameters=%str(analysis="glimmix normal rspl";),
glimmix_fe_re=%str(model outcome= trt time /dist=normal link=identity solution cl; random intercept /subject=cluster;random intercept /subject=cluster*time;) );
* combine the output dataset with summaries; 
data &ds_out; set _sol1 _sol2: ;run; * susing wildcard : in _sol: could cause old _sol1  being used; 
%mend analyze_repmeas;

options nonotes; *faster simulation;
%sim_cluster_repmeas(n_clus=&n_clus, n_rep=&n_rep, delta_trt=&delta_trt, data_time_effects=data_time_effects,
sigma2_c=&sigma2_c, sigma2_ct=&sigma2_ct, n_sim=500, sim_block=500,seed_start=1, dir='.', store=%str(work), ds_out=dir.&scenario);

options notes;
* check design;
data _null_; set _outcomes; if _n_=1 then call symput('first_available_sim', sim); run;
proc tabulate data=_outcomes;where sim=&first_available_sim;
class cluster time;
var trt;
table cluster,time*trt=" "*mean=" "*f=2.1;
run;
*check cluster-period sizes;
proc freq data=_outcomes; where sim=&first_available_sim and hypo=0;table cluster * time/nopercent norow nocol;run;

proc print data=dir.&scenario._;var analysis hypo n_sim n_clus n_rep noconv sigma2_c sigma2_ct delta_trt trt_est trt_reject ; run;
/* check normality of estimates:
proc sgpanel data=dir.&scenario(where=(trt_est ne .)); by analysis; panelby hypo; histogram trt_est;density trt_est;run; 
*/


****>>>>>>> sensitivity analysis of above, varying subjects in cluster-periods <<<<<<<<<<<<<*****;

%let scenario=sw_sens_trt&delta_trt._c&n_clus._p&n_rep._s&n_subj;*%put &scenario;
title "&scenario";
%macro clussize_ClusterTimeTrt(); 
clussize=20;
if cluster = 1 then do; if time in (12,10) then clussize = 5 ;
						else if time in (3,8, 13) then clussize =3; else if time in (5) then clussize=0;else if time in (7) then clussize=16;
						else clussize= 10; end;  
if cluster=2 then do; if time in (1, 8, 20 14) then clussize= 5; 
					  if time in (2, 10) then clussize = 25; 
					  else if time in (8, 13) then clussize=20; 
					 else clussize =10; end;
if cluster = 3 then do; if time in (1, 8, 13) then clussize=15; 
						else if time in (2, 14) then clussize=25; 
						else if time in (5) then clussize=5; end;
if cluster = 4 then do; if time in (3, 9) then clussize=5; 
						else if time in (1,5, 11, 13) then clussize=35; end;
if cluster=5 then do; if time in (2, 13) then clussize = 25; 
					  else if time in (9) then clussize=5; else if time in (4, 7, 14) then clussize = 35; else if time in (6) then clussize=0;
					  else clussize=30; end;
if cluster=6 then do; if time in (5, 14) then clussize=25; 
					   else if time in (2,4,7) then clussize=45; else if time in (11, 13) then clussize=10;
                      else clussize=35; end;
%mend;


** analysis with RSPL instead of laplace for the negbin model; 
%macro analyze_repmeas(ds_in=, ds_out=, sim_parameters=%str(;) );
* determines which analysis/es are done;
* analysis_parameters should at least contain the variable *analysis*;
* time as continuous;
/*%glimmix_repmeas(ds_in=&ds_in, ds_out=_sol1, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=RSPL),  analysis_parameters=%str(analysis="glimmix negbin RSPL   ";),
glimmix_fe_re=%str(model outcome= trt time /dist=negbin link=log solution cl; random intercept /subject=cluster;) );
*/
%glimmix_repmeas(ds_in=&ds_in, ds_out=_sol2, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=rspl),  analysis_parameters=%str(analysis="glimmix normal rspl";),
glimmix_fe_re=%str(model outcome= trt time /dist=normal link=identity solution cl; random intercept /subject=cluster;random intercept /subject=cluster*time;) );
* combine the output dataset with summaries; 
data &ds_out; set _sol2 ;run;
%mend analyze_repmeas;

options nonotes; *faster simulation;
%sim_cluster_repmeas(n_clus=&n_clus, n_rep=&n_rep, delta_trt=&delta_trt, data_time_effects=data_time_effects,
sigma2_c=&sigma2_c, sigma2_ct=&sigma2_ct, n_sim=500, sim_block=500,seed_start=1, dir='.', store=%str(work), ds_out=dir.&scenario);

options notes;
* check design;
data _null_; set _outcomes; if _n_=1 then call symput('first_available_sim', sim); run;
proc tabulate data=_outcomes;where sim=&first_available_sim;
class cluster time;
var trt;
table cluster,time*trt=" "*mean=" "*f=2.1;
run;
*check cluster-period sizes;
proc freq data=_outcomes; where sim=&first_available_sim and hypo=0;table cluster * time/nopercent norow nocol;run;

proc print data=dir.&scenario._;var analysis hypo n_sim n_clus n_rep noconv sigma2_c sigma2_ct delta_trt trt_est trt_reject ; run;
/* proc sgpanel data=dir.&scenario; by analysis; panelby hypo; histogram trt_est;density trt_est;run; */






************************************************************************************************************;
********* cluster parallel group design: normally distributed data  *********** ****************************;
************************************************************************************************************;

/*  
i i i i i i i i i i i i i i i ...
i i i i i i i i i i i i i i i ...
...
i i i i i i i i i i i i i i i ...
i i i i i i i i i i i i i i i ...
C C C C C C C C C C C C C C C ...
C C C C C C C C C C C C C C C ...
...
C C C C C C C C C C C C C C C ...
C C C C C C C C C C C C C C C ...
*/
*** design *****;
%macro missing_ClusterTimeTrt();
missing=0; * no missings;
%mend;
%let n_time_effects=25;
data data_time_effects; 
array time_effect{&n_time_effects} time_effect1-time_effect&n_time_effects; 
do i=1 to &n_time_effects; time_effect{i}= 0.01 + (i-1)*( 0.01 )/ 10; *exp(0.01)=1.01, so 1% change per year;
* drift due to time  with +1% over 10 years;
end;run;
* normally distributed data ;
%macro data_H0(); * data generation depending on time_effect{time} and random effect of cluster: random_c;
mean=time_effect{time}+random_c; 
sd=&sd; 
outcome= rand('normal',mean,sd);
%mend;
%macro data_H1(); * data generation depending on time_effect{time} and random effect of cluster: random_c;	
mean=time_effect{time}+random_c+trt*&delta_trt; 
sd=&sd; 
outcome= rand('normal',mean,sd);
%mend;		

* analyses; 
%macro analyze_repmeas(ds_in=, ds_out=, sim_parameters=%str(;) );
* determines which analysis/es are done;
* analysis_parameters should at least contain the variable *analysis*, which should have equal length;
* time as continuous;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_out1, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=laplace),  analysis_parameters=%str(analysis="glimmix time continuous ";),
glimmix_fe_re=%str(model outcome= trt time /dist=normal link=identity solution cl; random intercept /subject=cluster;) );
***time as class;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_out2, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=laplace),  analysis_parameters=%str(analysis="glimmix time categorical";),
glimmix_fe_re=%str(class time; model outcome= trt time /dist=normal link=identity solution cl; random intercept /subject=cluster;) );
* combine the output dataset with summaries; 
data &ds_out; set _out: ;run;
%mend analyze_repmeas;

************************************************************************************************************;
********* cluster parallel group design: normally distributed data  *********** ****************************;
************************************************************************************************************;

/*  
i i i i i i i i i i i i i i i ...
i i i i i i i i i i i i i i i ...
...
i i i i i i i i i i i i i i i ...
i i i i i i i i i i i i i i i ...
C C C C C C C C C C C C C C C ...
C C C C C C C C C C C C C C C ...
...
C C C C C C C C C C C C C C C ...
C C C C C C C C C C C C C C C ...
*/
*** design *****;
%macro missing_ClusterTimeTrt();
missing=0; * no missings;
%mend;
%let n_time_effects=25;
data data_time_effects; 
array time_effect{&n_time_effects} time_effect1-time_effect&n_time_effects; 
do i=1 to &n_time_effects; time_effect{i}= 0.01 + (i-1)*( 0.01 )/ 10; *exp(0.01)=1.01, so 1% change per year;
* drift due to time  with +1% over 10 years;
end;run;
* normally distributed data ;
%macro data_H0(); * data generation depending on time_effect{time} and random effect of cluster: random_c;
mean=time_effect{time}+random_c; 
sd=&sd; 
outcome= rand('normal',mean,sd);
%mend;
%macro data_H1(); * data generation depending on time_effect{time} and random effect of cluster: random_c;	
mean=time_effect{time}+random_c+trt*&delta_trt; 
sd=&sd; 
outcome= rand('normal',mean,sd);
%mend;		

* analyses; 
%macro analyze_repmeas(ds_in=, ds_out=, sim_parameters=%str(;) );
* determines which analysis/es are done;
* analysis_parameters should at least contain the variable *analysis*, which should have equal length;
* time as continuous;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_out1, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=laplace),  analysis_parameters=%str(analysis="glimmix time continuous ";),
glimmix_fe_re=%str(model outcome= trt time /dist=normal link=identity solution cl; random intercept /subject=cluster;) );
***time as class;
%glimmix_repmeas(ds_in=&ds_in, ds_out=_out2, sim_parameters=&sim_parameters, alpha=0.05,
proc_options=%str(method=laplace),  analysis_parameters=%str(analysis="glimmix time categorical";),
glimmix_fe_re=%str(class time; model outcome= trt time /dist=normal link=identity solution cl; random intercept /subject=cluster;) );
* combine the output dataset with summaries; 
data &ds_out; set _out1 _out2: ;run;
%mend analyze_repmeas;
*********** 10 vs 10 clusters with 24 months inclusion ****************************;
/* 
i: 3 x
C: 3 x
*/  

%macro trt_clusterTime();
*code to define "trt" depending on "cluster","time";
trt=(cluster le 3);
%mend;
****  20 clusters, ratio 9.1 vs 10.1 (gestorven), SD=0.9 (IQR from 5.6 to 18.8 in control condition) , ICC=0.05 ***;

%let sd=0.9; %let sd_c=%sysfunc(putn(&sd,4.2));%let sd_char=%sysfunc(compress(&sd_c,'.')); *%put &sd_char;
%let icc=0.05; %let icc_c=%sysfunc(putn(&icc,4.2));%let icc_char=%sysfunc(compress(&icc_c,'.'));*%put &icc_char;
%let sigma2_c=%sysevalf ( &sd**2 * &icc);
*gestorven;
%let delta_trt=%sysfunc( log(7.6/10.1) ); %let delta_c=%sysfunc(putn(-&delta_trt,4.2));
	%let delta_char=%sysfunc(compress(&delta_c,'.')); %put &delta_char;
%let n_clus=6;%let n_rep=24;%let n_subj=7;
* make the scenario name custom made;
%let scenario=pg_d&delta_char.sd&sd_char.c&n_clus.r&n_rep.s&n_subj.icc&icc_char;*%put &scenario;
title "&scenario";
%macro clussize_ClusterTimeTrt(); 
clussize=&n_subj;
%mend;

options nonotes; *faster simulation;
%sim_cluster_repmeas(n_clus=&n_clus, n_rep=&n_rep, delta_trt=&delta_trt, data_time_effects=data_time_effects,
sigma2_c=&sigma2_c, 
n_sim=100, sim_block=100,seed_start=1, dir='.', store=%str(work), ds_out=dir.&scenario);
options notes;
* check design;
data _null_; set _outcomes; if _n_=1 then call symput('first_available_sim', sim); run;
proc tabulate data=_outcomes;where sim=&first_available_sim;
class cluster time;
var trt;
table cluster,time*trt=" "*mean=" "*f=2.1;
run;
*check cluster-period sizes;
proc freq data=_outcomes; where sim=&first_available_sim and hypo=0;table cluster * time/nopercent norow nocol;run;
* output simulation results;
proc print data=dir.&scenario._;var analysis hypo n_sim n_clus n_rep sim noconv sigma2_c delta_trt trt_est var_trt_est  trt_reject ; run;
/* proc sgpanel data=dir.&scenario; by analysis; panelby hypo; histogram trt_est;density trt_est;run; */

proc print data=_analyses_re; where sim=1;run;
