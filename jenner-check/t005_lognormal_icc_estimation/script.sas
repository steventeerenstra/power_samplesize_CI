* the median, Q1, Q3 are provided on the original scale;
* in case of multiple clusters (so estimation of ICC as well):
*   the dataset contain one record for each cluster;

data a; input raw_med raw_q1 raw_q3;
datalines;
3.0 2.0  6.0
4.0 2.0  7.0
5.0 3.0  9.0
4.0 2.0  6.0
4.0 2.0  7.0
4.0 2.0  8.0
5.0 3.0  9.0
3.0 2.0  5.0
5.0 2.0  9.0
4.0 2.0  7.0
4.0 2.0  7.0
;
run;


* calculating mean and sd on log-scale;
data a1; set a;
* on logscale;
mean=log(raw_med); q1=log(raw_q1); q3=log(raw_q3);
midpoint_q1_q3=(q1+q3)/2; * to check whether the data is lognormally distributed;
* distance q3 to q1;
dist=probit(0.75)-probit(0.25);
sd=(q3-q1)/(dist);
sd_h=(q3-mean)/(dist/2);* to check whether left and right of the mean the same distance;
sd_l=(mean-q1)/(dist/2); *idem;
sd2=sd**2;
run;
title2 "on natural log scale";
proc print data=a1 noobs; var raw_med raw_q1 raw_q3 mean midpoint_q1_q3 q1 q3 sd sd2;
run;
proc means data=a1 mean var; var mean sd2;
output out=a2 var(mean)=between_sd2 mean(sd2)=within_sd2 ;
run;

* in case only one record, set the between-variance to zero;
data a2; set a2; if between_sd2=. then between_sd2=0;run;

data icc; set a2(drop=_type_ _freq_);
icc=between_sd2/(between_sd2 + within_sd2);
sd2_total=between_sd2 + within_sd2; sd_total=sqrt(sd2_total);
run;
proc odstext data=icc;
p "The between-variance is "||put(between_sd2,10.8)||
	" based on the variance of the medians."/style=[fontsize=12pt];
p "The within-variance is " ||put(within_sd2,10.8)||
	" calculated as the average over all the clusters of their within-variances."/style=[fontsize=12pt];
p "The ICC is "||put(icc,10.8)||"."/style=[fontsize=12pt];
run;
