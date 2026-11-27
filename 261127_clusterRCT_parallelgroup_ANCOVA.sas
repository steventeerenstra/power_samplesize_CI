/*
title "RCT on difference score";
footnote "QoR";
data rct; 
alpha=0.05; power=0.8;mcid=6;
do SD=26; 
do contamination=0,0.1,0.3, 0.5, 0.8;
effect=mcid*(1-contamination);
size_arm= (probit(1-alpha/2)+probit(power))**2 * 2*(SD/effect)**2;
total=2*size_arm;
output;
end; end;
run;

proc print;run; 


title "parallel group cluster RCT on difference score";
data clus_rct; 
alpha=0.05; delta=6;SD=26; 
do n_clus=8;
do clussize=360, 480; 
do rho=0.01, 0.02,0.05;
total_clus=2*n_clus;
se2=   2*SD**2 *(1+(clussize-1)*rho)/(clussize) * 1/n_clus;
powert=probt( delta/sqrt(se2) - tinv(1-alpha/2,2*n_clus-2 ), 2*n_clus-2 ) ; 
*powerz=probnorm( delta/sqrt(se2) - probit(1-alpha/2)) ; 
output;
end; end;end;
run;

proc sort data=clus_rct; by alpha delta SD;  
proc print noobs;by alpha delta sd; var clussize rho total_clus powert; run;

***;
title "parallel group cluster RCT on difference score";
data clus_rct; 
alpha=0.05; delta=6;SD=26; 
do n_clus=8;
do clussize=360, 480; 
do rho=0.01, 0.02,0.05;
total_clus=2*n_clus;
se2=   2*SD**2 *(1+(clussize-1)*rho)/(clussize) * 1/n_clus;
powert=probt( delta/sqrt(se2) - tinv(1-alpha/2,2*n_clus-2 ), 2*n_clus-2 ) ; 
*powerz=probnorm( delta/sqrt(se2) - probit(1-alpha/2)) ; 
output;
end; end;end;
run;

proc sort data=clus_rct; by alpha delta SD;  
proc print noobs;by alpha delta sd; var clussize rho total_clus powert; run;

*/
***************************************lower sample size*******************************************;

title "parallel group cluster RCT on difference score";
footnote "Pain, SD=2.7";
data cRCT_parallel; 
alpha=0.05; delta=1;SD=2.7; 
do n_clus0=4,5; * number of control clusters; 
do n_clus1=n_clus0; *number of intervention clusters;
do clussize=100, 200, 400,600; 
do ICC=0.01, 0.02,0.05;
total_clus=n_clus0 +n_clus1;
DE_clus=1+(clussize-1)*ICC; *design effect due to clustering;
se2=   DE_clus * SD**2 * (1/clussize)* (1/n_clus0 +1/n_clus1);
se=sqrt(se2);
halfwidth=1.96*se;
powert=probt( delta/se - tinv(1-alpha/2,total_clus-2 ), total_clus-2 ) ; 
*powerz=probnorm( delta/sqrt(se2) - probit(1-alpha/2)) ; 
output;
end; end;end;end;
run;

proc sort data=cRCT_parallel; by alpha delta SD;  
proc print noobs;by alpha delta sd; var clussize ICC total_clus powert; run;


***********************************;
ods rtf file="a.doc" style=minimal; 
title "parallel group cluster RCT on difference score";
footnote "Pain: SD=2.7, MCID=1 // QoR: SD=26, MCID=6";
data cRCT_ancova; 
alpha=0.05; *two-sided;delta=1; SD=2.7;
do n_clus0=4,5; *number of control clusters;
do n_clus1=n_clus0; *number of intervention clusters;
do ICC=0.01,0.02,0.05;
do clussize=30,60,90;
do r_clus=0.9;*cluster autocorrelation;
do r_subj=0; * crossectional design;
total_clus=n_clus0 + n_clus1;
DE_clus=1+(clussize-1)*ICC; *design effect due to clustering;
r=r_clus*(clussize*ICC)/DE_clus + r_subj*(1-ICC)/DE_clus; * correlation of clusteraverages;
se2=(1-r**2) * DE_clus * SD**2 * (1/clussize) *(1/n_clus0 + 1/n_clus1);
se2_QoR=(1-r**2) * DE_clus * (26)**2 * (1/clussize) *(1/n_clus0 + 1/n_clus1);*SD=26 for QoR;
se=sqrt(se2);
se_QoR=sqrt(se2_QoR);
df=total_clus*2 - 2 -1; * number of cluster periods minus number of periods minus 1, as inhttps://clusterrcts.shinyapps.io/rshinyapp/;
powert=probt( delta/se - tinv(1-alpha/2,df), df) ; 
powerz=probnorm(delta/se - probit(1-alpha/2));
precision_t_QoR=tinv(1-alpha/2,df)*se_QoR;
powert_QoR=probt( 6/se_QoR- tinv(1-alpha/2,df), df);
output;
end;end;end;end;end;end;
run;

proc sort data=cRCT_ancova; by alpha delta SD clussize;  
proc print noobs;by alpha delta sd; var clussize r_clus ICC total_clus powert se_QoR precision_t_QoR powert_QoR; run;
ods rtf close;
