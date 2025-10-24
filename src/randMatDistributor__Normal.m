#Author: C.J. Destefani, 7/7/20.
#Independently distributed Normal Random Variables.
clear

p=5; 
scaleR=1; 
shiftR=0;
scaleI=1;
shiftI=0;
Focallength=[];
Minoraxis=[];
Majoraxis=[];
Eccentricity=[];
FroNorm=[];

for j=1:10^p
  A=scaleR*randn(2)+shiftR; 
  B=scaleI*randn(2)+shiftI;
  C=A+B*i;
  D=C'*C-C*C';
  
  s=abs(C(1,2))^2 + abs(C(2,1))^2 + 0.5*abs(C(1,1)-C(2,2))^2;
  t=abs((C(1,1)-C(2,2))^2 + 4*C(2,1)*C(1,2));
  
  FroNorm(j) = norm(D,'fro');
  Focallength(j) = .5*sqrt(t);
  Minoraxis(j) = sqrt(s - .5*t);
  Majoraxis(j) = sqrt(s + .5*t);
  Eccentricity(j) = 2*Focallength(j)/Majoraxis(j);
endfor

coE=sqrt(1-Eccentricity.^2);
FroEcorr=corr(FroNorm,coE);
avgFo=mean(Focallength);
sFo=std(Focallength);
medFo=median(Focallength);
avgMi=mean(Minoraxis);
sMi=std(Minoraxis);
medMi=median(Minoraxis);
avgMa=mean(Majoraxis);
sMa=std(Majoraxis);
medMa=median(Majoraxis);
avgEc=mean(Eccentricity);
sEc=std(Eccentricity);
medEc=median(Eccentricity);
avgcoE=mean(coE);
scoE=std(coE);
medcoE=median(coE);
avgFro=mean(FroNorm);
sFro=std(FroNorm);
medFro=median(FroNorm);
M=[avgFo,sFo,medFo;avgMi,sMi,medMi;avgMa,sMa,medMa;avgEc,sEc,medEc;avgcoE,scoE,medcoE;avgFro,sFro,medFro];

bins=50;
subplot(3,2,1)
hist(Focallength,bins,1);
title("Focal Length");
subplot(3,2,2)
hist(Minoraxis,bins,1);
title("Minor Axis");
subplot(3,2,3)
hist(Majoraxis,bins,1);
title("Major Axis");
subplot(3,2,4)
hist(Eccentricity,bins,1);
title("Eccentricity");
subplot(3,2,5)
hist(coE,bins,1);
title("Co-Eccentricity");
subplot(3,2,6)
hist(FroNorm,bins,1);
title("Frobenius Norm");

disp("");
disp("INDEPENDENT NORMAL RANDOM VARIABLES");
disp("");
disp("Real Entries' Standard Deviation:");
disp(scaleR);
disp("Real Entries' Mean:");
disp(shiftR);
disp("Imaginary Entries' Standard Deviation:");
disp(scaleI);
disp("Imaginary Entries' Mean:");
disp(shiftI);
disp("");
disp("   Avg       Std       Median");
disp(M);
disp("");
disp("Legend:");
disp("Row 1-Focal Length, Row 2-Minor Axis");
disp("Row 3-Major Axis, Row 4-Eccentricity");
disp("Row 5-CoEccentricity, Row 6-Frobenius Norm");
disp("");
disp("R^2 of Frobenius Norm and Co-Eccentricity");
disp(FroEcorr^2);
disp("");
disp("");
disp("");