#Author: C.J. Destefani, 7/2/20
#Matrix Entries are Independently Distributed Standard Normal Random Variables
clear

p=5;
Focallength=[];
Minoraxis=[];
Majoraxis=[];
Eccentricity=[];

for j=1:10^p
  A=randn(2); 
  B=randn(2); 
  C=A+B*i;
  
  s=abs(C(1,2))^2 + abs(C(2,1))^2 + 0.5*abs(C(1,1)-C(2,2))^2;
  t=abs((C(1,1)-C(2,2))^2 + 4*C(2,1)*C(1,2));
  
  Focallength(j) = .5*sqrt(t);
  Minoraxis(j) = sqrt(s - .5*t);
  Majoraxis(j) = sqrt(s + .5*t);
  Eccentricity(j) = 2*Focallength(j)/Majoraxis(j);
endfor

bins=50;
subplot(2,2,1)
hist(Focallength,bins,1);
title("Focal Length");
subplot(2,2,2)
hist(Minoraxis,bins,1);
title("Minor Axis");
subplot(2,2,3)
hist(Majoraxis,bins,1);
title("Major Axis");
subplot(2,2,4)
hist(Eccentricity,bins,1);
title("Eccentricity");