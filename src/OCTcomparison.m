#Author: C.J. Destefani, 8/3/21
#test origin hypothesis

#If a matrix A=[a,b;c,d] satisfies [X] real(conj(a)*d)+ [Y] abs(a*d-b*c) <= [Z](abs(b)^2+abs(c)^2)/2, then the origin is contained in W(A).
# See if this equals the actual value:  maa-|lambda1|-|lambda2|  >= 0,  0 contained in W(A).
# Further, compare these with the new refomulation:  tr(A*A)-|tr(A)|^2-2|det(A)| >=0,  0 contained in W(A).

#Results: 
# All three conditions are equivalent at 0. When one is true on a given matrix, the other two will be true too.
# The 'Actual' condition's histogram differs from the other two, but the Original and New are identical except for some minor computational error (on order of 10^-16 per operation).

clear
p=4;       #generates 10^p matrices

Original=[]; #Value of X+Y-Z. Is the original condition of the origin containment theorem as contained in thesis. if <=0, matrix has origin
Actual=[];      #Value of actual origin condition
New=[];   #value of new reformulation

counter1=0; #count number of times Original thinks containment true
counter2=0; #count number of times Actual thinks containment true
counter3=0; #number of times Original and Actual agree on the same matrix
agreement=0; #number of times W and Origin agree
error=0; #amount of disagreement between metrics

for j=1:10^p
  A = rand(2); 
  B = rand(2); 
  C = A+B*i;   
  
  a = C(1,1); 
  b = C(1,2); 
  c = C(2,1); 
  d = C(2,2);
  Original(j) = (real(conj(a)*d)+abs(a*d-b*c)-(abs(b)^2+abs(c)^2)/2)*2; 
  
  L=eig(C);
  maa=sqrt(trace(C'*C)-2*real(L(1)'*L(2)));
  Actual(j) = (abs(L(1))+abs(L(2))-maa);
  
  New(j) = -1*(trace(C'*C) - abs(trace(C))^2 - 2*abs(det(C)));  #*-1 makes it so value less than 0 satisfies OCT
  
  if Original(j) <= 0
    counter1++;
  endif
  if Actual(j) <= 0
    counter2++;
  endif
  if Original(j) <= 0 && Actual(j) <= 0
    counter3++;
  endif
  if Original(j) == New(j)
    agreement++;
  endif
endfor

error=sum((Original-Actual).^2);
scaleFactor=mean(New./Actual);
scaledActual=Actual*scaleFactor;
difference=Original.-scaledActual;

bins=50;
figure
subplot(2,2,1)
hist(Original,bins,1);
title("Origin Containment Theorem Condition");
subplot(2,2,2)
hist(scaleFactor*Actual,bins,1);
title("Scaled Actual Condition");
subplot(2,2,3)
hist(New,bins,1);
title("New Condition");
subplot(2,2,4)
hist(difference,bins,1);
title("Original-Actual");

disp("counter 1:");
disp(counter1/10^p);
disp("counter 2:");
disp(counter2/10^p);
disp("counter 3:");
disp(counter3/10^p);
disp("agreement:");
disp(agreement/10^p);
disp("error");
disp(error/10^p);
disp("average difference");
disp(mean(difference));