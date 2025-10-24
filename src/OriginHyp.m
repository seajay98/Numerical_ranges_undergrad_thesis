#Author: C.J. Destefani, 2/3/21
#Use existing numerical range generator to make test origin hypothesis
#Matrix Entries are Independently Distributed Standard Normal Random Variables
# Hypothesis: If a matrix A=[a,b;c,d] satisfies [X] real(conj(a)*d)+ [Y] abs(a*d-b*c) <= [Z](abs(b)^2+abs(c)^2)/2, then the origin is contained in W(A).

clear
p=5;       #generates 10^p matrices
X=[];      #abar*d+a*dbar
Y=[];      #norm of matrix determinant
Z=[];      #average norm of off diagonals
Origin=[]; #Value of X+Y-Z. if <=0, matrix has origin
M=[];      #matrix (just one) to save and plot
counter=0; #count number of times origin in W(A)
minX=100000;    #min value of X
shift=0;   #added shift to entries

for j=1:10^p
  A = rand(2)+shift; 
  B = rand(2)+shift; 
  C = A+B*i;   
  a = C(1,1); 
  b = C(1,2); 
  c = C(2,1); 
  d = C(2,2);
#  c=0; #special case of upper triangular
  
  X(j) = real(conj(a)*d);
  Y(j) = abs(a*d-b*c);
  Z(j) = (abs(b)^2+abs(c)^2)/2; 
  Origin(j) = X(j)+Y(j)-Z(j); 
  if Origin(j) <= 0
    counter++;
  endif
  if X(j) <= minX
    minX=X(j);
    M=[a,b;c,d];
  endif
endfor

bins=50;
figure (1);
subplot(2,2,1)
hist(Origin,bins,1);
title("Origin");
subplot(2,2,2)
hist(X,bins,1);
title("diagonal product");
subplot(2,2,3)
hist(Y,bins,1);
title("normed matrix determinant");
subplot(2,2,4)
hist(Z,bins,1);
title("avg of normed off diagonals ");
disp("Proportion Containing Origin:");
disp(counter/10^p);
disp("Smallest X value:");
disp(minX);
disp("Associated Matrix:");

#{
#plot W(A) of chosen M.
A=M
x=linspace(0,2*pi);
B=schur(A);
trB=B(1,1)+B(2,2);
if B(1,1)==B(2,2); #equal eigenvalues
  WA=@(x) abs(B(1,2)/2)*cos(x) + i*abs(B(1,2)/2)*sin(x) + trB/2; #circular disk
  disp("circle");
else #unique eigenvalues
  row=abs(B(1,2)/(B(1,1)-B(2,2))); #semiminor axis
  q=(B(1,1)-B(2,2))/2; #rotation/scale
  WA=@(x) q*(sqrt(1+row^2)*cos(x) + i*row*sin(x)) + trB/2;
  disp("ellipse");
endif

figure (2)
plot(real(WA(x)),imag(WA(x)),'-');
hold on
plot(0,0,'k+');
xlabel ("Real");
ylabel ("Imaginary");
title("Numerical Range Plotter--InHouse method");

#}