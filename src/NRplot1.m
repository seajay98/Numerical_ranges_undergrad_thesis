#2x2 numerical range solver and plotter--first method
#C.J. Destefani, 6/19/20, last modified 7/1/2021

clear
a=1+1i; #initial matrix values
b=2+0i;
c=1-1i;
d=3-1i;
#A=[a,b;c,d]; #matrix
A=[-1+i,1;0,3-i];
L=eig(A);  #eigenvalues
x=linspace(0,2*pi); #parameterization variable
marker=false; #plotting boolean
B=A*A';

if B==A'*A; #A is normal 
  marker=true; 
  WA=@(x) L(2)*(x/(2*pi)) + L(1)*(1-(x/(2*pi))); #line segment or point
else #general case
  tr=L(1)+L(2); #trace of A
  smia=sqrt(trace(B)-abs(L(1))^2-abs(L(2))^2)/2;  #semiminor axis length
  q=(L(1)-L(2))/2; #rotation factor. 
  smaa=sqrt(abs(q)^2+smia^2); #semimajor axis length
  if L(1)==L(2);
    WA=@(x) smia(cos(x) + i*sin(x)) + tr/2; #circular disk
  else
    WA=@(x) q/abs(q)*(smaa*cos(x) + i*smia*sin(x)) + tr/2; #ellipse
  endif
endif

figure
if marker
  plot(real(WA(x)),imag(WA(x)),'o');
else
  plot(real(WA(x)),imag(WA(x)),'-');
  fill(real(WA(x)),imag(WA(x)),'c');
endif
xlabel ("Real");
ylabel ("Imaginary");
axis([real(tr/2)-smaa,real(tr/2)+smaa,imag(tr/2)-smaa,imag(tr/2)+smaa],"square");
title("Numerical Range Plotter--InHouse v1");