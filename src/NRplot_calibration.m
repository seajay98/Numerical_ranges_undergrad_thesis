#2x2 numerical range solver and plotter--first method
#C.J. Destefani, 6/19/20, last modified 7/1/2021

clear
a=-7+2i;
b=2-3i;
c=-4+1i;
d=1-6i;
A=[a,b;c,d];
L=eig(A);
x=linspace(0,2*pi);
marker=false; #plotting boolean
B=A*A';

if B==A'*A; #A is normal 
  marker=true; 
  WA=@(x) L(2)*(x/(2*pi)) + L(1)*(1-(x/(2*pi))); #line segment or point
else #general case
  tr=L(1)+L(2);
  smia=sqrt(trace(B)-abs(L(1))^2-abs(L(2))^2)/2;  #semiminor axis length
  q=(L(1)-L(2))/2; #rotation factor. abs(q)=focal length
  smaa=sqrt(abs(q)^2+smia^2); #semimajor axis length
  if L(1)==L(2);
    WA=@(x) smia*(cos(x) + i*sin(x)) + tr/2; #circular disk
  else
    WA=@(x) q/abs(q)*(smaa*cos(x) + i*smia*sin(x)) + tr/2; #ellipse
  endif
endif

figure
if marker
  plot(real(WA(x)),imag(WA(x)),'o');
else
  plot(real(WA(x)),imag(WA(x)),'-');#plot envelope and interior
  fill(real(WA(x)),imag(WA(x)),'c');
  hold on
  plot(real(L(1)),imag(L(1)),'rx'); #add foci
  hold on
  plot(real(L(2)),imag(L(2)),'rx');
  hold on
  plot(real(tr/2),imag(tr/2),'ro');  #add center
  
  y=linspace(0,smaa/abs(q));  #add major axis
  maa1=@(y) L(1)*y+(tr/2)*(1-y);
  maa2=@(y) L(2)*y+(tr/2)*(1-y);
  plot(real(maa1(y)),imag(maa1(y)),'k');
  hold on
  plot(real(maa2(y)),imag(maa2(y)),'k');
  hold on
  
  z=linspace(0,smia/abs(q));  #add minor axis
  mia1=@(z) ((L(1)-tr/2)*i+tr/2)*z + (tr/2)*(1-z);
  mia2=@(z) ((L(2)-tr/2)*i+tr/2)*z + (tr/2)*(1-z);
  plot(real(mia1(z)),imag(mia1(z)),'k');
  hold on
  plot(real(mia2(z)),imag(mia2(z)),'k');
endif
xlabel ("Real");
ylabel ("Imaginary");
axis([real(tr/2)-smaa,real(tr/2)+smaa,imag(tr/2)-smaa,imag(tr/2)+smaa],"square");
title("Numerical Range Plotter--Calibrator");