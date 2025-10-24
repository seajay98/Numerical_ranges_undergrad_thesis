#draw ellipse
#C.J. Destefani, 7/2/2021
#research continued--goal: explore the best ways to draw ellipse.
#to do: plot ellipse via closeness corollary of the OCT,
#   make code that draws generalized ellipses

clear

a=1+1i;
b=2+0i;
c=1-1i;
d=3-1i;
A=[a,b;c,d]; 

#plot via revolution
x=linspace(0,2*pi); 
L=eig(A);
maa=sqrt(trace(A'*A)-2*real(L(1)'*L(2)));
mia=sqrt(trace(A'*A)-abs(L(1))^2-abs(L(2))^2);
q=L(1)-L(2);
tr=L(1)+L(2);

WA=@(x) q/abs(q)*((maa/2)*cos(x) + i*mia/2*sin(x)) + tr/2;

figure
plot(real(WA(x)),imag(WA(x)),'-');
fill(real(WA(x)),imag(WA(x)),'r');
axis([real(tr/2)-maa,real(tr/2)+maa,imag(tr/2)-maa,imag(tr/2)+maa],"square");
xlabel ("Real");
ylabel ("Imaginary");
title("Bounding W(A) with closeness corollary");

hold on 
#plot via OCT extension
L=eig(A);
maa=sqrt(trace(A'*A)-2*real(L(1)'*L(2)));  #length of major axis
t2=(L(1)+L(2))/2; #center of W(A)
c=maa; #constant to roughly guide how widely to spread points
x=linspace(0,2*pi); #parameterization variable
cap=25;
for j=1:cap
  zR=2*c*rand()-c+real(t2); #uniformly distributed RV centered at center of W(A).
  zI=2*c*rand()-c+imag(t2);
  z=zR+zI*i;

  X=(abs(z-L(1))+abs(z-L(2))-maa)/2 #when quantity negative, z contained in W(A)
  Y=(abs(z-L(1))+abs(z-L(2))+maa)/2; #max dist to a point in W(A)
  
  #{
  if j==1
    figure
  endif
  #}
  plot(zR,zI,'gx');
  hold on
  if X<0
    plot(X*cos(x)+zR,X*sin(x)+zI,'k');
    fill(X*cos(x)+zR,X*sin(x)+zI,'r');
    hold on
  else
    plot(X*cos(x)+zR,X*sin(x)+zI,'k');
    hold on
  endif
  plot(Y*cos(x)+zR,Y*sin(x)+zI,'r');
  if j!=cap
    hold on
  endif
endfor
