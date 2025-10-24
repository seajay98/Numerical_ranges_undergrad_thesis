a=2+i;
b=3i;
c=1-i;
#{
plot(real(a),imag(a),'x');
hold on;
plot(real(b),imag(b),'x');
hold on;
plot(real(c),imag(c),'x');
#}
x=linspace(0,1);
#hold on
side1=@(x) a*x+(1-x)*b;
side2=@(x) b*x+(1-x)*c;
side3=@(x) a*x+(1-x)*c;
figure
plot(real(side1(x)),imag(side1(x)));
#{
z=(a-c)/(a-b);
y=(b-c)/(a-b);
hold on
plot(real(z),imag(z),'x');
hold on;
plot(0,0,'x');
hold on
plot(real(y),imag(y),'x');
#}