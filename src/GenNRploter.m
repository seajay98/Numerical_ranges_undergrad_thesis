#General numerical range solver/plotter--"In a nutshell" method
#Author: Panos Psarrakos, commented by C.J. Destefani, 6/22/20
# This is an implementation of the shoemaker formula!

clear
a=1+1i; #initial matrix values
b=2+0i;
c=0-0i;
d=3+1i;
#a=[a,b;c,d];
a=[-1+i,1;0,3-i];
#a=[5,1;0,5];
#a=[1,0,2+i;0,3,-1;0,0,-4];
#a=[ 0.00467 - 0.00953i,  -0.06262 + 1.88175i;
#   0.00000 + 0.00000i ,  0.00467 - 0.00953i];

#define variables and matrix
[n,m]=size(a); #main matrix is a, n and m are its dimensions
e1=1;  #error/tolerance
r=2;   #number of rotations/bounding bars used
p=[];  #circumscribing vertices
q=[];  #inscribing vertices
normdif=norm(a,2); #finds largest value of a

while  e1>0.001 #if tolerance not met, repeat
  r=2*r;
  d=(2*pi)/r; #uniformly spacing r checks across unit circle
  for  k=1:r
    B=(cos(k*d)+i*sin(k*d))*a; #gives e^i*theta A
    H=0.5*(B+B'); #Hermitian projection of e^i*theta A onto real axis
    [X,L]=eig(H); #saves evectors in X and evalues in L
    g=diag(real(L)); #real parts of eigenvalues
    #find max evalue and evector of rotated projection 
    for c=1:n   #n=rank of L
      if g(c)==max(g)
        l(k)=g(c); #saves the largest eigenvalue of this rotation
        IV(:,k)=X(:,c); #largest eigenvector of this rotation
      endif
    endfor
  endfor
  l(k+1)=l(1);
  for k=1:r  #compute location of vertices
    p(k)=IV(:,k)'*a*IV(:,k); #x*Ax
    f=(l(k)*cos(d)-l(k+1))/sin(d);  #v why add that? (below)
    q(k)=(cos(k*d)-i*sin(k*d))*(l(k) + (i*f)); #pj in paper
  endfor
  p(r+1)=p(1);
  q(r+1)=q(1);
  s1=0;
  s2=0;
  for  k=1:r
    s1=s1+q(k)'*q(k+1); #area of enclosed shapes
    s2=s2+p(k)'*p(k+1);
  endfor
  e1=0.5*imag(s2-s1)/normdif; #area difference/norm(A). why is this?
endwhile

figure
plot(real(p),imag(p), 'b');
hold on
plot(real(q),imag(q), 'c');
fill(real(p),imag(p),'c');
xlabel ("Real");
ylabel ("Imaginary");
title("Numerical Range Plotter--Nutshell method");