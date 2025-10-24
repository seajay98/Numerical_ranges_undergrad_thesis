# General numerical range solver/plotter--"In a nutshell" method
# Author: Panos Psarrakos, commented by C.J. Destefani, 6/22/20
# Rearranged and made own on 7/1/2021.

clear
a=1+i;
b=0;
c=0;
d=0;
e=3-i;
f=0;
g=0;
h=0;
j=1;
A=[a,b,c;d,e,f;g,h,j];

holyCow=trace(A'*A)-abs(trace(A))^2-2*abs(det(A))

#define variables and matrix
n=3;
e1=1;  #error/tolerance
r=2;   #number of rotations used per loop
p=[];  #circumscribing vertices
q=[];  #inscribing vertices
normdif=norm(A,2); #finds largest value of A
while  e1>0.001 #if tolerance not met, repeat
  r=2*r;
  d1=(2*pi)/r; #uniformly spacing r checks across unit circle
  for  k=1:r
    B=(cos(k*d1)+i*sin(k*d1))*A; #gives e^i*theta A
    H=0.5*(B+B'); #Hermitian projection of e^i*theta A onto real axis
    [X,L]=eig(H); #saves evectors in X and evalues in L
    g1=diag(real(L)); #real parts of eigenvalues
    #find max evalue and evector of rotated projection 
    for lcv=1:n
      if g1(lcv)==max(g1)
        l(k)=g1(lcv); #saves the largest eigenvalue of this rotation
        IV(:,k)=X(:,lcv); #largest eigenvector of this rotation
      endif
    endfor
  endfor
  l(k+1)=l(1);
  for k=1:r  #compute location of vertices
    p(k)=IV(:,k)'*A*IV(:,k); #x*Ax
    m=(l(k)*cos(d1)-l(k+1))/sin(d1);  #v why add that? (below)
    q(k)=(cos(k*d1)-i*sin(k*d1))*(l(k) + (i*m)); #pj in paper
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


#compare the NR of a 3x3 to the NRs of multiple 2x2 submatrices 
a=[a,a,e]; #initial matrix values
b=[b,c,f]; #A1=[a,b;d,e], A2=[a,c;g,j], and A3=[e,f;h,j].
c=[d,g,h]; 
d=[e,j,j];
for lcv=1:length(a)
  A=[a(lcv),b(lcv);c(lcv),d(lcv)]; #matrix
  L=eig(A);  #eigenvalues
  x=linspace(0,1); #parameterization variable
  marker=false; #plotting boolean
  B=A*A';

  if B==A'*A; #A is normal 
    marker=true; 
    WA=@(x) L(2)*x + L(1)*(1-x); #line segment or point
  else #general case
    tr=L(1)+L(2); #trace of A
    smia=sqrt(trace(B)-abs(L(1))^2-abs(L(2))^2)/2;  #semiminor axis length
    q=(L(1)-L(2))/2; #rotation factor
    smaa=sqrt(abs(q)^2+smia^2); #semimajor axis length
    if L(1)==L(2);
      WA=@(x) smia*(cos(x*2*pi) + i*sin(x*2*pi)) + tr/2; #circular disk
    else
      WA=@(x) q/abs(q)*(smaa*cos(x*2*pi) + i*smia*sin(x*2*pi)) + tr/2; #ellipse
    endif
  endif
  
  #plot
  if lcv==1
    figure
    plot(real(p),imag(p), 'b');
    hold on
    plot(real(q),imag(q), 'c');
    fill(real(p),imag(p),'c');
    xlabel ("Real");
    ylabel ("Imaginary");
    title("Submatrices comparison");
  endif
  if marker
    plot(real(WA(x)),imag(WA(x)),'o');
  else
    plot(real(WA(x)),imag(WA(x)),'-');
    fill(real(WA(x)),imag(WA(x)),'g');
  endif
  hold on
  plot(real(L(1)),imag(L(1)),'kx');
  hold on
  plot(real(L(2)),imag(L(2)),'kx');
  hold on
  plot(0,0,'kx');
  if lcv!=length(a)
    hold on
  endif
endfor