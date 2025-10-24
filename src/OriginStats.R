#Author: C.J. Destefani, 2/23/21

#Complex Normal
n <- 10000000
X <- numeric(n)    #abar*d+a*dbar
Y <- numeric(n)    #norm of matrix determinant
Z <- numeric(n)    #average norm of off diagonals
O <- numeric(n)    # Origin. Value of X+Y-Z. if <=0, matrix has origin

a <- complex(real=rnorm(n),imaginary=rnorm(n))
b <- complex(real=rnorm(n),imaginary=rnorm(n))
c <- complex(real=rnorm(n),imaginary=rnorm(n)) #make 0 for upper triangular case
d <- complex(real=rnorm(n),imaginary=rnorm(n))
  
X <- Re(Conj(a)*d);
Y <- Mod(a*d-b*c);
Z <- (Mod(b)^2+Mod(c)^2)/2; 
O <- X+Y-Z

hist(O,freq=FALSE,main='Origin Distribution',xlab='Sample Values',col='blue',breaks=50)
hist(X,freq=FALSE,main='Real part of diagonals',xlab='Sample Values',col='blue',breaks=50)
hist(Y,freq=FALSE,main='Determinant\'s norm',xlab='Sample Values',col='blue',breaks=50)
hist(Z,freq=FALSE,main='Cross terms norms',xlab='Sample Values',col='blue',breaks=50)
mean(O <= 0)


#Complex Uniform
n <- 10000000
X <- numeric(n)    #abar*d+a*dbar
Y <- numeric(n)    #norm of matrix determinant
Z <- numeric(n)    #average norm of off diagonals
O <- numeric(n)    # Origin. Value of X+Y-Z. if <=0, matrix has origin

a <- complex(real=runif(n),imaginary=runif(n))
b <- complex(real=runif(n),imaginary=runif(n))
c <- complex(real=runif(n),imaginary=runif(n)) #make 0 for upper triangular case
d <- complex(real=runif(n),imaginary=runif(n))

X <- Re(Conj(a)*d);
Y <- Mod(a*d-b*c);
Z <- (Mod(b)^2+Mod(c)^2)/2; 
O <- X+Y-Z

hist(O,freq=FALSE,main='Origin Distribution',xlab='Sample Values',col='blue',breaks=50)
hist(X,freq=FALSE,main='Real part of diagonals',xlab='Sample Values',col='blue',breaks=50)
hist(Y,freq=FALSE,main='Determinant\'s norm',xlab='Sample Values',col='blue',breaks=50)
hist(Z,freq=FALSE,main='Cross terms norms',xlab='Sample Values',col='blue',breaks=50)
mean(O <= 0)


#Real Normal
n <- 10000000
X <- numeric(n)    #abar*d+a*dbar
Y <- numeric(n)    #norm of matrix determinant
Z <- numeric(n)    #average norm of off diagonals
O <- numeric(n)    # Origin. Value of X+Y-Z. if <=0, matrix has origin

a <- rnorm(n)
b <- rnorm(n)
c <- rnorm(n)
d <- rnorm(n)

X <- Re(Conj(a)*d);
Y <- Mod(a*d-b*c);
Z <- (Mod(b)^2+Mod(c)^2)/2; 
O <- X+Y-Z

hist(O,freq=FALSE,main='Origin Distribution',xlab='Sample Values',col='blue',breaks=50)
hist(X,freq=FALSE,main='Real part of diagonals',xlab='Sample Values',col='blue',breaks=50)
hist(Y,freq=FALSE,main='Determinant\'s norm',xlab='Sample Values',col='blue',breaks=50)
hist(Z,freq=FALSE,main='Cross terms norms',xlab='Sample Values',col='blue',breaks=50)
mean(O <= 0)


#Real Uniform
n <- 10000000
X <- numeric(n)    #abar*d+a*dbar
Y <- numeric(n)    #norm of matrix determinant
Z <- numeric(n)    #average norm of off diagonals
O <- numeric(n)    # Origin. Value of X+Y-Z. if <=0, matrix has origin

a <- runif(n)
b <- runif(n)
c <- runif(n)
d <- runif(n)

X <- Re(Conj(a)*d);
Y <- Mod(a*d-b*c);
Z <- (Mod(b)^2+Mod(c)^2)/2; 
O <- X+Y-Z

hist(O,freq=FALSE,main='Origin Distribution',xlab='Sample Values',col='blue',breaks=50)
hist(X,freq=FALSE,main='Real part of diagonals',xlab='Sample Values',col='blue',breaks=50)
hist(Y,freq=FALSE,main='Determinant\'s norm',xlab='Sample Values',col='blue',breaks=50)
hist(Z,freq=FALSE,main='Cross terms norms',xlab='Sample Values',col='blue',breaks=50)
mean(O <= 0)