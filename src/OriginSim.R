#C.J. Destefani, 2/10/2021, Thesis Research
#simulation of proportion containing origin based on distributions
#given A=[a,b;0,a], how often should the origin be in it?
#by calculation,|a^2|<=|b/2|^2, which with random variables should (hypothesis):
#produce ratio of 1/4

N <- 10^7

samp1 <- rnorm(N)  # is Re(a)
samp2 <- rnorm(N)  # is Re(b)
samp3 <- rnorm(N)  # is Im(a)
samp4 <- rnorm(N)  # is Im(b)
  
a <- samp1^2+samp3^2
b <- samp2^2+samp4^2

mean( 4*a <= b)
#This seems to give ~.2, which is not .25--this lines up with tests from other program
#This is analytically shown to be correct! --2/23/21