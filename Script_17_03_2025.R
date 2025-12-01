#Eigen analysis
#Matrix P
P=matrix(c(0.6,0,2.4,0.1,0.85,0,0,0.05,0.95),3,3, byrow=T)
#package
library(popbio)
###analyis
eigen.analysis(P)
##population increase at 67% according Lambda, the great eigenvalue
##Eigen_Decomposition
eigen(P)
##the 2nd and the 3rd eigenvalues have same complex value but one is negative and the other is positive.
#They are the conjuguate eigenvalues that create the transcient dynamic
##The  dominate eigenvalue  is Lambda 1.
###The sub-dominate eigenvalue  is Lamda 2 and 3.
###real value for the 2nd eigenvalue
v<-abs(0.6661062+0.1458857i)
###The ratio
w<-v/1.067788
##TRANSP
eigen(t(P))
LTRE()
