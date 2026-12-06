# This program generates nData Monte Carlo (MC) replicates. Each MC replicate has three clusters
# with two clusters having chain graphs and one cluster a random graph.

library(mvtnorm)
library(abind)

setwd("./GitHub")
# used to define seeds
SLURM_ID=1
# generate nData Monte Carlo replicates
nData<-1
# number of nodes
nodes<-10
# sample size for each cluster
n1<-100

# Chain networks
# cluster 1
precision1<- matrix(rep(0,(nodes*nodes)),nrow=nodes)
cov1<-cov2<-matrix(NA,nrow=nodes,ncol=nodes)

a<-0.1
diag(cov1)<-1
s<-rep(0,nrow(precision1))
s[1]<-1
set.seed(12345)
for (i in 2:length(s))
{
  s[i]<-s[i-1]+runif(1,0.5,1)
}

for (i in 1:(nrow(precision1)-1))
{
  for (j in (i+1):nrow(precision1))
  {
    cov1[i,j]<-exp(-a*abs(s[j]-s[i]))
    cov1[j,i]<-cov1[i,j]
  }
}
precision1<-solve(cov1)

lower<-precision1*lower.tri(precision1)
loc<-which(abs(lower)<(10*10^(-4)),arr.ind=TRUE)
loc1<-which(abs(lower)>(10*10^(-4)),arr.ind=TRUE)

for (i in 1:nrow(loc))
{
  lower[loc[i,1],loc[i,2]]<-0
}
for (i in 1:nrow(loc1))
{
  lower[loc1[i,1],loc1[i,2]]<-1
}
G1<-lower+t(lower)


# cluster 2
# Precision 2
precision2<- matrix(rep(0,(nodes*nodes)),nrow=nodes)

cov2<-matrix(NA,nrow=nodes,ncol=nodes)

a<-0.01
diag(cov2)<-1
s<-rep(0,nrow(precision2))
s[1]<-1
for (i in 2:length(s))
{
  s[i]<-s[i-1]+runif(1,0.5,1)
}

for (i in 1:(nrow(precision2)-1))
{
  for (j in (i+1):nrow(precision2))
  {
    cov2[i,j]<-exp(-a*abs(s[j]-s[i]))
    cov2[j,i]<-cov2[i,j]
  }
}
precision2<-solve(cov2)
precision2[2,3]<-precision2[3,2]<-precision2[3,4]<-precision2[4,3]<-0
cov2<-solve(precision2)

lower<-precision2*lower.tri(precision2)
loc<-which(abs(lower)<(10*10^(-4)),arr.ind=TRUE)
loc1<-which(abs(lower)>(10*10^(-4)),arr.ind=TRUE)

for (i in 1:nrow(loc))
{
  lower[loc[i,1],loc[i,2]]<-0
}
for (i in 1:nrow(loc1))
{
  lower[loc1[i,1],loc1[i,2]]<-1
}
G2<-lower+t(lower)

# cluster 3 -- a random graph
# Number of nodes
set.seed(12345)
n_nodes <- nodes
n_edges <- 10

# Function to create a random symmetric positive definite matrix
create_precision_matrix <- function(n) {
  mat <- matrix(rnorm(n * n), n, n)
  mat <- mat + t(mat)  # Make it symmetric
  mat <- mat + n * diag(n)  # Make it diagonally dominant, hence positive definite
  return(mat)
}

# Generate the precision matrix
precision_matrix <- create_precision_matrix(n_nodes)

# Function to threshold the precision matrix to get exactly 20 edges
create_adj_matrix <- function(precision_matrix, edges) {
  # Get the upper triangular part of the matrix (excluding diagonal)
  upper_tri <- upper.tri(precision_matrix, diag = FALSE)
  abs_values <- abs(precision_matrix[upper_tri])
  
  # Get the threshold value to have exactly 'edges' number of edges
  threshold <- sort(abs_values, decreasing = TRUE)[edges]
  
  # Create adjacency matrix by thresholding the precision matrix
  adj_matrix <- ifelse(abs(precision_matrix) >= threshold, 1, 0)
  
  # Ensure it's symmetric and remove self-loops
  adj_matrix <- adj_matrix * upper.tri(adj_matrix, diag = TRUE)
  adj_matrix <- adj_matrix + t(adj_matrix)
  diag(adj_matrix) <- 0
  
  return(adj_matrix)
}

# Create the adjacency matrix
G3 <- create_adj_matrix(precision_matrix, n_edges)

precision3<-G3*(precision_matrix)

loc<-which(precision3<0,arr.ind=TRUE)
if (nrow(loc)>=1)
{
  for (jj in 1:nrow(loc))
  {
    precision3[loc[jj,1],loc[jj,2]]<-precision3[loc[jj,1],loc[jj,2]]-2
  }
}
loc<-which(precision3>0,arr.ind=TRUE)
if (nrow(loc)>=1)
{
  for (jj in 1:nrow(loc))
  {
    precision3[loc[jj,1],loc[jj,2]]<-precision3[loc[jj,1],loc[jj,2]]+1
  }
}
diag(precision3)<-diag(precision_matrix)

#eigen(precision3)$values

mean11<-1
mean12<-5
mean21<-2
mean22<-3
mean3<-2

for (i in 1:nData)
{
  set.seed((SLURM_ID*100*i))
  x11<-rmvnorm((n1/2), mean = rep(mean11, nodes), sigma = solve(precision1))
  x12<-rmvnorm((n1/2), mean = rep(mean12, nodes), sigma = solve(precision1))
  x21<-rmvnorm((n1/2), mean = rep(mean21, nodes), sigma = solve(precision2))
  x22<-rmvnorm((n1/2), mean = rep(mean22, nodes), sigma = solve(precision2))
  x3<-rmvnorm(n1, mean = rep(mean3, nodes), sigma = solve(precision3))
  
  if (i==1) 
  {
    # 3 clusters
    dataAll<-rbind(x11,x12,x21,x22,x3)
    # 2 clusters
    #    dataAll<-rbind(x21,x22,x3)
  } else
  {
    # 3 clusters
    dataAll<-rbind(dataAll,x11,x12,x21,x22,x3)
    # 2 clusters
    #    dataAll<-rbind(dataAll,x21,x22,x3)
  }
}

G1True<-G1
G2True<-G2
G3True<-G3

# the following is for two clusters, one chain and one regular graph
#G1True<-G2
#G2True<-G3

GTrue<-abind(G1True, G2True,G3True,along=3)
#GTrue<-abind(G1True, G2True,along=3)

O1True<-precision1
O2True<-precision2
O3True<-precision3

# the following is for two clusters, one chain and one regular graph
#O1True<-precision2
#O2True<-precision3