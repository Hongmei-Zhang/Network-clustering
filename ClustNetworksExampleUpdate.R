# This program is to cluster subjects based on graph structures and strength of 
# connection between nodes. 
# Part I:   data simulation
# Part II:  clustering and graph estimation for each cluster  
#           output: PeBIC (PeBICData)
#                   number of clusters (NumClust)
#                   True positives of clustering (TpData)
#                   False positives of clustering (FpData)
#                   True positives of edge connections for each cluster (GTpData)
#                   False positives of edge connections for each cluster (GFpData)
#                   Can also output the same type of information for LOO-CV and WAIC

rm(list=ls())

setwd("./NetworkClustering")

library(loo)
library(MCMCpack)
library(mvtnorm)
library(pscl)
library(psych)
library(invgamma)
library(abind)
library(glasso)
library(igraph)


# Part I: generates nData Monte Carlo (MC) replicates. 
#         Each MC replicate has three clusters with two clusters having chain 
#         graphs and one cluster a random graph.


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

# Part II:  Estimating clusters, cluster assignment and graph estiamtion of 
#           each cluster

# conditional posterior of zeta
# input: par1: zeta, par2: sum of log Pi (probabilities in the multinomial 
# distribution of D_i), par3: length of Pi
# output: conditional posterior of zeta in log scale
dzeta<-function(par1,par2,par3){ 
  if(par1>1) tmp<-2*log(par1)
  else tmp<-0
  return(lgamma(par3*par1)+{par1-1}*par2-lgamma(par1)*par3-tmp)
}

# sampling of D (dn)
# input:  sampsize, data (sampsize*nodes), zeta (scalar), 
#         the number of Clusters (C), D (dn; sampsize*C), 
#         Omega: an array, precision matrix of each cluster (nodes*nodes*C)
# output: probability of cluster assignment (prob) and updated D (dn)
sampdn<-function(sampsize,data,zeta,C,dn,Omega,m.cur,mu.cur)
{
  pdn<-rep(0,C)
  
  prob<-rdirichlet(1,rep(zeta,C)+colSums(dn))
  
  for(i in 1:sampsize){
    mu<-mu.cur[m.cur[i],]
    covi<-(data[i,]-mu)%*%t(data[i,]-mu)
    
    for(j in 1:C){
      trace<-sum(diag(covi%*%Omega[,,j]))
      if (det(Omega[,,j])<=0) 
      {
        pdn[j]=-99999
      } else
      {
        pdn[j]<-log(prob[j])+0.5*(log(det(Omega[,,j]))-trace)
      }
    }
    pdn<-pdn-max(pdn)
    dn[i,]<-rmultinom(1,1,exp(pdn))
  }
  return(list(prob=prob, dn=dn))
}

# posterior likelihood
# input:  O: precision matrix (nodes*nodes),
#         covX: sample covariance matrix
#         n: sample size (n)
# output: posterior likelihood
lhCal<-function(O,covX,n)
{
  Trace<-sum(covX*t(O))
  if (det(O)<0)
  {
    lh<- -999999
  } else
  {
    lh<-n/2*(log(det(O))-Trace)
  }  
  return(lh)
}

# this is the posterior for each component in the precision matrix, O_ij
# input:  O: precision matrix (nodes*nodes),
#         Trace (sum(covX*t(O))),
#         R: an indicate of singularity of O
#         i,j,nu0
# output: posterior of O_ij
postOij<-function(O,Trace,R,G,i,j,nu0)
    
{
  #  part1<-lhCal(O,covX,n)
  
  #  R <- tryCatch(chol(O), error = function(e) NULL)
  if (is.null(R))
  {
    part1<- -999999
  } else
  {
    part1<-n/2*(2 * sum(log(diag(R)))-Trace)
  }
  
  if (i!=j)
  {
    part2<-G[i,j]*(-log(nu1)-(O[i,j])^2/(2*nu1^2))+(1-G[i,j])*(-log(nu0)-(O[i,j])^2/(2*nu0^2))
  }
  if (i==j)
  {
    # following Wang 2015's suggestion, the parameter lambda in exponential is 
    # taken as 1.
    part2<--O[i,i]
  }
  return(part1+part2)
}

# this is to update one node in precision matrix O, O_ij
# input:  covX: sample covariance matrix (nodes*nodes) of a given cluster, 
#         sample size of a given cluster. Others are the same as those for 
#         postOij
# output: updated precision matrix (O, nodes*nodes)
UpdateO<-function(O,covX,G,i,j,n,nu0)
{
  Rold <- tryCatch(chol(O), error = function(e) NULL)
  
  if (!is.null(Rold))
  {
    Trace<-sum(covX*t(O))
    probO<-postOij(O,Trace,Rold,G,i,j,nu0)
    
  } else
  {
    probO<- -999999
  }
  
  proposal<-rnorm(1,O[i,j],jump)
  Otemp<-O
  Otemp[i,j]<-Otemp[j,i]<-proposal
  
  delta <- proposal - O[i,j]
  TraceChange <- if (i == j) {
    delta * covX[i, i]
  } else {
    delta * (covX[i, j] + covX[j, i])
  }
  TraceNew <- if (!is.null(Rold)) {
    Trace + TraceChange    
  } else
  {
    sum(covX*t(Otemp))
  }
  R <- tryCatch(chol(Otemp), error = function(e) NULL)
  probO0proposal <- if (is.null(R)) 
  {
    -9999999
  } else
  {
    postOij(Otemp,TraceNew,R,G,i,j,nu0)
  }
  
  ratio<-probO0proposal-probO
  judge<-log(runif(1))
  #  cat("O ij ",O[i,j]," O temp ij ", Otemp[i,j],"ratio ",ratio," judge ",judge,"\n")
  if (ratio>judge)
  {
    O[i,j]<-O[j,i]<-Otemp[i,j]
  }
  return(O)
}#end update O


# this is the posterior for each component in the graph matrix, G, G_ij
# input:  graph topology (G) for a cluster. others are the same input as those
#         defined for UpdateO
# output: posterior of G_ij
postGij<-function(O,covX,G,i,j,n,nu0)
{
  part1<-lhCal(O,covX,n)
  
  part2<-G[i,j]*(-log(nu1)-(O[i,j])^2/(2*nu1^2))+(1-G[i,j])*(-log(nu0)-(O[i,j])^2/(2*nu0^2))
  
  # this is based on the suggestion of Wang 2015 with nu0=0.02
  #	pi<-2/(p-1)*1.38
  pi<-0.1
  partG<-log(pi/(1-pi))*(G[i,j])+log(1-pi)
  postOG<-part1+part2+partG
  return(postOG)
}

# Update graph topology for a given cluster
# input:  the same as those defined for postGij
# output: updated graph topology, G
UpdateG<-function(O,covX,G,i,j,n,nu0)
{
  accept<-0
  Gtemp<-G
  if (G[i,j]==0)
  {
    probG0<-postGij(O,covX,G,i,j,n,nu0)
    Gtemp[i,j]<-Gtemp[j,i]<-1
    Otemp<-UpdateO(O,covX,Gtemp,i,j,n,nu0)
    #		Otemp<-O
    probG1<-postGij(Otemp,covX,Gtemp,i,j,n,nu0)
    
    maxp<-max(probG1,probG0)
    ratio<-exp(probG1-maxp)/(exp(probG0-maxp)+exp(probG1-maxp))
    #      ratio<-probOG1-probOG0
    judge<-runif(1)
    if (ratio>judge)
    {
      G[i,j]<-G[j,i]<-1
      O[i,j]<-O[j,i]<-Otemp[i,j]
    }
  }
  if (G[i,j]==1)
  {
    probG1<-postGij(O,covX,G,i,j,n,nu0)
    Gtemp[i,j]<-Gtemp[j,i]<-0
    Otemp<-UpdateO(O,covX,Gtemp,i,j,n,nu0)
    probG0<-postGij(Otemp,covX,Gtemp,i,j,n,nu0)
    #      ratio=-probOG1+probOG0
    maxp<-max(probG1,probG0)
    ratio<-1-exp(probG1-maxp)/(exp(probG0-maxp)+exp(probG1-maxp))
    judge<-runif(1)
    if (ratio>judge)
    {
      G[i,j]<-G[j,i]<-0
      O[i,j]<-O[j,i]<-Otemp[i,j]
    }
  }
  return(list(G=G,O=O))
}

# graph estimation
# input:  number of nodes (nodes1; nodes1 is different from nodes and can 
#         include pseudo nodes). Other input are the same as those for UpdateG.
# output: Updated graph, G
GraphEst<-function(O,covX,G,n,nodes1,nu0)
{
  # diagonal
  for (i in 1:nodes1)
  {
    O<-UpdateO(O,covX,G,i,i,n,nu0)
  } 
  
  for (i in 1:(nodes1-1))
  {
    for (j in (i+1):nodes1)
    {
      GG<-UpdateG(O,covX,G,i,j,n,nu0)
      G<-GG$G
      O<-GG$O
    }
  } #for (i in 1:(p-1))
  return(list(O=O,G=G))
}

# sample sigma^2 in the base distribution for mu
# input:  sampsize (n) and current mu (sampsize*nodes) in the DP
# output: updated sigma^2
sampsig2<-function(n,mu)
{
  a1<-a2<-0.5
  tmp<-a1+n/2
  sum.mu<-0
  for(i in 1:nodes)
    sum.mu<-sum.mu+sum((mu[,i])^2)
  scale=a2+sum.mu/2
  # if needed for each nodes
  #  for(i in 1:nodes)
  #    sigma2[i]<-1/rgamma(1,tmp,scale=a2+sum((mu[,i])^2)/2)
  sigma2<-1/rgamma(1,tmp,scale=scale)
  return(sigma2)
}

# Dirichlet process to update mu
# input:  data (sampsize*nodes), nodes, alpha,
#         m.cur: the cluster assignment for mu_i's for the sampsize subjects
#         mu.cur: a matrix consistent of unique mu's for each cluster
#         sigma2 in the DP base distribution, D (dn)
#         OclustArr: precision matrix for each cluster (nodes*nodes*C)
#         GclustArr: adjacency matrix for each cluster (nodes*nodes*C)
# output: updated m.cur,mu.cur,OclustArr,GclustArr
DPmu<-function(data,nodes,alpha,m.cur,mu.cur,sigma2,dn,OclustArr,GclustArr)
{
  for(i in 1:sampsize){
    m.i<-m.cur[i]
    m.rle<-rle(sort(m.cur[-i]))
    m.uniq.len<-length(m.rle$values)
    last<-m.uniq.len+1
    prob<-1:last
    
    c.i<-which(dn[i,]!=0)
    Oi<-OclustArr[,,c.i]
    Sigma.mui<-solve(Oi+diag(1/sigma2,nrow=nodes))
    yOmega<-data[i,]%*%Oi
    for(j in 1:m.uniq.len){
      prob[j]<-log(m.rle$lengths[j])+yOmega%*%mu.cur[j,]-t(mu.cur[j,])%*%Oi%*%mu.cur[j,]/2 #The log prob in DP
    }
    
    prob[last]<-log(alpha)+{log(det(Sigma.mui))+yOmega%*%Sigma.mui%*%t(yOmega)-nodes*(log(sigma2))}/2
    prob<-exp(prob-max(prob))
    #prob<-prob/sum(prob)
    newm<-which(rmultinom(1,1,prob)==1)
    #newc<-order(prob)[last]
    
    del<-which(m.i==sort(unique(m.cur)))
    change<-F
    if(newm==last){
      change<-TRUE
      if(is.element(m.i,m.rle$values)){
        m.cur[i]<-m.rle$values[m.uniq.len]+1
        #          bmi.cur.m<-rbind(bmi.cur.m,rmultnorm(1,Sigma.bmi%*%t(tmp),Sigma.bmi))
        mu.cur<-rbind(mu.cur,rmvnorm(1,solve(Oi)%*%t(yOmega),solve(Oi)))
      }
      else mu.cur[del,]<-rmvnorm(1,solve(Oi)%*%t(yOmega),solve(Oi))
    }
    else{
      m.cur[i]<-m.rle$values[newm]
      if(!is.element(m.i,m.rle$values)) mu.cur<-matrix(mu.cur[-del,],ncol=nodes)
    }
    
    #relabel the clusters for the means
    uniquem<-sort(unique(m.cur))
    m.cur.update<-seq(1,length(uniquem))
    tmp.m.cur<-m.cur
    for (k in 1:length(uniquem))
    {
      loc<-which(tmp.m.cur==uniquem[k])
      m.cur[loc]<-m.cur.update[k]
    }
    
    # update O and G if the mean of subject i changes
    if(m.i!=m.cur[i]|change){
      c.i<-which(dn[i,]!=0)
      c.loc<-which(dn[,c.i]==1)
      c.mean<-matrix(rep(0,(nodes*length(c.loc))),nrow=length(c.loc))
      m.c.i<-unique(m.cur[c.loc])
      for (ii in 1: (length(m.c.i)))
      {
        m.loc<-which(m.cur[c.loc]==m.c.i[ii])
        c.mean[m.loc,]<-mu.cur[m.c.i[ii],]
      }
      O<-OclustArr[,,c.i]
      G<-GclustArr[,,c.i]
      m.c.data<-data[c.loc,]
      num<-length(c.loc)
      
      if (num==1) 
      {
        covXc<-t(m.c.data-c.mean)%*%((m.c.data-c.mean))
      } else 
      {
        covXc<-t(m.c.data-c.mean)%*%((m.c.data-c.mean))/(num-1)
      }
      Graphs<-GraphEst(O,covXc,G,num,nodes,nu0)
      eig<-eigen(Graphs$O)
      len<-length(which(eig$values<0))
      if (len==0)
      {
        OclustArr[,,c.i]<-Graphs$O
        GclustArr[,,c.i]<-Graphs$G
      }
    }
  }
  
  m.uniq.len<-length(unique(m.cur))
  m.uniq<-sort(unique(m.cur))
  for(i in 1:m.uniq.len){
    #      iclu<-which(c.cur[,m]==i)
    mclu<-which(m.cur==m.uniq[i])
    
    tmp2<-matrix(0,nrow=nodes,ncol=nodes)
    tmp3<-matrix(0,nrow=nodes,ncol=1)
    for(j in mclu){
      c.j<-which(dn[j,]!=0)
      O<-OclustArr[,,c.j]
      
      tmp2<-tmp2+O
      tmp3<-tmp3+O%*%data[j,]
    }
    tmp<-solve(tmp2+diag(1/sigma2,nrow=nodes))
    mu.cur[m.uniq[i],]<-rmvnorm(1,tmp%*%tmp3,tmp)
    
  }
  return(list(m.cur=m.cur,mu.cur=mu.cur,OclustArr=OclustArr,GclustArr=GclustArr))
}

# generate pseudo graph with num pseudo nodes
# input:  data (sampsize*nodes),
#         num: number of pseudo nodes
# output: generated pseudo nodes (sampsize*num)
GenPseudo<-function(data,num)
{
  n<-nrow(data)
  nodes<-ncol(data)
  n0<-floor((n/nodes))
  
  pseudoD<-matrix(NA,nrow=(nrow(data)),ncol=num)
  loc<-sample(seq(1:nodes),nodes,replace=FALSE)
  pseudoD<-data[,loc]
  for (j in 1:num)
  {  
    set.seed(12345*j)
    loc<-sample(1:nrow(pseudoD), (nrow(pseudoD)), replace = FALSE)
    pseudoD[,j]<-pseudoD[loc,j]
  }
  return(pseudoD[,1:num])
}

# generate an initial graph used in MCMC simulations
# input:  O: precision matrix (nodes*nodes)
# output: generated graph topology (nodes*nodes)
initalGraph<-function(O)
{
  nrows<-nrow(O)
  iGraph<-matrix(1,nrow=nrows,ncol=nrows)
  diag(iGraph)<-0
  Ovect<-rep(0,(nrows*(nrows-1)/2))
  k<-1
  for (i in 1:(nrows-1))
  {
    for (j in (i+1):nrows)
    {
      Ovect[k]<-O[i,j]
      k<-k+1
    }
  }
  Omedian<-quantile(abs(Ovect),prob=0.05)
  k<-1
  for (i in 1:(nrows-1))
  {
    for (j in (i+1):nrows)
    {
      if (abs(O[i,j])<= Omedian) iGraph[i,j]<-iGraph[j,i]<-0
    }
  }  
  return(iGraph)
}

# tune nu_0 in the prior distribution of precision matrix off-diagonal components
# input:  data: pseudo nodes augmented data 
#              (sampsize*[nodes+number of pseudo nodes]),
#         tune: the number of iterations needed to estimate 
#               the proportion of false connections
# output: O:  precision matrix ([nodes+num]*[nodes+num]) with num being 
#             the number of pseudo nodes
#         G:  adjacency matrix with the same dimension as O
#         nu0: tuned nu0
TuneNu0<-function(data,nodes,sampsize,tune)
{
  ######################################
  # Tune nu0                           #
  ######################################
  set.seed(12345)
  nu0<-0.01
  # the lower bound needs to be adjusted based on prior knowledge
  low<-nodes-3
  upp<-ceiling(nodes+sqrt(nodes*(1-2/(nodes-1)))*10)
  
  # generate NumPseudo pseudo variables
  pseudo<-GenPseudo(data,NumPseudo)
  dataAugment<-cbind(data,pseudo)
  nodesAug<-ncol(dataAugment)

  covAugX<-cov(dataAugment)
  O0<-solve(covAugX)
  G<-matrix(0,nrow=nrow(O0),ncol=nrow(O0))
  G0<-initalGraph(O0)
  
  stop<-0
  unchange<-0
  record<-1
  checkk<-0
  
  while (stop==0)
  {
    count<-0
    G<-G0
    O<-O0
    for (i in 1:tune)
    {
      Graphs<-GraphEst(O,covAugX,G,sampsize,nodesAug,nu0)
      O<-Graphs$O
      G<-Graphs$G
      WrongCon2<-sum(G[seq((nodesAug-NumPseudo+1):nodesAug),(1:(nodesAug-NumPseudo))])
      if (WrongCon2>(FPRate*(NumPseudo*nodes))) count<-count+1
    }
    rate<-count/tune
    if (rate<=record)
    {
      record<-rate
      recordNu0<-nu0
    } else
    {
      checkk<-1
      nucheck<-recordNu0
    }
    
    if (rate<=(cut+cut0))
    {
      stop<-1
    } else
    {
      if (checkk==1)
      {
        stop<-1
        nu0<-nucheck
      } else
      {
        nu0<-nu0*1.1
        
        if (nu0>nu1)
        {
          nu0<-nu1-0.1
          stop<-1
        }
      }
    }
  }
  
  unchange<-0
  count<-0
  while (stop==1)
  {
    Graphs<-GraphEst(O,covAugX,G,sampsize,nodesAug,nu0)
    O<-Graphs$O
    G<-Graphs$G
    
    NumEdg<-sum(G[1:nodes,1:nodes])/2
    if (NumEdg>upp) 
    {
      nu0<-nu0*1.1
      if (nu0>nu1) 
      {
        nu0<-nu1-0.1
        stop<-2
      }
      unchange<-0
      count<-0
    }
    else if (NumEdg<low) 
    {
      nu0<-nu0*0.9
      if (nu0<0.0004)
      {
        nu0<-0.0004
        stop<-2
      }
      unchange<-0
      count<-0
    }
    else if (low<=NumEdg & NumEdg<=upp) 
    {
      unchange<-unchange+1 
      WrongCon2<-sum(G[seq((nodesAug-NumPseudo+1):nodesAug),(1:(nodesAug-NumPseudo))])
      if (WrongCon2>(FPRate*(NumPseudo*nodes))) count<-count+1
      
      if (unchange==50) 
      {
        stop=2
      }
    }  
  }
  WrongCon2<-sum(G[seq((nodesAug-NumPseudo+1):nodesAug),(1:(nodesAug-NumPseudo))])
  cat("WrongCon2 ",WrongCon2," nu0 ",nu0,"\n")
  return(list(O=O[1:nodes,1:nodes], G=G[1:nodes,1:nodes],nu0=nu0))
}

# main program for clustering and graph estimation of each cluster

# MCMC setting (one chain)
#   nloops:   number of iterations
#   percent:  proportion of nloop iterations used for burn-in

nloops<-500 # number of loops
percent<-0.5

alpha<-1.5 # value of alpha in DP

TrueC<-2 #the true number of clusters based on graphs
maxC<-5

sampsize<-nrow(dataAll)/nData
nu1<-4
tune<-20
tune0<-100

cut<-0.5
cut0<-0.1
FPRate<-0.2
NumPseudo<-nodes

# nxC indicator matrix
step<-floor(sampsize/TrueC)
zeta<-0.75
sigma2<-1
# this is the variance of a log-normal, the jumping function for sampling of zeta. 
v<-1.8
# this is for the jumping function for sampling O
jump<-0.1

TpData<-FpData<-matrix(NA,nrow=nData,ncol=5)
PrecisionTP<-PrecisionTN<-matrix(NA,nrow=(nloops-(nloops * percent)),ncol=TrueC)
PrecisionTPC<-PrecisionTNC<-NULL
PrecisionTNMean<-PrecisionTPMean<-rep(0,TrueC)
GTPMeanC<-GTNMeanC<-GACCMeanC<-rep(0,TrueC)
GTPMeanCloo<-GTNMeanCloo<-GACCMeanCloo<-rep(0,TrueC)
GTPMeanCwaic<-GTNMeanCwaic<-GACCMeanCwaic<-rep(0,TrueC)
ptm<-proc.time()

for (d in 1:nData)
{
  cat("Data ",d,"\n")
  LocStart<-1+(d-1)*sampsize
  LocEnd<-d*sampsize
  
  data<-dataAll[LocStart:LocEnd,]
  data<-apply(data,2,function(y) y-mean(y))
  data<-as.matrix(data)
  covX<-cov(data)
  
  # tune nu0
  GraphTuned<-TuneNu0(data,nodes,sampsize,tune)
  nu0<-GraphTuned$nu0
  cat("nu0 ", nu0,"\n")
 
  Oinit<-GraphTuned$O
  Ginit<-GraphTuned$G
  # End of tune nu0
  
  # Clustering based on graphs
  PeBIC<-counts<-looResultsC<-waicResultsC<-rep(0,(maxC-1))
  PrecisionTPC<-PrecisionTNC<-NULL
  markwaic<-markloo<-0
  for (C in 2: maxC)
  {
    cat("Value of C ",C,"\n")
    mu<-matrix(rep(0,(sampsize*nodes)),nrow=sampsize)
    m.cur<-rep(1,sampsize)
    mu.cur<-t(as.matrix(rep(0,nodes)))
    dn<-matrix(rep(0,(C*sampsize)),nrow=sampsize)
    
    for (c in 1:(C-1))
    {
      if (c==1)
      {
        dn[,c]<-rbinom(nrow(data),1,(1/C))
        loc<-which(dn[,c]==0)
      } else
      {
        dn[loc,c]<-rbinom(length(loc),1,(1/C))
        loc<-which(rowSums(dn[,seq(1,c)])==0)
      }
    }
    dn[loc,C]<-1

    GClust<-Ginit[1:nodes,1:nodes]
    OClust<-Oinit[1:nodes,1:nodes]
    loc<-which(GClust==1, arr.ind = TRUE)
    
    # initial values for the clusters of G and O
    for (c in 1:C)
    {
      if (c==1)
      {
        GclustArr<-GClust
        OclustArr<-OClust
      } else
      {
        GClust1<-GClust
        GClust1[loc[c,1],loc[c,2]]<-GClust1[loc[c,2],loc[c,1]]<-0
        OClust1<-OClust
        OClust1[loc[c,1],loc[c,2]]<-OClust1[loc[c,2],loc[c,1]]<-0
        
        GclustArr<-abind(GclustArr,GClust1,along=3)
        OclustArr<-abind(OclustArr,OClust1,along=3)
      }
    }
    
    Tp<-Fp<-rep(0,(nloops-(nloops * percent)))
    exclude<-0
    freqPTP<-freqPTN<-matrix(NA,nrow=TrueC,ncol=C)
    postlh<-matrix(0,nrow=(nloops-(nloops * percent)),ncol=sampsize)
    kklh<-1
    for (i in 1:nloops)
    {
      for (sub in 1:sampsize)
      {
        mu[sub,]<-mu.cur[m.cur[sub],]
      }
      sigma2<-sampsig2(sampsize,mu)
      
      # update mu's
      muClust<-DPmu(data,nodes,alpha,m.cur,mu.cur,sigma2,dn,OclustArr,GclustArr)

      m.cur<-muClust$m.cur
      mu.cur<-muClust$mu.cur
      OclustArr<-muClust$OclustArr
      GclustArr<-muClust$GclustArr
      
      # update graphs in each cluster
      for (c in 1:C)
      {
        c.loc<-which(dn[,c]==1)
        if (length(c.loc)>0)
        {
          c.mean<-matrix(rep(0,(nodes*length(c.loc))),nrow=length(c.loc))
          m.c.i<-unique(m.cur[c.loc])
          for (ii in 1: (length(m.c.i)))
          {
            m.loc<-which(m.cur[c.loc]==m.c.i[ii])
            c.mean[m.loc,]<-mu.cur[m.c.i[ii],]
          }
          
          O<-OclustArr[,,c]
          G<-GclustArr[,,c]
          m.c.data<-data[c.loc,]
          num<-length(c.loc)
          
          if (num==1) 
          {
            covXc<-t(m.c.data-c.mean)%*%((m.c.data-c.mean))
          } else 
          {
            covXc<-t(m.c.data-c.mean)%*%((m.c.data-c.mean))/(num-1)
          }
          Graphs<-GraphEst(O,covXc,G,num,nodes,nu0)
          eig<-eigen(Graphs$O)
          len<-length(which(eig$values<0))
          if (len==0)
          {
            OclustArr[,,c]<-Graphs$O
            GclustArr[,,c]<-Graphs$G
          }
          
          if (i>(nloops*percent))
          {
            tmpO<-OclustArr[,,c]*(GclustArr[,,c]+diag(1,nrow=nodes))
            for (numc in 1:num)
            {
              if (num==1)
              {
                x<-as.matrix(t(m.c.data))[numc,]
                postlh[kklh,numc]<-mvtnorm::dmvnorm(x=x,mean=c.mean[numc,],sigma=solve(tmpO),log=TRUE)
                
              } else
              {
                postlh[kklh,numc]<-mvtnorm::dmvnorm(x=m.c.data[numc,],mean=c.mean[numc,],sigma=solve(tmpO),log=TRUE)
              }
            }
            if (c==C)
            {
              kklh<-kklh+1
            }
          }
        }
      }

      # update cluster assignment and pi (graphs)
      ProbAndSigClust<-sampdn(sampsize,data,zeta,C,dn,OclustArr,m.cur,mu.cur)
      dn<-ProbAndSigClust$dn
      
      # MH to update zeta with jumping dist lognormal
      sum.log.P<-sum(log(ProbAndSigClust$prob))
      zeta.l<-log(zeta)
      can<-rlnorm(1,zeta.l,v)
      ratio<-min(exp(dzeta(can,sum.log.P,C)-dzeta(zeta,sum.log.P,C))/ (dlnorm(can,zeta.l,v)/dlnorm(zeta,zeta.l,v)),1)
      if(is.nan(ratio)){
        ratio<-0
      }
      if(runif(1)<ratio){
        zeta<-can
      }
      
      if (i==(nloops*percent+1))
      {
        sumGclustArr<-GclustArr
        sumOclustArr<-OclustArr
        
        m.means<-matrix(rep(0,(nodes*nrow(data))),nrow=nrow(data))
        m.unique<-unique(m.cur)
        for (ii in 1: (length(m.unique)))
        {
          m.loc<-which(m.cur==m.unique[ii])
          m.means[m.loc,]<-mu.cur[m.unique[ii],]
        }
        summu<-m.means
        sumdn<-dn
      }
      if (i>(nloops*percent+1))
      {
        for (cc in 1:C)
        {
          sumGclustArr[,,cc]<-sumGclustArr[,,cc]+GclustArr[,,cc]
          sumOclustArr[,,cc]<-sumOclustArr[,,cc]+OclustArr[,,cc]
        }
      }
      
      if (i>(nloops*percent))
      {
        for (c in 1:TrueC)
        {
          locT<-which(GTrue[,,c]==1, arr.ind = TRUE)
          locF<-which(GTrue[,,c]==0, arr.ind = TRUE)
          
          for (cc in 1:C)
          {
            Diff<-GTrue[,,c]-GclustArr[,,cc]
            sumTP<-sumFP<-sumTN<-sumFN<-0
            if (nrow(locT)>=1)
            {
              for (jj in 1:nrow(locT))
              {
                if (Diff[locT[jj,1],locT[jj,2]]==0)
                {
                  sumTP<-sumTP+1
                } else
                {
                  sumFN<-sumFN+1
                }
              }
            }
            
            if (nrow(locF)>=1)
            {
              for (jj in 1:nrow(locF))
              {
                if (Diff[locF[jj,1],locF[jj,2]]==0)
                {
                  sumTN<-sumTN+1
                } else
                {
                  sumFP<-sumFP+1
                }
              }
            }
            freqPTP[c,cc]<-sumTP/(sumTP+sumFP)
            if (sumTP==0) freqPTP[c,cc]<-0
            freqPTN[c,cc]<-(sumTN-nodes)/(sumTN-nodes+sumFN)
            if (sumTN==0) freqPTN[c,cc]<-0
          }
          PrecisionTP[(i-(nloops*percent)), c]<-max(freqPTP[c,])
          loc<-which(freqPTP[c,]==PrecisionTP[(i-(nloops*percent)),c])
          if (length(loc)>1)
          {
            PrecisionTN[(i-(nloops*percent)), c]<-freqPTN[c,loc[1]]
          } else            
          {
            PrecisionTN[(i-(nloops*percent)), c]<-freqPTN[c,loc]
          }
        }
      }
      if (i>(nloops*percent))
      {
        m.unique<-unique(m.cur)
        for (ii in 1: (length(m.unique)))
        {
          m.loc<-which(m.cur==m.unique[ii])
          m.means[m.loc,]<-mu.cur[m.unique[ii],]
        }
        summu<-m.means+summu
        sumdn<-dn+sumdn
      }
      
      if (i>(nloops*percent))
      {
        # calculate sensitivity and specificity for each C  
        freq<-matrix(NA,nrow=TrueC,ncol=C)
        freqTp<-freqFp<-rep(0,TrueC)
        
        for (c in 1:TrueC)
        {
          for (cc in 1:C)
          {
            freq[c,cc]<-sum(dn[(step*(c-1)+1):(step*c),cc])
          }
          freqTp[c]<-max(freq[c,])
          loc<-which(freq[c,]==freqTp[c])
          freqFp[c]<-sum(dn[-((step*(c-1)+1):(step*c)),loc])
        }
        Tp[(i-(nloops*percent))]<-sum(freqTp)/nrow(dn)
        Fp[(i-(nloops*percent))]=sum(freqFp)/(TrueC*(nrow(dn)-step))
        
      }
    }# end for (in in 1:nloops)
    # LOO-CV statistic calculation for C determintaion; ; lower the better
    Rloo<-tryCatch(loo(postlh)$estimates["looic","Estimate"], error = function(e) NULL)
    if (is.null(Rloo))
    {
      looResultsC[C-1] <- 99999
    } else 
    {
      looResultsC[C-1]<-loo(postlh)$estimates["looic","Estimate"]
    }
    
    # WAIC statistic calculation for C determintaion; lower the better
    waicResultsC[C-1]<-waic(postlh)$estimates["waic","Estimate"]
    if (is.na(waicResultsC[C-1]))
    {
      waicResultsC[C-1]<-99999
    }
    # summarize sensitivities and specificities for each C. 
    tmp1<-quantile(Tp,probs = c(0,0.025,0.5,0.975,1))
    mTp<-mean(Tp)
    tmp1<-c(tmp1,mTp)
    if (C==2)
    {
      TpC<-as.matrix(t(tmp1))
    } else
      TpC<-rbind(TpC,tmp1)
    
    tmp1<-quantile(Fp,probs = c(0,0.025,0.5,0.975,1))
    mFp<-mean(Fp)
    tmp1<-c(tmp1,mFp)
    if (C==2)
    {
      FpC<-as.matrix(t(tmp1))
    } else
      FpC<-rbind(FpC,tmp1)
    
    for (c in 1:C)
    {
      sumGclustArr[,,c]<-sumGclustArr[,,c]/(nloops*(1-percent))
      sumOclustArr[,,c]<-sumOclustArr[,,c]/(nloops*(1-percent))
    }
    
    for (c in 1:TrueC)
    {
      locT<-which(GTrue[,,c]==1, arr.ind = TRUE)
      locF<-which(GTrue[,,c]==0, arr.ind = TRUE)
      
      for (cc in 1:C)
      {
        Diff<-GTrue[,,c]-round(sumGclustArr[,,cc],digits=0)
        sumTP<-sumFP<-sumTN<-sumFN<-0
        if (nrow(locT)>=1)
        {
          for (jj in 1:nrow(locT))
          {
            if (Diff[locT[jj,1],locT[jj,2]]==0)
            {
              sumTP<-sumTP+1
            } else
            {
              sumFN<-sumFN+1
            }
          }
        }
        
        if (nrow(locF)>=1)
        {
          for (jj in 1:nrow(locF))
          {
            if (Diff[locF[jj,1],locF[jj,2]]==0)
            {
              sumTN<-sumTN+1
            } else
            {
              sumFP<-sumFP+1
            }
          }
        }
        freqPTP[c,cc]<-sumTP/(sumTP+sumFP)
        if (sumTP==0) freqPTP[c,cc]<-0
        freqPTN[c,cc]<-(sumTN-nodes)/(sumTN-nodes+sumFN)
        if (sumTN==0) freqPTN[c,cc]<-0
      }
      PrecisionTPMean[c]<-max(freqPTP[c,])
      loc<-which(freqPTP[c,]==PrecisionTPMean[c])
      if (length(loc)>1)
      {
        PrecisionTNMean[c]<-max(freqPTN[c,loc])
      } else            
      {
        PrecisionTNMean[c]<-freqPTN[c,loc]
      }
    }
    
    # the following is to finish PeBIC calculation
    tmpd<-sumdn/(nloops*(1-percent))
    
    max_cols <- apply(tmpd, 1, which.max)
    
    # Combine with row indices
    locations <- cbind(row = 1:nrow(tmpd), col = max_cols)
    tmpdn<-matrix(0,nrow=nrow(sumdn),ncol=C)
    tmpdn[locations]<-1
    
    tmpmu<-summu/(nloops*(1-percent))
    
    PeBIC[(C-1)]<- 0  
    
    for (c in 1:C)
    {
      c.loc<-which(tmpdn[,c]==1)
      c.mean<-tmpmu[c.loc,]
      c.data<-data[c.loc,]
      if (c==1 && C==2)
      {
        if ((is.vector(c.data)==TRUE))
        {
          tmpMat<-as.matrix(t(c.data))
          Cdata<-cbind(tmpMat,rep(c,nrow(tmpMat)))
        } else
          Cdata<-cbind(c.data,rep(c,nrow(c.data)))
      } else
      {
        if ((is.vector(c.data)==TRUE))
        {
          tmpMat<-as.matrix(t(c.data))
          Cdata<-rbind(Cdata,cbind(tmpMat,rep(c,nrow(tmpMat))))
        } else
          Cdata<-rbind(Cdata,cbind(c.data,rep(c,nrow(c.data))))
      }
      
      num<-length(c.loc)
      
      if (num==1) 
      {
        covXc<-(c.data-c.mean)%*%t((c.data-c.mean))
      } else 
      {
        #        covXc<-cov(m.c.data)
        covXc<-t(c.data-c.mean)%*%((c.data-c.mean))/(num-1)
      }
      #      tmpO<-sumOclustArr[,,c]*round((sumGclustArr[,,c]+diag(1,nrow=nodes)),digits=0)
      tmpO<-sumOclustArr[,,c]*(sumGclustArr[,,c]+diag(1,nrow=nodes))
      tmpG<-round(sumGclustArr[,,c],digits=0)
      
      if (num >10)
      {
        loglh<-lhCal(tmpO,covXc,num)        
      } else {
        loglh<-0
        counts[C-1]<-counts[C-1]+1
      }
      
      # calculae PeBIC; take gamma=1
      ga=1
      df<-sum(tmpG[upper.tri(tmpG)] != 0)
      penalty<-4 * ga * log(nodes) * df
      PeBIC[(C-1)]<-PeBIC[(C-1)]+2*loglh -(C-counts[C-1])*(log(sampsize)*df+penalty)
    }

    for (c in 1:TrueC)
    {
      PrecisionTNC<-rbind(PrecisionTNC,c(quantile(PrecisionTN[, c],probs = c(0,0.025,0.5,0.975,1)),PrecisionTNMean[c]))
      PrecisionTPC<-rbind(PrecisionTPC,c(quantile(PrecisionTP[, c],probs = c(0,0.025,0.5,0.975,1)),PrecisionTPMean[c]))
    }
    
    if (C==2) 
    {
      Finalmu<-tmpmu
    } else
    {
      Finalmu<-rbind(Finalmu,tmpmu)
    }
  } # end "for" for C
  
  maxDICTmp<-max(PeBIC)
  loc0Tmp<-which(PeBIc==maxDICTmp)
  locTmp<-loc0Tmp-counts[loc0Tmp]
  
  minloo<-min(looResultsC)
  minwaic<-min(waicResultsC)
  loc0loo<-min(which(looResultsC==minloo))
  if (loc0loo==(maxC-1)) 
  {
    minloo<-min(looResultsC[-(maxC-1)])
    loc0loo<-min(which(looResultsC==minloo))
  }
  
  locloo<-loc0loo-counts[loc0loo]
  
  loc0waic<-min(which(waicResultsC==minwaic))
  if (loc0waic==(maxC-1)) 
  {
    minwaic<-min(waicResultsC[-(maxC-1)])
    loc0waic<-min(which(waicResultsC==minwaic))
  }  
  
  locwaic<-loc0waic-counts[loc0waic]
  dataSelectloo<-Cdata[(sampsize*(loc0loo-1)+1):(sampsize*loc0loo),]

  dataSelectwaic<-Cdata[(sampsize*(loc0waic-1)+1):(sampsize*loc0waic),]

  dataSelect<-Cdata[(sampsize*(loc0Tmp-1)+1):(sampsize*loc0Tmp),]
  muSelect<-Finalmu[(sampsize*(loc0Tmp-1)+1):(sampsize*loc0Tmp),]
  clusters<-unique(dataSelect[,(nodes+1)])
  for (cc in 1:length(clusters))
  {
    locSub<-which(dataSelect[,(nodes+1)]==clusters[cc])
    
    muSelectSub<-muSelect[locSub,]
    dataSelectSub<-dataSelect[locSub,1:nodes]
    dataSelectSub1<-dataSelectSub-muSelectSub
    if ((is.vector(dataSelectSub)==TRUE))
    {
      num<-1
    } else
      num<-nrow(dataSelectSub)
    if (cc==1)
    {
      if (num<(nodes*2+5) || (length(num)==0))
      {
        GclustFinal<-array(matrix(0,nrow=nodes,ncol=nodes),dim=c(nodes,nodes,1))
      } else {
        tmpp<-TuneNu0(dataSelectSub,nodes,num,tune0)
        
        covXcFinal<-t(dataSelectSub1)%*%(dataSelectSub1)
        O<-tmpp$O
        G<-tmpp$G
        nu0Final<-tmpp$nu0
        for (ig in 1:tune0)
        {
          Graphs<-GraphEst(O,covXcFinal,G,num,nodes,nu0Final)
          O<-Graphs$O
          G<-Graphs$G
          
          if (ig==(tune0/2+1))
            sumGG<-G
          if (ig>(tune0/2+1))
          {
            sumGG<-G+sumGG
          }
        }
        sumGG<-round((sumGG/(tune0/2)),digits=0)
        GclustFinal<-array(sumGG,dim=c(nodes,nodes,1))
      }
    } else {
      if (num<(nodes*2+5) || (length(num)==0))
      {
        GclustFinal<-abind(GclustFinal,matrix(0,nrow=nodes,ncol=nodes),along=3)
      } else {
        tmpp<-TuneNu0(dataSelectSub,nodes,num,tune0)
        
        covXcFinal<-t(dataSelectSub1)%*%(dataSelectSub1)
        O<-tmpp$O
        G<-tmpp$G
        nu0Final<-tmpp$nu0
        for (ig in 1:tune0)
        {
          Graphs<-GraphEst(O,covXcFinal,G,num,nodes,nu0Final)
          O<-Graphs$O
          G<-Graphs$G
          
          if (ig==(tune0/2+1))
            sumGG<-G
          if (ig>(tune0/2+1))
          {
            sumGG<-G+sumGG
          }
        }
        sumGG<-round((sumGG/(tune0/2)),digits=0)
        GclustFinal<-abind(GclustFinal,sumGG,along=3)
      }
    }
  }
  
  # Assess the quality of estimated graph
  freqGTP<-freqGTN<-freqGACC<-matrix(NA,nrow=TrueC,ncol=(length(clusters)))
  for (c in 1:TrueC)
  {
    locT<-which(GTrue[,,c]==1, arr.ind = TRUE)
    locF<-which(GTrue[,,c]==0, arr.ind = TRUE)
    
    for (cc in 1:(length(clusters)))
    {
      Diff<-GTrue[,,c]-GclustFinal[,,cc]
      sumTP<-sumFP<-sumTN<-sumFN<-0
      if (nrow(locT)>=1)
      {
        for (jj in 1:nrow(locT))
        {
          if (Diff[locT[jj,1],locT[jj,2]]==0)
          {
            sumTP<-sumTP+1
          } else
          {
            sumFN<-sumFN+1
          }
        }
      }
      
      if (nrow(locF)>=1)
      {
        for (jj in 1:nrow(locF))
        {
          if (Diff[locF[jj,1],locF[jj,2]]==0)
          {
            sumTN<-sumTN+1
          } else
          {
            sumFP<-sumFP+1
          }
        }
      }
      freqGTP[c,cc]<-sumTP/(sumTP+sumFN)
      if (sumTP==0) freqGTP[c,cc]<-0
      freqGTN[c,cc]<-(sumTN-nodes)/(sumTN-nodes+sumFP)
      if (sumTN==0) freqGTN[c,cc]<-0
      freqGACC[c,cc]<-(nrow(which(Diff==0, arr.ind = TRUE))-nodes)/(nodes*(nodes-1))
    }
    GTPMeanC[c]<-max(freqGTP[c,])
    loc<-which(freqGTP[c,]==GTPMeanC[c])
    if (length(loc)>1)
    {
      GTNMeanC[c]<-max(freqGTN[c,loc])
    } else
    {
      GTNMeanC[c]<-freqGTN[c,loc]
    }
    GACCMeanC[c]<-max(freqGACC[c,])
  }
  
  # loo based clustering and graph inference statistics
  muSelect<-Finalmu[(sampsize*(loc0loo-1)+1):(sampsize*loc0loo),]
  clusters<-unique(dataSelectloo[,(nodes+1)])
  for (cc in 1:length(clusters))
  {
    locSub<-which(dataSelectloo[,(nodes+1)]==clusters[cc])
    
    muSelectSub<-muSelect[locSub,]
    dataSelectSub<-dataSelectloo[locSub,1:nodes]
    dataSelectSub1<-dataSelectSub-muSelectSub
    if ((is.vector(dataSelectSub)==TRUE))
    {
      num<-1
    } else
      num<-nrow(dataSelectSub)
    if (cc==1)
    {
      if (num<(nodes*2+5) || (length(num)==0))
      {
        GclustFinal<-array(matrix(0,nrow=nodes,ncol=nodes),dim=c(nodes,nodes,1))
      } else {
        tmpp<-TuneNu0(dataSelectSub,nodes,num,tune0)
        
        covXcFinal<-t(dataSelectSub1)%*%(dataSelectSub1)
        O<-tmpp$O
        G<-tmpp$G
        nu0Final<-tmpp$nu0
        for (ig in 1:tune0)
        {
          Graphs<-GraphEst(O,covXcFinal,G,num,nodes,nu0Final)
          O<-Graphs$O
          G<-Graphs$G
          
          if (ig==(tune0/2+1))
            sumGG<-G
          if (ig>(tune0/2+1))
          {
            sumGG<-G+sumGG
          }
        }
        sumGG<-round((sumGG/(tune0/2)),digits=0)
        GclustFinal<-array(sumGG,dim=c(nodes,nodes,1))
      }
    } else {
      if (num<(nodes*2+5) || (length(num)==0))
      {
        GclustFinal<-abind(GclustFinal,matrix(0,nrow=nodes,ncol=nodes),along=3)
      } else {
        tmpp<-TuneNu0(dataSelectSub,nodes,num,tune0)
        
        covXcFinal<-t(dataSelectSub1)%*%(dataSelectSub1)
        O<-tmpp$O
        G<-tmpp$G
        nu0Final<-tmpp$nu0
        for (ig in 1:tune0)
        {
          Graphs<-GraphEst(O,covXcFinal,G,num,nodes,nu0Final)
          O<-Graphs$O
          G<-Graphs$G
          
          if (ig==(tune0/2+1))
            sumGG<-G
          if (ig>(tune0/2+1))
          {
            sumGG<-G+sumGG
          }
        }
        sumGG<-round((sumGG/(tune0/2)),digits=0)
        GclustFinal<-abind(GclustFinal,sumGG,along=3)
      }
    }
  }
  
  # Assess the quality of estimated graph using loo
  freqGTP<-freqGTN<-freqGACC<-matrix(NA,nrow=TrueC,ncol=(length(clusters)))
  for (c in 1:TrueC)
  {
    locT<-which(GTrue[,,c]==1, arr.ind = TRUE)
    locF<-which(GTrue[,,c]==0, arr.ind = TRUE)
    
    for (cc in 1:(length(clusters)))
    {
      Diff<-GTrue[,,c]-GclustFinal[,,cc]
      sumTP<-sumFP<-sumTN<-sumFN<-0
      if (nrow(locT)>=1)
      {
        for (jj in 1:nrow(locT))
        {
          if (Diff[locT[jj,1],locT[jj,2]]==0)
          {
            sumTP<-sumTP+1
          } else
          {
            sumFN<-sumFN+1
          }
        }
      }
      
      if (nrow(locF)>=1)
      {
        for (jj in 1:nrow(locF))
        {
          if (Diff[locF[jj,1],locF[jj,2]]==0)
          {
            sumTN<-sumTN+1
          } else
          {
            sumFP<-sumFP+1
          }
        }
      }
      freqGTP[c,cc]<-sumTP/(sumTP+sumFN)
      if (sumTP==0) freqGTP[c,cc]<-0
      freqGTN[c,cc]<-(sumTN-nodes)/(sumTN-nodes+sumFP)
      if (sumTN==0) freqGTN[c,cc]<-0
      freqGACC[c,cc]<-(nrow(which(Diff==0, arr.ind = TRUE))-nodes)/(nodes*(nodes-1))
    }
    GTPMeanCloo[c]<-max(freqGTP[c,])
    loc<-which(freqGTP[c,]==GTPMeanCloo[c])
    if (length(loc)>1)
    {
      GTNMeanCloo[c]<-max(freqGTN[c,loc])
    } else
    {
      GTNMeanCloo[c]<-freqGTN[c,loc]
    }
    GACCMeanCloo[c]<-max(freqGACC[c,])
  }
  
  # waic based clustering and graph inference statistics
  muSelect<-Finalmu[(sampsize*(loc0waic-1)+1):(sampsize*loc0waic),]
  clusters<-unique(dataSelectwaic[,(nodes+1)])
  for (cc in 1:length(clusters))
  {
    locSub<-which(dataSelectwaic[,(nodes+1)]==clusters[cc])
    
    muSelectSub<-muSelect[locSub,]
    dataSelectSub<-dataSelectwaic[locSub,1:nodes]
    dataSelectSub1<-dataSelectSub-muSelectSub
    if ((is.vector(dataSelectSub)==TRUE))
    {
      num<-1
    } else
      num<-nrow(dataSelectSub)
    if (cc==1)
    {
      if (num<(nodes*2+5) || (length(num)==0))
      {
        GclustFinal<-array(matrix(0,nrow=nodes,ncol=nodes),dim=c(nodes,nodes,1))
      } else {
        tmpp<-TuneNu0(dataSelectSub,nodes,num,tune0)
        
        covXcFinal<-t(dataSelectSub1)%*%(dataSelectSub1)
        O<-tmpp$O
        G<-tmpp$G
        nu0Final<-tmpp$nu0
        for (ig in 1:tune0)
        {
          Graphs<-GraphEst(O,covXcFinal,G,num,nodes,nu0Final)
          O<-Graphs$O
          G<-Graphs$G
          
          if (ig==(tune0/2+1))
            sumGG<-G
          if (ig>(tune0/2+1))
          {
            sumGG<-G+sumGG
          }
        }
        sumGG<-round((sumGG/(tune0/2)),digits=0)
        GclustFinal<-array(sumGG,dim=c(nodes,nodes,1))
      }
    } else {
      if (num<(nodes*2+5) || (length(num)==0))
      {
        GclustFinal<-abind(GclustFinal,matrix(0,nrow=nodes,ncol=nodes),along=3)
      } else {
        tmpp<-TuneNu0(dataSelectSub,nodes,num,tune0)
        
        covXcFinal<-t(dataSelectSub1)%*%(dataSelectSub1)
        O<-tmpp$O
        G<-tmpp$G
        nu0Final<-tmpp$nu0
        for (ig in 1:tune0)
        {
          Graphs<-GraphEst(O,covXcFinal,G,num,nodes,nu0Final)
          O<-Graphs$O
          G<-Graphs$G
          
          if (ig==(tune0/2+1))
            sumGG<-G
          if (ig>(tune0/2+1))
          {
            sumGG<-G+sumGG
          }
        }
        sumGG<-round((sumGG/(tune0/2)),digits=0)
        GclustFinal<-abind(GclustFinal,sumGG,along=3)
      }
    }
  }
  # Assess the quality of estimated graph using waic
  freqGTP<-freqGTN<-freqGACC<-matrix(NA,nrow=TrueC,ncol=(length(clusters)))
  for (c in 1:TrueC)
  {
    locT<-which(GTrue[,,c]==1, arr.ind = TRUE)
    locF<-which(GTrue[,,c]==0, arr.ind = TRUE)
    
    for (cc in 1:(length(clusters)))
    {
      Diff<-GTrue[,,c]-GclustFinal[,,cc]
      sumTP<-sumFP<-sumTN<-sumFN<-0
      if (nrow(locT)>=1)
      {
        for (jj in 1:nrow(locT))
        {
          if (Diff[locT[jj,1],locT[jj,2]]==0)
          {
            sumTP<-sumTP+1
          } else
          {
            sumFN<-sumFN+1
          }
        }
      }
      
      if (nrow(locF)>=1)
      {
        for (jj in 1:nrow(locF))
        {
          if (Diff[locF[jj,1],locF[jj,2]]==0)
          {
            sumTN<-sumTN+1
          } else
          {
            sumFP<-sumFP+1
          }
        }
      }
      freqGTP[c,cc]<-sumTP/(sumTP+sumFN)
      if (sumTP==0) freqGTP[c,cc]<-0
      freqGTN[c,cc]<-(sumTN-nodes)/(sumTN-nodes+sumFP)
      if (sumTN==0) freqGTN[c,cc]<-0
      freqGACC[c,cc]<-(nrow(which(Diff==0, arr.ind = TRUE))-nodes)/(nodes*(nodes-1))
    }
    GTPMeanCwaic[c]<-max(freqGTP[c,])
    loc<-which(freqGTP[c,]==GTPMeanCwaic[c])
    if (length(loc)>1)
    {
      GTNMeanCwaic[c]<-max(freqGTN[c,loc])
    } else
    {
      GTNMeanCwaic[c]<-freqGTN[c,loc]
    }
    GACCMeanCwaic[c]<-max(freqGACC[c,])
  }
  
  if (d==1)
  {
    PeBICData<-PeBIC
    
    # Cluster quality (number of clusters, true positive and false positve rates)
    
    NumClust<-locTmp+1
    NumClustLoo<-locloo+1
    NumClustWaic<-locwaic+1
    TpData<-TpC[loc0Tmp,]
    FpData<-FpC[loc0Tmp,]
    
    # LOO-CV
    TpDataloo<-TpC[loc0loo,]
    FpDataloo<-FpC[loc0loo,]
    
    # WAIC
    TpDatawaic<-TpC[loc0waic,]
    FpDatawaic<-FpC[loc0waic,]
    
    # Graph quality (true positive and false positive rates)
    GTpData<-GTPMeanC
    GFpData<-1-GTNMeanC
    
    GTpDataloo<-GTPMeanCloo
    GFpDataloo<-1-GTNMeanCloo
    
    GTpDatawaic<-GTPMeanCwaic
    GFpDatawaic<-1-GTNMeanCwaic
  } else
  {
    NumClust<-c(NumClust,(locTmp+1))
    NumClustLoo<-c(NumClustLoo,(locloo+1))
    NumClustWaic<-c(NumClustWaic,(locwaic+1))
    TpData<-rbind(TpData,TpC[loc0Tmp,])
    FpData<-rbind(FpData,FpC[loc0Tmp,])
    GTpData<-rbind(GTpData,GTPMeanC)
    GFpData<-rbind(GFpData,(1-GTNMeanC))
    
    TpDataloo<-rbind(TpDataloo,TpC[loc0loo,])
    FpDataloo<-rbind(FpDataloo,FpC[loc0loo,])
    GTpDataloo<-rbind(GTpDataloo,GTPMeanCloo)
    GFpDataloo<-rbind(GFpDataloo,(1-GTNMeanCloo))
    
    TpDatawaic<-rbind(TpDatawaic,TpC[loc0waic,])
    FpDatawaic<-rbind(FpDatawaic,FpC[loc0waic,])
    GTpDatawaic<-rbind(GTpDatawaic,GTPMeanCwaic)
    GFpDatawaic<-rbind(GFpDatawaic,(1-GTNMeanCwaic))
  }
} #end data
write.table(PeBICData, file=paste("TwoClust",n1,"PeBIC",SLURM_ID,".txt", sep=""),col.names=FALSE,row.names=FALSE)
write.table(NumClust, file=paste("TwoClust",n1,"NumClusters",SLURM_ID,".txt", sep=""),col.names=FALSE,row.names=FALSE)
write.table(TpData, file=paste("TwoClust",n1,"Tps",SLURM_ID,".txt",sep=""),col.names=FALSE,row.names=FALSE)
write.table(FpData, file=paste("TwoClust",n1,"Fps",SLURM_ID,".txt",sep=""),col.names=FALSE,row.names=FALSE)
write.table(GTpData, file=paste("TwoClust",n1,"GTpData",SLURM_ID,".txt",sep=""),col.names=FALSE,row.names=FALSE)
write.table(GFpData, file=paste("TwoClust",n1,"GFpData",SLURM_ID,".txt",sep=""),col.names=FALSE,row.names=FALSE)

# If needed, can write out the corresponding outputs for LOO-CV and WAIC