#This is the log likelihood function for xsdm using the new g-e function, the one
#using orthogonal matrices. 
#
#Because orthogonal matrices are parameterized in an ad hoc manner for 2 d, and the
#only such matrix I need to consider for the 1 d case is the matrix 1, I have
#two separate functions, one for 1d, one for 2d. The best way to parameterize the
#set of orthogonal matrices for our purposes is still an open question. I've done
#one way, here, a way where the real numbers map to orthogonal matrices in a
#redundant but "unbroken" manner. Some of the purpose of writing this code is to
#see how well that choice may or may not work out. 
#
#Reuman
#2025 08 04

source("expit_logit.R")

#A worker function, computes log probability of detection for each of a bunch of
#locations. This used to be most of the guts of the fucntion loglik_orthog_nd
#below, but I decided to modularize it out, because I needed it separately, as 
#well, for habitat suitability maps and virtual species.
#
#Args
#ctil           Real scalar. Equals -b(log(lambda_max)-c), helps eliminate the structural non-
#                 identifiability
#O              The orthogonal *matrix*, p by p. Must satisfy O %*% t(O) = I (not checked)
#mu             For the growth-env function, real p-vector
#sigLtil, sigRtil     For the growth-env function, real p-vectors of positive values. Equals
#                 sigL/sqrt(b) and sigR/sqrt(b), helps eliminate structural non-indentifiability
#pd             Max probability of detection, >0 and <=1
#envdat         Environmental data, *array* of dimensions p by time series length by number 
#                 of locations
#
#Output - A vector of log probabilities of detection for each location.
#
logprobdetect = function(ctil,O,mu,sigLtil,sigRtil,pd,envdat)
{
  #get various dimensions for convenience
  p = length(mu) #dimensions/number of env vars
  tslen = dim(envdat)[2]
  n = dim(envdat)[3] #number of locations with detections or nondetections
  
  #subtract mu and apply O to get to u
  envdat_mat = matrix(envdat,p,tslen*n)
  u = t(O) %*% (envdat_mat - matrix(mu,p,tslen*n))
  
  #apply the asymmetries
  if (p==1)
  {
    DLinv = matrix(1/sigLtil,1,1)
    DRinv = matrix(1/sigRtil,1,1)
  }else{
    DLinv = diag(1/sigLtil) 
    DRinv = diag(1/sigRtil)
  }
  uasym = (DLinv %*% u + (DRinv - DLinv) %*% matrix(pmax(0,u),p,tslen*n))^2  
  
  #compute the probability of detection for each location
  h = matrix(apply(FUN = sum,X=uasym,MARGIN=2),tslen,n)
  h = 0.5*apply(FUN=mean,X=h,MARGIN=2) 
  #pdetext = pd/(1+exp(ctil+h)) #this is what you want, but you want to compute it originally on the log scale
  #logpdetect = log(pd)-log(1+exp(ctil+h)) #this is what you want on the log scale, but need to use a numerically stable version of log(1+e) 
  logpdetect = log(pd)-copula::log1pexp(ctil+h)

  return(logpdetect)  
}

#The general n d log likelihood but with an orthonormal matrix as a parameter, which
#is not practical for optimization, but the below two functions are wrappers of this.
#The structural non-identifiability has been removed.
#
#Args
#ctil           Real scalar. Equals -b(log(lambda_max)-c), helps eliminate the structural non-
#                 identifiability
#O              The orthogonal *matrix*, p by p. Must satisfy O %*% t(O) = I (not checked)
#mu             For the growth-env function, real p-vector
#sigLtil, sigRtil     For the growth-env function, real p-vectors of positive values. Equals
#                 sigL/sqrt(b) and sigR/sqrt(b), helps eliminate structural non-indentifiability
#pd             Max probability of detection, >0 and <=1
#envdat         Environmental data, *array* of dimensions p by time series length by number 
#                 of locations
#pa             Presence absence vector of 0s and 1s as long as the third dimension on envdat
#
#Watch out no input error checking but it is expected that the above are followed exactly. 
#In particular, dimensions must not be dropped compared to the above descriptions when, say,
#p is 1.
#
#Output - the log likelihood for xsdm, as a single number
#
loglik_orthog_nd = function(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
{
  #get the probability of detection for each location
  logpdetect = logprobdetect(ctil,O,mu,sigLtil,sigRtil,pd,envdat)

  #now get the log likelihood and return
  #res = sum(pa*logpdetect+(1-pa)*log(1-exp(logpdetect))) #this is what you want but you probably want to use a log1mexp type function for numeric stability
  res = sum(pa*logpdetect+(1-pa)*copula::log1mexp(-logpdetect)) #copula::log1mexp(a) for positive a is actually log(1-exp(-a)) for some reason 
  return(res)
}

#The n d log likelihood with unconstrained parameters. A wrapper to the above. Uses
#the matrix exponential map.
#
#Args
#parms          Unconstrained space of parameters as follows:
#                 The first entry equals ctil
#                 The next (n^2-n)/2 entries control O
#                 The next n entries equal mu
#                 The next n entries equal log(sigLtil)
#                 The next n entries equal log(sigRtil)
#                 The last entry is an unconstrained version of pd.
#envdat         Environmental data, *array* of dimensions p by time series length by number 
#                 of locations
#pa             Presence absence vector of 0s and 1s as long as the third dimension on envdat
#
#Note: So, overall, there are 1+(n^2-n)/2+3n+1  entries of parms. For n=1, this is
#5. For n=2 this is 9. For n=3 this is 14. For n=4, it's 20. For n=5 its 27, which
#is starting to be quite a lot of parameters, and maybe what I'd want if I want to
#use that many environmental variables is some g-e function with less flexibility 
#and few parameters, which would be a re-thinking of the approach but perhaps it
#would be warranted. For instance, in that case maybe you want to just use ellipses.
#
loglik_orthog_nd_unconstr = function(parms,envdat,pa)
{
  #**prep the arguments to loglik_orthog_nd
  n = dim(envdat)[1]
  if (n>1)
  {
    ctil = parms[1]
  

    entries = parms[2:(1+(n^2-n)/2)]
    sk = matrix(0,n,n)
    sk[lower.tri(sk)] = entries
    sk = sk-t(sk)
    O = expm::expm(sk)
    
    mu = parms[(1+(n^2-n)/2+1):(1+(n^2-n)/2+n)]
    sigLtil = exp(parms[(1+(n^2-n)/2+n+1):(1+(n^2-n)/2+2*n)])
    sigRtil = exp(parms[(1+(n^2-n)/2+2*n+1):(1+(n^2-n)/2+3*n)])
    pd = expit(parms[1+(n^2-n)/2+3*n+1])
  }

  if (n==1)
  {
    ctil = parms[1]
    
    O = matrix(1,1,1)
    
    mu = parms[2]
    sigLtil = exp(parms[3])
    sigRtil = exp(parms[4])
    
    pd = expit(parms[5])
  }
  
  #**now call it and return
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  if (!is.finite(res))
  {
    save(parms,envdat,pa,file="Temp.RData")
  }
  return(res)  
}

#The 2 d log likelihood. A wrapper to the above for the 2 d case. This approach
#parameterizes orthonormal matrices in a redundant but uninterrupted manner - see
#the code.
#
#Args
#parms          Unconstrained space of parameters as follows:
#                 Entry 1 equals ctil
#                 Entry 2 controls O
#                 Entries 3 and 4 equal mu
#                 Entries 5 and 6 equal log(sigLtil)
#                 Entries 7 and 8 equal log(sigRtil)
#                 Entry 9 is an unconstrained version of pd
#envdat         Environmental data, *array* of dimensions p by time series length by number 
#                 of locations
#pa             Presence absence vector of 0s and 1s as long as the third dimension on envdat
#
loglik_orthog_2d = function(parms,envdat,pa)
{
  #**prep the arguments to loglik_orthog_nd
  ctil = parms[1]

  #this old approach is not what I'm after, here, but saving it in case I need it later
  #lambda = parms[2]
  #a = sqrt(1/(1+lambda^2))
  #b = a*lambda
  #O = matrix(c(a,b,-b,a),2,2)
  
  #this approach makes a many-to-one map from unconstrained parameters to matrices,
  #but it is also an "uninterrupted map" 
  theta = parms[2] #real number, construed as an angle in radians
  x = cos(theta)
  y = sin(theta)
  O = matrix(c(x,y,-y,x),2,2)

  #the rest of the params are straighforward
  mu = parms[3:4]
  sigLtil = exp(parms[5:6])
  sigRtil = exp(parms[7:8])
  pd = expit(parms[9])
  
  #**now call it and return
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  if (!is.finite(res))
  {
    save(parms,envdat,pa,file="Temp.RData")
  }
  return(res)  
}

#The 1 d log likelihood. A wrapper to the above for the 1 d case.
#
#Args
#parms          Unconstrained space of parameters as follows:
#                 Entry 1 equals ctil
#                 Entry 2 equals mu
#                 Entry 3 is log(sigLtil)
#                 Entry 4 is log(sigRtil)
#                 Entry 5 is an unconstrained version of pd
#envdat         Environmental data, *array* of dimensions p by time series length by number 
#                 of locations
#pa             Presence absence vector of 0s and 1s as long as the third dimension on envdat
#
loglik_orthog_1d = function(parms,envdat,pa)
{
  #prep the arguments to loglik_orthog_nd
  ctil = parms[1]
  O = matrix(1,1,1)
  mu = parms[2]
  sigLtil = exp(parms[3])
  sigRtil = exp(parms[4])
  pd = 1/(1+exp(-parms[5]))
  
  #now call it and return
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  return(res)
}


