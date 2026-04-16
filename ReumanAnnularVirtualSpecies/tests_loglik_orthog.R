context("loglik_orthog.R")

source("loglik_orthog.R")

test_that("test the one that takes the parameters seperately (bio scale), nd",{

  #test for correct format, 2d case
  set.seed(1010)
  envdat = array(rnorm(2*30*100),c(2,30,100))
  pa = sample.int(2,100,replace=TRUE)-1
  ctil = 1
  O = matrix(c(1,0,0,1),2,2)
  mu = c(0,0)
  sigLtil = c(1,2)
  sigRtil = c(3,4)
  pd = 0.8
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  testthat::expect_equal(class(res),"numeric")
  testthat::expect_equal(length(res),1)
  
  #test for accuracy, 2d case - very special case
  sigLtil = c(1,1)
  sigRtil = c(1,1)
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  h = apply(FUN=sum,X=envdat^2,MARGIN=c(2,3))
  h = .5*apply(FUN=mean,X=h,MARGIN=2)
  pdetect = pd/(1+exp(ctil+h))
  res2 = sum(pa*log(pdetect)+(1-pa)*log(1-pdetect))
  testthat::expect_equal(res,res2)
  
  #test for accuracy, 2d case - somewhat more general
  ctil = 1.1
  a = sqrt(2)/2
  O = matrix(c(a,-a,a,a),2,2)
  mu = c(1.2,3.6)
  sigLtil = c(1,2)
  sigRtil = c(3,4)
  pd = 0.8
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  h = t(O) %*% (matrix(envdat,2,3000)-matrix(mu,2,3000))
  for (c1 in 1:(dim(h)[1]))
  {
    for (c2 in 1:(dim(h)[2]))
    {
      if (h[c1,c2]>0)
      {
        h[c1,c2] = h[c1,c2]/sigRtil[c1]
      }else{
        h[c1,c2] = h[c1,c2]/sigLtil[c1]
      }
      
    }
  }
  h = apply(FUN=sum,MARGIN=2,X=h^2)
  h = .5*apply(X=matrix(h,30,100),FUN=mean,MARGIN=2)
  pdetect = pd/(1+exp(ctil+h))
  res2 = sum(pa*log(pdetect)+(1-pa)*log(1-pdetect))
  testthat::expect_equal(res,res2)
  
  #test for correct format, 1d case
  set.seed(1010)
  envdat = array(rnorm(1*30*100),c(1,30,100))
  pa = sample.int(1,100,replace=TRUE)-1
  ctil = 1
  O = matrix(1,1,1)
  mu = 0
  sigLtil = 2
  sigRtil = 3
  pd = 0.8
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  testthat::expect_equal(class(res),"numeric")
  testthat::expect_equal(length(res),1)
  
  #test for accuracy, 1d case - very special case
  sigLtil = 1
  sigRtil = 1
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  h = matrix(envdat^2,30,100)
  h = .5*apply(FUN=mean,X=h,MARGIN=2)
  pdetect = pd/(1+exp(ctil+h))
  res2 = sum(pa*log(pdetect)+(1-pa)*log(1-pdetect))
  testthat::expect_equal(res,res2)
  
  #test for accuracy, 1d case - somewhat more general
  ctil = 1.1
  O = matrix(1,1,1)
  mu = 1.2
  sigLtil = 2
  sigRtil = 3
  pd = 0.8
  res = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  h = envdat-mu
  for (c1 in 1:(dim(h)[2]))
  {
    for (c2 in 1:(dim(h)[3]))
    {
      if (h[1,c1,c2]>0)
      {
        h[1,c1,c2] = h[1,c1,c2]/sigRtil
      }else{
        h[1,c1,c2] = h[1,c1,c2]/sigLtil
      }
    }
  }
  h = .5*apply(FUN=mean,MARGIN=3,X=h^2)
  pdetect = pd/(1+exp(ctil+h))
  res2 = sum(pa*log(pdetect)+(1-pa)*log(1-pdetect))
  testthat::expect_equal(res,res2)
})

test_that("now test the 1d wrapper",{
  
  set.seed(1010)
  envdat = array(rnorm(1*30*100),c(1,30,100))
  pa = sample.int(1,100,replace=TRUE)-1
  
  ctil = 1
  O = matrix(1,1,1)
  mu = 0
  sigLtil = 2
  sigRtil = 3
  pd_math = 3
  pd = 1/(1+exp(-pd_math))
  
  parms = c(ctil,mu,log(sigLtil),log(sigRtil),pd_math)
  res = loglik_orthog_1d(parms,envdat,pa)
  
  #test correct format
  testthat::expect_equal(class(res),"numeric")
  testthat::expect_equal(length(res),1)
    
  #test accuracy  
  res2 = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  testthat::expect_equal(res,res2)
})

test_that("now test the 2d wrapper",{
  
  set.seed(1010)
  envdat = array(rnorm(2*30*100),c(2,30,100))
  pa = sample.int(1,100,replace=TRUE)-1
  
  ctil = 1
  theta = .2
  x = cos(theta)
  y = sin(theta)
  O = matrix(c(x,y,-y,x),2,2)
  mu = c(1.2,-1)
  sigLtil = c(2,3)
  sigRtil = c(4,5)
  pd_math = 3
  pd = 1/(1+exp(-pd_math))
  
  parms = c(ctil,theta,mu,log(sigLtil),log(sigRtil),pd_math)
  res = loglik_orthog_2d(parms,envdat,pa)
  
  #test correct format
  testthat::expect_equal(class(res),"numeric")
  testthat::expect_equal(length(res),1)
  
  #test accuracy  
  res2 = loglik_orthog_nd(ctil,O,mu,sigLtil,sigRtil,pd,envdat,pa)
  testthat::expect_equal(res,res2)
})
