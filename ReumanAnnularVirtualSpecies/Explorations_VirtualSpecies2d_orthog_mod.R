#This is an attempt to explore a virtual species and the xsdm likelihood function
#using the new growth-environment function based on an orthogonal matrix. This
#is a 2d example. It draws from Explore_VirtualSpecies_WithAngel..., except it 
#generates its own virtual species. 
#
#Reuman
#2025 08 13


#**setup

rm(list=ls())
setwd("ReumanAnnularVirtualSpecies/")
source("loglik_orthog.R")
source("expit_logit.R")

#virtual species parameters, modified from the ones Angel provided
mu1 <- 14.2 #same as Angel
mu2 <- 6.8 #same as Angel
sigl1 <- 1.4 #same as Angel
sigl2 <- 0.5 #same as Angel
sigr1 <- 1.35 #same as Angel
sigr2 <- 0.1 #same as Angel
ctil <- -17.6 #same as Angel
pd <- 0.9 #same as Angel
theta <- 0.2
O <- expm::expm(matrix(c(0,theta,-theta,0),2,2))

example_1_param_list_example <- list(
    mu = c(mu1, mu2),
    sigltil = c(sigl1,sigl2),
    sigrtil = c(sigr1, sigr2),
    ctil = ctil,
    pd = pd,
    o_mat = O
  )


#**load environmental data - these data came from Emilio, they have been detrended
#(but not de-meaned), and then we change the precip units (see below)

#load 
library(terra)

bio1 = terra::rast("BIO01-detrended-NM.tif")
bio1 = xsdmMle::example_1_bio01 |> unwrap()
bio1 <- bio1/100
#bio12 = terra::rast("BIO12-detrended-NM.tif")
bio12 = xsdmMle::example_1_bio12 |> unwrap()
bio12 <- bio12/100
bio1a = terra::as.array(bio1)
bio12a = terra::as.array(bio12)
dim(bio1a)
dim(bio12a)

#the units or precip make for really large numbers so let's change them for now,
#maybe to revise later to coordinate with Emilio and Angel
#bio12a = bio12a/10000

env = array(NA, c(2,dim(bio1)))
env[1,,,] = bio1a
env[2,,,] = bio12a

#look at averages 
mbio1a = apply(FUN=mean,MARGIN=c(1,2),X=bio1a)
mbio12a = apply(FUN=mean,MARGIN=c(1,2),X=bio12a)

colbar = rainbow(115)
colbar = colbar[1:100]
library("spam")
fields::image.plot(mbio1a,col=colbar,main="mean, bio 1")
fields::image.plot(mbio12a,col=colbar,main="mean, bio12")

plot(mbio1a,mbio12a,type="p",pch=20,cex=0.25)


#**Generate some artificial detections and non-detections 

#get a map of probabilities of detection
dim(env)
envreshape = aperm(env,c(1,4,2,3))
envreshape = array(envreshape, c(2,39,128*123))
#envreshape = array(envreshape, c(2,39,32*31))
lpd = logprobdetect(ctil,O,mu=c(mu1,mu2),sigLtil=c(sigl1,sigl2),sigRtil=c(sigr1,sigr2),
                    pd=0.9,envdat=envreshape)
lpd = matrix(lpd,128,123)
#lpd = matrix(lpd,32,31)
linpd = exp(lpd)
dim(linpd)
fields::image.plot(linpd,col=colbar,main="prob detect")
image(linpd > 0.5)
#now get a list of detections and nondetections
inds_good = which(linpd > 0.5)
set.seed(101)
locs = c(sample(inds_good,1000,replace=FALSE),
         sample(1:(128*123),
                1000,replace=FALSE))



pa = rbinom(length(locs),1,linpd[locs])
locs = arrayInd(locs, dim(linpd))


## Convert location index (row, col) to cell number
## Get coordinates of each point from the raster
# Convert (row, col) -> cell
r <- bio1[[1]]
cells <- cellFromRowCol(r, row = locs[,1], col = locs[,2])
# Convert cell -> (x, y) coordinates (cell centers, in the raster's CRS)
xy <- xyFromCell(r, cells)
pts <- vect(xy, crs = crs(r))   # point geometry from coordinates
xy <- xy |> as.data.frame()
names(xy) <- c("longitude", "latitude")
# Combine for a neat result: each row is a pair with its coordinates
example_1_occurrence_df <- data.frame(name = "Mus virtualis", xy, presence = pa)
example_1_occurrence_df[ , c("name", "latitude", "longitude", "presence")]

#export as a data object for the R package
usethis::use_data(example_1_occurrence_df, overwrite = TRUE)

# Make points in the raster's CRS

plot(r)
points(pts[ pa == 1], col = "red")
points(pts[ pa == 0], col = "white")

#now plot to make sure it looks right
points(locs[pa==1, 1]/128, locs[pa==1,2]/123,type="p",pch=20,cex=0.5)
points(locs[pa==0,1]/128,locs[pa==0,2]/123,type="p",pch=20,cex=0.5,col="white")

#now get the env data just for the sampled locations
envdat = array(NA,c(2,39,2000))
for (counter in 1:(dim(locs)[1]))
{
  envdat[1,,counter] = env[1,locs[counter,1],locs[counter,2],]
  envdat[2,,counter] = env[2,locs[counter,1],locs[counter,2],]
}

#save for later use
#saveRDS(envdat,"env.Rds")
#example_1_env_array <- aperm(envdat) |> dim()
#usethis::use_data(example_1_env_array)

#example_1_occurence_vector <- pa
#usethis::use_data(example_1_occurence_vector)


#**Maximize the likelihood

#first just call it a couple times
parmsT = c(ctil,theta,mu1,mu2,log(sigl1),log(sigl2),log(sigr1),log(sigr2),logit(pd))
# loglik_orthog_2d(parmsT,envdat,pa)
# loglik_orthog_nd_unconstr(parmsT,envdat,pa)
# exmp = rnorm(9)
# loglik_orthog_2d(exmp,envdat,pa)
# loglik_orthog_nd_unconstr(exmp,envdat,pa)

#now optimize it starting from the best parameters
res1BF_pre = optim(par=parmsT,fn=loglik_orthog_2d,method="BFGS",envdat=envdat,pa=pa,
                   control=list(trace=1000,fnscale=-1,REPORT=1))
res1BF = optim(par=parmsT,fn=loglik_orthog_nd_unconstr,method="BFGS",envdat=envdat,pa=pa,
               control=list(trace=1000,fnscale=-1,REPORT=1))
res1NM = optim(par=parmsT,fn=loglik_orthog_nd_unconstr,method="Nelder-Mead",envdat=envdat,pa=pa,
               control=list(trace=1000,fnscale=-1,maxit=3000)) 
#compare
res1BF_pre$value
res1BF$value
rbind(res1BF_pre$par,res1BF$par) #exact agreement!

res1NM
#Both converged, but NM took much longer and BFGS got to a slightly better value
rbind(res1BF$par,res1NM$par)
#The parameters were pretty similar, but a bit more different in some respects 
#than I might have expected.


#**Now optimize from numerous initial conditions

#do the optimizations

resBest = res1BF
allres = list()
set.seed(103)
for (counter in 1:50)
{
  #generate some start parameters
  parms0 = parmsT+c(runif(1,-2.5,2.5),runif(1,-.2,.2),runif(2,-1,-1),
                    runif(4,-1,1),runif(1,-1,1))
  
  #optimize
  thisres = optim(par=parms0,fn=loglik_orthog_nd_unconstr,method="BFGS",envdat=envdat,pa=pa,
                  control=list(trace=1000,fnscale=-1,reltol=1e-12))
  allres[[counter]] = list(parms0=parms0,optimres=thisres)
  
  #store if better than you have so far
  if (thisres$value>resBest$value)
  {
    resBest = thisres
  }
  
  saveRDS(allres,file="RunningResult_orthog.Rds")
}

#check if you ever beat res1BF
res1BF$value
resBest$value
resBest$value-res1BF$value #ever so slightly better
res1BF$par
resBest$par #virtually the same - so basically these additional optimizations did 
#not really improve us past where we already were

#check the heterogeneity of results
h = sapply(FUN=function(x){x$optimres$value},X=allres)
h
conv = sapply(FUN=function(x){x$optimres$convergence},X=allres)
conv
cbind(h,conv)

#lots are around -629, so look at the params of all those
inds = which(h>-629.4 & conv==0)
pars = sapply(FUN=function(x){x$optimres$par},X=allres[inds])
apply(FUN=function(x){sd(x)},MARGIN=1,X=pars)
apply(FUN=function(x){sd(x)/abs(mean(x))},MARGIN=1,X=pars)
apply(FUN=function(x){diff(range(x))},MARGIN=1,X=pars)
apply(FUN=function(x){diff(range(x))/abs(mean(x))},MARGIN=1,X=pars)
#Parameters ctil, mu1, mu2, and pd are very consistent across these, but 
#theta and the sigmas are not
rbind(pars[2,]*180/pi,pars[c(5:8),],h[inds])
#OK, these are all the same to within the identification of distinct parameters
#that map onto the same function, wich is nice to see. But it also means that,
#for the (artificial) level of heterogeneity that we established in starting 
#conditions for optimization, you CAN go to different isomorphic peaks of the
#log likelihood. 

#Several optima were around -1382, look briefly at those
h[1]
conv[1]
expit(allres[[1]]$optimres$par[9])
sum(pa==1)/length(pa)
#So I bet this is the case that I got before, explored in L 174ff of the file
#Explore_VirtualSpecies_WithAngel... (which was for a different growth-environment
#function and a different dataset), where basically the sigma parameters are large
#so that all locations have probability of detection pd, and then pd is adjusted
#to equal the fraction of locations where there was a detection.


#**See if you can use the hessian

#get the hessian 
hessian = optimHess(par=resBest$par,fn=loglik_orthog_nd_unconstr,envdat=envdat,pa=pa,
                    control=list(fnscale=-1,maxit=1000,trace=1000,REPORT=1,reltol=1e-20))
det(hessian) #not close to singular

#see if you can get the standard errors
ih = solve(-hessian) #this is supposed to be like the covariance of the MLE
diag(ih) 
cbind(resBest$par,sqrt(diag(ih))) #these could actually be plausible as standard errors of the ML parameters

#get the correlation matrix for the mle
D = diag(1/sqrt(diag(ih)))
cormat = D %*% ih %*% D 
diag(cormat) = NA
max(abs(cormat),na.rm=TRUE)
#some of these off-diagonal entries are large, but none are 
#ridiculously huge, so maybe this is good? Find out for sure by profiling.


#**Now let's do profiling

#The function to optimize for the profiling. Note this works with loglik_orthog_nd_unconstr.
#
#Args     
#par      Vector with all the parameters except the one you're profiling
#parnum   Index of the one you are profiling in the original parameter vector, so 
#           could be any integer from 1 to length(par)+1 
#parfix   Fixed value to use for the profiling parameter
#envdat, pa   Same as other functions
#
#Output - the log likelihood
#
loglik_profile_wrap = function(par,parnum,parfix,envdat,pa)
{
  if (parnum==1)
  {
    parms = c(parfix,par)
    return(loglik_orthog_nd_unconstr(parms,envdat,pa))
  }
  if (parnum == length(par)+1)
  {
    parms = c(par,parfix)
    return(loglik_orthog_nd_unconstr(parms,envdat,pa))
  }
  parms = c(par[1:(parnum-1)],parfix,par[parnum:length(par)])
  return(loglik_orthog_nd_unconstr(parms,envdat,pa))
}

#The profiling function. Note this works with loglik_profile_wrap and loglik_orthog_nd_unconstr. 
#
#Args
#parnum       The index of the parameter to profile (1 to 8)
#inc          The increment to use
#numsteps     The number of steps to the left and right to go, max
#alpha        Confidence level for the threshold
#par_optim    Optimal parameter vector from optimizing the whole log likelihood
#value_optim  Result of optimizing the whole likelihood
#envdat, pa   Previous arguments
#
#Output - returns a list with these named elements
#parnum       The input
#x            The value of the profiled parameter
#y            The likelihood maximized across the other parameters
#problems     Were there optimization problems? Boolean, same length as x and y
#par          The optimized other parameters corresponding to each value of the 
#               profiled parameter
#
#Note, when you call this, there needs to exist global variables called
#best_ever_par and best_ever_value which contain the best parameters and log
#likelihood value you have ever obtained, by any means. These should initially
#equal the inputs par_optim and value_optim but they get updated if better values
#are found.
#
make_profile = function(parnum,inc,numsteps,alpha=0.95,par_optim,value_optim,envdat,pa)
{
  #initialization for the right half of the profile
  x_right = seq(from=par_optim[parnum],by=inc,length.out=numsteps+1)
  y_right = NA*numeric(length(x_right))
  y_right[1] = value_optim
  problems_right = NA*logical(length(x_right))
  problems_right[1] = 0
  par_right = matrix(NA,length(par_optim)-1,length(x_right))
  par_right[,1] = par_optim[-parnum]
  
  #downward increment for alpha confidence level, and corresponding threshold
  incr_down = qchisq(alpha,1)/2
  thresh = value_optim - incr_down
  
  #do the profile, right branch
  par0 = par_optim[-parnum] #initially, start from the overall-best parameters
  for (counter in 1:numsteps)
  {
    #do the profiling step
    print(paste0("Profiling right, ",counter," of ",numsteps))
    #function spec for reference: loglik_profile_wrap = function(par,parnum,parfix,envdat,pa)
    thisres = optim(par=par0,fn=loglik_profile_wrap,
                    parnum=parnum,parfix=x_right[counter+1],envdat=envdat,pa=pa,
                    method="BFGS",
                    control=list(fnscale=-1,maxit=500,trace=1000,REPORT=1))
    y_right[counter+1] = thisres$value
    if (thisres$convergence==0 && is.null(thisres$message))
    {
      problems_right[counter+1] = 0
      par0 = thisres$par
    }else{
      problems_right[counter+1] = 1
    }
    par_right[,counter+1] = thisres$par
    
    #if it is better than the best you've ever seen, record
    if (thisres$value>best_ever_value)
    {
      best_ever_value<<-thisres$value
      if (parnum==1)
      {
        best_ever_par<<-c(x_right[counter+1],thisres$par)
      }
      if (parnum == length(thisres$par)+1)
      {
        best_ever_par<<-c(thisres$par,x_right[counter+1])
      }
      if (parnum>1 && parnum<length(thisres$par)+1)
      {
        best_ever_par<<-c(thisres$par[1:(parnum-1)],
                          x_right[counter+1],
                          thisres$par[parnum:length(thisres$par)])
      }
    }
    
    #if you are now below the threshold, stop the iteration
    if (thisres$value<thresh)
    {
      break
    }
  }
  
  #initialize for the left branch
  x_left = seq(from=par_optim[parnum]-inc,by=-inc,length.out=numsteps)
  y_left = NA*numeric(length(x_left))
  problems_left = NA*logical(length(x_left))
  par_left = matrix(NA,length(par_optim)-1,length(x_left))
  
  #do the left branch
  par0 = par_optim[-parnum] #again start from the overall-best parameters
  for (counter in 1:numsteps)
  {
    #do the profiling step
    print(paste0("Profiling left, ",counter," of ",numsteps))
    #function spec for reference: loglik_profile_wrap = function(par,parnum,parfix,envdat,pa)
    thisres = optim(par=par0,fn=loglik_profile_wrap,
                    parnum=parnum,parfix=x_left[counter],envdat=envdat,pa=pa,
                    method="BFGS",
                    control=list(fnscale=-1,maxit=500,trace=1000,REPORT=1))
    y_left[counter] = thisres$value
    if (thisres$convergence==0 && is.null(thisres$message))
    {
      problems_left[counter] = 0
      par0 = thisres$par
    }else{
      problems_left[counter] = 1
    }
    par_left[,counter] = thisres$par
    
    #if it is better than the best you've ever seen, record
    if (thisres$value>best_ever_value)
    {
      best_ever_value<<-thisres$value
      if (parnum==1)
      {
        best_ever_par<<-c(x_left[counter],thisres$par)
      }
      if (parnum == length(thisres$par)+1)
      {
        best_ever_par<<-c(thisres$par,x_left[counter])
      }
      if (parnum>1 && parnum<length(thisres$par)+1)
      {
        best_ever_par<<-c(thisres$par[1:(parnum-1)],
                          x_left[counter],
                          thisres$par[parnum:length(thsires$par)])
      }
    }
    
    #if you are now below the threshold, stop the iteration
    if (thisres$value<thresh)
    {
      break
    }
  }
  
  #put the two branches together
  x = c(x_left[length(x_left):1],x_right)
  y = c(y_left[length(y_left):1],y_right)
  problems = c(problems_left[length(problems_left):1],problems_right)
  par = cbind(par_left[,(dim(par_left)[2]):1],par_right)
  
  #return
  return(list(parnum=parnum,x=x,y=y,problems=problems,par=par))
}

#Plot a profile stored in the format returned by the above function. Currently this 
#is simple but likely it will evolve to be more complex.
#
#Args
#prof       Output of the above function
#alpha      Confidence level to use - only for drawing a horizontal threshold
#filename   File prefix, including path, of where to store results as pdfs. Default 
#             NA goes to default plotting device.
#truval     True parameter value (in the case of a virtual species) to plot as a
#             vertical line, for comparison
#
#Output - makes a plot, returns nothing
#
plot_profile = function(prof,alpha=0.95,filename=NA,truval=NA)
{
  #plot the profile likelihood
  if (!is.na(filename))
  {
    pdf(file=paste0(filename,"LogLik.pdf"))
  }
  
  midind = ceiling(length(prof$x)/2)
  cols = c(rep("black",midind-1),"red",rep("black",midind-1))
  plotyes = (!is.na(prof$x) & !is.na(prof$y))
  goodinds = which(plotyes)
  plot(prof$x[goodinds],prof$y[goodinds],type='o',cex=1,
       xlab="Profiled parameter",ylab="Log likelihood")
  points(prof$x[prof$problems==0],prof$y[prof$problems==0],type="p",pch=20,cex=1,col=cols)
  
  incr_down = qchisq(alpha,1)/2
  lines(range(prof$x),rep(max(prof$y,na.rm=TRUE)-incr_down,2),type="l",lty="dashed")
  
  if (!is.na(truval))
  {
    lines(rep(truval,2),range(prof$y,na.rm=TRUE),type="l",col="red")
  }
  
  if (!is.na(filename))
  {
    dev.off()
  }
  
  #plot each of the other parameters against the profiled parameter
  for (counter in 1:(dim(prof$par)[1]))
  {
    if (!is.na(filename))
    {
      pdf(file=paste0(filename,paste0(filename,"OtherParam",counter,".pdf")))
    }
    
    plot(prof$x[goodinds],prof$par[counter,goodinds],type="o",xlab="Profiled parameter",
         ylab = paste0("Other parameter ",counter),col=cols[goodinds])
    
    if (!is.na(filename))
    {
      dev.off()
    } 
  }
}

#now profile the first parameter - ctil
best_ever_par = resBest$par
best_ever_value = resBest$value
profile1 = make_profile(parnum=1,inc=0.25,numsteps=20,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile1,"Orthog_Profile_ctil.Rds")
plot_profile(prof=profile1,truval=parmsT[1],filename="Orthog_Profile_ctil_") 
best_ever_value-resBest$value 

#NOTE: I ran this once, all the way through, using the likelihood function 
#loglik_orthog_2d, and all results are saved in a sub-folder, OrthogResults1_...
#Then I wrote loglik_orthog_nd_unconst. I then changed this file to call
#that version of the likelihood, and ran it up to here. Since all the results
#I got so far were the same as the one in OrthogResults1_..., I did not consider 
#it necessary to re-run the rest of the code below this point. 

#now profile theta
profile2 = make_profile(parnum=2,inc=0.0025,numsteps=30,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile2,"Orthog_Profile_theta.Rds")
plot_profile(prof=profile2,truval=parmsT[2],filename="Orthog_Profile_theta_") 
best_ever_value-resBest$value 

#now profile mu1
profile3 = make_profile(parnum=3,inc=0.05,numsteps=30,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile3,"Orthog_Profile_mu1.Rds")
plot_profile(prof=profile3,truval=parmsT[3],filename="Orthog_Profile_mu1_") 
best_ever_value-resBest$value 

#now profile mu2
profile4 = make_profile(parnum=4,inc=0.05,numsteps=30,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile4,"Orthog_Profile_mu2.Rds")
plot_profile(prof=profile4,truval=parmsT[4],filename="Orthog_Profile_mu2_") 
best_ever_value-resBest$value 

#now profile sigL1
profile5 = make_profile(parnum=5,inc=0.01,numsteps=50,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile5,"Orthog_Profile_sigL1.Rds")
plot_profile(prof=profile5,truval=parmsT[5],filename="Orthog_Profile_sigL1_") 
best_ever_value-resBest$value 

#now profile sigL2
profile6 = make_profile(parnum=6,inc=0.01,numsteps=50,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile6,"Orthog_Profile_sigL2.Rds")
plot_profile(prof=profile6,truval=parmsT[6],filename="Orthog_Profile_sigL2_") 
best_ever_value-resBest$value

#now profile sigR1
profile7 = make_profile(parnum=7,inc=0.05,numsteps=50,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile7,"Orthog_Profile_sigR1.Rds")
plot_profile(prof=profile7,truval=parmsT[7],filename="Orthog_Profile_sigR1_")
best_ever_value-resBest$value

#now profile sigR2
profile8 = make_profile(parnum=8,inc=0.01,numsteps=50,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile8,"Orthog_Profile_sigR2.Rds")
plot_profile(prof=profile8,truval=parmsT[8],filename="Orthog_Profile_sigR2_") 
best_ever_value-resBest$value

#now do pd
profile9 = make_profile(parnum=9,inc=0.025,numsteps=50,
                        par_optim=best_ever_par,value_optim=best_ever_value,
                        envdat=envdat,pa=pa)
saveRDS(profile9,"Orthog_Profile_pd.Rds")
plot_profile(prof=profile9,truval=parmsT[9],filename="Orthog_Profile_pd_") 
best_ever_value-resBest$value
