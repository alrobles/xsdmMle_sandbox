expit = function(x)
{
  return(1/(1+exp(-x)))
}

logit = function(p)
{
  return(log(p/(1-p)))
}