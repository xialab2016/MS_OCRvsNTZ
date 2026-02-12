med.range = function(x,digits = 2)
{
  x = x[!is.na(x)]
  paste0(
    format(as.numeric(round(median(x),
                            digits = digits)),nsmall=digits), " (",
    format(as.numeric(round(min(x),
                            digits = digits)),nsmall=digits), '-',
    format(as.numeric(round(max(x),
                            digits = digits)),nsmall=digits), ')'
  )
}

med.q = function(x,digits = 0, q1=0.25, q2=0.75)
{
  x = x[!is.na(x)]
  paste0(
    format(as.numeric(round(median(x),
                            digits = digits)),nsmall=digits), " (",
    format(as.numeric(round(quantile(x, q1),
                            digits = digits)),nsmall=digits), '-',
    format(as.numeric(round(quantile(x,q2),
                            digits = digits)),nsmall=digits), ')'
  )
}

mean.sd = function(x,digits = 2)
{
  x = x[!is.na(x)]
  paste0(
    format(as.numeric(round(mean(x),
                            digits = digits)),nsmall=digits), " (",
    format(as.numeric(round(sd(x),
                            digits = digits)),nsmall=digits),  ')'
  )
}

cnt.rate = function(x,digits = 0)
{
  x[is.na(x)] = 0
  paste0(
    format(as.numeric(sum(x!=0)),nsmall=digits), " (",
    format(round(mean(x!=0)*100),2),  ' %)'
  )
}

cnt.rate.onlypercentage = function(x,digits = 0)
{
  x[is.na(x)] = 0
  paste0(
    format(round(mean(x!=0)*100),2),  ' %'
  )
}


wgt.cnt.rate = function(x,w,digits = 0)
{
  x[is.na(x)] = 0
  w = w/mean(w)
  paste0(
    format(round(sum(w[x!=0]),digits = digits),
           nsmall=digits), " (",
    format(round(mean(w*(x!=0))*100),2),  ' %)'
  )
}

wgt.mean.sd = function(x,w,digits = 2)
{
  w = w[!is.na(x)]
  w = w/mean(w)
  x = x[!is.na(x)]
  paste0(
    format(as.numeric(round(mean(x*w),
                            digits = digits)),nsmall=digits), " (",
    format(as.numeric(round(sqrt(mean((x-mean(x*w))^2*w)),
                            digits = digits)),nsmall=digits),  ')'
  )
}

pval = function(x,digits = 3)
{
  x[is.na(x)] = 1
  x = round(x,digits = digits)
  out = format(x, nsmall = digits)
  out[x<10^(-digits)] = paste0('<',format(10^(-digits),
                                          nsmall = digits))
  gsub("0\\.",'\\.', out)
}

est.ci = function(est,boot,digits = 3)
{
  paste0(
    format(as.numeric(round(est,
                            digits = digits)),nsmall=digits), " (",
    format(as.numeric(round(quantile(boot,probs=0.025),
                            digits = digits)),nsmall=digits), '-',
    format(as.numeric(round(quantile(boot,probs=0.975),
                            digits = digits)),nsmall=digits), ')'
  )
}