.libPaths("/home/feh370/R-4.3.1/library")

breslow = function(surv, hr)
{
  X.order = order(-surv[,1],surv[,2])
  surv = surv[X.order,]
  hr = hr[X.order]
  last = rev(!duplicated(rev(surv[,1])))
  evnt = cumsum(surv[,2])
  rsk = cumsum(hr)
  tk = rev(surv[last,1])
  haz = rev(evnt[last]/rsk[last])
  Haz = cumsum(haz)
  
  return(
    data.frame(time = c(0,tk),
         haz = c(0,haz),
         Haz = c(0,Haz))
  )
  
}

expit = function(x)
{
  return(1/(1+exp(-x)))
}

mapt = function(t1,t2)
{
  rank(c(t1,t2),ties.method="max")[1:length(t1)] - rank(t1,ties.method="max")
}


# surv.tr = lY.surv
# status.tr =  lY.status
# hr1.tr = hr1.tst =  exp(SL.cv)
# hr2.tr = hr2.tst = exp(SL2.cv)


CIF.csh = function(surv.tr,status.tr, hr1.tr, hr2.tr, hr1.tst, hr2.tst, 
                   time.grid)
{
  Haz1 = breslow(Surv(surv.tr[,1],as.numeric(status.tr==1)), hr1.tr)
  Haz2 = breslow(Surv(surv.tr[,1],as.numeric(status.tr==2)), hr2.tr)
  k1 = nrow(Haz1)
  
  St = exp(- outer(hr1.tst,Haz1$Haz[-k1]) - 
             outer(hr2.tst,
                   Haz2$Haz[mapt(Haz1$time[-k1],Haz2$time)]))
  F1t = cbind(0,t(apply(St* outer(
    hr1.tst,Haz1$haz[-1]),1,cumsum)))[,mapt(time.grid,Haz1$time)]
  return(F1t)
}

file.backlog = function(proj.dir,file.init, version)
{
  # use the data if exact match found
  if(file.exists(paste0(proj.dir,
                        file.init)))
  {
    return(paste0(proj.dir,
                  file.init))
  }
  
  # Identify the pattern: letter number letter number...
  version.tag = strsplit(version, "[0-9]")[[1]]
  version.num = setdiff(
    strsplit(version, "[a-z]*|[A-Z]*")[[1]], 
    "")
  poslist = c(rbind(1:length(version.tag),
                    length(version.tag)+
                      1:length(version.num)))
  poslist = poslist[!duplicated(poslist)]
  tagnum = c(version.tag,version.num)[poslist]
  for(jpos in length(tagnum):2)
  {
    if((jpos %% 2 == 0) & as.integer(tagnum[jpos])>1)
    {
      for(jnum in (as.integer(tagnum[jpos])-1):1)
      {
        version.new = paste(c(tagnum[1:(jpos-1)],
                              jnum),collapse = '')
        file.new = gsub(paste0('_',version,'.'),
                        paste0('_',version.new,'.'),
                        file.init)
        if(file.exists(paste0(proj.dir,
                              file.new)))
        {
          warning(paste0("Version ", version, " was not found. ",
                         "Loaded ", version.new, " instead."))
          return(paste0(proj.dir,
                        file.new))
        }
      }
    }
    
    # Try remove the additional tags
    version.new = paste(tagnum[1:(jpos-1)],collapse = '')
    file.new = gsub(paste0('_',version,'.'),
                    paste0('_',version.new,'.'),
                    file.init)
    if(file.exists(paste0(proj.dir,
                          file.new)))
    {
      warning(paste0("Version ", version, " was not found. ",
                     "Loaded ", version.new, " instead."))
      return(paste0(proj.dir,
                    file.new))
    }
      
  }
  
  file.new = gsub(paste0('_',version,'.'),
                  paste0('.'),
                  file.init)
  if(file.exists(paste0(proj.dir,
                        file.new)))
  {
    warning(paste0("Version ", version, " was not found. ",
                   "Loaded base version instead."))
    return(paste0(proj.dir,
                  file.new))
  }
  
  stop(paste0("Cannot find any version of ", file.new, ". "))
  
}

file.backlog2 = function(proj.dir, fname, type, version)
{
  fname = paste0(fname, version, '.', type)
  return(file.backlog(proj.dir,fname,version))
}
  
load.packlist = function(pak.list)
{
  for (pak in pak.list)
  {
    yo = require(pak, character.only = T)
    if(!yo)
    {
      install.packages(pak,repos = "http://cran.us.r-project.org",
                       lib = "~/R-4.2.1/")
      require(pak, character.only = T)
    }
  }
  return(invisible())
}