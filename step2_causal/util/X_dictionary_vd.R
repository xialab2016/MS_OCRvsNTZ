
dict.match = function(x,y)
{
  xy = which(x %in% y)
  yx = match(x[xy], y)
  
  return(data.frame(
    write = xy,
    read = yx
  ))
}

compile.var.interest <- function(){
  dict.dir =  "/n/data1/hsph/biostat/celehs/lab/feh370/other/UPMC_MS/Dictionary"
  all.fts.file = "all_ms_dictionary.csv"
  var.interest.list <- c( "White_NonHispanic",        "subject_sex_ch",               
     "Age_at_DMT_Initiation",    "Yr_Earliest_DMT_to_Study_DMT"  ,             
     "Followup_Duration",        "Disease_Duration" ,            
     "Utilization_Total",         "calendar_time"  ,        
     "preDMT_pdds_true_outcome",  "preDMT_relapse_true_outcome",
     "enrollment_subtype","subtype")
  
  rpdr.dict = read.csv(here(dict.dir,all.fts.file),
                       stringsAsFactors = FALSE)
  
  var.interest.list <- unique(c(var.interest.list, rpdr.dict$code))
  return(var.interest.list)
}

descr = function(x)
{
  dict.dir =  "/n/data1/hsph/biostat/celehs/lab/feh370/other/UPMC_MS/Dictionary"
  all.fts.file = "all_ms_dictionary.csv"
  out = rep(NA,length(x))
  lowd.var = c( "White_NonHispanic",        "subject_sex_ch",               
                "Age_at_DMT_Initiation",    "Yr_Earliest_DMT_to_Study_DMT"  ,             
                "Followup_Duration",        "Disease_Duration" ,            
                "Utilization_Total",         "calendar_time"  ,        
                "preDMT_pdds_true_outcome",  "preDMT_relapse_true_outcome",
                "enrollment_subtype","subtype")
  lowd.descr = c(
    "White and nonhispanic", 
    "Sex: Male", 
    "Age at DMT initialization",
    "Years since earliest DMT", 
    "Years of follow up", 
    "Years since first MS diagnosis",
    "Total utilization",
    "Calendar year", 
    "Probability of severe disability pre-DMT", 
    "Probability of relapse pre-DMT",
    "MS subtype at enrollment",
    "subtype"
  )
  
  lowd.match = dict.match(x, lowd.var)
  out[lowd.match$write] = lowd.descr[lowd.match$read]
  
  # EHR.key = gsub("_past|_near|_Tsp[1-4]{1}", '',
  #                x)
  
  rpdr.dict = read.csv(here(dict.dir,all.fts.file),
                       stringsAsFactors = FALSE)
  
  rpdr.match = dict.match(x,rpdr.dict$code)
  out[rpdr.match$write] = 
    paste0(rpdr.dict$desc[rpdr.match$read])
  
  # cui.dict = read.csv(paste0(dict.dir,
  #                            ONCE.nlp.file),
  #                     stringsAsFactors = FALSE)
  # 
  # cui.match = dict.match(EHR.key,cui.dict$cui)
  # out[cui.match$write] = 
  #   paste0("NLP: ",cui.dict$term[cui.match$read])
  # 
  # past.pos = grep("_past", x)
  # out[past.pos] = paste0(out[past.pos], " before baseline")
  # near.pos = grep("_near", x)
  # out[near.pos] = paste0(out[near.pos], " near baseline")
  # tsp.pos = grep("_Tsp", x)
  # out[tsp.pos] = paste0(out[tsp.pos], " temporal")
  
  return(out)
}