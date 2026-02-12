
relabel_death<-function(df){
  
  df_death<- cohort_join%>%filter(!is.na(age_at_death))%>%
    filter(PATIENT_NUM%in%unique(df$PATIENT_NUM))%>%
    mutate(death_month=floor((age_at_death-age_at_t0)*12))%>%
    filter(death_month>0)
  
  df_death_tmp<-df%>%arrange(PATIENT_NUM,desc(month))%>%
    group_by(PATIENT_NUM)%>%
    slice_head(n=1)%>%
    left_join(df_death[,c("PATIENT_NUM","death_month")],by="PATIENT_NUM")%>%
    mutate(death_month=max(death_month,month))
  
  return(df_death_tmp[,c("PATIENT_NUM","month","death_month")])
}
