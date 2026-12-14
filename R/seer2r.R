#' Convert db.txt db.dic files generated in a SEER*stat Case Listing session into an R tibble
#'
#'
#'
#' @param db database name.
#' @param path folder name.
#' @returns A tibble.
#' @importFrom SEER2R read.SeerStat
#' @importFrom dplyr mutate rename filter select bind_cols as_tibble relocate
#' @importFrom stringr str_sub
#' @importFrom forcats as_factor
#' @export
seer2r=function(db,path="~/data/CMLepi") {
  # pak::pak("cran/SEER2R") #installs fine from  GitHub even though no longer on CRAN
  # library(SEER2R)
  # db="cml8"
  # path="~/data/CMLepi"
  # gimmick to get rid of unwanted notes in R CMD check
  id=sex=agedx=histo3=surv=yrdx=cancer=COD=CODS=COD2=COD12=Year=Age=ICDO3=mapCOD12=NULL

  (inF=file.path(path,paste0(db,".dic")))
  dn = read.SeerStat(inF,UseVarLabelsInData=FALSE) #get numbers
  dn<-attr(dn,"assignColNames")(dn,c("id","sex","Age","Year","ICDO3","surv","COD"))
  (d=dn|>rename(yrdx=Year,agedx=Age,histo3=ICDO3)|>as_tibble())
  d=d|>mutate(yrdx=yrdx+1800,surv=surv/365.25)
  d=d|>mutate(histo3=histo3+8000)
  d=d|>mutate(status=as.numeric(COD>0),.after=surv)
  d=d|>mutate(sex=ifelse(sex==1,"Male","Female"))
  (d=d|>mutate(sex=as_factor(sex)))

  # c = SEER2R::read.SeerStat(inF,UseVarLabelsInData=TRUE)
  dc = read.SeerStat(inF,UseVarLabelsInData=TRUE)
  dc<-attr(dc,"getSubDataByVarName")(dc,c("COD_to_site_recode"))
  d$CODS=dc
  d=d|>filter(histo3%in%c(9863,9875,9945)) #leave out rare jCMML=9946 and atypical CML=9876
  (d=d|>mutate(cancer=ifelse(histo3%in%c(9863,9875),"CML","CMML"),.after=histo3))
  d=d|>filter(agedx<120) #leave out unknown ages coded as age = 125 (in case default is unchecked in Selection)
  d=d|>mutate(COD2=ifelse(COD==0,"alive",ifelse((COD>=74)&(COD<=85)|(COD==89),"LC","OC")),.after=COD)
  d=d|>mutate(CODS=as_factor(CODS)) #to save a little memory

  # mapCOD7=function(D){
  #   COD=D$COD #start with vec of integers. Map to a vec of Strings
  #   CODt=rep("UNK",dim(D)[1]) #set default to "unknown" type of death
  #   CODt[COD==0]="alive"
  #   CODt[(COD>=1)&(COD<=73)|(COD==86)|(COD==90)]="CA"
  #   CODt[(COD>=74)&(COD<=85)|(COD==89)]="LC"
  #   CODt[COD==130]="CA" #in situ (benign)
  #   CODt[(COD>=133)&(COD<=145)]="IN" # infection
  #   CODt[COD==148]="DK"  # diabetes
  #   CODt[COD==151]="YOC"  # alzheimers -> yet other causes
  #   CODt[COD==154]="CV"  # heart disease
  #   CODt[COD==157]="CV" # hypertension without HD
  #   CODt[COD==160]="CV"  #cerebroVasc"
  #   CODt[COD==163]= "CV" #"athero"
  #   CODt[COD==166]= "CV"     #"aoritic aneurysm"
  #   CODt[COD==169]= "CV"  #"other disease of Vasc"
  #   CODt[COD==172]= "IN" #"pneumonia"
  #   CODt[COD==175]="YOC" # COPD, no signal so smoking makes both. chronic obstructive pulminary disease
  #   CODt[COD==178]="YOC" # ulcer
  #   CODt[COD==181]="YOC" # liver disease
  #   CODt[COD==184]="DK" # kidney disease
  #   CODt[COD==199]="ASH" #"accidents"
  #   CODt[COD==202]="ASH"  #"suicide"
  #   CODt[COD==205]="ASH" # homocide"
  #   CODt[COD%in%c(187,190,193)]="YOC" # perinatal conditions
  #   CODt[COD%in%c(196,208,252)]="YOC" # other causes, including ill-defined and unknown
  #   # CODt[COD==252]="UNK" # same if no comment => all accounted for
  #   D$COD7=CODt
  #   D|>relocate(COD7, .after = COD2)
  # }
  # d=mapCOD7(d)
  mapCOD12=function(D){
    COD=D$COD #start with vec of integers. Map to a vec of Strings
    CODt=rep("UNK",dim(D)[1]) #set default to "unknown" type of death
    CODt[COD==0]="alive"
    CODt[(COD>=1)&(COD<=73)|(COD==90)]="CA"
    CODt[(COD>=74)&(COD<=85)|(COD==89)]="LC"
    CODt[COD==86]="MCA" #Miscellaneous malignant CAncer
    CODt[COD==130]="BEN" #in situ (benign)
    CODt[(COD>=133)&(COD<=145)]="IN" # infection
    CODt[COD==148]="DK"  # diabetes
    CODt[COD==151]="MSPC"  # alzheimers -> miscellaneous specific cause
    CODt[COD==154]="CV"  # heart disease
    CODt[COD==157]="CV" # hypertension without HD
    CODt[COD==160]="CV"  #cerebroVasc"
    CODt[COD==163]= "CV" #"athero"
    CODt[COD==166]= "CV"     #"aoritic aneurysm"
    CODt[COD==169]= "CV"  #"other disease of Vasc"
    CODt[COD==172]= "IN" #"pneumonia"
    CODt[COD==175]="COPD" # COPD, chronic obstructive pulminary disease
    CODt[COD==178]="MSPC" # ulcer
    CODt[COD==181]="MSPC" # liver disease
    CODt[COD==184]="DK" # kidney disease
    CODt[COD==196]="ILL" # ill-defined and unknown"
    CODt[COD==199]="ASH" #"accidents"
    CODt[COD==202]="ASH"  #"suicide"
    CODt[COD==205]="ASH" # homocide"
    CODt[COD%in%c(187,190,193)]="MSPC" # perinatal conditions
    CODt[COD==208]="OCD" # Other Causes of Death = 208
    CODt[COD==252]="OCD" # no DC or DC but no COD => send OCD
    # CODt[COD==252]="UNK" # no DC or DC but no COD (decide later where to send these)
    D$COD12=CODt
    D|>relocate(COD12, .after = COD2)
  }
  mapCOD12(d)
}
