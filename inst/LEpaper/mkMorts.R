# mkMorts.R  
# Start a SEER*Stat Rate Session and using 
# Mortality - All COD, Aggregated Total U.S. (1969-2024) <Katrina/Rita Population Adjustment> 
# (CDC vital statistics data that amounts to raw death certificates)
# and make a Table with Cause of death recode as pages, Age recode with <1 year olds and 90+ 
# and User-Defined Sex (no totals) as rows, and user defined Year of Death (no totals) as columns. 
# Execute and export to create CDC.txt and CDC.dic and put them in ~/data/CMLepi
search()
library(tidyverse)
search()
# vars=c("COD","sex","a20","year","rate","num","denom")
# d=readr::read_csv("~/data/CMLepi/CDC.txt", col_names=vars,skip=0) # less robust => switch to SEER2R
head(n<-SEER2R::read.SeerStat("~/data/CMLepi/CDC.dic",UseVarLabelsInData=FALSE),3) #get numbers(n)
head(n<-attr(n,"assignColNames")(n,c("cause","sex","age","rate")),3)
head(n<-n|>rename(COD=cause,year=Year_no_total,a20=age,num=Count,denom=Population)|>as_tibble(),3)
#     COD   sex   a20  year  rate     num     denom
#   <int> <int> <int> <int> <dbl>   <int>     <int>
# 1     0     0     0     0  937. 1959092 209143907
# 2     0     0     0     1 2148.   75073   3494217
# 3     0     0     0     2 2128.   74667   3508906
# head(d,3) #same answer. Using dic is more robust to how export was done in SEER*stat (comma vs tab delim)
d=n|>mutate(year=year+1969)
# d=d|>filter(year>=1975)  
d=d|>filter(a20!=20)  #only known ages 
d=d|>mutate(ageMid=ifelse(a20==19,92.3,ifelse(a20==0,0.5,ifelse(a20==1,3,(a20-1)*5+2.5))))
(d=d|>mutate(rate2=num/denom,sex=ifelse(sex==0,"Male","Female")))
tail(d)
SEERaBomb::mkMrtLocal()  #makes ~/data/mrt/mrtUSA.RData from Mx_1x1.txt in ~/data/hmd_countries/USA" 4/6/26 => thru 2024
mrt=NULL #to avoid positron "problem"
load("~/data/mrt/mrtUSA.RData")# mrt is a list of 3 matrices. Used by SEERaBomb::msd() in Figs 5, 6, and 7
mrt[["Both"]][1:5,1:5]
CMLepi::mkAges() #makes ~/data/mrt/Ages.RData from ~/data/mrt/mrtUSA.RData 
Ages=NULL # remove positron "problem"
load("~/data/mrt/Ages.RData") # Ages = list of PY-weighted 5-year bin age-group midpoints 
getAge=function(a20,year,sex) Ages[[sex]][[as.character(a20),as.character(year)]]
(d=d|>mutate(age=pmap_dbl(list(a20,year,sex),getAge))) #update ages 
save(d,file="~/data/CMLepi/cdcMrt.RData") # 248.64k × 10
# save(d,file="~/data/CMLepi/seerMrt.RData") # 336,000 × 10

#the following lines make Generalized Additive Models (GAM): G2 for LC, OC and AC, G6 for CV, IN, CA, DK, ASH and YOC instead of OC
if(1) { # switch to 1 if you need to run these to make G*.RData files ... they take 80 secs
  # system.time(SEERaBomb::mkG2(seerHome="~/data/CMLepi"))#30s so comment after run. Puts .RData files Glc, Goc and Gac in ~/data/CMLepi
  # system.time(SEERaBomb::mkG6(seerHome="~/data/CMLepi"))#50s. Puts G6.RData in ~/data/CMLepi 
  system.time(CMLepi::mkG12())#100s. Puts G12.RData in ~/data/CMLepi 
}

# also do this block once a year for ageDx specific LT estimates of LEs in 
files=c("Deaths_1x1.txt", "Exposures_1x1.txt", "Population.txt", "Mx_1x1.txt")
files=paste0("~/data/hmd_countries/USA/stats/",files)
us_mort=vital::read_hmd_files(files)
save(us_mort,file="~/data/mrt/us_mort.RData") #us_mort is one big tibble used by life table methods in R package vital


