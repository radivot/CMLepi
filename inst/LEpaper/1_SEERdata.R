# 1_SEERdata.R  (makes Figure 1A and 1B of a CML LE paper in the works)
graphics.off();rm(list=ls()) 
library(tidyverse)
load("~/data/CMLepi/cml20.RData") 
head(d20<-d20|>filter(histo3%in%c(9863,9875))) #45636
d20$db="SEER20"
D20=d20|>summarize(n=n(),.by = c(yrdx, histo3,db))|>mutate(histo3=factor(histo3))

load("~/data/CMLepi/cml12.RData") 
head(d12<-d12|>filter(histo3%in%c(9863,9875))) #15325 
d12$db="SEER12"
D12=d12|>summarize(n=n(),.by = c(yrdx, histo3,db))|>mutate(histo3=factor(histo3))

load("~/data/CMLepi/cml8.RData") 
head(d8<-d8|>filter(histo3%in%c(9863,9875))) #14919 
d8$db="SEER8"
D8=d8|>summarize(n=n(),.by = c(yrdx, histo3,db))|>mutate(histo3=factor(histo3))
D=bind_rows(D20,D12,D8)|>mutate(db=as_factor(db)) 
Dtot=D|>summarize(n=sum(n),.by = c(yrdx,db))
myt=theme(
  legend.key.size = unit(0.5, "cm"),
  legend.position = c(0.2,0.65),
  legend.text = element_text(size = 9),
  legend.title = element_text(size = 9, margin = margin(b = 1, unit = "pt")),
  legend.key.spacing.y = unit(0.0, "cm"),
  legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt")) 
jco=ggsci::scale_color_jco()
Dtot|>ggplot(aes(x=yrdx,y=n,col=db))+geom_point(size=1)+ jco+
  labs(y="Number of Cases",x="Year of Diagnosis",col="Database")+
  ylim(c(0,NA))+theme_classic(base_size=14)+ myt
ggsave("LE/outs/1A_caseCounts.pdf",width=4,height=2.5) 
ggsave("LE/outs/pngs/1A_caseCounts.png",width=4,height=2.5) 

D|>ggplot(aes(x=yrdx,y=n,col=db,shape=histo3))+geom_point(size=1)+jco+
  labs(y="Number of Cases",x="Year of Diagnosis",col="Database",shape="ICD-O-3")+
  scale_shape_manual(values = c(6,2))+
  ylim(c(0,NA))+theme_classic(base_size=14)+myt
ggsave("LE/outs/1B_countsByCodes.pdf",width=4,height=2.5) 
ggsave("LE/outs/pngs/1B_countsByCodes.png",width=4,height=2.5) 

d=bind_rows(d20,d12,d8) #75880
d=d|>distinct(pick(-db)) # don't count it as different via db being different
d #  unique diagnoses 
(id2=d$id[duplicated(d$id)])# 28903294 in there twice
d|>filter(id%in%id2)
#         id sex   agedx  yrdx histo3 cancer  surv status   COD COD2  COD12 CODS 
#      <int> <fct> <int> <dbl>  <dbl> <chr>  <dbl>  <dbl> <int> <chr> <chr> <fct>
# 1 28903294 Male     42  2006   9863 CML     17.2      0     0 alive alive Alive
# 2 28903294 Male     48  2012   9875 CML     11.4      0     0 alive alive Alive
### so here we only want the early year of Dx entry
d=d|>arrange(yrdx) 
d=d|>distinct(id,.keep_all = TRUE) #remove duplicated id
d|>filter(id%in%id2) #check, yes, we got the first one
#         id sex   agedx  yrdx histo3 cancer  surv status   COD COD2  COD12 CODS 
# 1 28903294 Male     42  2006   9863 CML     17.2      0     0 alive alive Alive
d # 53253 unique cases = number in figure legend; others there were read off by eye
system.time(save(d,file="~/data/CMLepi/cml.RData"))  # 0.1 secs 
# Note: this binary is smaller than cml20.RData (60.8k cases) because it does not include CMML.


hist(d$surv) #outlier cluster past 80 are unknown survival times
(du=d|>filter(surv>80)) # 668 with unknown survival times = 89.7
table(du$status) # 666 of 668 are dead
(d0=d|>filter(surv==0)) #261 likely left registry area right after Dx
table(d$agedx)

dOld=d|>filter(agedx>=90) #1295
table(dOld$status)# 91 alive, 1204 dead
table(dOld$COD2) #635 by LC, 569 by OC
dOldOC=dOld|>filter(COD2=="OC")
sort(table(dOldOC$CODS)) # heart=223, cerebroVasc=25, athero=11 => 223+25+11=259 in text
table(dOld$COD12) #263 by CV (3 more via hypertension + 1 via aortic aneurism)
table(dOld$status,dOld$yrdx) # tells us to take it up thru 2017 to have most cases dead
# dOld=dOld|>filter(surv<80) # 1159 => lost 136 to survival unknown
# dOld=dOld|>filter(surv>0) # 1135  => lost 24 more to survival = 0
dOld=dOld|>mutate(surv=ifelse(surv>80,0.001,surv))
dOld=dOld|>mutate(surv=ifelse(surv==0,0.001,surv))
dOld|>group_by(yrdx)|>summarize(mn=mean(surv))|>t() # and 2017 is where LE peaks before censoring brings it back down
dOld=dOld|>filter(yrdx<=2017)
table(dOld$status) #988 dead, 8 still alive ... was 870 dead, 8 still alive
(dOld=dOld|>mutate(yrG=cut(yrdx,breaks=c(1975,1990,2000,2005,2011,2017),include.lowest=T,dig.lab=4)))
dOld|>group_by(yrG)|>summarize(mn=mean(surv),sd=sd(surv)) 
summary(lm(surv~yrdx,data=dOld))
summary(lmG<-lm(surv~0+yrG,data=dOld))
(ci=round(cbind(coef(lmG),confint(lmG)),2))
paste0(ci[,1]," (",ci[,2],", ",ci[,3],")",collapse=", ")
# "0.98 (0.64, 1.31), 0.79 (0.5, 1.08), 0.86 (0.62, 1.11), 1.15 (0.93, 1.37), 1.6 (1.4, 1.8)"
0.86/3.8 #23%
1.6/4.0 #40%
# Was all this when S=0 and S=NA were excluded from agedx==90. Using S=0.001 instead shortens LEs
# "1.02 (0.67, 1.38), 0.92 (0.6, 1.24), 1 (0.73, 1.27), 1.32 (1.08, 1.57), 1.81 (1.58, 2.03)"
# 1/3.8 #26%
# 1.81/4.0 #45%

d20
# # A tibble: 45,636 × 13
#        id sex    agedx  yrdx histo3 cancer    surv status   COD COD2  COD7  CODS                                                  db    
#     <int> <fct>  <int> <dbl>  <dbl> <chr>    <dbl>  <dbl> <int> <chr> <chr> <fct>                                                 <chr> 
#  1   5253 Female    71  2002   9863 CML    14.0         1   208 OC    YOC   Other Cause of Death                                  SEER20
#  2   9874 Male      33  2002   9875 CML    21.7         0     0 alive alive Alive                                                 SEER20
d|>filter(yrdx>=2000) #45636 ... should be and is the same as d20
# # A tibble: 45,636 × 12
#        id sex    agedx  yrdx histo3 cancer    surv status   COD COD2  COD7  CODS                                                 
#     <int> <fct>  <int> <dbl>  <dbl> <chr>    <dbl>  <dbl> <int> <chr> <chr> <fct>                                                
#  1   5253 Female    71  2002   9863 CML    14.0         1   208 OC    YOC   Other Cause of Death                                 
#  2   9874 Male      33  2002   9875 CML    21.7         0     0 alive alive Alive                                                
table(d20$status) # 18748 deaths by all causes (AC)
table(d20$COD2) # 8194 by leukemia, 10554 by other causes
sort(table(d20$CODS)) 
table(d20$CODS=="Chronic Myeloid Leukemia")       # 5210 by CML
table(d20$CODS=="Aleukemic, Subleukemic and NOS") # 1117 by sub-Leu
table(d20$CODS=="Acute Myeloid Leukemia")          # 772 by AML
table(d20$CODS=="Acute Monocytic Leukemia")        # 8 AMoL => AML=780
table(d20$CODS=="Chronic Lymphocytic Leukemia")   # 220 by CLL
table(d20$CODS=="Acute Lymphocytic Leukemia")     # 134 by ALL
table(d20$CODS=="Other Myeloid/Monocytic Leukemia") # 488 by OML
table(d20$CODS=="Other Acute Leukemia")          # 226 by OAL
table(d20$CODS=="Other Lymphocytic Leukemia") # 19 OLL
1117+772+8+220+134+488+226+19 # 2984
488+226+19 #733 by OL
1117+780+220+134+733#2984 = sum of subleu=1117,AML=780,CLL=220,ALL=134,OL=733
# 2984 deaths by other leukemias is way too high relative to  
table(d20$CODS=="Lung and Bronchus")# 351 lung cancer deaths
#the following also seem high. Make me wonder if zooming out to other leukemias didn't continue to higher levels
table(d20$CODS=="In situ, benign or unknown behavior neoplasm") # 455
table(d20$CODS=="Miscellaneous Malignant Cancer") # 312
table(d20$CODS=="Other Cause of Death") # 1806 

8194*2.4# 19665.6 US CML patient deaths by a leukemia in 2000-2023 among those Diagnosed in 2000-2023
5210/8194 #63% are correct
# these final calcs also exist in mkSEER.R.  They are now also in here since they follow next in the text 
dc=d8|>filter(yrdx<2000)
(dc=dc|>mutate(year=yrdx+surv,status=ifelse(year>2000,0,1)))
table(dc$status) # 1206 alive; 12*1206 = 14472 is prevalence of cases alive entering 2000 
table(d8$status) # 5500 alive, 9419 dead;12*5500 = 66000 is prevalence on dec31 2023


dd=d12|>filter(yrdx>=2000)
table(dd$status) # 7390 deaths by all causes (AC)
table(dd$COD2) # 2079 by leukemia, 2536 by other causes
sort(table(dd$CODS)) 
table(dd$CODS=="Chronic Myeloid Leukemia")       # 1423 by CML  1423/2079=68.4% are correct
table(dd$CODS=="Aleukemic, Subleukemic and NOS") # 197 by sub-Leu  (much less NOS so better in SEER8)
table(dd$CODS=="Acute Myeloid Leukemia")          # 193 by AML
table(dd$CODS=="Acute Monocytic Leukemia")        # 1 AMoL => AML=194
table(dd$CODS=="Chronic Lymphocytic Leukemia")   # 56 by CLL
table(dd$CODS=="Acute Lymphocytic Leukemia")     # 37 by ALL
table(dd$CODS=="Other Myeloid/Monocytic Leukemia") # 117 by OML
table(dd$CODS=="Other Acute Leukemia")          # 52 by OAL
table(dd$CODS=="Other Lymphocytic Leukemia") # 3 OLL
table(dd$CODS=="Lung and Bronchus")# 100 lung cancer deaths  3.5 fold reduction, 5210/1423=3.66 right on


dd=d8|>filter(yrdx>=2000)
table(dd$status) # 3263 deaths by all causes (AC)
table(dd$COD2) # 1428 by leukemia, 1835 by other causes
sort(table(dd$CODS)) 
table(dd$CODS=="Chronic Myeloid Leukemia")       # 978 by CML  978/1428=68.5% are correct
table(dd$CODS=="Aleukemic, Subleukemic and NOS") # 143 by sub-Leu  (much less NOS so better in SEER8)
table(dd$CODS=="Acute Myeloid Leukemia")          # 126 by AML
table(dd$CODS=="Acute Monocytic Leukemia")        # 1 AMoL => AML=127
table(dd$CODS=="Chronic Lymphocytic Leukemia")   # 40 by CLL
table(dd$CODS=="Acute Lymphocytic Leukemia")     # 22 by ALL
table(dd$CODS=="Other Myeloid/Monocytic Leukemia") # 79 by OML
table(dd$CODS=="Other Acute Leukemia")          # 37 by OAL
table(dd$CODS=="Other Lymphocytic Leukemia") # 2 OLL
table(dd$CODS=="Lung and Bronchus")# 77 lung cancer deaths 351/77  4.5 fold reduction, 5210/978=5.3





