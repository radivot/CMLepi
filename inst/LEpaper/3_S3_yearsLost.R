# 3_S3_yearsLost.R   (This script produces Figures 3A, 3B, 3C a d S3 of an upcoming CML LE paper)
graphics.off();rm(list=ls()) 
library(tidyverse)
tc=function(sz) theme_classic(base_size=sz)
load("~/data/CMLepi/cml12.RData") 
head(d<-d12|>filter(histo3%in%c(9863,9875))) #15325 
table(d$histo3,d$yrdx) #see new code really only starts in 2001 
d=d|>filter(histo3==9863|(histo3=9875)&(yrdx>2000)) 
(d=d|>mutate(histo3=as_factor(histo3)))
D=d|>group_by(yrdx,histo3)|>summarize(mage=mean(agedx))#both 
gh=geom_hline(yintercept=c(50,59),col="gray")
gv=geom_vline(xintercept=c(1992,2007),col="gray")
jco=ggsci::scale_color_jco()
myt=theme(
  legend.key.size = unit(0.4, "cm"),
  legend.position = c(0.20,0.4),
  legend.text = element_text(size = 8),
  legend.title = element_text(size = 8, margin = margin(b = 1, unit = "pt")),
  legend.key.spacing.y = unit(0.0, "cm"),
  legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt")
)
D|>ggplot(aes(x=yrdx,y=mage,group=histo3,col=histo3)) + gh + gv + geom_line()+tc(13)+ jco+
  labs(y="Mean Age at Dx",x="Year of Dx",col="ICD-O-3")+
  scale_x_continuous(breaks=c(1992,2000,2007,2023))+
  scale_y_continuous(breaks=c(50,53,56,59))+myt
ggsave("LE/outs/3A_dxAges.pdf",width=2.5,height=2) 
ggsave("LE/outs/pngs/3A_dxAges.png",width=2.5,height=2) 

# get life expectancy at 59 as function of years
# https://github.com/robjhyndman/vital  updated for US HMD data
library(vital)  
library(tsibble)
files=c("Deaths_1x1.txt", "Exposures_1x1.txt", "Population.txt", "Mx_1x1.txt")
files=paste0("~/data/hmd_countries/USA/stats/",files) #put files above from HMD into here
us_mort=read_hmd_files(files) # function in R package vital
# save(us_mort,file="~/data/mrt/us_mort.RData") # save to replace 3 lines above with one below
# load("~/data/mrt/us_mort.RData")              # when we need to do this again
(D=us_mort |>filter(Sex == "Total", Year >= 1992)|>life_table()|>filter(Age==59))
gh=geom_hline(yintercept=c(24.5),col="gray")
gv=geom_vline(xintercept=c(2019,2024),col="gray")
D|>ggplot(aes(x=Year,y=ex))+gh+gv+ 
  geom_line()+tc(13)+labs(y="LE at Age 59",x="Year") + #ylim(c(0,25))+
  scale_y_continuous(breaks=c(0,6,16,24.5),limits=c(0,25))+
  scale_x_continuous(breaks=c(1992,2000,2010,2019,2024))+
  theme(axis.text.x = element_text(size = 9) )
# ggsave("LE/outs/3B_normalLEs0to25.pdf",width=3,height=2)


D|>ggplot(aes(x=Year,y=ex))+gh+gv+ 
  geom_line()+tc(13)+labs(y="LE at Age 59",x="Year") +
  scale_x_continuous(breaks=c(1992,2000,2010,2019,2024))+
  theme(axis.text.x = element_text(size = 9) )
ggsave("LE/outs/3B_normalLEs.pdf",width=3,height=2)
ggsave("LE/outs/pngs/3B_normalLEs.png",width=3,height=2)

head(d<-d12|>filter(histo3%in%c(9863,9875))) #15325 
d=d|>mutate(surv=ifelse(surv>80,0.001,surv)) # stick with >80 for identifying S=NA cases
d=d|>mutate(surv=ifelse(surv==0,0.001,surv)) # could leave these at 0 here, but to be consistent
table(d$histo3,d$yrdx)
d=d|>filter(histo3==9863|(histo3=9875)&(yrdx>2000)) # >50 deaths by 9875 after year 2000
(Dt=d|>mutate(ageDth=surv+agedx)) 
(Dt=Dt|>mutate(yrDth=floor(surv+yrdx),histo3=as_factor(histo3)))
(Dt=Dt|>filter(status==1))
(DT=Dt|>group_by(yrDth,histo3)|>summarize(mage=mean(ageDth)))
gh=geom_hline(yintercept=c(65,75),col="gray")
DT|>ggplot(aes(x=yrDth,y=mage,group=histo3,col=histo3)) + gh + geom_line()+tc(13)+jco +
  labs(y="Mean Age at Death",x="Year of Death",col="ICD-O-3") + 
  scale_y_continuous(breaks=seq(65,75,5))+geom_smooth()+
  scale_x_continuous(breaks=c(1975,1986,1992,2000,2010,2023))+ myt +
theme(legend.position = c(0.85,0.18))
ggsave("LE/outs/3C_deathsAges.pdf",width=2.5,height=2)
ggsave("LE/outs/pngs/3C_deathsAges.png",width=2.5,height=2)

## now get numbers of deaths by any cause 
(DT=Dt|>group_by(yrDth,histo3)|>summarize(n=n()))
(Dtot=Dt|>group_by(yrDth)|>summarize(n=n()))
Dtot$histo3="Total"
DT=bind_rows(DT,Dtot)
gv=geom_vline(xintercept=c(2000,2002),col="gray")
DT|>ggplot(aes(x=yrDth,y=n,group=histo3,col=histo3)) + gv + geom_line()+tc(13)+jco +
  labs(y="Numbers of Deaths",x="Year of Death",col="ICD-O-3") + 
  guides(x = guide_axis(angle = 55)) +
  # scale_y_continuous(breaks=seq(65,75,5))+geom_smooth()+
  scale_x_continuous(breaks=c(1975,1986,1992,2000,2002,2010,2023))+ myt +
theme(legend.position = c(0.5,0.85))
ggsave("LE/outs/S3_deathsYearAll.pdf",width=3.2,height=3)
DT|>filter(yrDth%in%c(2000,2002))
208/279 #54%

# ## now get numbers of deaths by CML 
# (Dcml=Dt|>filter(CODS=="Chronic Myeloid Leukemia"))
# (DT=Dcml|>group_by(yrDth,histo3)|>summarize(n=n()))
# (Dtot=Dcml|>group_by(yrDth)|>summarize(n=n()))
# Dtot$histo3="Total"
# DT=bind_rows(DT,Dtot)
# gv=geom_vline(xintercept=c(2000,2002),col="gray")
# DT|>ggplot(aes(x=yrDth,y=n,group=histo3,col=histo3)) + gv + geom_line()+tc(13)+jco +
#   labs(y="Numbers of CML Deaths",x="Year of Death",col="ICD-O-3") + 
#   guides(x = guide_axis(angle = 55)) +
#   # scale_y_continuous(breaks=seq(65,75,5))+geom_smooth()+
#   scale_x_continuous(breaks=c(1975,1986,1992,2000,2002,2010,2023))+ myt +
# theme(legend.position = c(0.85,0.85))
# ggsave("LE/outs/S3_deathsYearCML.pdf",width=3.2,height=3)
# DT|>filter(yrDth%in%c(2000,2002))
# 79/146 #54%


## now get numbers of deaths by any leukemia
Dt
(Dl=Dt|>filter(COD2=="LC"))
(DT=Dl|>group_by(yrDth,histo3)|>summarize(n=n()))
(Dtot=Dl|>group_by(yrDth)|>summarize(n=n()))
Dtot$histo3="Total"
DT=bind_rows(DT,Dtot)
gv=geom_vline(xintercept=c(2000,2002),col="gray")
DT|>ggplot(aes(x=yrDth,y=n,group=histo3,col=histo3)) + gv + geom_line()+tc(13)+jco +
  labs(y="Numbers of LC Deaths",x="Year of Death",col="ICD-O-3") + 
  guides(x = guide_axis(angle = 55)) +
  # scale_y_continuous(breaks=seq(65,75,5))+geom_smooth()+
  scale_x_continuous(breaks=c(1975,1986,1992,2000,2002,2010,2023))+ myt +
theme(legend.position = c(0.85,0.85))
ggsave("LE/outs/S3_deathsYearLC.pdf",width=3.2,height=3)
DT|>filter(yrDth%in%c(2000,2002))
79/146 #54%

