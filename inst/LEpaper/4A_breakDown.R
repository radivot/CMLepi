## 4A_breakDown.R
graphics.off();rm(list=ls())#clear plots and environment 
library(tidyverse)
library(vital)  
library(tsibble)
load("~/data/mrt/us_mort.RData") #us_mort is a class vital object (single tibble-like)  
load("~/data/mrt/mrtUSA.RData")#mrt is list of 3 matrices
load("~/data/CMLepi/cml20.RData") #made in mkSEER.R
(d20=d20|>filter(histo3==9863,agedx<90)) #26748
d20=d20|>mutate(surv=ifelse(surv>80,0.001,surv)) # S=NA cases =>0.001
d20=d20|>mutate(surv=ifelse(surv==0,0.001,surv)) # S=0 => 0.001
d=d20|>select(yrdx,agedx,sex,surv,status) 

# dt=d20|>filter(agedx>=80,agedx<90) #4.7k
# (D=SEERaBomb::msd(dt,mrt,brkst=c(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15)))
# D=D|>rename(Group="sex")|>select(Group,int,everything())
# (D=SEERaBomb::foldD(D,keep=c("int")))
# (dL=tibble(t=5:25,EAR=c(rep(0.1,21))))

gx=xlab("Years Since Diagnosis")
gl=geom_line()
gp=geom_point()
gyE=ylab("Excess Absolute Risk of Death")
tc=function(sz) theme_classic(base_size=sz)
geE=geom_errorbar(aes(ymin=LL,ymax=UL),width=0.2)#for absolute risks
gh0=geom_hline(yintercept=0)
txt="Age at Diagnosis in 54-64"
# ghp06=geom_hline(yintercept=0.06,col="gray")
gv0=geom_vline(xintercept=0,col="gray")
jco=ggsci::scale_color_jco()
# 1. #0073C2FF (A deep, professional blue)
# 2. #EFC000FF (A prominent mustard yellow)
# 3. #868686FF (A muted neutral gray)
ccEAR=coord_cartesian(ylim=c(0,0.1))
dt=d20|>filter(agedx>=54,agedx<65) #8.2k
ghp01=geom_hline(yintercept=0.016,col="gray")
(D=SEERaBomb::msd(dt,mrt,brkst=c(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21)))
D=D|>rename(Group="sex")|>select(Group,int,everything())
(D=SEERaBomb::foldD(D,keep=c("int")))
(dL22=tibble(t=22:51,EAR=rep(D$EAR[22],30)))
(dL=tibble(t=20:51,EAR=rep(0.03,32)))
D|>ggplot(aes(x=t,y=EAR))+gv0+gp+gl+gx+gyE+gh0+ghp01+tc(13)+geE+ccEAR+jco+
  geom_line(data=dL22,col="#0073C2FF",linewidth=1)+
  geom_line(data=dL,col="#0073C2FF",linewidth=1)+
  scale_y_continuous(breaks=c(0,0.016,0.03,0.05,0.075,0.1)) +
  ggtitle(txt)+  theme(plot.title = element_text(size = 10))
ggsave("LE/outs/4A_breakDown.pdf",width=4,height=3)
(Vit=us_mort|>filter(Sex == "Total", Year == 2024))
Vit=Vit|>filter(Age>58)
(n59=Vit|>life_table()|>filter(Age==59)) # 24.5 years
vit=Vit|>mutate(Mortality=0.016+Mortality)
vit|>life_table()|>filter(Age==59) #19.7 years =>lost 4.8 lost to slab
dD=D|>filter(t<20)
length(vit$Mortality) #52 long
length(dD$EAR) #20 long, so add 32
vit=Vit  #reset Vit
vit$Mortality=vit$Mortality+c(dD$EAR,dL$EAR) 
(v59=vit|>life_table()|>filter(Age==59)) # 16 years so 24.5-16 = 8.5 is total missing, 3.7 to spike and rear 

dD22=D|>filter(t<22)
length(dD22$EAR) #22 long, so add 30
vit=Vit  #reset Vit
vit$Mortality=vit$Mortality+c(dD22$EAR,dL22$EAR) 
(v59=vit|>life_table()|>filter(Age==59)) # 16 years so 24.5-15.5 = 9.0 is total missing, 4.2 to spike and rear 


dD=D|>filter(t<10)
(lenV=length(vit$Mortality)) #52 long
(lenD=length(dD$EAR)) #10 long, so add 42
vit=Vit  #reset Vit
vit$Mortality=vit$Mortality+c(dD$EAR,rep(0.016,42))
vit|>life_table()|>filter(Age==59) # 16.7 years so 24.5-16.7 = 7.8  to spike and slab, so 3.0 to spike and 0.7 or 1.2 to rear 

vit=Vit  #reset Vit to ask what doubling mortality does stating at age 59
vit$Mortality=vit$Mortality*2
vit|>life_table()|>filter(Age==59) # 18.7 years so 24.5-18.7 = 5.8 lost by doubling mortality (i.e. <25%)
5.8/24.5 #23.6% to be precise, note that slab and rear add up to 4.8+0.7=5.5 (close to 5.8), spike of 3 is real diff.

