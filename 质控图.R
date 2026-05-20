library(openxlsx)
library(ineq)
library(ggplot2)
library(dplyr)
library(stringr)
workpath <- "E://crk26-129-fs/CRK26-129-FS1-3/"

setwd(workpath)

clean_data <- read.csv(paste0(workpath,"1. Clean_data", "/clean_summary.csv"))
# 饼状图
data<-data.frame(label=c("Clean reads in read1","Discard reads"),
                 value=c(clean_data[1,3],clean_data[1,4]))

data$pct <- paste0(round(data$value/sum(data$value) *100,1),'%')

pie <- ggplot(data,aes(x=c(1,1.5),y=value,fill=label))+
  geom_bar(stat = 'identity',width = 8,size = 1.5,position ="stack", color="white")+
  geom_text(aes(x=1.2,y=sum(value)-cumsum(value)+value/2 ,label=pct),size=8)+
  scale_fill_manual(values=c("#CCCCCC", "#D01027"))+
  theme_bw()+
  theme(rect = element_rect(fill = "transparent"),
        plot.background = element_rect(fill = "transparent", color = NA),
        legend.title = element_blank(),
        legend.position = "right",
        legend.text = element_text(colour = 'black',size = 16),
        axis.text = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        panel.border = element_blank(),
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5,vjust=-5,size = 25),
  )+
  coord_polar(theta = 'y')

print(pie)
png("Raw reads classification_HHQC_3.png",width = 300*8, height=300*6, res = 72*4, bg="transparent")
print(pie)
dev.off()




# 碱基质量值与错误率
data <- read.csv(paste0(workpath,"1. Clean_data", "/score.csv"), header = FALSE)
score_data = data.frame(x=1:150,score=as.numeric(data[1,1:150])/as.numeric(data[2,1:150]))

p2<-ggplot(score_data, aes(x=x,y=score)) +
  geom_point(size=1, color="#D01027")+
  geom_line(color="#D01027")+
  scale_y_continuous(name="Mean Quality",
                     sec.axis = sec_axis(~./100,name = 'Error Rate(%)',breaks = seq(0,0.4,0.05)),
                     expand = c(0,0),limits = c(0,42),
                     breaks = seq(0,40,5))+
  # coord_cartesian(ylim = c(0, 40)) +
  xlab("Base Position ") +
  geom_point(data=score_data, aes(x=x,y=10^(-score/10)*100*100) ,color="#00913a", size=1) +
  geom_line(data=score_data, aes(x=x,y=10^(-score/10)*100*100),color="#00913a")+
  theme(panel.background = element_rect(fill = '#c2dcf2', colour = 'white'))


print(p2)

png(file = "base_quality_and_error_HHQC_3.png",width = 480*3,height = 480*2,res = 72*3)
print(p2)
dev.off()