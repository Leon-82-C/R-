library(openxlsx)
library(ineq)
library(ggplot2)
library(dplyr)
library(stringr)

workpath <- "E:/work/biopython/crk25-244-fs/CRK25-244-CTRL1/"
setwd(workpath)

clean_data <- read.csv(paste0(workpath,"//1. Clean_data", "//clean_summary.csv"),)
# pie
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

#print(pie)
png("Raw reads classification.png",width = 480*5, height=480*2.5, res = 72*2, bg="transparent")
# png("Raw reads classification.png",width = 300*8, height=300*6, res = 72*4, bg="transparent")
print(pie)
dev.off()




# Base mass value and error rate
data <- read.csv(paste0(workpath,"//1. Clean_data", "//score.csv"), header = FALSE)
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


#print(p2)

png(file = "base_quality_and_error_rate.png",width = 480*3,height = 480*2,res = 72*3)
print(p2)
dev.off()

# base_data = data.frame(x=1:150,A_f=character(150), T_f=character(150),G_f=character(150),C_f=character(150),N_f=character(150))
# for (i in 1:150){
#   json = as.numeric(unlist(str_extract_all(data[6,i], "\\d+")))
#   base_data[i,]$A_f = round(json[1]/sum(json)*100,2)
#   base_data[i,]$T_f = round(json[2]/sum(json)*100,2)
#   base_data[i,]$G_f = round(json[3]/sum(json)*100,2)
#   base_data[i,]$C_f = round(json[4]/sum(json)*100,2)
#   base_data[i,]$N_f = round(json[5]/sum(json)*100,2)
# }
# 
# p3<-ggplot(base_data,aes(x=x, y=A_f)) +
#   geom_line()
# 
# print(p3)
# 
# date = Sys.Date()-1:30
# pop1=sample(100,30)
# pop2=sample(300,30)
# df = data.frame(date,pop1,pop2)
# ggplot(df, aes(x=date,y=pop1))+geom_point()



data <- read.csv(paste0(workpath,"//2. Mapping", "//output.csv"))
data$log2<- log2(data[,4])
data$log10<- log10(data[,4])
x<-data[,4]


# p4 sgRNA Sequencing depth
p4<-ggplot(data, aes(log2)) +
  geom_histogram(color="blue", fill=NA, binwidth=0.2)+
  xlab("log2 sgRNA Read Counts") + ylab("sgRNA count") + 
  scale_x_continuous(breaks=c(0,2,4,6,8,10,12))
#print(p4)

png(file = "sgRNA_sequencing_depth.png",width = 480*3,height = 480*2,res = 72*3)
print(p4)
dev.off()


# p5 Slope of uniformity
N10 <- as.numeric(quantile(data$counts, probs = c(10,90)/100)[1])
N50 <- as.numeric(quantile(data$counts, probs = c(50,90)/100)[1])
N90 <- as.numeric(quantile(data$counts, probs = c(10,90)/100)[2])
# data[which(data$counts<10000),]
p5<-ggplot(data[which(data$counts<15000),], aes(counts)) +
  stat_ecdf(geom="smooth",color="red", size=1)+
  # geom_line(stat = 'ecdf',size=1, color="red") +
  geom_vline(xintercept = N10, linetype="dashed", color='blue') + 
  geom_vline(xintercept = N90, linetype="dashed", color='blue') + 
  annotate("text", x=N10+max(data[which(data$counts<15000),]$counts)/23+50,y=0.1,label=paste0(N10, " reads"), size=3) + 
  annotate("text", x=N90+max(data[which(data$counts<15000),]$counts)/22+50,y=0.2,label=paste0(N90, " reads"), size=3) + 
  annotate("text", x=N90+max(data[which(data$counts<15000),]$counts)/12+150,y=0.8,label=paste0("Skew Ration:", round(N90/N10,2)), size=3)+
  xlab("Sequencing depth") + ylab("Fraction of gRNAs")

#p5
png(file = "uniformity_slope.png", width = 480*3,height = 480*2,res = 72*3)
print(p5)
dev.off()


library(DescTools)
Gini(data$counts)
N50
